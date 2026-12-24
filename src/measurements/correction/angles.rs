//! Corrections of angles.
use super::super::partials::{number, Place, Unknowns, V};
use super::super::passage::Case;
use super::super::{wrap, Kind, Satellite, C};
use super::atmosphere;
use crate::ionosphere::Klobuchar;
use crate::frames::dual::Timed;
use crate::frames::{Spin, Transform};
use crate::math::fast::{atan2, exp, normalize_angle, tan, TWO_PI};
use crate::math::gradient::{Gradient, Real, Triple};
use crate::math::{Convention, Rotation, Vector3};
use std::f64::consts::FRAC_PI_2;

/// What the way of the satellite during the delay by the ionosphere adds to its azimuth and elevation.
pub(super) fn ionosphere(case: &Case, model: &Klobuchar, frequency: f64, values: &mut [f64; 2]) -> Option<()> {
    let Kind::AzimuthElevation { near } = *case.kind else { return Some(()) };
    let (state, station, ellipsoid) = (case.passage.satellite(case.satellite)?, case.observer.station, &case.observer.ellipsoid);
    // where the station is at the date by its clock, as in Orekit
    let sky = station.after(case.earth.gcrf_to_itrf(case.date, None).rotation);
    let angles = |s: &Satellite| {
        let p = sky.local(s.by_elements().0);
        let azimuth = atan2(p.x, p.y);
        let azimuth = if azimuth < 0.0 { azimuth + TWO_PI } else { azimuth };
        [wrap(azimuth, near), p.delta()]
    };
    let itrf = case.earth.gcrf_to_itrf(state.date, None).rotation;
    let delay = atmosphere::ionosphere(model, frequency, ellipsoid, itrf, &state, station.inverse().local(Vector3::ZERO))?;
    let (now, before) = (angles(&state), angles(&state.after(-(delay / C))?));
    for i in 0..2 { values[i] += before[i] - now[i]; }
    Some(())
}

pub(super) fn parallactic_refraction(case: &Case, height: f64, index: f64, values: &mut [f64; 2]) -> Option<()> {
    let Kind::RaDec { near, axes } = *case.kind else { return Some(()) };
    let (state, observer) = (case.passage.satellite(case.satellite)?, case.observer);
    let (itrf, position) = (|date| case.earth.gcrf_to_itrf(date, None).rotation, state.by_elements().0);
    let altitude = observer.ellipsoid.geodetic(itrf(case.date).apply(position)).altitude;
    let station = observer.station.after(itrf(observer.clock.correct(case.date)));
    let back = station.inverse();
    let place = back.rotation.compose(axes, Convention::FrameTransform).apply(back.offset);
    let sight = axes.apply(position) - place;
    let to_local = axes.revert().compose(station.rotation, Convention::FrameTransform);
    let local = to_local.apply(sight);
    let elevation = local.delta();
    if elevation > 0.0 {
        let ratio = altitude / height;
        let higher = elevation + (1.0 - index) * tan(FRAC_PI_2 - elevation) * (exp(-ratio) - 1.0) / ratio;
        let seen = to_local.revert().apply(Vector3::from_angles(local.alpha(), higher));
        *values = [wrap(values[0] + (seen.alpha() - sight.alpha()), near), values[1] + (seen.delta() - sight.delta())];
    }
    Some(())
}

/// The direction in which something is seen by a moving station, whose velocity over that of light is `-v`, turned into that for a station at rest.
fn at_rest<T: Real>([alpha, delta]: [T; 2], v: Triple<T>, sin_cos: impl Fn(T) -> (T, T), quotient: impl Fn(T, T) -> T) -> Triple<T> {
    let ((sa, ca), (sd, cd)) = (sin_cos(alpha), sin_cos(delta));
    let direction = Triple([ca * cd, sa * cd, sd]);
    let slower = (-v.norm_sq() + T::ONE).sqrt();
    let along = quotient(direction.dot(v), slower + T::ONE) + T::ONE;
    direction.scale(slower) + v.scale(along)
}

pub(super) fn aberration(case: &Case, barycenter: Vector3, values: &mut [f64; 2]) {
    let Kind::RaDec { near, axes } = *case.kind else { return };
    let s = case.observer.station.at_rest().after(&case.earth.gcrf_to_itrf(case.date, None));
    let to_sky = Transform { translation: s.offset, velocity: s.drift, spin: s.spin }.inverse().then(&Spin { rotation: axes, rate: Vector3::ZERO }.into());
    let velocity = to_sky.position_velocity(Vector3::ZERO, Vector3::ZERO).1;
    let seen = at_rest(*values, (barycenter - velocity).scale(1.0 / C).into(), crate::math::fast::sin_cos, |a, b| a / b).0;
    let seen = Vector3::new(seen[0], seen[1], seen[2]);
    *values = [wrap(seen.alpha(), near), seen.delta()];
}

/// The same with derivatives for the place of the station. Orekit leaves out those for the state of the satellite, which hardly matter.
pub(super) fn aberration_with_derivatives<const N: usize>(case: &Case, barycenter: Vector3, near: f64, axes: Rotation, chosen: u32, rows: &mut [Gradient<N>; 2]) {
    let place = Place::new(case.observer, case.earth, Unknowns { first: 6, chosen }, 3);
    let velocity = place.moving_seen_from(case.date, axes).1;
    let v: V<N> = (V::from(barycenter) - velocity).scale(number(1.0 / C));
    let seen = at_rest(rows.map(|r| number(r.v)), v, Timed::sin_cos, |a, b| a / b);
    let [x, y, z] = seen.0;
    let (alpha, delta) = (y.atan2(x), Real::asin(z / seen.norm()));
    for (row, new) in rows.iter_mut().zip([alpha + number(normalize_angle(alpha.v, near) - alpha.v), delta]) {
        row.v = new.v;
        for (d, n) in row.d.iter_mut().zip(new.d) { *d += n; }
    }
}
