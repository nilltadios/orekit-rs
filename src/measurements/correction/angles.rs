//! Corrections of angles.
use super::super::partials::{number, Place, Unknowns, V, WITHOUT_SHIFT};
use super::super::passage::Case;
use super::super::{wrap, Kind, Satellite, C};
use super::atmosphere;
use crate::errors::Error;
use crate::ionosphere::Source;
use crate::frames::dual::Timed;
use crate::math::fast::{atan2, exp, normalize_angle, tan, TWO_PI};
use crate::math::gradient::{Gradient, Real, Triple};
use crate::math::{Convention, Rotation, Vector3};
use std::f64::consts::FRAC_PI_2;

/// What the way of the satellite during the delay by the ionosphere adds to its azimuth and elevation.
pub(super) fn ionosphere(case: &Case, source: Source, frequency: f64, values: &mut [f64; 2]) -> Result<(), Error> {
    let Kind::AzimuthElevation { near } = *case.kind else { return Ok(()) };
    let (state, ellipsoid) = (case.passage.satellite(case.satellite)?, &case.observer.ellipsoid);
    let station = |s: &Satellite| Ok::<_, Error>(case.observer.known_at(case.earth, s.date)?.station);
    // how the Earth is turned at the date by the clock of the station, as in Orekit
    let turned = case.earth.gcrf_to_itrf(case.date, None).rotation;
    let angles = |s: &Satellite| {
        let p = station(s)?.after(turned).local(s.by_elements().0);
        let azimuth = atan2(p.x, p.y);
        let azimuth = if azimuth < 0.0 { azimuth + TWO_PI } else { azimuth };
        Ok::<_, Error>([wrap(azimuth, near), p.delta()])
    };
    let itrf = case.earth.gcrf_to_itrf(state.date, None).rotation;
    let delay = atmosphere::ionosphere(&source, frequency, ellipsoid, itrf, &state, station(&state)?.inverse().local(Vector3::ZERO))?;
    let (now, before) = (angles(&state)?, angles(&state.after(-(delay / C))?)?);
    for i in 0..2 { values[i] += before[i] - now[i]; }
    Ok(())
}

pub(super) fn parallactic_refraction(case: &Case, height: f64, index: f64, values: &mut [f64; 2]) -> Result<(), Error> {
    let Kind::RaDec { near, axes } = *case.kind else { return Ok(()) };
    let (state, observer) = (case.passage.satellite(case.satellite)?, case.observer);
    let (itrf, position) = (|date| case.earth.gcrf_to_itrf(date, None).rotation, state.by_elements().0);
    let altitude = observer.ellipsoid.geodetic(itrf(case.date).apply(position)).altitude;
    let station = observer.at_date(case.earth, case.date).station.after(itrf(observer.clock.correct(case.date)?));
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
    Ok(())
}

/// The direction in which something is seen by a moving station, whose velocity over that of light is `-v`, turned into that for a station at rest.
pub(in crate::measurements) fn at_rest<T: Real>([alpha, delta]: [T; 2], v: Triple<T>, sin_cos: impl Fn(T) -> (T, T), quotient: impl Fn(T, T) -> T) -> Triple<T> {
    let ((sa, ca), (sd, cd)) = (sin_cos(alpha), sin_cos(delta));
    let direction = Triple([ca * cd, sa * cd, sd]);
    let slower = (-v.norm_sq()).and_one().sqrt();
    let along = quotient(direction.dot(v), slower.and_one()).and_one();
    direction.scale(slower) + v.scale(along)
}

pub(super) fn aberration(case: &Case, barycenter: Vector3, near: f64, axes: Rotation, values: &mut [f64; 2]) {
    let velocity = case.observer.to_sky(case.earth, case.date, Some(axes)).position_velocity(Vector3::ZERO, Vector3::ZERO).1;
    let seen = at_rest(*values, (barycenter - velocity).scale(1.0 / C).into(), crate::math::fast::sin_cos, |a, b| a / b).0;
    let seen = Vector3::new(seen[0], seen[1], seen[2]);
    *values = [wrap(seen.alpha(), near), seen.delta()];
}

/// The same with derivatives for the place of the station. Orekit leaves out those for the state of the satellite, which hardly matter.
pub(super) fn aberration_with_derivatives<const N: usize>(case: &Case, barycenter: Vector3, near: f64, axes: Rotation, chosen: u32, rows: &mut [Gradient<N>; 2]) {
    let place = Place::new(case.observer, case.earth, Unknowns::bits(6, chosen), 3, Some(std::array::from_fn(|k| WITHOUT_SHIFT + k)));
    let velocity = place.moving_seen_from(case.date, axes).1;
    let v: V<N> = (V::from(barycenter) - velocity).times(1.0 / C);
    let seen = at_rest(rows.map(|r| number(r.v)), v, Timed::sin_cos, |a, b| a / b);
    let [x, y, z] = seen.0;
    let (alpha, delta) = (y.atan2(x), Real::asin(z / seen.norm()));
    for (row, new) in rows.iter_mut().zip([alpha + (normalize_angle(alpha.v, near) - alpha.v), delta]) {
        row.v = new.v;
        for j in 6..N { if chosen >> (j - 6) & 1 != 0 { row.d[j] += new.d[j]; } }
    }
}
