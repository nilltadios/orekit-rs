//! Frames of the Sun, the Moon and the planets for the C interface.
//!
//! A frame is given by what it is centered on, in the order of [`Center::ALL`], and its axes: 0 aligned with ICRF, 1 along the
//! equator of the body, 2 turning with it, 3 and 4 at the Lagrange points L1 and L2 with a second body, 5 rotating with that body
//! about the center of mass, 6 at a station on an ellipsoid.
use super::Context;
use crate::bodies::poles::{self, Pole, Series, Wave};
use crate::bodies::{moon, sun, BodyAxes, BodyFrame, Center, Ephemeris, LagrangeFrame, Libration, Moment};
use crate::ccsds::Motion;
use crate::ellipsoid::Ellipsoid;
use crate::frames::{Conditions, FullTransform, Grid, Interpolating, Shifting, StaticTransform, Transform};
use crate::ground::Station;
use crate::magnetic::{Field, FieldWork};
use crate::math::Vector3;
use crate::time::Epoch;
use super::slice;

pub(super) fn center(id: i32) -> Option<Center> { usize::try_from(id).ok().and_then(|i| Center::ALL.get(i).copied()) }

/// A frame as the caller describes it. `other` is the second body, `ratio` the mass of it in units of both (not a number for that of
/// the ephemeris), and `place` the latitude, longitude and altitude of a station.
#[derive(Clone, Copy)]
#[repr(C)]
pub struct FrameOf { center: i32, axes: i32, other: i64, ratio: f64, shape: Ellipsoid, place: [f64; 3] }

pub(super) fn frame(ephemeris: &Ephemeris, f: FrameOf) -> Option<BodyFrame> {
    let main = center(f.center)?;
    let other = || center(f.other as i32);
    Some(BodyFrame::new(main, match f.axes {
        0 => BodyAxes::Icrf,
        1 => BodyAxes::Equator,
        2 => BodyAxes::Fixed,
        3 => BodyAxes::L1(other()?),
        4 => BodyAxes::L2(other()?),
        5 => BodyAxes::Rotating { other: other()?, ratio: if f.ratio.is_nan() { ephemeris.mass_ratio(main, other()?) } else { f.ratio } },
        6 => BodyAxes::Local(Station::new(&f.shape, f.place[0], f.place[1], f.place[2])),
        _ => return None,
    }))
}

pub(super) fn flat<const N: usize>(vectors: impl IntoIterator<Item = Vector3>) -> [f64; N] {
    let mut out = [0.0; N];
    for (o, v) in out.chunks_exact_mut(3).zip(vectors) { o.copy_from_slice(&[v.x, v.y, v.z]); }
    out
}

/// Numbers of a change of frame, see [`write`].
pub(super) const SIZE: usize = 19;

pub(super) fn read(n: &[f64; SIZE]) -> FullTransform {
    let at = |i| Vector3::new(n[i], n[i + 1], n[i + 2]);
    FullTransform { turn: Motion::from_slice(&n[..10]), translation: at(10), velocity: at(13), acceleration: at(16) }
}

pub(super) fn write(o: &mut [f64; SIZE], t: FullTransform) {
    o[..10].copy_from_slice(&t.turn.to_array());
    o[10..].copy_from_slice(&flat::<9>([t.translation, t.velocity, t.acceleration]));
}

/// Changes between frames of bodies at `n` dates: quaternion, angular velocity and acceleration, translation, its velocity and its
/// acceleration. `detail` is 0 for positions only, 1 with velocities, 2 with accelerations too; what it leaves out is zero.
/// Axes 7 and 8 are those of 3 and 4 with their motion, which starts anew with each call. Returns -1 for an unknown frame.
/// # Safety
/// `epochs` must point to `n` dates and `out` to `19n` doubles.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_body_transforms(ephemeris: &Ephemeris, detail: i32, from: &FrameOf, to: &FrameOf, n: usize,
        epochs: *const Epoch, out: *mut [f64; 19]) -> i32 {
    let mut moving = Vec::new();
    let mut read = |f: &FrameOf| {
        if !matches!(f.axes, 7 | 8) { return frame(ephemeris, *f); }
        let frame = frame(ephemeris, FrameOf { axes: f.axes - 4, ..*f })?;
        moving.push(LagrangeFrame::new(frame)?);
        Some(frame)
    };
    let (Some(from), Some(to)) = (read(from), read(to)) else { return -1 };
    let (e, o) = unsafe { (slice::from_raw_parts(epochs, n), slice::from_raw_parts_mut(out, n)) };
    for (&e, o) in e.iter().zip(o) {
        let at = Moment::new(e);
        write(o, match detail {
            0 => ephemeris.moving_transform::<StaticTransform>(from, to, at, &mut moving).into(),
            1 => {
                let t = ephemeris.moving_transform::<Transform>(from, to, at, &mut moving);
                FullTransform { translation: t.translation, velocity: t.velocity, acceleration: Vector3::ZERO, turn: Motion::uniform(t.spin.rotation, t.spin.rate) }
            }
            _ => ephemeris.moving_transform(from, to, at, &mut moving),
        });
    }
    0
}

/// Gives a body a pole of the user. `numbers` holds right ascension and declination of the north pole, the angle of the prime meridian, and, if
/// there is more, right ascension and declination of the node. Each angle is written as three terms, their unit of time, that of its waves and the
/// number of the waves, then start, rate, sine and cosine for each. Returns -1 for an unknown body or incomplete numbers.
/// # Safety
/// `numbers` must point to `len` doubles.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_set_pole(ephemeris: &mut Ephemeris, body: i32, numbers: *const f64, len: usize) -> i32 {
    let mut rest = unsafe { slice::from_raw_parts(numbers, len) };
    let mut series = || {
        let (&[a, b, c, unit, wave_unit, n], more) = rest.split_first_chunk()?;
        let (waves, more) = more.split_at_checked(4 * n as usize)?;
        rest = more;
        let waves = waves.as_chunks().0.iter().map(|&[start, rate, sine, cosine]| Wave { start, rate, sine, cosine }).collect();
        Some(Series { terms: [a, b, c], unit, waves, wave_unit })
    };
    let (Some(body), Some(alpha), Some(delta), Some(meridian)) = (center(body), series(), series(), series()) else { return -1 };
    ephemeris.set_pole(body, Pole { north: [alpha, delta], node: series().zip(series()).map(|(a, d)| [a, d]), meridian });
    0
}

/// Libration of the Moon at `n` dates (phi, theta, psi) from an ephemeris file. Returns 1 if the file does not contain it.
/// # Safety
/// `bytes` must point to `len` bytes, `epochs` to `n` dates and `out` to `3n` doubles.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_libration(bytes: *const u8, len: usize, n: usize, epochs: *const Epoch, out: *mut [f64; 3]) -> i32 {
    let (bytes, e, o) = unsafe { (slice::from_raw_parts(bytes, len), slice::from_raw_parts(epochs, n), slice::from_raw_parts_mut(out, n)) };
    let span = e.iter().min().zip(e.iter().max()).map(|(&a, &b)| (a, b));
    let Ok(libration) = Libration::parse(bytes, span) else { return 1 };
    for (&e, o) in e.iter().zip(o) { *o = libration.at(Moment::new(e)); }
    0
}

/// Changes from GCRF to a frame of the Earth at `n` dates, in the order of the dates, through Orekit's `InterpolatingTransformProvider` or, if `shifting` is
/// not zero, its `ShiftingTransformProvider`, as [`orekit_rs_body_transforms`] writes them. `raw` is 0 for CIRF, 1 for ITRF and 2 for a frame
/// that keeps its axes while its origin moves with the cube of time, for comparisons. `conditions` tells how much of the samples is
/// used for the translation and for the rotation: 1 for values, 2 with rates, 3 with accelerations; `grid` is the step between dates, the number of series, the longest
/// span of a series and the gap that starts a new one. Returns -1 if this cannot be done.
/// # Safety
/// `epochs` must point to `n` dates and `out` to `19n` doubles.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_interpolated_transforms(ctx: &Context, raw: i32, shifting: i32, points: usize, conditions: &[i32; 2], grid: &[f64; 4], n: usize,
        epochs: *const Epoch, out: *mut [f64; 19]) -> i32 {
    let [step, series, span, gap] = *grid;
    let [translation, rotation] = conditions.map(|c| c.max(0) as usize);
    let Some(mut direct) = Interpolating::new(points, Conditions { translation, rotation }, Grid { step, series: series as usize, span, gap }) else { return -1 };
    let (e, o) = unsafe { (slice::from_raw_parts(epochs, n), slice::from_raw_parts_mut(out, n)) };
    let mut exact = |date: Epoch| {
        if raw == 1 { return ctx.earth.gcrf_to_itrf_full(date); }
        if raw == 2 {
            let (t, path) = (date.since(Epoch::J2000), Vector3::new(1e-12, -2e-13, 3e-13));
            return FullTransform { translation: path.scale(t * t * t), velocity: path.scale(3.0 * t * t), acceleration: path.scale(6.0 * t), ..FullTransform::IDENTITY };
        }
        let turn = Motion::still(ctx.earth.gcrf_to_cirf(date, &ctx.earth.eop.at(date), None));
        FullTransform { turn, ..FullTransform::IDENTITY }
    };
    if shifting == 0 { for (&e, o) in e.iter().zip(o) { write(o, direct.at(e, &mut exact)); } } else {
        let mut shifting = Shifting::new(direct);
        for (&e, o) in e.iter().zip(o) { write(o, shifting.at(e, &mut exact)); }
    }
    0
}

/// States of a center in a frame at `n` dates: position, velocity and acceleration, then the position and the velocity as
/// Orekit gives them alone.
/// Returns the gravitational coefficient of the center, or NaN for an unknown center or frame.
/// # Safety
/// `epochs` must point to `n` dates and `out` to `15n` doubles.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_body_states(ephemeris: &Ephemeris, body: i32, within: &FrameOf, n: usize, epochs: *const Epoch, out: *mut [f64; 15]) -> f64 {
    let (Some(body), Some(frame)) = (center(body), frame(ephemeris, *within)) else { return f64::NAN };
    let (e, o) = unsafe { (slice::from_raw_parts(epochs, n), slice::from_raw_parts_mut(out, n)) };
    for (&e, o) in e.iter().zip(o) {
        let at = Moment::new(e);
        let [p, v, a] = ephemeris.state_in(body, frame, at);
        *o = flat([p, v, a, ephemeris.position_in(body, frame, at), ephemeris.velocity_in(body, frame, at)]);
    }
    ephemeris.gm_of(body)
}

/// Directions of the pole and of the node, and angle of the prime meridian of a body at `n` dates. Returns -1 for an unknown body.
/// # Safety
/// `epochs` must point to `n` dates and `out` to `7n` doubles.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_poles(body: i32, n: usize, epochs: *const Epoch, out: *mut [f64; 7]) -> i32 {
    let Some(body) = center(body) else { return -1 };
    let (e, o) = unsafe { (slice::from_raw_parts(epochs, n), slice::from_raw_parts_mut(out, n)) };
    for (&e, o) in e.iter().zip(o) {
        let at = Moment::new(e);
        *o = flat(poles::pole(body, at));
        o[6] = poles::prime_meridian(body, at);
    }
    0
}

/// Positions of the Moon, or of the Sun if `body` is not zero, from a short series at `n` dates, in EME2000 and in GCRF.
/// # Safety
/// `epochs` must point to `n` dates and `out` to `6n` doubles.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_analytical_positions(ctx: &Context, body: i32, n: usize, epochs: *const Epoch, out: *mut [f64; 6]) {
    let (e, o, utc) = unsafe { (slice::from_raw_parts(epochs, n), slice::from_raw_parts_mut(out, n), &ctx.earth.utc) };
    for (&e, o) in e.iter().zip(o) {
        *o = flat(if body == 0 { [moon::position_eme2000(e, utc), moon::position(e, utc)] } else { [sun::position_eme2000(e, utc), sun::position(e, utc)] });
    }
}

/// Position and velocity in GCRF of a station fixed to the Earth (ITRF) at `n` dates, then position, velocity and acceleration.
/// # Safety
/// `place` must point to latitude, longitude and altitude, `epochs` to `n` dates and `out` to `15n` doubles.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_station_states(ctx: &Context, shape: &Ellipsoid, place: *const [f64; 3], n: usize, epochs: *const Epoch, out: *mut [f64; 15]) {
    let (e, o, [latitude, longitude, altitude]) = unsafe { (slice::from_raw_parts(epochs, n), slice::from_raw_parts_mut(out, n), *place) };
    let station = Station::new(shape, latitude, longitude, altitude);
    for (&e, o) in e.iter().zip(o) {
        let (p, v) = station.state(&ctx.earth.gcrf_to_itrf(e, None).into());
        let full = station.full_state(&ctx.earth.gcrf_to_itrf_full(e));
        *o = flat([p, v].into_iter().chain(full));
    }
}

/// Changes from GCRF to Orekit's `LocalMagneticFieldFrame` for `n` states (position, velocity and acceleration) in GCRF, as [`orekit_rs_body_transforms`] writes them.
/// `reference` is 0 for the position, 1 for the velocity, 2 for the momentum, and 3 to 5 for their opposites. Returns -1 for another one.
/// # Safety
/// `epochs` must point to `n` dates, `states` to `9n` doubles and `out` to `19n` doubles.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_magnetic_frames(ctx: &Context, field: &Field, reference: i32, n: usize, epochs: *const Epoch, states: *const [f64; 9],
        out: *mut [f64; 19]) -> i32 {
    if !(0..6).contains(&reference) { return -1; }
    let (e, s, o) = unsafe { (slice::from_raw_parts(epochs, n), slice::from_raw_parts(states, n), slice::from_raw_parts_mut(out, n)) };
    let mut work = FieldWork::default();
    for ((&e, s), o) in e.iter().zip(s).zip(o) {
        let state @ [p, v, _] = [0, 3, 6].map(|i| Vector3::new(s[i], s[i + 1], s[i + 2]));
        let side = [p, v, p.cross(v)][reference as usize % 3];
        let to_ground = StaticTransform { translation: Vector3::ZERO, rotation: ctx.earth.gcrf_to_itrf(e, None).rotation };
        write(o, field.frame(state, if reference < 3 { side } else { -side }, &to_ground, &mut work));
    }
    0
}
