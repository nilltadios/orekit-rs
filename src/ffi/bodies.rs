//! Frames of the Sun, the Moon and the planets for the C interface.
//!
//! A frame is given by what it is centered on, in the order of [`Center::ALL`], and its axes: 0 aligned with ICRF, 1 along the
//! equator of the body, 2 turning with it, 3 and 4 at the Lagrange points L1 and L2 with a second body, 5 rotating with that body
//! about the center of mass, 6 at a station on an ellipsoid.
use super::Context;
use crate::bodies::{moon, poles, BodyAxes, BodyFrame, Center, Ephemeris, Moment};
use crate::ccsds::Motion;
use crate::ellipsoid::Ellipsoid;
use crate::frames::{FullTransform, StaticTransform};
use crate::ground::Station;
use crate::magnetic::{Field, FieldWork};
use crate::math::Vector3;
use crate::time::Epoch;
use std::slice;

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

/// Changes between frames of bodies at `n` dates: quaternion, angular velocity and acceleration, translation, its velocity and its
/// acceleration. `detail` is 0 for positions only, 1 with velocities, 2 with accelerations too; what it leaves out is zero.
/// Returns -1 for an unknown frame.
/// # Safety
/// `epochs` must point to `n` dates and `out` to `19n` doubles.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_body_transforms(ephemeris: &Ephemeris, detail: i32, from: &FrameOf, to: &FrameOf, n: usize,
        epochs: *const Epoch, out: *mut [f64; 19]) -> i32 {
    let (Some(from), Some(to)) = (frame(ephemeris, *from), frame(ephemeris, *to)) else { return -1 };
    let (e, o) = unsafe { (slice::from_raw_parts(epochs, n), slice::from_raw_parts_mut(out, n)) };
    for (&e, o) in e.iter().zip(o) {
        let at = Moment::new(e);
        let t = match detail {
            0 => ephemeris.static_transform(from, to, at).into(),
            1 => {
                let t = ephemeris.transform(from, to, at);
                FullTransform { translation: t.translation, velocity: t.velocity, acceleration: Vector3::ZERO, turn: Motion::uniform(t.spin.rotation, t.spin.rate) }
            }
            _ => ephemeris.full_transform(from, to, at),
        };
        o[..10].copy_from_slice(&t.turn.to_array());
        o[10..].copy_from_slice(&flat::<9>([t.translation, t.velocity, t.acceleration]));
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

/// Positions of the Moon from a short series at `n` dates, in EME2000 and in GCRF.
/// # Safety
/// `epochs` must point to `n` dates and `out` to `6n` doubles.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_analytical_moon(ctx: &Context, n: usize, epochs: *const Epoch, out: *mut [f64; 6]) {
    let (e, o) = unsafe { (slice::from_raw_parts(epochs, n), slice::from_raw_parts_mut(out, n)) };
    for (&e, o) in e.iter().zip(o) { *o = flat([moon::position_eme2000(e, &ctx.earth.utc), moon::position(e, &ctx.earth.utc)]); }
}

/// Position and velocity in GCRF of a station fixed to the Earth (ITRF), at `n` dates.
/// # Safety
/// `place` must point to latitude, longitude and altitude, `epochs` to `n` dates and `out` to `6n` doubles.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_station_states(ctx: &Context, shape: &Ellipsoid, place: *const [f64; 3], n: usize, epochs: *const Epoch, out: *mut [f64; 6]) {
    let (e, o, [latitude, longitude, altitude]) = unsafe { (slice::from_raw_parts(epochs, n), slice::from_raw_parts_mut(out, n), *place) };
    let station = Station::new(shape, latitude, longitude, altitude);
    for (&e, o) in e.iter().zip(o) {
        let (p, v) = station.state(&ctx.earth.gcrf_to_itrf(e, None).into());
        *o = flat([p, v]);
    }
}

/// Quaternions from GCRF to the axes of Orekit's `LocalMagneticFieldFrame` for `n` states (x, y, z, vx, vy, vz) in GCRF. `reference` is 0 for the
/// position, 1 for the velocity, 2 for the momentum, and 3 to 5 for their opposites. Returns -1 for another one.
/// # Safety
/// `epochs` must point to `n` dates, `states` to `6n` doubles and `out` to `4n` doubles.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_magnetic_axes(ctx: &Context, field: &Field, reference: i32, n: usize, epochs: *const Epoch, states: *const [f64; 6],
        out: *mut [f64; 4]) -> i32 {
    if !(0..6).contains(&reference) { return -1; }
    let (e, s, o) = unsafe { (slice::from_raw_parts(epochs, n), slice::from_raw_parts(states, n), slice::from_raw_parts_mut(out, n)) };
    let mut work = FieldWork::default();
    for ((&e, &[x, y, z, vx, vy, vz]), o) in e.iter().zip(s).zip(o) {
        let (p, v) = (Vector3::new(x, y, z), Vector3::new(vx, vy, vz));
        let side = [p, v, p.cross(v)][reference as usize % 3];
        let to_ground = StaticTransform { translation: Vector3::ZERO, rotation: ctx.earth.gcrf_to_itrf(e, None).rotation };
        let q = field.axes(p, if reference < 3 { side } else { -side }, &to_ground, &mut work);
        *o = [q.q0, q.q1, q.q2, q.q3];
    }
    0
}
