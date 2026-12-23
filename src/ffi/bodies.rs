//! Frames of the Sun, the Moon and the planets for the C interface.
//!
//! A frame is given by what it is centered on, in the order of [`Center::ALL`], and its axes: 0 aligned with ICRF, 1 along the
//! equator of the body, 2 turning with it.
use super::Context;
use crate::bodies::{moon, poles, BodyAxes, BodyFrame, Center, Ephemeris, Moment};
use crate::ccsds::Motion;
use crate::frames::FullTransform;
use crate::math::Vector3;
use crate::time::Epoch;
use std::slice;

fn center(id: i32) -> Option<Center> { usize::try_from(id).ok().and_then(|i| Center::ALL.get(i).copied()) }

fn frame([id, axes]: [i32; 2]) -> Option<BodyFrame> {
    let axes = match axes { 0 => BodyAxes::Icrf, 1 => BodyAxes::Equator, 2 => BodyAxes::Fixed, _ => return None };
    Some(BodyFrame::new(center(id)?, axes))
}

fn flat<const N: usize>(vectors: impl IntoIterator<Item = Vector3>) -> [f64; N] {
    let mut out = [0.0; N];
    for (o, v) in out.chunks_exact_mut(3).zip(vectors) { o.copy_from_slice(&[v.x, v.y, v.z]); }
    out
}

/// Changes between frames of bodies at `n` dates: quaternion, angular velocity and acceleration, translation, its velocity and its
/// acceleration. `detail` is 0 for positions only, 1 with velocities, 2 with accelerations too; what it leaves out is zero.
/// Returns -1 for an unknown frame.
/// # Safety
/// `from` and `to` must point to two numbers each, `epochs` to `n` dates and `out` to `19n` doubles.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_body_transforms(ephemeris: &Ephemeris, detail: i32, from: *const [i32; 2], to: *const [i32; 2], n: usize,
        epochs: *const Epoch, out: *mut [f64; 19]) -> i32 {
    let (Some(from), Some(to)) = (unsafe { (frame(*from), frame(*to)) }) else { return -1 };
    let (e, o) = unsafe { (slice::from_raw_parts(epochs, n), slice::from_raw_parts_mut(out, n)) };
    for (&e, o) in e.iter().zip(o) {
        let at = Moment::new(e);
        let t = match detail {
            0 => {
                let t = ephemeris.static_transform(from, to, at);
                FullTransform { translation: t.translation, turn: Motion::still(t.rotation), ..FullTransform::IDENTITY }
            }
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
/// `within` must point to two numbers, `epochs` to `n` dates and `out` to `15n` doubles.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_body_states(ephemeris: &Ephemeris, body: i32, within: *const [i32; 2], n: usize, epochs: *const Epoch, out: *mut [f64; 15]) -> f64 {
    let (Some(body), Some(frame)) = (center(body), frame(unsafe { *within })) else { return f64::NAN };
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
