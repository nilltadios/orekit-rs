//! Attitudes with their rate and acceleration.
use super::Context;
use crate::attitude::{aligned, celestial, compensated, facing, spinning, steered, Direction, Motion, State, Target};
use crate::ellipsoid::Ellipsoid;
use crate::lof::{Axes, Lof};
use crate::math::{Rotation, Vector3};
use crate::time::Epoch;
use std::slice;

const AXES: [Axes; 10] = [Axes::Tnw, Axes::Qsw, Axes::Lvlh, Axes::LvlhCcsds, Axes::Vvlh, Axes::Vnc, Axes::Eqw, Axes::Ntw, Axes::Enu, Axes::Ned];

/// Local axes by their number in [`AXES`], inertial if the other one is 1.
pub(super) fn lof(axes: i32, inertial: i32) -> Option<Lof> { Some(Lof { axes: *AXES.get(usize::try_from(axes).ok()?)?, inertial: inertial == 1 }) }

/// An attitude law, by number:
/// 0 `motion` at `start`, turning on at its rate and acceleration;
/// 1 the rotation of `motion` after local axes, `choice[0]` in `AXES`, inertial if `choice[1]` is 1;
/// 2 towards a target; 3 the same with yaw compensation; 4 with yaw steering, `vectors[1]` being the phasing axis;
/// 5 towards the body given with each state, with `vectors` the direction of the sky, and the two of the satellite;
/// 6 law 1 spinning about `vectors[0]` at `rate` since `start`;
/// 7 the axes `vectors[0]` and `vectors[1]` along the `choice` in `Direction::ALL`.
/// The target is `vectors[0]` (Earth-fixed) if `choice[0]` is 0, or below the satellite towards the centre (1) or straight down (2).
#[repr(C)]
pub struct Law { kind: i32, choice: [i32; 3], start: Epoch, motion: [f64; 10], vectors: [Vector3; 3], rate: f64, ellipsoid: Ellipsoid }

impl Law {
    fn lof(&self) -> Option<Lof> { lof(self.choice[0], self.choice[1]) }

    /// `None` if the law is not understood; what Orekit refuses is not a number.
    fn at(&self, ctx: &Context, date: Epoch, s: State, body: State) -> Option<Motion> {
        let v = &self.vectors;
        let earth = || ctx.earth.gcrf_to_itrf(date, None);
        let local = || Some(Motion::still(Rotation::new(self.motion[0], self.motion[1], self.motion[2], self.motion[3]))
            .after(self.lof()?.motion(s.position, s.velocity, s.acceleration)));
        let nothing = || Motion::from_slice(&[f64::NAN; 10]);
        Some(match self.kind {
            0 => Motion::from_slice(&self.motion).shifted(date.since(self.start)),
            1 => local()?,
            2..=4 => {
                let target = match self.choice[0] { 0 => Target::Point(v[0]), 1 => Target::Centre(self.ellipsoid), 2 => Target::Nadir(self.ellipsoid), _ => return None };
                let earth = earth();
                target.state(s, earth).and_then(|t| match self.kind {
                    2 => facing(s, t),
                    3 => compensated(s, t, earth),
                    _ => steered(facing(s, t)?, s, body, v[1]),
                }).unwrap_or_else(nothing)
            }
            5 => celestial(s, body, v[0], v[1], v[2]),
            6 => spinning(local()?, v[0], self.rate, date.since(self.start)),
            7 => {
                let direction = |i: usize| Direction::ALL.get(usize::try_from(self.choice[i]).ok()?).copied();
                aligned(s, body, &self.ellipsoid, earth(), [v[0], v[1]], [direction(0)?, direction(1)?])
            }
            _ => return None,
        })
    }
}

/// Rotations from GCRF with their rates and accelerations (q0 to q3, then two vectors) for `n` states, not numbers where there
/// is no attitude. Returns 1 for an unknown law.
/// # Safety
/// `epochs`, `states` (each with that of a body, such as the Sun) and `out` must point to `n` items each.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_attitude_motions(ctx: &Context, law: &Law, n: usize, epochs: *const Epoch, states: *const [[f64; 9]; 2], out: *mut [f64; 10]) -> i32 {
    let (epochs, states, out) = unsafe { (slice::from_raw_parts(epochs, n), slice::from_raw_parts(states, n), slice::from_raw_parts_mut(out, n)) };
    let state = |s: &[f64; 9]| State { position: Vector3::new(s[0], s[1], s[2]), velocity: Vector3::new(s[3], s[4], s[5]), acceleration: Vector3::new(s[6], s[7], s[8]) };
    for ((&date, [s, body]), o) in epochs.iter().zip(states).zip(out) {
        let Some(motion) = law.at(ctx, date, state(s), state(body)) else { return 1 };
        *o = motion.to_array();
    }
    0
}
