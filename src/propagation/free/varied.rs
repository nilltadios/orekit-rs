//! Derivatives of attitudes without a central body.
use super::seen::Seen;
use crate::attitude::Attitude;
use crate::frames::Transform;
use crate::lof::Axes;
use crate::math::gradient::{Gradient, Real, Triple};
use crate::math::{Convention, Rotation, Vector3};
use crate::propagation::partials::pointing;
use crate::time::Epoch;
use std::array::from_fn;

impl Seen<'_> {
    /// Whether Orekit's derivatives are known here. It goes by a position in the wrong frame for laws that point to the ground from another one (F233).
    pub(crate) fn differentiable(&self, law: &Attitude) -> bool { self.same(law) || !matches!(law, Attitude::Nadir(_) | Attitude::Centre(_)) }

    /// Whether Orekit cannot differentiate a law there, though it finds the attitude: axes towards the east exactly above a pole.
    pub(crate) fn over_pole(&self, law: &Attitude, p: Vector3) -> bool {
        p.x == 0.0 && p.y == 0.0 && self.same(law) && matches!(law, Attitude::Local(l, _) if matches!(l.axes, Axes::Enu | Axes::Ned))
    }

    /// See [`pointing::turning`].
    pub(crate) fn varied<const N: usize>(&self, law: &Attitude, date: Epoch, p: Vector3, v: Vector3, to_earth: Rotation, moving: bool) -> [Gradient<N>; 4] {
        match law {
            Attitude::Centre(earth) if self.same(law) && !moving => pointing::centre_unturned(earth, p, v, to_earth),
            _ if self.same(law) => pointing::attitude(law, p, v, to_earth, moving),
            Attitude::Local(axes, offset) => {
                let (t, first) = self.to_laws(date, moving);
                let (p, v) = position_velocity(&t, Triple::variables(0, p), Triple::variables(3, v));
                pointing::quaternion_of(axes.quaternion(p.0, v.0), |q| first.compose(q, Convention::FrameTransform).compose(*offset, Convention::FrameTransform))
            }
            _ => {
                let turn = || to_earth;
                // the last digits differ along the equators of bodies
                let q = if moving { self.rotation_with_rate(law, date, p, v, [&turn; 2]) } else { self.rotation(law, date, p, v, turn) };
                [q.q0, q.q1, q.q2, q.q3].map(Gradient::constant)
            }
        }
    }
}

/// A state whose derivatives go through a change of frame.
fn position_velocity<const N: usize>(t: &Transform, p: Triple<Gradient<N>>, v: Triple<Gradient<N>>) -> (Triple<Gradient<N>>, Triple<Gradient<N>>) {
    let q = t.spin.rotation;
    let p = Gradient::moved(p, |u| q.apply(u + t.translation), |u| q.apply(u));
    let v = Gradient::moved(v, |u| q.apply(u + t.velocity), |u| q.apply(u));
    let across: [Vector3; N] = from_fn(|i| t.spin.rate.cross(Vector3::new(p.0[0].d[i], p.0[1].d[i], p.0[2].d[i])));
    let value = t.spin.rate.cross(Vector3::new(p.0[0].v, p.0[1].v, p.0[2].v));
    let part = |of: fn(&Vector3) -> f64| Gradient { v: of(&value), d: from_fn(|i| of(&across[i])) };
    (p, v - Triple([part(|u| u.x), part(|u| u.y), part(|u| u.z)]))
}
