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

/// The mapper needs the ordinary attitude. EpochDerivativesEquations then asks for it again in
/// NumericalGradientConverter, with different rounding and tolerance. Only the values decide both tests.
pub(in crate::propagation) fn has_rates(shape: crate::ellipsoid::Ellipsoid, state: crate::attitude::State, spin: crate::frames::Spin) -> bool {
    use crate::attitude::{Motion, Target, facing};
    use crate::coordinates::{FieldPlace, FieldTurn};
    use crate::lof::Number;
    if Target::Centre(shape).state(state, spin).and_then(|at| facing(state, at)).ok().is_none() { return false; }

    let satellite = FieldPlace::<Gradient<0>>::fixed([state.position, state.velocity, state.acceleration]);
    let turn = FieldTurn::fixed(&Motion::uniform(spin.rotation, spin.rate));
    let fixed = turn.apply(satellite);
    // BodyCenterPointing uses ordinary sums here, unlike its calculation without derivatives.
    let axes = |Triple([x, y, z]): Triple<Gradient<0>>| [x / shape.radius, y / shape.radius, z / (shape.radius * (1.0 - shape.flattening))];
    let [u, v, w] = axes(fixed.position);
    let [du, dv, dw] = axes(fixed.velocity);
    let [au, av, aw] = axes(fixed.acceleration);
    let d2 = u.square() + v.square() + w.square();
    let d = d2.sqrt();
    let first = (u * du + v * dv + w * dw) / d;
    let second = (u * au + v * av + (w * aw + (du.square() + dv.square() + dw.square() - first.square()))) / d;
    let k = d.inverse();
    let slope = -first / d2;
    let bend = (first.square() * 2.0 - d * second) / (d * d2);
    let target = turn.revert().apply(FieldPlace {
        position: fixed.position.by(k),
        velocity: Triple::sum([k, slope], [fixed.velocity, fixed.position]),
        acceleration: Triple::sum([k, slope * 2.0, bend], [fixed.acceleration, fixed.velocity, fixed.position]),
    });
    let sight = target - satellite;
    let FieldPlace { position: p, velocity: v, acceleration: a } = satellite;
    let jerk = Triple::sum([p.dot(v) * -3.0 / p.norm_sq(), -(a.norm() / p.norm())], [a, v]);
    let normal = sight.cross(FieldPlace { position: v, velocity: a, acceleration: jerk }).normalized();
    let axes = [Vector3::PLUS_K, Vector3::PLUS_J].map(|axis| FieldPlace::new(Triple::fixed(axis), Triple::ZERO));
    FieldTurn::aligning([sight.normalized(), normal], axes, 1.0e-6).is_some()
}
