//! Changes of frame with a moving origin.
use super::Spin;
use crate::math::Vector3;

/// A translation (with its velocity), then a rotation (with its rate).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Transform { pub translation: Vector3, pub velocity: Vector3, pub spin: Spin }

impl From<Spin> for Transform {
    fn from(spin: Spin) -> Self { Self { translation: Vector3::ZERO, velocity: Vector3::ZERO, spin } }
}

impl Transform {
    pub const IDENTITY: Self = Self { translation: Vector3::ZERO, velocity: Vector3::ZERO, spin: Spin::IDENTITY };

    pub fn position(&self, p: Vector3) -> Vector3 { self.spin.position(p + self.translation) }
    pub fn position_velocity(&self, p: Vector3, v: Vector3) -> (Vector3, Vector3) {
        self.spin.position_velocity(p + self.translation, v + self.velocity)
    }

    /// This change of frame followed by `next`.
    pub fn then(&self, next: &Self) -> Self {
        let Spin { rotation, rate } = self.spin;
        Self { translation: self.translation + rotation.apply_inverse(next.translation),
            velocity: self.velocity + rotation.apply_inverse(next.velocity + rate.cross(next.translation)),
            spin: self.spin.then(&next.spin) }
    }

    pub fn inverse(&self) -> Self {
        let Spin { rotation, rate } = self.spin;
        let (p, v) = (rotation.apply(self.translation), rotation.apply(self.velocity));
        Self { translation: -p, velocity: rate.cross(p) - v, spin: self.spin.inverse() }
    }
}
