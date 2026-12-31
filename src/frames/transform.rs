//! Changes of frame with a moving origin.
use super::heap::boxed;
use super::Spin;
use crate::ccsds::Motion;
use crate::math::matrix::Matrix6;
use crate::math::{Convention, Rotation, Vector3};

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

    /// Derivatives of the position and velocity in the new frame with respect to those in the old one.
    pub fn jacobian(&self) -> Matrix6 {
        let r = self.spin.rotation.matrix();
        let Vector3 { x, y, z } = self.spin.rate;
        let mut m = [[0.0; 6]; 6];
        for i in 0..3 {
            for j in 0..3 { m[j][i] = r[j][i]; m[3 + j][3 + i] = r[j][i]; }
            m[3][i] = -(y * r[2][i] - z * r[1][i]);
            m[4][i] = -(z * r[0][i] - x * r[2][i]);
            m[5][i] = -(x * r[1][i] - y * r[0][i]);
        }
        m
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

/// The same with accelerations of the translation and of the rotation.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FullTransform { pub translation: Vector3, pub velocity: Vector3, pub acceleration: Vector3, pub turn: Motion }

impl FullTransform {
    pub const IDENTITY: Self = Self { translation: Vector3::ZERO, velocity: Vector3::ZERO, acceleration: Vector3::ZERO,
        turn: Motion { rotation: Rotation::IDENTITY, rate: Vector3::ZERO, acceleration: Vector3::ZERO } };

    /// Derivatives of position, velocity and acceleration in the new frame with respect to those in the old one. With derivatives other zeros are negative, as in Orekit: see [`super::FieldTransform::jacobian`].
    pub fn jacobian(&self) -> [[f64; 9]; 9] {
        let Motion { rotation, rate, acceleration } = self.turn;
        let known = Transform { translation: self.translation, velocity: self.velocity, spin: Spin { rotation, rate } }.jacobian();
        let mut m = [[0.0; 9]; 9];
        for (row, known) in m.iter_mut().zip(known) { row[..6].copy_from_slice(&known); }
        let (w, d) = ([rate.x, rate.y, rate.z], [acceleration.x, acceleration.y, acceleration.z]);
        for k in 0..3 {
            let (next, last) = ((k + 1) % 3, (k + 2) % 3);
            for i in 0..3 {
                m[6 + k][i] = -(d[next] * m[last][i] - d[last] * m[next][i]) - (w[next] * m[3 + last][i] - w[last] * m[3 + next][i]);
                m[6 + k][3 + i] = -2.0 * (w[next] * m[last][i] - w[last] * m[next][i]);
                m[6 + k][6 + i] = m[k][i];
            }
        }
        m
    }

    /// Position, velocity and acceleration in the new frame.
    pub fn apply(&self, [p, v, a]: [Vector3; 3]) -> [Vector3; 3] {
        let Motion { rotation, rate, acceleration } = self.turn;
        let p = rotation.apply(p + self.translation);
        let across = rate.cross(p);
        let v = rotation.apply(v + self.velocity) - across;
        let parts = [rotation.apply(a + self.acceleration), rate.cross(v), rate.cross(across), acceleration.cross(p)];
        [p, v, Vector3::combine([1.0, -2.0, -1.0, -1.0], parts)]
    }
}

impl FullTransform {
    /// The change of frame some seconds later if its accelerations stay the same.
    pub fn shifted(&self, dt: f64) -> Self {
        let Self { translation: p, velocity: v, acceleration: a, turn } = *self;
        Self { translation: Vector3::combine([1.0, dt, 0.5 * dt * dt], [p, v, a]), velocity: Vector3::combine([1.0, dt], [v, a]), acceleration: a, turn: turn.shifted(dt) }
    }
}

impl From<FullTransform> for Transform {
    fn from(FullTransform { translation, velocity, turn, .. }: FullTransform) -> Self {
        Self { translation, velocity, spin: Spin { rotation: turn.rotation, rate: turn.rate } }
    }
}

impl From<FullTransform> for StaticTransform {
    fn from(t: FullTransform) -> Self { Self { translation: t.translation, rotation: t.turn.rotation } }
}

impl From<StaticTransform> for FullTransform {
    fn from(t: StaticTransform) -> Self { Self { translation: t.translation, turn: Motion::still(t.rotation), ..Self::IDENTITY } }
}

/// Changes of frame of any detail that can be put together.
pub trait Chain: Copy {
    const IDENTITY: Self;
    /// This change of frame followed by `next`.
    fn then(&self, next: &Self) -> Self;
    fn inverse(&self) -> Self;
}

impl Chain for FullTransform {
    const IDENTITY: Self = Self::IDENTITY;
    fn then(&self, next: &Self) -> Self {
        let Motion { rotation, rate, acceleration } = self.turn;
        let (p, v) = (next.translation, next.velocity);
        let across = rate.cross(p);
        let a = Vector3::combine([1.0, 2.0, 1.0, 1.0], [next.acceleration, rate.cross(v), rate.cross(across), acceleration.cross(p)]);
        Self { translation: self.translation + rotation.apply_inverse(p), velocity: self.velocity + rotation.apply_inverse(v + across),
            acceleration: self.acceleration + rotation.apply_inverse(a), turn: next.turn.after(self.turn) }
    }
    fn inverse(&self) -> Self {
        let Motion { rotation, rate, acceleration } = self.turn;
        let [p, v, a] = [self.translation, self.velocity, self.acceleration].map(|u| rotation.apply(u));
        let across = rate.cross(p);
        Self { translation: -p, velocity: across - v, turn: self.turn.revert(),
            acceleration: Vector3::combine([-1.0, 2.0, 1.0, -1.0], [a, rate.cross(v), acceleration.cross(p), rate.cross(across)]) }
    }
}

impl Chain for Transform {
    const IDENTITY: Self = Self::IDENTITY;
    fn then(&self, next: &Self) -> Self { self.then(next) }
    fn inverse(&self) -> Self { self.inverse() }
}

/// A translation, then a rotation, both without their rates.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct StaticTransform { pub translation: Vector3, pub rotation: Rotation }

impl StaticTransform {
    pub fn position(&self, p: Vector3) -> Vector3 { self.rotation.apply(self.translation + p) }
}

impl Chain for StaticTransform {
    const IDENTITY: Self = Self { translation: Vector3::ZERO, rotation: Rotation::IDENTITY };
    fn then(&self, next: &Self) -> Self {
        Self { translation: self.translation + self.rotation.apply_inverse(next.translation),
            rotation: self.rotation.compose(next.rotation, Convention::FrameTransform) }
    }
    fn inverse(&self) -> Self { Self { translation: -self.rotation.apply(self.translation), rotation: self.rotation.revert() } }
}

/// The lowest frame that two hang below.
fn common<F: Copy + PartialEq>(from: F, to: F, parent: impl Fn(F) -> Option<F>) -> F {
    let above = |mut f: F, frame: F| loop {
        if f == frame { return true; }
        match parent(f) { Some(p) => f = p, None => return false }
    };
    let mut common = from;
    while !above(to, common) { common = parent(common).expect("frames of one tree"); }
    common
}

/// The change between two frames of a tree. `parent` gives the frame above, and `step` the change from there.
pub(crate) fn between<F: Copy + PartialEq, T: Chain>(from: F, to: F, parent: impl Fn(F) -> Option<F>, step: impl Fn(F) -> T) -> T {
    let common = common(from, to, &parent);
    let down = |mut frame: F| {
        let mut change = T::IDENTITY;
        while frame != common {
            change = step(frame).then(&change);
            frame = parent(frame).expect("the common frame is above");
        }
        change
    };
    if from == to { T::IDENTITY } else if from == common { T::IDENTITY.then(&down(to)) } else { down(from).inverse().then(&down(to)) }
}

/// The same for large changes, which stay on the heap, see [`super::heap`]. The first error ends it.
pub(crate) fn between_boxed<F: Copy + PartialEq, T: Chain, E>(from: F, to: F, parent: impl Fn(F) -> Option<F>, step: impl Fn(F) -> Result<Box<T>, E>) -> Result<Box<T>, E> {
    let common = common(from, to, &parent);
    let down = |mut frame: F| {
        let mut change = boxed(|| T::IDENTITY);
        while frame != common {
            let above = step(frame)?;
            change = boxed(|| above.then(&change));
            frame = parent(frame).expect("the common frame is above");
        }
        Ok(change)
    };
    if from == to { return Ok(boxed(|| T::IDENTITY)); }
    let up = if from == common { boxed(|| T::IDENTITY) } else { let change = down(from)?; boxed(|| change.inverse()) };
    let change = down(to)?;
    Ok(boxed(|| up.then(&change)))
}
