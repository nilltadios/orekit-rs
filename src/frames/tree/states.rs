//! Positions, motions, orbits and attitudes that are given in one frame of a tree and wanted in another.
use super::{Frame, FrameError, FullTransform, StaticTransform, Transform, Tree};
use crate::ccsds::Motion;
use crate::math::{Convention, Vector3};
use crate::orbits::Orbit;
use crate::time::Epoch;
use std::f64::consts::FRAC_PI_2;

/// What is given in the frame it is wanted in stays unchanged, except for [`Tree::orbit`].
impl Tree<'_> {
    /// A position, by the [`StaticTransform`].
    pub fn position(&self, from: Frame, to: Frame, date: Epoch, p: Vector3) -> Vector3 {
        if from == to { p } else { self.transform::<StaticTransform>(from, to, date).position(p) }
    }

    /// The direction in another frame of something seen in `from`, by its right ascension and declination there, or by azimuth and elevation if that is the frame `at_station` (`getObservedLineOfSight`).
    pub fn line_of_sight(&self, from: Frame, to: Frame, date: Epoch, [first, second]: [f64; 2], at_station: bool) -> Vector3 {
        self.transform::<StaticTransform>(from, to, date).rotation.apply(Vector3::from_angles(if at_station { FRAC_PI_2 - first } else { first }, second))
    }

    /// Position and velocity, by the [`Transform`]; the last digits of the position can differ from [`Tree::position`].
    pub fn position_velocity(&self, from: Frame, to: Frame, date: Epoch, p: Vector3, v: Vector3) -> (Vector3, Vector3) {
        if from == to { (p, v) } else { self.transform::<Transform>(from, to, date).position_velocity(p, v) }
    }

    /// Position, velocity and acceleration, by the [`FullTransform`].
    pub fn state(&self, from: Frame, to: Frame, date: Epoch, state: [Vector3; 3]) -> [Vector3; 3] {
        if from == to { state } else { self.transform::<FullTransform>(from, to, date).apply(state) }
    }

    /// The velocity at `date` of a satellite on an orbit that is given at another one in the frame `from`. As in Orekit the change of frame is that at the date of the orbit (F293).
    pub fn orbit_velocity_at(&self, orbit: &Orbit, given: Epoch, from: Frame, date: Epoch, to: Frame) -> Option<Vector3> {
        let orbit = if date == given { *orbit } else { orbit.shifted(date.since(given)).ok()? };
        orbit.acceleration().ok()?;
        Some(self.position_velocity(from, to, given, orbit.position, orbit.velocity).1)
    }

    /// An orbit with the same kind of elements in another inertial frame: the counterpart of `Orbit.inFrame`. As in Orekit the new one is made from
    /// position and velocity, even in the same frame, and has an acceleration of its own only if other forces than the central attraction act.
    /// Both frames must be inertial.
    pub fn orbit(&self, orbit: &Orbit, from: Frame, to: Frame, date: Epoch) -> Result<Orbit, FrameError> {
        if let Some(turning) = [from, to].into_iter().find(|&f| !self.is_inertial(f)) { return Err(FrameError::NotInertial(self.name(turning).into())); }
        let moved = || {
            let (p, v, a) = (orbit.position, orbit.velocity, orbit.acceleration().ok()?);
            let [p, v, a] = if orbit.forced { self.state(from, to, date, [p, v, a]) } else {
                let (p, v) = self.transform::<Transform>(from, to, date).position_velocity(p, v);
                [p, v, Vector3::ZERO]
            };
            let new = Orbit::from_motion(orbit.variables, p, v, a, orbit.mu).ok()?;
            let Some(kind) = orbit.variables.angle().filter(|_| new.variables != orbit.variables) else { return Some(new) };
            let (mut values, mut rates) = (new.values, new.rates);
            (values[5], rates[5]) = new.angle(kind).ok()?;
            Orbit::with_rates(orbit.variables, values, rates, orbit.mu).ok()
        };
        moved().ok_or(FrameError::NoOrbit)
    }

    /// The attitude of a satellite, which is the turn from the axes of the first frame to its own, as the turn from those of another frame: the counterpart
    /// of `Attitude.withReferenceFrame`.
    pub fn attitude(&self, attitude: Motion, from: Frame, to: Frame, date: Epoch) -> Motion {
        if from == to { return attitude; }
        attitude.relative_to(self.transform::<FullTransform>(to, from, date).turn)
    }
}

impl Motion {
    /// An attitude relative to another frame, from which `back` leads to its own one. As in Orekit the accelerations are only added, other than by [`Motion::after`].
    pub(crate) fn relative_to(self, back: Self) -> Self {
        let Self { rotation, rate, acceleration } = self;
        Self {
            rotation: rotation.compose(back.rotation, Convention::VectorOperator),
            rate: rate + rotation.apply(back.rate),
            acceleration: acceleration + rotation.apply(back.acceleration),
        }
    }
}
