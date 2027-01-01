//! The state of a satellite as every propagator gives it.
use crate::attitude::{self, Motion};
use crate::errors::{Error, Orekit};
use crate::frames::{Frame, Tree};
use crate::math::Vector3;
use crate::orbits::{smooth::no_hyperbola, Orbit};
use crate::propagation::Variables;
use crate::time::Epoch;
use std::sync::Arc;

/// How a satellite moves: on an orbit about a central body, or freely.
#[derive(Clone, Copy, Debug)]
#[allow(clippy::large_enum_variant)] // nearly all are orbits
pub enum Path { Orbit(Orbit), Free(attitude::State) }

/// Numbers with names, in the order in which they came (`DataDictionary`).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Numbers(Vec<(Arc<str>, Vec<f64>)>);

impl Numbers {
    pub fn get(&self, name: &str) -> Option<&[f64]> { self.0.iter().find(|n| &*n.0 == name).map(|n| &*n.1) }
    /// Puts numbers at the end, in place of those with the same name.
    pub fn put(&mut self, name: impl Into<Arc<str>>, values: impl Into<Vec<f64>>) {
        let name = name.into();
        self.0.retain(|n| n.0 != name);
        self.0.push((name, values.into()));
    }
    pub fn iter(&self) -> impl Iterator<Item = (&Arc<str>, &[f64])> { self.0.iter().map(|(name, values)| (name, &**values)) }
    pub fn is_empty(&self) -> bool { self.0.is_empty() }
}

/// The state of a satellite at a date: the counterpart of `SpacecraftState`.
#[derive(Clone, Debug)]
pub struct State {
    pub date: Epoch,
    /// The frame of the path, and the one from which the attitude turns.
    pub frame: Frame,
    pub path: Path,
    pub attitude: Motion,
    /// In kg, and its rate in kg/s.
    pub mass: f64, pub mass_rate: f64,
    /// Further numbers, and the rates (per second) of those that have one.
    pub data: Numbers, pub rates: Numbers,
}

impl State {
    /// A constant mass and no other numbers.
    pub fn new(date: Epoch, frame: Frame, path: Path, attitude: Motion, mass: f64) -> Self {
        Self { date, frame, path, attitude, mass, mass_rate: 0.0, data: Numbers::default(), rates: Numbers::default() }
    }

    pub fn with(mut self, name: impl Into<Arc<str>>, values: impl Into<Vec<f64>>) -> Self {
        self.data.put(name, values);
        self
    }

    pub fn orbit(&self) -> Option<&Orbit> { match &self.path { Path::Orbit(orbit) => Some(orbit), Path::Free(_) => None } }
    pub fn position(&self) -> Vector3 { self.path.position() }
    pub fn velocity(&self) -> Vector3 { match &self.path { Path::Orbit(o) => o.velocity, Path::Free(s) => s.velocity } }
    /// Position and velocity in a frame. As in Orekit it is the change of frame with accelerations that gives them: the rates of the frames of a body that [`Tree::position_velocity`] takes can have other last digits.
    pub fn position_velocity_in(&self, tree: &Tree, frame: Frame) -> (Vector3, Vector3) {
        let [p, v, _] = tree.state(self.frame, frame, self.date, [self.position(), self.velocity(), Vector3::ZERO]);
        (p, v)
    }
    /// Position, velocity and acceleration; an error for an orbit whose elements give no acceleration.
    pub fn motion(&self) -> Result<attitude::State, Error> { self.path.motion() }

    /// Position in another frame. In the last digits it is not that of [`Self::position`]: Orekit computes it from the elements of the orbit alone here.
    pub fn position_in(&self, tree: &Tree, frame: Frame) -> Vector3 {
        let own = match &self.path { Path::Orbit(o) => o.position_alone(), Path::Free(_) => self.position() };
        tree.position(self.frame, frame, self.date, own)
    }

    /// Position, velocity and acceleration in another frame.
    pub fn motion_in(&self, tree: &Tree, frame: Frame) -> Result<attitude::State, Error> {
        let attitude::State { position, velocity, acceleration } = self.motion()?;
        let [position, velocity, acceleration] = tree.state(self.frame, frame, self.date, [position, velocity, acceleration]);
        Ok(attitude::State { position, velocity, acceleration })
    }

    pub fn attitude_in(&self, tree: &Tree, frame: Frame) -> Motion { tree.attitude(self.attitude, self.frame, frame, self.date) }

    /// The orbit in another inertial frame, see [`Tree::orbit`].
    pub fn orbit_in(&self, tree: &Tree, frame: Frame) -> Result<Orbit, Error> { tree.orbit(self.orbit().ok_or(Orekit::UndefinedOrbit)?, self.frame, frame, self.date) }

    /// Position, velocity and mass, as the functions for many satellites give them.
    pub fn row(&self) -> [f64; 7] { let (p, v) = (self.position(), self.velocity()); [p.x, p.y, p.z, v.x, v.y, v.z, self.mass] }

    /// Whether its numbers can be shifted: Orekit fails where there are more rates than numbers.
    pub(crate) fn numbers_shift(&self) -> bool { self.rates.0.iter().all(|(name, rates)| self.data.get(name).is_none_or(|x| x.len() >= rates.len())) }

    /// The state a little later or earlier, without any model: the counterpart of `shiftedBy`. An error where numbers have more rates than there are of them.
    pub fn shifted(&self, dt: f64) -> Result<Self, Error> {
        if !self.numbers_shift() { return Err(Error::unchecked("numbers of a state have more rates than there are of them")); }
        let path = match &self.path {
            Path::Orbit(orbit) => Path::Orbit(orbit.later(dt)?),
            Path::Free(s) => Path::Free(attitude::State {
                position: Vector3::combine([1.0, dt, 0.5 * dt * dt], [s.position, s.velocity, s.acceleration]),
                velocity: Vector3::combine([1.0, dt], [s.velocity, s.acceleration]), ..*s
            }),
        };
        let mut data = self.data.clone();
        for (name, values) in &mut data.0 {
            let rates = self.rates.get(name).unwrap_or_default();
            for (x, rate) in values.iter_mut().zip(rates) { *x += dt * rate; }
        }
        Ok(Self { date: self.date.shifted(dt), path, attitude: self.attitude.shifted(dt), mass: self.mass + dt * self.mass_rate, data, ..self.clone() })
    }
}

impl Orbit {
    /// The shifted orbit. Orekit fails where it finds no anomaly of a hyperbola for its rate.
    pub(crate) fn later(&self, dt: f64) -> Result<Self, Error> {
        let later = self.shifted(dt)?;
        let found = !later.forced || !matches!(later.variables, Variables::Keplerian(_)) || later.values[0] >= 0.0 || later.values[5].is_finite();
        if found { Ok(later) } else { Err(no_hyperbola()) }
    }
}

impl Path {
    pub fn position(&self) -> Vector3 { match self { Self::Orbit(o) => o.position, Self::Free(s) => s.position } }
    /// What a law sees that is given an orbit alone and not the propagator: Orekit then shifts the orbit by nothing.
    pub(super) fn alone(&self) -> Result<Self, Error> { Ok(match self { Self::Orbit(o) => Self::Orbit(o.shifted(0.0)?), free => *free }) }
    /// What an integration sees that begins there and knows no rates yet.
    pub(super) fn without_rates(&self) -> Result<Self, Error> {
        Ok(match self { Self::Orbit(o) => Self::Orbit(Orbit::new(o.variables, o.values, o.mu)?), Self::Free(s) => Self::Free(attitude::State { acceleration: Vector3::ZERO, ..*s }) })
    }
    pub(super) fn motion(&self) -> Result<attitude::State, Error> {
        match self {
            Self::Orbit(o) => Ok(attitude::State { position: o.position, velocity: o.velocity, acceleration: o.acceleration()? }),
            Self::Free(s) => Ok(*s),
        }
    }
}
