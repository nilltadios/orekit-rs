//! The state of a satellite with derivatives, as `FieldSpacecraftState`.
use super::{Error, FieldLaw, Hipparchus, Orekit, unknown};
use crate::attitude::Motion;
use crate::coordinates::{FieldAbsolute, FieldPlace, FieldTurn, StampedPlace, StampedTurn, Triple};
use crate::covariance::Reference;
use crate::frames::heap::apart;
use crate::frames::{Chain, FieldStaticTransform, FieldTransform, FieldTree, Frame, Tree};
use crate::math::scalar::Scalar;
use crate::math::Convention::VectorOperator;
use crate::math::Vector3;
use crate::orbits::field::{FieldElements, FieldOrbit};
use crate::orbits::Orbit;
use crate::time::{Dated, Epoch, FieldEpoch};
use std::any::Any;
use std::array::from_fn;
use std::fmt;
use std::sync::Arc;

/// How far apart (s) the dates of path and attitude may be.
const SAME_DATE: f64 = 100e-9;
/// Mass (kg) that Orekit gives to a satellite without one.
pub(super) const DEFAULT_MASS: f64 = 1000.0;

/// An attitude at a date in a frame, as `FieldAttitude`: how the satellite turns as seen from there.
#[derive(Clone, Copy, Debug)]
pub struct FieldAttitude<T> { pub frame: Frame, pub stamped: StampedTurn<T> }

impl<T: Scalar> Dated<T> for FieldAttitude<T> { fn at(&self) -> FieldEpoch<T> { self.stamped.at } }

impl<T: Scalar> FieldAttitude<T> {
    pub fn fixed(date: Epoch, frame: Frame, turn: &Motion) -> Self { Self { frame, stamped: StampedTurn::fixed(date, turn) } }

    /// Along the axes of the frame `axes`, as `FrameAlignedProvider` gives it to a satellite in `frame`.
    pub fn aligned(tree: &FieldTree<'_, T>, axes: Frame, at: &FieldEpoch<T>, frame: Frame) -> Result<Self, Error> {
        Ok(Self { frame, stamped: tree.transform_boxed::<FieldTransform<T>>(frame, axes, at)?.turn.at(*at) })
    }

    /// From a message, as `AttitudeEndpoints.build`: the turn into the body of the satellite, or out of it if not `into_body`, from or to a frame of the tree or a local orbital frame. `state` gives the motion of the satellite in `frame`, for the latter.
    pub fn of_message(tree: &FieldTree<'_, T>, outer: &Reference, turn: StampedTurn<T>, into_body: bool, frame: Frame, state: impl FnOnce() -> FieldPlace<T>) -> Result<Self, Error> {
        let stamped = if into_body { turn } else { turn.revert() };
        match *outer {
            Reference::Frame(outer, _) => Self { frame: outer, stamped }.in_frame(tree, frame),
            Reference::Local(axes) => {
                let place = state();
                let local = axes.field_transform(&place)?;
                Ok(Self { frame, stamped: stamped.after(local.turn) })
            }
        }
    }

    /// The date loses its derivatives, as in Orekit.
    pub fn shifted(&self, dt: f64) -> Self { Self { stamped: self.stamped.shifted(dt), ..*self } }
    pub fn shifted_by(&self, dt: T) -> Self { Self { stamped: self.stamped.shifted_by(dt), ..*self } }

    /// The same attitude as seen from another frame.
    pub fn in_frame(&self, tree: &FieldTree<'_, T>, frame: Frame) -> Result<Self, Error> {
        if frame == self.frame { return Ok(*self); }
        let change = tree.transform_boxed::<FieldTransform<T>>(frame, self.frame, &self.stamped.at)?;
        Ok(apart(|| {
            let (FieldTurn { rotation, rate, acceleration }, at, t) = (self.stamped.turn, self.stamped.at, &change.turn);
            let turn = FieldTurn { rotation: rotation.compose(t.rotation, VectorOperator), rate: rate + rotation.apply(t.rate), acceleration: acceleration + rotation.apply(t.acceleration) };
            Self { frame, stamped: turn.at(at) }
        }))
    }
}

/// How a satellite moves: on an orbit about a central body, given in a frame, or freely.
#[derive(Clone, Debug)]
#[allow(clippy::large_enum_variant)] // nearly all are orbits
pub enum FieldPath<T> { Orbit(FieldOrbit<T>, Frame), Free(FieldAbsolute<T>) }

impl<T: Scalar> Dated<T> for FieldPath<T> { fn at(&self) -> FieldEpoch<T> { match self { Self::Orbit(orbit, _) => orbit.at, Self::Free(place) => place.stamped.at } } }

impl<T: Scalar> FieldPath<T> {
    /// An orbit, whose frame must be inertial.
    pub fn on_orbit(tree: &Tree, orbit: FieldOrbit<T>, frame: Frame) -> Result<Self, Error> {
        if tree.is_inertial(frame) { Ok(Self::Orbit(orbit, frame)) } else { Err(tree.turning(frame).into()) }
    }

    pub fn frame(&self) -> Frame { match self { Self::Orbit(_, frame) => *frame, Self::Free(place) => place.frame } }

    /// None where Orekit finds no place for the elements, as for all functions about places here.
    pub fn position(&self) -> Result<Triple<T>, Error> { match self { Self::Orbit(orbit, _) => orbit.position(), Self::Free(place) => Ok(place.stamped.place.position) } }
    pub fn velocity(&self) -> Result<Triple<T>, Error> { Ok(self.stamped()?.place.velocity) }
    /// Position, velocity and acceleration. The position can have other last digits than [`FieldPath::position`].
    pub fn stamped(&self) -> Result<StampedPlace<T>, Error> { match self { Self::Orbit(orbit, _) => orbit.stamped(), Self::Free(place) => Ok(place.stamped) } }

    pub fn shifted(&self, dt: f64) -> Result<Self, Error> { Ok(match self { Self::Orbit(orbit, frame) => Self::Orbit(orbit.shifted(dt)?, *frame), Self::Free(place) => Self::Free(place.shifted(dt)) }) }
    pub fn shifted_by(&self, dt: T) -> Result<Self, Error> { Ok(match self { Self::Orbit(orbit, frame) => Self::Orbit(orbit.shifted_by(dt)?, *frame), Self::Free(place) => Self::Free(place.shifted_by(dt)) }) }

    pub fn position_in(&self, tree: &FieldTree<'_, T>, frame: Frame) -> Result<Triple<T>, Error> { self.position_at(tree, &self.at(), frame) }
    pub fn stamped_in(&self, tree: &FieldTree<'_, T>, frame: Frame) -> Result<StampedPlace<T>, Error> {
        Ok(match self { Self::Orbit(orbit, from) => tree.orbit_place(orbit, *from, frame)?, Self::Free(place) => tree.place(place, frame)? })
    }

    /// Where the satellite is at another date if nothing but the central body acts, or if its acceleration stays as it is.
    pub fn position_at(&self, tree: &FieldTree<'_, T>, at: &FieldEpoch<T>, frame: Frame) -> Result<Triple<T>, Error> {
        Ok(match self { Self::Orbit(orbit, from) => tree.orbit_position_at(orbit, *from, at, frame)?, Self::Free(place) => tree.position_at(place, at, frame)? })
    }
    pub fn stamped_at(&self, tree: &FieldTree<'_, T>, at: &FieldEpoch<T>, frame: Frame) -> Result<StampedPlace<T>, Error> {
        Ok(match self { Self::Orbit(orbit, from) => tree.orbit_place_at(orbit, *from, at, frame)?, Self::Free(place) => tree.place_at(place, at, frame)? })
    }
}

/// Things with names, in the order in which they came (`FieldDataDictionary` and `FieldArrayDictionary`).
#[derive(Clone, Debug)]
pub struct Named<V>(Vec<(Arc<str>, V)>);

impl<V> Default for Named<V> { fn default() -> Self { Self(Vec::new()) } }

impl<V> Named<V> {
    pub fn get(&self, name: &str) -> Option<&V> { self.0.iter().find(|n| &*n.0 == name).map(|n| &n.1) }
    /// Puts a thing at the end, in place of the one with the same name.
    pub fn put(&mut self, name: impl Into<Arc<str>>, thing: impl Into<V>) {
        let name = name.into();
        self.0.retain(|n| n.0 != name);
        self.0.push((name, thing.into()));
    }
    pub fn iter(&self) -> impl Iterator<Item = (&Arc<str>, &V)> { self.0.iter().map(|(name, thing)| (name, thing)) }
    pub fn len(&self) -> usize { self.0.len() }
    pub fn is_empty(&self) -> bool { self.0.is_empty() }

    /// Every thing made into another one, under the same name.
    pub(super) fn map<W>(&self, f: impl Fn(&V) -> W) -> Named<W> { Named(self.0.iter().map(|(name, thing)| (name.clone(), f(thing))).collect()) }

    /// The first name that another collection does not have.
    fn missing_in<W>(&self, other: &Named<W>) -> Result<(), Error> {
        match self.0.iter().find(|n| other.get(&n.0).is_none()) { Some((name, _)) => Err(unknown(name)), None => Ok(()) }
    }
}

/// What a state has besides path, attitude and mass: numbers, or a thing of the user that is only handed on.
#[derive(Clone)]
pub enum Extra<T> { Numbers(Vec<T>), Other(Arc<dyn Any + Send + Sync>) }

impl<T: fmt::Debug> fmt::Debug for Extra<T> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result { match self { Self::Numbers(numbers) => numbers.fmt(f), Self::Other(_) => f.write_str("..") } }
}

impl<T> From<Vec<T>> for Extra<T> { fn from(numbers: Vec<T>) -> Self { Self::Numbers(numbers) } }

impl<T> Extra<T> {
    pub fn numbers(&self) -> Option<&[T]> { match self { Self::Numbers(numbers) => Some(numbers), Self::Other(_) => None } }
    fn map<U>(&self, f: impl Fn(&T) -> U) -> Extra<U> { match self { Self::Numbers(numbers) => Extra::Numbers(numbers.iter().map(f).collect()), Self::Other(thing) => Extra::Other(thing.clone()) } }
}

/// The state of a satellite at a date.
#[derive(Clone, Debug)]
pub struct FieldState<T> {
    pub path: FieldPath<T>,
    pub attitude: FieldAttitude<T>,
    /// In kg, and its rate in kg/s.
    pub mass: T, pub mass_rate: T,
    /// Further things, and the rates (per second) of those numbers that have one.
    pub extra: Named<Extra<T>>, pub rates: Named<Vec<T>>,
}

/// A path without derivatives: an orbit, or position, velocity and acceleration.
#[derive(Clone, Copy, Debug)]
#[allow(clippy::large_enum_variant)] // nearly all are orbits
pub enum PlainPath { Orbit(Orbit), Free([Vector3; 3]) }

/// What `SpacecraftState` holds, from which states with derivatives are made.
#[derive(Clone, Debug)]
pub struct PlainState {
    pub date: Epoch,
    /// The frame of the path, and the one from which the attitude turns.
    pub frame: Frame,
    pub path: PlainPath,
    /// With its own date.
    pub attitude: (Epoch, Motion),
    pub mass: f64, pub mass_rate: f64,
    pub extra: Named<Extra<f64>>, pub rates: Named<Vec<f64>>,
}

impl<T: Scalar> Dated<T> for FieldState<T> { fn at(&self) -> FieldEpoch<T> { self.path.at() } }

impl<T: Scalar> FieldState<T> {
    /// A state of constant mass without further data. Path and attitude must be at the same date and in the same frame; a state that is put together from its fields is
    /// not checked, as with some constructors of Orekit (finding F412).
    pub fn new(tree: &Tree, path: FieldPath<T>, attitude: FieldAttitude<T>, mass: T) -> Result<Self, Error> {
        Self { path, attitude, mass, mass_rate: T::ZERO, extra: Named::default(), rates: Named::default() }.checked(tree)
    }

    /// A satellite of 1000 kg along the axes of its frame.
    pub fn simple(tree: &FieldTree<'_, T>, path: FieldPath<T>) -> Result<Self, Error> {
        let (at, frame) = (path.at(), path.frame());
        Self::new(tree.plain(), path, FieldAttitude::aligned(tree, frame, &at, frame)?, T::from(DEFAULT_MASS))
    }

    pub fn fixed(state: &PlainState) -> Result<Self, Error> {
        let path = match &state.path {
            PlainPath::Orbit(orbit) => FieldPath::Orbit(FieldOrbit::fixed(orbit, state.date)?, state.frame),
            PlainPath::Free(place) => FieldPath::Free(FieldAbsolute { frame: state.frame, stamped: StampedPlace::fixed(state.date, *place) }),
        };
        Ok(Self {
            path, attitude: FieldAttitude::fixed(state.attitude.0, state.frame, &state.attitude.1), mass: T::from(state.mass), mass_rate: T::from(state.mass_rate),
            extra: state.extra.map(|e| e.map(|&x| T::ZERO + x)), rates: state.rates.map(|rates| rates.iter().map(|&x| T::from(x)).collect()),
        })
    }

    /// A state whose elements or coordinates and mass have derivatives: `number` makes each from which one it is (0 to 6) and its value. The attitude is that of the law, or without derivatives if there is none. With variables this is
    /// `DerivativeStateUtils.buildSpacecraftStateGradient`, with the rows of a transition matrix `buildSpacecraftStateTransitionGradient`; that leaves out rows of coordinates if the matrix has fewer columns (F492).
    pub fn varied(tree: &FieldTree<'_, T>, state: &PlainState, law: Option<&dyn FieldLaw<T>>, number: impl Fn(usize, f64) -> T) -> Result<Self, Error> {
        let fixed = Self::fixed(&PlainState { mass_rate: 0.0, extra: Named::default(), rates: Named::default(), ..state.clone() })?;
        let path = match fixed.path {
            FieldPath::Orbit(o, frame) => {
                let elements = FieldElements { variables: o.variables, values: from_fn(|i| number(i, o.values[i].value())) };
                FieldPath::Orbit(FieldOrbit::with_rates(elements, o.rates, o.at, o.mu)?, frame)
            }
            FieldPath::Free(mut free) => {
                let place = &mut free.stamped.place;
                for (first, v) in [(0, &mut place.position), (3, &mut place.velocity)] { *v = Triple(from_fn(|i| number(first + i, v.0[i].value()))); }
                FieldPath::Free(free)
            }
        };
        let attitude = match law { Some(law) => law.attitude(tree, &path, &path.at(), state.frame)?, None => fixed.attitude };
        Self::new(tree.plain(), path, attitude, number(6, state.mass))
    }

    /// The values alone, if path and attitude match. As in Orekit the mass does not change any more (finding F413).
    pub fn plain(&self, tree: &Tree) -> Result<PlainState, Error> {
        let (date, path) = match &self.path {
            FieldPath::Orbit(orbit, _) => { let (date, orbit) = orbit.plain()?; (date, PlainPath::Orbit(orbit)) }
            FieldPath::Free(place) => { let (date, place) = place.stamped.plain(); (date, PlainPath::Free(place)) }
        };
        let attitude = self.attitude.stamped.plain();
        consistent(tree, date.since(attitude.0), [date, attitude.0], self.frame(), self.attitude.frame)?;
        Ok(PlainState {
            date, frame: self.frame(), path, attitude, mass: self.mass.value(), mass_rate: 0.0,
            extra: self.extra.map(|e| e.map(|x| x.value())), rates: self.rates.map(|rates| rates.iter().map(|x| x.value()).collect()),
        })
    }

    /// This state, if its attitude is for its date and frame.
    pub fn checked(self, tree: &Tree) -> Result<Self, Error> {
        consistent(tree, self.at().since(&self.attitude.stamped.at).value(), [self.at().date, self.attitude.stamped.at.date], self.frame(), self.attitude.frame)?;
        Ok(self)
    }

    pub fn with_attitude(self, tree: &Tree, attitude: FieldAttitude<T>) -> Result<Self, Error> { Self { attitude, ..self }.checked(tree) }
    pub fn with(mut self, name: impl Into<Arc<str>>, thing: impl Into<Extra<T>>) -> Self { self.extra.put(name, thing); self }
    pub fn with_rate(mut self, name: impl Into<Arc<str>>, rates: impl Into<Vec<T>>) -> Self { self.rates.put(name, rates); self }

    pub fn frame(&self) -> Frame { self.path.frame() }
    pub fn orbit(&self) -> Option<&FieldOrbit<T>> { match &self.path { FieldPath::Orbit(orbit, _) => Some(orbit), FieldPath::Free(_) => None } }

    /// The numbers with a name, as `getAdditionalState`.
    pub fn numbers(&self, name: &str) -> Result<&[T], Error> { self.extra.get(name).ok_or_else(|| unknown(name))?.numbers().ok_or_else(|| Error::new(Orekit::AdditionalStateBadType, [name.into()])) }

    /// Whether both states have data and rates of the same names, with as many numbers.
    pub fn is_compatible(&self, other: &Self) -> Result<(), Error> {
        for (name, extra) in self.extra.iter() {
            match (extra, other.extra.get(name).ok_or_else(|| unknown(name))?) {
                (Extra::Numbers(a), Extra::Numbers(b)) => same_length(a, b)?,
                (Extra::Other(_), Extra::Numbers(_)) => return Err(Error::unchecked(format!("additional data \"{name}\" are not of the same type"))),
                _ => {}
            }
        }
        for (name, rates) in self.rates.iter() {
            same_length(rates, other.rates.get(name).ok_or_else(|| unknown(name))?)?;
        }
        other.extra.missing_in(&self.extra)?;
        other.rates.missing_in(&self.rates)
    }

    /// The state some seconds later, without any model: the counterpart of `shiftedBy`. The attitude loses the derivatives of its date.
    pub fn shifted(&self, dt: f64) -> Result<Self, Error> { self.moved(self.path.shifted(dt), self.attitude.shifted(dt), |x, rate| x + rate * dt) }
    pub fn shifted_by(&self, dt: T) -> Result<Self, Error> { self.moved(self.path.shifted_by(dt), self.attitude.shifted_by(dt), |x, rate| x + rate * dt) }

    fn moved(&self, path: Result<FieldPath<T>, Error>, attitude: FieldAttitude<T>, later: impl Fn(T, T) -> T) -> Result<Self, Error> {
        let mut extra = self.extra.clone();
        for (name, thing) in &mut extra.0 {
            if let (Some(rates), Extra::Numbers(numbers)) = (self.rates.get(name), thing) {
                // Orekit runs out of its array here
                if rates.len() > numbers.len() { return Err(Error::unchecked(format!("additional data \"{name}\" have more rates than numbers"))); }
                for (x, &rate) in numbers.iter_mut().zip(rates) { *x = later(*x, rate); }
            }
        }
        Ok(Self { path: path?, attitude, mass: later(self.mass, self.mass_rate), mass_rate: self.mass_rate, extra, rates: self.rates.clone() })
    }

    /// From the frame of the state to the axes of the satellite.
    pub fn transform(&self) -> Result<FieldTransform<T>, Error> { Ok(FieldTransform::from(-self.path.stamped()?.place).then(&self.attitude.stamped.turn.into())) }
    /// The same for positions alone, which can have other last digits.
    pub fn static_transform(&self) -> Result<FieldStaticTransform<T>, Error> { Ok(FieldStaticTransform { translation: -self.path.position()?, rotation: self.attitude.stamped.turn.rotation }) }
}

fn consistent(tree: &Tree, apart: f64, [date, turned]: [Epoch; 2], frame: Frame, other: Frame) -> Result<(), Error> {
    if apart.abs() > SAME_DATE { return Err(Error::new(Orekit::OrbitAndAttitudeDatesMismatch, [date.into(), turned.into()])); }
    if frame != other { return Err(Error::new(Orekit::FramesMismatch, [tree.name(frame).into(), tree.name(other).into()])); }
    Ok(())
}

/// The length of the other numbers comes first in the text.
fn same_length<A>(own: &[A], other: &[A]) -> Result<(), Error> {
    if own.len() == other.len() { Ok(()) } else { Err(Error::new(Hipparchus::DimensionsMismatch, [other.len().into(), own.len().into()])) }
}

impl PlainState {
    /// As [`FieldState::is_compatible`]; things that are not numbers must be of the same type here.
    pub fn is_compatible(&self, other: &Self) -> Result<(), Error> {
        for (name, extra) in self.extra.iter() {
            match (extra, other.extra.get(name).ok_or_else(|| unknown(name))?) {
                (Extra::Numbers(a), Extra::Numbers(b)) => same_length(a, b)?,
                (Extra::Other(a), Extra::Other(b)) if (**a).type_id() == (**b).type_id() => {}
                _ => return Err(unknown(name)),
            }
        }
        for (name, rates) in self.rates.iter() {
            same_length(rates, other.rates.get(name).ok_or_else(|| unknown(name))?)?;
        }
        other.extra.missing_in(&self.extra)?;
        other.rates.missing_in(&self.rates)
    }
}
