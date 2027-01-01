//! Propagation with derivatives by integration, as `FieldNumericalPropagator` with what it takes from `FieldAbstractIntegratedPropagator`.
use super::common::{Common, Provided};
use super::events::{Along, Detector, Watch};
use super::formula::Analytical;
use super::integrated::{Integrated, Steps};
use super::measures::Live;
use super::ode::{integrate, Method, Point, Problem, Stretch};
use super::steps::{Step, StepHandler};
use super::{Error, FieldAttitude, FieldLaw, FieldPath, FieldState, Orekit, lengths};
use crate::coordinates::{FieldAbsolute, FieldPlace, FieldTurn, StampedPlace, Triple};
use crate::dsst::Grid;
use crate::frames::{FieldTree, Frame};
use crate::math::scalar::Scalar;
use crate::orbits::field::{FieldElements, FieldOrbit};
use crate::orbits::Anomaly;
use crate::propagation::events::Event as Rules;
use crate::propagation::{Action, Variables};
use crate::time::{Dated, FieldEpoch};
use std::cell::{Cell, OnceCell};
use std::rc::Rc;
use std::sync::Arc;

/// Orekit has an ephemeris only after a propagation.
fn no_steps() -> Error { Error::unchecked("nothing was propagated yet") }

/// Position, velocity and mass, or what stands for them.
const MAIN: usize = 7;

/// What a force does at one state: an acceleration (m/s²) in the frame of the state, and how fast the mass changes (kg/s) if it does. That must not be more than zero.
#[derive(Clone, Copy, Debug)]
pub struct Push<T> { pub acceleration: Triple<T>, pub flow: Option<T> }

impl<T> From<Triple<T>> for Push<T> { fn from(acceleration: Triple<T>) -> Self { Self { acceleration, flow: None } } }

/// A force on a satellite beside the attraction of the central body as a point (`ForceModel` for `FieldSpacecraftState`).
pub trait Force<T: Scalar> {
    /// Before each integration.
    fn begin(&self, _tree: &FieldTree<'_, T>, _initial: &FieldState<T>, _target: &FieldEpoch<T>) -> Result<(), Error> { Ok(()) }
    /// Whether it needs to know how fast the satellite turns. Without such a force the states that forces are asked for do not turn at all.
    fn needs_spin(&self) -> bool { false }
    /// None while it does nothing.
    fn push(&self, tree: &FieldTree<'_, T>, state: &FieldState<T>) -> Result<Option<Push<T>>, Error>;
    /// Where the integration has to start anew, because the force changes there.
    fn switches(&self) -> Vec<Detector<'_, T>> { Vec::new() }
    /// Told that this one of [`Force::switches`] has found something, before the integration starts anew. It goes on as if nothing had happened for `false`.
    fn switched(&self, _detector: usize, _at: &FieldEpoch<T>, _increasing: bool, _forward: bool) -> bool { true }
}

/// Other numbers that are integrated along with the motion (`FieldAdditionalDerivativesProvider`). The initial state must have them under this name.
pub trait Equations<T: Scalar> {
    fn name(&self) -> &str;
    /// How many there are.
    fn count(&self) -> usize;
    fn begin(&self, _initial: &FieldState<T>, _target: &FieldEpoch<T>) -> Result<(), Error> { Ok(()) }
    /// Whether the rates of others are needed first, which the state then has too.
    fn waits(&self, _state: &FieldState<T>) -> bool { false }
    /// The rates, and what is added to those of the motion and the mass, if anything.
    #[allow(clippy::type_complexity)]
    fn rates(&self, state: &FieldState<T>) -> Result<(Vec<T>, Option<Vec<T>>), Error>;
}

/// Forces on mean elements, and the short-period terms that belong to them.
pub(super) trait Averaging<'l, T: Scalar> {
    /// The mean state of an osculating one.
    fn mean_of(&self, tree: &FieldTree<'_, T>, law: &dyn FieldLaw<T>, state: &FieldState<T>) -> Result<FieldState<T>, Error>;
    /// Before each integration, with the mean state; `short` if there are to be short-period terms.
    fn begin(&self, tree: &FieldTree<'_, T>, law: &dyn FieldLaw<T>, initial: &FieldState<T>, short: bool) -> Result<(), Error>;
    /// New terms from the mean states of a step.
    fn renew(&self, tree: &FieldTree<'_, T>, law: &dyn FieldLaw<T>, states: &[FieldState<T>]) -> Result<(), Error>;
    /// The rates of the mean elements without the central attraction.
    fn rates(&self, tree: &FieldTree<'_, T>, law: &dyn FieldLaw<T>, state: &FieldState<T>) -> Result<[T; 6], Error>;
    /// Adds the terms for a mean orbit to its elements.
    fn add_to(&self, tree: &FieldTree<'_, T>, orbit: &FieldOrbit<T>, frame: Frame, y: &mut [T]) -> Result<(), Error>;
    /// The factors of the terms at a date with their names, all or these.
    fn coefficients(&self, at: &FieldEpoch<T>, names: &[String]) -> Result<Vec<(String, [T; 6])>, Error>;
    /// The same with the terms that it has now, whatever is propagated later.
    fn kept(&self) -> Rc<dyn Averaging<'l, T> + 'l>;
}

/// How the motion is integrated: which numbers stand for it and what acts.
#[derive(Clone)]
pub(super) struct Model<'l, T: Scalar> {
    /// None for position and velocity without an orbit.
    variables: Option<Variables>,
    forces: Vec<Arc<dyn Force<T> + 'l>>,
    /// Forces that the averages ask. Here it counts only where they change.
    averaged: Vec<Arc<dyn Force<T> + 'l>>,
    equations: Vec<Arc<dyn Equations<T> + 'l>>,
    /// Attraction of the central body (m³/s²); that of the first orbit if it is NaN. Orekit keeps no derivative of it while the central body attracts (finding F417).
    mu: T,
    /// Whether the central body attracts.
    centered: bool,
    /// What acts if the elements are mean ones.
    averaging: Option<Rc<dyn Averaging<'l, T> + 'l>>,
    /// Whether the states that are told have osculating elements in this case.
    short: bool,
    /// Where in each step these terms are computed.
    grid: Grid,
    /// Which factors of short-period terms are told with such states: none, all if there are no names, or these.
    selected: Option<Vec<String>>,
}

impl<'l, T: Scalar> Model<'l, T> {
    fn set_mu(&mut self, mu: T) { self.mu = if self.centered { T::from(mu.value()) } else { mu }; }

    /// The numbers that stand for a state, at the start or after an event.
    fn numbers(&self, state: &FieldState<T>, event: bool) -> Result<Vec<T>, Error> {
        let mut y = Vec::with_capacity(MAIN + self.count());
        match (self.variables, &state.path) {
            (None, FieldPath::Free(place)) => { let place = place.stamped.place; y.extend(place.position.0); y.extend(place.velocity.0); }
            (Some(variables), FieldPath::Orbit(orbit, _)) => {
                let orbit = orbit.convert(variables)?;
                match variables.angle() {
                    None => { let place = orbit.place()?; y.extend(place.position.0); y.extend(place.velocity.0); }
                    Some(kind) => y.extend(orbit.elements().with_angle(kind)?.values),
                }
            }
            (Some(_), FieldPath::Free(_)) => return Err(Orekit::UndefinedOrbit.into()),
            (None, FieldPath::Orbit(..)) => return Err(Orekit::UndefinedAbsolutePvcoordinates.into()),
        }
        y.push(state.mass);
        // after an event Orekit has room for as many numbers as there are equations (finding F418)
        let room = if event { self.equations.len() } else { self.count() };
        y.resize(MAIN + room, T::ZERO);
        let mut from = MAIN;
        for e in &self.equations {
            let more = state.numbers(e.name())?;
            // at the start it copies all that are there, also into the place of the next ones
            let many = if event { e.count() } else { more.len() };
            let (Some(to), Some(more)) = (y.get_mut(from..from + many), more.get(..many)) else { return Err(lengths(e.name())) };
            to.copy_from_slice(more);
            from += e.count();
        }
        Ok(y)
    }
    pub fn has_more(&self) -> bool { !self.equations.is_empty() }
    fn count(&self) -> usize { self.equations.iter().map(|e| e.count()).sum() }

    /// The same for those that are told, whose elements can be osculating ones.
    #[allow(clippy::too_many_arguments)]
    pub fn told(&self, tree: &FieldTree<'_, T>, law: &dyn FieldLaw<T>, spin: bool, frame: Frame, at: FieldEpoch<T>, y: &[T], rates: Option<&[T]>) -> Result<FieldState<T>, Error> {
        let Some(averaging) = self.averaging.as_ref().filter(|_| self.short) else { return self.state(tree, law, spin, frame, at, y, rates) };
        let FieldPath::Orbit(mean, _) = self.path(frame, at, y, rates)? else { return Err(Orekit::UndefinedOrbit.into()) };
        let mut all = y.to_vec();
        averaging.add_to(tree, &mean, frame, &mut all)?;
        let mut state = self.state(tree, law, spin, frame, at, &all, rates)?;
        if let Some(names) = &self.selected { for (name, values) in averaging.coefficients(&at, names)? { state.extra.put(name, values.to_vec()); } }
        Ok(state)
    }

    /// The state that numbers and, if they are known, their rates stand for, without the data that belong to it.
    #[allow(clippy::too_many_arguments)]
    pub fn state(&self, tree: &FieldTree<'_, T>, law: &dyn FieldLaw<T>, spin: bool, frame: Frame, at: FieldEpoch<T>, y: &[T], rates: Option<&[T]>) -> Result<FieldState<T>, Error> {
        let mass = y[6];
        if mass.value() <= 0.0 { return Err(Error::new(Orekit::NotPositiveSpacecraftMass, [mass.value().into()])); }
        let path = self.path(frame, at, y, rates)?;
        let attitude = if spin { law.attitude(tree, &path, &at, frame)? } else {
            let turn = FieldTurn { rotation: law.rotation(tree, &path, &at, frame)?, rate: Triple::ZERO, acceleration: Triple::ZERO };
            FieldAttitude { frame, stamped: turn.at(at) }
        };
        // Orekit does not tell the rate of the mass along with mean elements
        let flow = rates.filter(|_| self.averaging.is_none()).map_or(T::ZERO, |r| r[6]);
        Ok(FieldState { mass_rate: flow, ..FieldState::new(tree.plain(), path, attitude, mass)? })
    }

    fn path(&self, frame: Frame, at: FieldEpoch<T>, y: &[T], rates: Option<&[T]>) -> Result<FieldPath<T>, Error> {
        Ok(match self.variables {
            None => {
                let triple = |x: &[T]| Triple([x[0], x[1], x[2]]);
                let place = FieldPlace { position: triple(y), velocity: triple(&y[3..]), acceleration: rates.map_or(Triple::ZERO, |r| triple(&r[3..])) };
                FieldPath::Free(FieldAbsolute { frame, stamped: place.at(at) })
            }
            Some(variables) => {
                let elements = FieldElements { variables, values: std::array::from_fn(|i| y[i]) };
                let mu = self.mu;
                let orbit = match rates { None => FieldOrbit::new(elements, at, mu), Some(r) => FieldOrbit::with_rates(elements, std::array::from_fn(|i| r[i]), at, mu) };
                FieldPath::Orbit(orbit?, frame)
            }
        })
    }

    /// Puts the other numbers into a state.
    pub fn more(&self, state: &mut FieldState<T>, y: &[T], slope: Option<&[T]>) {
        let mut from = MAIN;
        for e in &self.equations {
            let to = from + e.count();
            state.extra.put(e.name(), y[from..to].to_vec());
            if let Some(slope) = slope { state.rates.put(e.name(), slope[from..to].to_vec()); }
            from = to;
        }
    }

    fn all(&self) -> impl Iterator<Item = &Arc<dyn Force<T> + 'l>> { self.forces.iter().chain(&self.averaged) }

    /// Whether the elements have to be related to the velocity at each state.
    fn needs_jacobian(&self) -> bool {
        self.variables.is_some_and(|v| v != Variables::Cartesian) && !self.forces.is_empty()
    }

    /// The rates of the first seven numbers.
    fn rates(&self, tree: &FieldTree<'_, T>, law: &dyn FieldLaw<T>, state: &FieldState<T>) -> Result<[T; MAIN], Error> {
        let mut main = match (&self.averaging, &state.path) { (Some(averaging), FieldPath::Orbit(..)) => averaging.rates(tree, law, state)?, _ => [T::ZERO; 6] };
        let mut flow = T::ZERO;
        let mut jacobian: [[T; 6]; 6] = std::array::from_fn(|i| std::array::from_fn(|j| if i == j { T::ONE } else { T::ZERO }));
        if self.needs_jacobian() && let (Some(kind), Some(orbit)) = (self.variables.and_then(Variables::angle), state.orbit()) { jacobian = orbit.jacobian(kind)?; }
        for force in &self.forces {
            let Some(push) = force.push(tree, state)? else { continue };
            let [x, y, z] = push.acceleration.0;
            for (rate, row) in main.iter_mut().zip(&jacobian) { *rate = *rate + T::combine3([row[3], row[4], row[5]], [x, y, z]); }
            if let Some(q) = push.flow {
                if q.value() > 0.0 { return Err(Error::new(Orekit::PositiveFlowRate, [q.value().into()])); }
                flow = flow + q;
            }
        }
        match (&state.path, self.variables) {
            (FieldPath::Orbit(orbit, _), Some(variables)) => if self.centered { orbit.add_kepler_rates(variables.angle().unwrap_or(Anomaly::True), self.mu, &mut main)?; },
            (FieldPath::Free(place), _) => {
                let place = place.stamped.place;
                if self.centered && self.mu.value() > 0.0 {
                    let r2 = place.position.norm_sq();
                    let pull = -(r2 * r2.sqrt()).inverse() * self.mu;
                    for i in 0..3 { main[3 + i] = main[3 + i] + pull * place.position.0[i]; }
                }
                for i in 0..3 { main[i] = main[i] + place.velocity.0[i]; }
            }
            (FieldPath::Orbit(..), None) => return Err(Orekit::UndefinedAbsolutePvcoordinates.into()),
        }
        let [a, b, c, d, e, f] = main;
        Ok([a, b, c, d, e, f, flow])
    }
}

/// A propagator that integrates.
pub struct Numerical<'t, 'l, T: Scalar> {
    tree: &'t FieldTree<'t, T>,
    common: Common<'l, T>,
    model: Model<'l, T>,
    pub method: Method,
    /// How often one integration may compute the forces, if there is a limit (`setMaxEvaluations`).
    pub most: Option<u32>,
    /// Whether the end of a propagation is the start of the next one.
    pub goes_on: bool,
    /// Whether to store the steps, for [`Numerical::ephemeris`].
    pub stores: bool,
    stored: Option<Stored<T>>,
    /// The date that the times of the last integration count from, and its frame, also if it failed at once and stored nothing (finding F425).
    origin: Option<(FieldEpoch<T>, Frame)>,
    /// Where the last propagation was to end.
    target: Option<FieldEpoch<T>>,
    /// Whether the initial state has osculating elements while mean ones are integrated.
    osculating: bool,
    /// Whether attitudes have no rate until the next slope is computed. Orekit leaves it so where it could not make a state that needs none (finding F424).
    frozen: Cell<bool>,
}

/// The steps of the last propagation that made any, or began to.
struct Stored<T> { steps: Vec<Stretch<T>>, forward: bool }

impl<'t, 'l, T: Scalar> Numerical<'t, 'l, T> {
    /// From a state on, with equinoctial elements for an orbit. Only the central body acts until there are forces.
    pub fn new(tree: &'t FieldTree<'t, T>, method: Method, law: impl FieldLaw<T> + 'l, initial: FieldState<T>) -> Self {
        let variables = initial.orbit().map(|_| Variables::Equinoctial(Anomaly::Eccentric));
        let model = Model { variables, forces: Vec::new(), averaged: Vec::new(), equations: Vec::new(), mu: T::from(f64::NAN), centered: true, averaging: None, short: false, grid: Grid::default(), selected: None };
        Self { tree, common: Common::new(Arc::new(law), initial), model, method, most: None, goes_on: true, stores: false, stored: None, origin: None, target: None, osculating: false, frozen: Cell::new(false) }
    }

    /// From now on the elements are mean ones: whether those of the initial state are osculating, and those of the states that are told.
    pub(super) fn average(&mut self, averaging: Rc<dyn Averaging<'l, T> + 'l>, given: bool, wanted: bool) { (self.model.averaging, self.osculating, self.model.short) = (Some(averaging), given, wanted); }
    /// At how many dates of each step averaged motion has short-period terms, which hold between them.
    pub fn set_grid(&mut self, grid: Grid) { self.model.grid = grid; }
    /// Osculating states from averaged motion then also have the factors of short-period terms with these names, or all for an empty list (`setSelectedCoefficients`).
    pub fn select_coefficients(&mut self, names: Option<Vec<String>>) { self.model.selected = names; }
    /// Which elements are integrated; none for position and velocity without an orbit.
    pub fn set_variables(&mut self, variables: Option<Variables>) { self.model.variables = variables; }
    /// The attraction of the central body from now on, also in the orbits. Its derivatives count only if the central body does not attract by itself.
    pub fn set_attraction(&mut self, mu: T) { self.model.set_mu(mu); }
    pub fn attraction(&self) -> T { self.model.mu }
    /// Without the attraction of the central body as a point: one of the forces should have it.
    pub fn without_center(&mut self) { self.model.centered = false; }
    pub fn add_force(&mut self, force: impl Force<T> + 'l) { self.model.forces.push(Arc::new(force)); }
    pub(super) fn add_averaged(&mut self, force: Arc<dyn Force<T> + 'l>) { self.model.averaged.push(force); }
    pub fn clear_forces(&mut self) { self.model.forces.clear(); }
    /// Another attitude law for what follows. The initial state stays as it is.
    pub fn set_law(&mut self, law: impl FieldLaw<T> + 'l) { self.common.law = Arc::new(law); self.frozen.set(false); }

    fn names(&self) -> Vec<Arc<str>> { self.model.equations.iter().map(|e| e.name().into()).collect() }
    /// Integrates more numbers from now on, under a name that is not used yet.
    pub fn integrate_too(&mut self, more: impl Equations<T> + 'l) -> Result<(), Error> {
        if self.names().iter().any(|n| **n == *more.name()) || self.common.is_computed(more.name()) { return Err(Error::new(Orekit::AdditionalStateNameAlreadyInUse, [more.name().into()])); }
        self.model.equations.push(Arc::new(more));
        Ok(())
    }
    pub fn provided(&self) -> &[Provided<'l, T>] { &self.common.provided }
    pub fn provide(&mut self, new: Provided<'l, T>) -> Result<(), Error> { let names = self.names(); self.common.provide(new, &names) }
    pub fn withdraw(&mut self, name: &str) { self.common.withdraw(name); }

    pub fn tree(&self) -> &'t FieldTree<'t, T> { self.tree }
    /// The initial state as it was given, or as the last propagation left it, with all that is computed. A change of the state is made again each time, also at the start of a propagation, as in Orekit.
    pub fn initial(&self) -> Result<FieldState<T>, Error> { self.common.first() }
    pub fn start(&self) -> FieldEpoch<T> { self.common.start }
    /// Starts anew from another state. If the central body does not attract by itself, its orbit says how much the body does, so that there must be one.
    pub fn reset(&mut self, state: &FieldState<T>) -> Result<(), Error> {
        self.common.initial = state.clone();
        self.common.start = state.at();
        if !self.model.centered { self.model.mu = state.orbit().ok_or(Orekit::UndefinedOrbit)?.mu; }
        Ok(())
    }
    /// The frame of its states.
    pub fn frame(&self) -> Frame { self.common.initial.frame() }

    pub fn propagate(&mut self, target: &FieldEpoch<T>) -> Result<FieldState<T>, Error> { self.go(target, Along::default()) }
    /// The motion of the last propagation, if its steps were stored, also as far as it came before a failure. Law, attraction and what is computed are those of now, so that nothing more may be
    /// integrated along since then.
    pub fn ephemeris(&self) -> Result<Analytical<'t, 'l, T, Integrated<'l, T>>, Error> {
        let (Some(Stored { steps, forward }), Some((reference, frame)), Some(target)) = (&self.stored, &self.origin, &self.target) else { return Err(no_steps()) };
        let (Some(first), Some(last)) = (steps.first(), steps.last()) else { return Err(no_steps()) };
        let (from, to) = (first.from.t, last.to.t);
        // equations that were added since then have no numbers in the steps, for which Orekit takes null (finding F423)
        if let Some(e) = self.model.equations.last() && steps.iter().any(|s| s.from.y.len() < MAIN + self.model.count()) { return Err(lengths(e.name())); }
        let start = reference.shifted_by(from);
        let end = if target.since(reference).value() == to.value() { *target } else { reference.shifted_by(to) };
        let names = self.names();
        let kept = self.common.first()?.extra.iter().filter(|(name, _)| !self.common.is_computed(name) && !names.contains(name)).map(|(name, thing)| (name.clone(), thing.clone())).collect();
        let formula = Integrated {
            model: Model { averaging: self.model.averaging.as_ref().map(|a| a.kept()), ..self.model.clone() }, steps: Steps { steps: steps.clone(), forward: *forward, index: Cell::new(steps.len() - 1) }, frame: *frame, reference: *reference, start,
            span: if to.value() < from.value() { [end, start] } else { [start, end] }, law: self.common.law.clone(), spin: !self.frozen.get(), kept,
        };
        // only what is computed is used of this state
        let mut made = Analytical::with(self.tree, formula, self.common.law.clone(), self.common.initial.clone());
        made.common.provided.clone_from(&self.common.provided);
        let initial = made.initial()?;
        made.common.set(initial);
        Ok(made)
    }

    pub fn go(&mut self, target: &FieldEpoch<T>, along: Along<'_, T>) -> Result<FieldState<T>, Error> { self.run(self.common.start, target, along) }

    /// Goes from one date to another with company, first alone to the former if that is not the date of the initial state.
    pub fn run(&mut self, start: FieldEpoch<T>, target: &FieldEpoch<T>, along: Along<'_, T>) -> Result<FieldState<T>, Error> {
        // it fails here already, before anybody hears of a propagation
        let from = self.common.first()?.at();
        self.common.prepare(target)?;
        if start != from { self.way(&start, &mut None, &mut None, false)?; }
        let Along { mut steps, events } = along;
        let forward = !target.is_before(&self.common.initial.at());
        let mut watch = events.map(|events| Watch::new(events, forward));
        self.target = Some(*target);
        let end = self.way(target, &mut watch, &mut steps, self.stores)?;
        if let Some(watch) = &mut watch { watch.finish(&end)?; }
        Ok(end)
    }

    /// Place at a date in a frame, to which it goes.
    pub fn place(&mut self, at: &FieldEpoch<T>, frame: Frame) -> Result<StampedPlace<T>, Error> { self.propagate(at)?.path.stamped_in(self.tree, frame) }
    /// The position alone, which can have other last digits.
    pub fn position(&mut self, at: &FieldEpoch<T>, frame: Frame) -> Result<Triple<T>, Error> { self.propagate(at)?.path.position_in(self.tree, frame) }

    fn way<'c>(&mut self, target: &FieldEpoch<T>, watch: &mut Option<Watch<'c, T>>, steps: &mut Option<&'c mut (dyn StepHandler<T> + 'c)>, stores: bool) -> Result<FieldState<T>, Error> {
        let names = self.names();
        self.common.keep(&names);
        let initial = self.common.first()?;
        let reference = initial.at();
        if reference == *target { return Ok(initial); }
        self.origin = Some((reference, initial.frame()));
        if self.model.mu.value().is_nan() && let Some(orbit) = initial.orbit() { let mu = orbit.mu; self.model.set_mu(mu); }
        if initial.mass.value() <= 0.0 { return Err(Error::new(Orekit::NotPositiveSpacecraftMass, [initial.mass.value().into()])); }
        let y = match &self.model.averaging {
            None => self.model.numbers(&initial, false)?,
            Some(averaging) => {
                let mean = if self.osculating { averaging.mean_of(self.tree, &*self.common.law, &initial)? } else { initial.clone() };
                averaging.begin(self.tree, &*self.common.law, &mean, self.model.short)?;
                self.model.numbers(&mean, false)?
            }
        };
        let end = target.since(&reference);
        let law = self.common.law.clone();
        let state = {
            let model = &self.model;
            let of_law = law.switches().into_iter().enumerate().map(|(k, d)| (Owner::Law(k), d));
            let of_forces = model.all().enumerate().flat_map(|(i, f)| f.switches().into_iter().enumerate().map(move |(k, d)| (Owner::Force(i, k), d)));
            // those of the forces come first unless the elements are mean ones
            let (owners, switches): (Vec<_>, Vec<_>) = if model.averaging.is_some() { of_law.chain(of_forces).unzip() } else { of_forces.chain(of_law).unzip() };
            let forward = end.value() >= 0.0;
            let live = switches.iter().map(|d| Live::new(&d.measure, forward)).collect();
            let mut flight = Flight { tree: self.tree, model, common: &mut self.common, frame: initial.frame(), reference, initial: &initial, watch, switches: &switches, owners, forward, live, seen: Vec::new(), steps, spin: false, frozen: &self.frozen, stored: stores.then_some(&mut self.stored) };
            let last = integrate(&mut flight, &self.method, self.most, T::ZERO, y, end)?;
            // the date asked for, with its derivatives, if it is the same but for these
            let at = if target.since(&reference).value() == last.t.value() { *target } else { reference.shifted_by(last.t) };
            flight.whole(at, &last)?
        };
        if self.goes_on { self.reset(&state)?; self.osculating = self.model.short; }
        Ok(state)
    }
}

/// Who gave a detector: a force or the law of attitude, with its number there.
#[derive(Clone, Copy)]
enum Owner { Force(usize, usize), Law(usize) }

/// An integration under way.
struct Flight<'x, 'l, 'c, 's, T: Scalar> {
    tree: &'x FieldTree<'x, T>, model: &'x Model<'l, T>, common: &'x mut Common<'l, T>, frame: Frame,
    /// The date that times are counted from.
    reference: FieldEpoch<T>,
    initial: &'x FieldState<T>,
    watch: &'x mut Option<Watch<'c, T>>,
    /// Detectors of forces and of the law of attitude.
    switches: &'s [Detector<'s, T>],
    /// Whose each is.
    owners: Vec<Owner>,
    /// Whether the propagation went forward at first.
    forward: bool,
    live: Vec<Live<'s, 's, T>>,
    /// The last time and value of each detector. Orekit asks again only if the time has another value, whatever its derivatives are.
    seen: Vec<Option<(f64, T)>>,
    steps: &'x mut Option<&'c mut (dyn StepHandler<T> + 'c)>,
    spin: bool,
    frozen: &'x Cell<bool>,
    stored: Option<&'x mut Option<Stored<T>>>,
}

impl<T: Scalar> Flight<'_, '_, '_, '_, T> {
    fn watched(&self) -> usize { self.watch.as_ref().map_or(0, Watch::count) }

    /// The state without data, for slopes and for detectors.
    fn bare(&self, spin: bool, told: bool, point: (T, &[T], Option<&[T]>)) -> Result<FieldState<T>, Error> {
        self.frozen.set(!spin);
        let (law, at) = (&*self.common.law, self.reference.shifted_by(point.0));
        let state = if told { self.model.told(self.tree, law, spin, self.frame, at, point.1, point.2)? } else { self.model.state(self.tree, law, spin, self.frame, at, point.1, point.2)? };
        self.frozen.set(false);
        Ok(state)
    }
    /// The state with all that belongs to it.
    fn whole(&self, at: FieldEpoch<T>, point: &Point<T>) -> Result<FieldState<T>, Error> {
        let mut state = self.model.told(self.tree, &*self.common.law, !self.frozen.get(), self.frame, at, &point.y, Some(&point.slope))?;
        self.model.more(&mut state, &point.y, Some(&point.slope));
        self.common.complete(state)
    }
    /// The same at the date that belongs to the time.
    fn here(&self, point: &Point<T>) -> Result<FieldState<T>, Error> { self.whole(self.reference.shifted_by(point.t), point) }

    fn start(&mut self, start: &Point<T>, end: T) -> Result<(), Error> {
        if self.seen.is_empty() && self.steps.is_none() { return Ok(()); }
        let (state, target) = (self.here(start)?, self.reference.shifted_by(end));
        if let Some(watch) = self.watch { watch.begin(&state, &target)?; }
        if self.owners.iter().any(|o| matches!(o, Owner::Law(_))) { self.common.law.begin(&state, &target); }
        if let Some(steps) = self.steps { steps.begin(&state, &target)?; }
        Ok(())
    }

    /// The state for a detector: without data and without a rate of the attitude if it needs only the motion.
    fn seen_by(&self, event: usize, point: &Point<T>) -> Result<FieldState<T>, Error> {
        let measure = match &*self.watch { Some(watch) if event < watch.count() => watch.measure(event), _ => &self.switches[event - self.watched()].measure };
        let shown = event >= self.watched() && matches!(self.owners[event - self.watched()], Owner::Law(k) if self.common.law.sees_all(k));
        if shown || measure.needs_all() { return self.here(point); }
        self.bare(false, true, (point.t, &point.y, Some(&point.slope)))
    }
}

struct Leg<'x, F, T: Scalar> { flight: &'x F, part: &'x Stretch<T>, ends: [OnceCell<FieldState<T>>; 2], forward: bool }

impl<T: Scalar> Leg<'_, Flight<'_, '_, '_, '_, T>, T> {
    fn end(&self, i: usize, point: &Point<T>) -> Result<&FieldState<T>, Error> {
        if let Some(state) = self.ends[i].get() { return Ok(state); }
        let state = self.flight.here(point)?;
        Ok(self.ends[i].get_or_init(|| state))
    }
}

impl<T: Scalar> Step<T> for Leg<'_, Flight<'_, '_, '_, '_, T>, T> {
    fn previous(&self) -> Result<&FieldState<T>, Error> { self.end(0, &self.part.from) }
    fn current(&self) -> Result<&FieldState<T>, Error> { self.end(1, &self.part.to) }
    fn forward(&self) -> bool { self.forward }
    fn at(&self, date: &FieldEpoch<T>) -> Result<FieldState<T>, Error> { self.flight.here(&self.part.at(date.since(&self.flight.common.start))) }
}

impl<T: Scalar> Problem<T> for Flight<'_, '_, '_, '_, T> {
    fn prepare(&mut self, t: T, y: &[T], end: T) -> Result<(), Error> {
        let (at, target) = (self.reference.shifted_by(t), self.reference.shifted_by(end));
        let first = self.model.state(self.tree, &*self.common.law, !self.frozen.get(), self.frame, at, y, None)?;
        let mut state = self.common.complete(first.clone())?;
        // numbers that are integrated too are those of the initial state here
        for e in &self.model.equations { state.extra.put(e.name(), self.initial.numbers(e.name())?.to_vec()); }
        // for the rates of mean elements Orekit always takes the whole attitude
        self.spin = self.model.averaging.is_some() || self.model.forces.iter().any(|f| f.needs_spin());
        for force in self.model.all() { force.begin(self.tree, &state, &target)?; }
        if !self.model.equations.is_empty() {
            let mut state = first;
            self.model.more(&mut state, y, None);
            let state = self.common.complete(state)?;
            for e in &self.model.equations { e.begin(&state, &target)?; }
        }
        Ok(())
    }

    fn slope(&mut self, t: T, y: &[T]) -> Result<Vec<T>, Error> {
        let at = self.reference.shifted_by(t);
        let state = self.common.complete(self.bare(self.spin, false, (t, y, None))?)?;
        let mut rates = self.model.rates(self.tree, &*self.common.law, &state)?.to_vec();
        if self.model.equations.is_empty() { return Ok(rates); }
        let mut state = self.model.state(self.tree, &*self.common.law, true, self.frame, at, y, Some(&rates))?;
        self.model.more(&mut state, y, None);
        let mut state = self.common.complete(state)?;
        let mut from = MAIN;
        let places: Vec<_> = self.model.equations.iter().map(|e| { let at = from; from += e.count(); at }).collect();
        rates.resize(from, T::ZERO);
        let mut waiting: std::collections::VecDeque<_> = (0..places.len()).collect();
        let mut passed = 0;
        while let Some(k) = waiting.pop_front() {
            let e = &self.model.equations[k];
            if e.waits(&state) {
                waiting.push_back(k);
                passed += 1;
                if passed >= waiting.len() { break; }
                continue;
            }
            let (own, main) = e.rates(&state)?;
            if own.len() != e.count() { return Err(lengths(e.name())); }
            rates[places[k]..places[k] + own.len()].copy_from_slice(&own);
            state.rates.put(e.name(), own);
            for (rate, more) in rates.iter_mut().zip(main.into_iter().flatten()) { *rate = *rate + more; }
            passed = 0;
        }
        Ok(rates)
    }

    fn begin(&mut self, start: &Point<T>, end: T) -> Result<(), Error> {
        self.seen = vec![None; self.watched() + self.switches.len()];
        self.start(start, end)?;
        // the handler that stores comes last
        if let Some(stored) = &mut self.stored { **stored = Some(Stored { steps: Vec::new(), forward: true }); }
        Ok(())
    }

    fn events(&self) -> Vec<(Rules, T)> {
        let own = self.switches.iter().map(|d| (d.rules(), d.threshold));
        self.watch.iter().flat_map(|w| w.events()).chain(own).collect()
    }

    fn switch(&mut self, event: usize, at: &Point<T>) -> Result<T, Error> {
        if let Some((t, g)) = self.seen[event] && t == at.t.value() { return Ok(g); }
        let users = self.watched();
        let state = self.seen_by(event, at)?;
        let g = match self.watch { Some(watch) if event < users => watch.value(self.tree, event, &state)?, _ => self.live[event - users].value(self.tree, &state)? };
        self.seen[event] = Some((at.t.value(), g));
        Ok(g)
    }

    fn interval(&mut self, event: usize, at: &Point<T>, forward: bool) -> Result<f64, Error> {
        let users = self.watched();
        let state = self.seen_by(event, at)?;
        match self.watch { Some(watch) if event < users => watch.interval(self.tree, event, &state, forward), _ => self.switches[event - users].interval.at(self.tree, &state, forward) }
    }

    fn respond(&mut self, event: usize, at: &Point<T>, increasing: bool) -> Result<(Action, Option<(T, Vec<T>)>), Error> {
        let users = self.watched();
        let state = self.here(at)?;
        let Some(watch) = self.watch.as_mut().filter(|_| event < users) else {
            let (force, number) = match self.owners[event - users] {
                Owner::Force(force, number) => (force, number),
                Owner::Law(k) => {
                    let (told, increasing) = self.live[event - users].told(&state, increasing)?;
                    return Ok((self.common.law.switched(self.tree, k, told.as_ref().unwrap_or(&state), increasing)?, None));
                }
            };
            let anew = self.model.all().nth(force).expect("one of them").switched(number, &state.at(), increasing, self.forward);
            return Ok((if anew { Action::ResetDerivatives } else { Action::Continue }, None));
        };
        let (action, new) = watch.occurred(self.tree, event, &state, increasing)?;
        let Some(mut new) = new else { return Ok((action, None)) };
        if let Some(averaging) = self.model.averaging.as_ref().filter(|_| self.model.short) { new = averaging.mean_of(self.tree, &*self.common.law, &new)?; }
        self.common.changed(&new);
        Ok((action, Some((new.at().since(&self.common.start), self.model.numbers(&new, true)?))))
    }

    fn restart(&mut self, at: &Point<T>, forward: bool) -> Result<(), Error> {
        // Orekit makes the whole state for each detector, also if none looks at it, and this can fail
        if !self.seen.is_empty() { self.here(at)?; }
        if let Some(watch) = self.watch { watch.restart(forward); }
        for live in &mut self.live { live.restart(forward); }
        self.seen.fill(None);
        Ok(())
    }

    fn stepped(&mut self, step: &Stretch<T>) -> Result<(), Error> {
        let Some(averaging) = self.model.averaging.as_ref().filter(|_| self.model.short) else { return Ok(()) };
        let mut states = Vec::new();
        for (t, point) in step.points(self.model.grid) {
            let at = self.reference.shifted_by(t);
            states.push(self.model.state(self.tree, &*self.common.law, !self.frozen.get(), self.frame, at, &point.y, Some(&point.slope))?);
        }
        averaging.renew(self.tree, &*self.common.law, &states)
    }

    fn step(&mut self, part: &Stretch<T>, forward: bool, last: bool) -> Result<(), Error> {
        let store = |stored: &mut Option<&mut Option<Stored<T>>>| if let Some(Some(stored)) = stored { stored.steps.push(part.clone()); stored.forward = forward; };
        let Some(steps) = self.steps.take() else { store(&mut self.stored); return Ok(()) };
        let leg = Leg { flight: &*self, part, ends: [OnceCell::new(), OnceCell::new()], forward };
        let told = if last { steps.last(&leg) } else { steps.step(&leg) };
        *self.steps = Some(steps);
        if told.is_ok() { store(&mut self.stored); }
        told
    }
}
