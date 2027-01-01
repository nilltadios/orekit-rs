//! Propagators from normalized numbers.
use super::orbit::renewed;
use super::named::{averaged, central, is_dated, Own, Settled, CENTRE};
use crate::errors::{Error, Hipparchus, Orekit};
use super::{elsewhere, no_builder, IntegratorBuilder, Names, OrbitFactory, TleFactory};
use crate::analytical::flight::{Flight, Theory};
use crate::analytical::Zonal;
use crate::attitude::{Attitude, Law, Motion};
use crate::dsst::{self, Kind};
use crate::ellipsoid::Ellipsoid;
use crate::events::{Fleet, Scene, Watch};
use crate::frames::{Frame, FullTransform, Transform, Tree};
use crate::gnss::factory::{self as gnss, TIME};
use crate::gnss::partials::Inertial;
use crate::math::matrix::Matrix6;
use crate::math::Rotation;
use crate::orbits::{Anomaly, Orbit};
use crate::parameters::{Driver, Drivers, List};
use crate::propagation::{Forces, Variables};
use crate::propagator::{placed, Analytical, Averaging, By, Column, Formula, Impelled, Integrated, Propagator, World};
use crate::stored::Stored;
use crate::time::Epoch;
use crate::tle::{Sgp4, Tle};
use std::array::from_fn;
use std::sync::Arc;

/// What has the six numbers that place the satellite.
#[derive(Clone)]
#[allow(clippy::large_enum_variant)] // a builder has one
enum Start { Orbit(OrbitFactory), Tle(TleFactory),
    /// The parameters live in the first six and the list, and the factory follows them.
    Message(gnss::Factory, [Driver; 6], Frame) }

/// What is made, besides what all have.
#[derive(Clone)]
enum Recipe<'a> {
    Kepler,
    EcksteinHechler(Zonal),
    BrouwerLyddane(Zonal),
    Tle,
    Navigation,
    /// The law is the one with which it was made, and nothing for attitudes of its own. The numbers of the first state are for copies.
    Stored { table: Arc<dyn Stored + Send + Sync>, law: Option<Law>, first: Box<OrbitFactory> },
    Numerical { forces: Forces<'a>, names: Names, steps: IntegratorBuilder },
    Mean { forces: dsst::Forces<'a>, steps: IntegratorBuilder, given: Kind, wanted: Kind },
}

/// Makes propagators of one kind from normalized numbers: the counterpart of all of Orekit's `PropagatorBuilder`s.
///
/// The parameters are the six of the orbit, which are selected at first, and those of the propagation in the order of their names: the attraction of the centre, the drag of a theory, and all that forces have. Those of one name are
/// one parameter. [`Self::build`] takes a normalized value for each selected one, first those of the orbit, and the builder keeps these values.
///
/// A propagator has copies of all it needs, so that later changes of the builder do not reach it, and no copy of a builder shares anything with it. In Orekit forces and their parameters are shared, and forces
/// on mean elements also what they decided for the first propagator (finding F430). Orekit goes on with a propagator whose first position is not a number or that has an orbit of no size, which is refused here.
///
/// ```
/// use orekit_rs::builders::{OrbitFactory, PropagatorBuilder};
/// # use orekit_rs::frames::{Earth, Tree};
/// # use orekit_rs::orbits::{Anomaly, Orbit};
/// # use orekit_rs::propagation::Variables;
/// # use orekit_rs::propagator::World;
/// # use orekit_rs::time::Epoch;
/// # fn example(world: World) -> Result<(), Box<dyn std::error::Error>> {
/// let orbit = Orbit::new(Variables::Keplerian(Anomaly::Mean), [7.0e6, 0.01, 1.7, 0.0, 0.0, 0.5], 3.986004415e14).unwrap();
/// let mut builder = PropagatorBuilder::kepler(world, OrbitFactory::new(&orbit, Anomaly::Mean, Tree::GCRF, Epoch::J2000, 10.0)?)?;
/// for name in ["e", "i", "ω", "Ω", "M"] { builder.select(name, false)?; }
/// // 10 m higher
/// let mut propagator = builder.build(Some(&[1.0]))?;
/// propagator.propagate(Epoch::J2000.shifted(6000.0))?;
/// # Ok(()) }
/// ```
#[derive(Clone)]
pub struct PropagatorBuilder<'a> {
    world: World<'a>,
    /// The attitude law of the propagators; at first the satellite does not turn in their frame. A propagator of stored states has the law with which the builder was made.
    pub law: Law,
    /// Mass at the start (kg), at first 1000, which stored states do not use.
    pub mass: f64,
    /// Impulses for propagators by the theories that begin with an orbit and for two-line elements, which come before the events of others. As in Orekit all other
    /// ones leave them out: those of a numerical propagation belong to its forces.
    pub impulses: Vec<Watch>,
    /// What the detectors of these impulses look at, if a propagation does not bring its own detectors.
    pub scene: Scene<'a>,
    start: Start,
    recipe: Recipe<'a>,
    all: Drivers,
    list: List,
    /// Start, stop, middle and duration of burns, which go together.
    dated: Vec<[usize; 4]>,
    /// The builder's own parameters, those of the forces in the order in which they are asked for, and that of the attraction of the centre as a force, which comes with the first propagator.
    centre: Option<usize>, own: Vec<usize>, newton: Option<usize>,
}

impl<'a> PropagatorBuilder<'a> {
    /// With all numbers of the orbit selected, and a parameter for the attraction of the centre if that is wanted.
    fn of(world: World<'a>, start: Start, recipe: Recipe<'a>, attracts: bool) -> Result<Self, Error> {
        let scene = Scene { earth: world.earth, grids: None, ellipsoid: Ellipsoid::WGS84, ephemeris: world.ephemeris, others: Fleet::Tle(&[]), attitude: Attitude::Fixed(Rotation::IDENTITY), magnetic: [None; 2] };
        let mut new = Self { world, law: Law::Fixed(Rotation::IDENTITY), mass: 1000.0, impulses: Vec::new(), scene, start, recipe, all: Drivers::new(), list: List::default(), centre: None, own: Vec::new(), newton: None, dated: Vec::new() };
        for d in new.six_mut() { d.selected = true; }
        if attracts { new.centre = Some(new.insert(central(new.mu()))?); }
        Ok(new)
    }

    fn insert(&mut self, driver: Driver) -> Result<usize, Error> {
        let id = self.all.insert(driver);
        self.all.add(&mut self.list, id)?;
        Ok(id)
    }

    /// Adds parameters of the recipe; one with the name of another one gives it its value.
    fn add(&mut self, drivers: Vec<Driver>) -> Result<(), Error> {
        let first = self.own.len();
        let dated: Vec<usize> = drivers.windows(4).enumerate().filter(|(_, four)| is_dated(four)).map(|(i, _)| first + i).collect();
        for driver in drivers {
            let attracts = driver.name == CENTRE;
            let id = self.insert(driver)?;
            self.own.push(id);
            if attracts { self.follow(); }
        }
        self.dated.extend(dated.into_iter().map(|i| from_fn(|k| self.own[i + k])));
        self.all.sort(&mut self.list);
        Ok(())
    }

    /// `KeplerianPropagatorBuilder`.
    pub fn kepler(world: World<'a>, factory: OrbitFactory) -> Result<Self, Error> { Self::of(world, Start::Orbit(factory), Recipe::Kepler, true) }

    /// `EcksteinHechlerPropagatorBuilder`. The orbit gets the attraction of the field.
    pub fn eckstein_hechler(world: World<'a>, factory: OrbitFactory, field: Zonal) -> Result<Self, Error> {
        let mut new = Self::of(world, Start::Orbit(factory), Recipe::EcksteinHechler(field), true)?;
        new.set_mu(field.mu);
        Ok(new)
    }

    /// `BrouwerLyddanePropagatorBuilder`, with the drag coefficient M2 (rad/s^2). The orbit gets the attraction of the field.
    pub fn brouwer_lyddane(world: World<'a>, factory: OrbitFactory, field: Zonal, m2: f64) -> Result<Self, Error> {
        let mut new = Self::of(world, Start::Orbit(factory), Recipe::BrouwerLyddane(field), true)?;
        new.set_mu(field.mu);
        new.add(vec![Driver::of("M2", m2, 1.0 / (1_u64 << 32) as f64, Driver::FREE).with(m2)])?;
        Ok(new)
    }

    /// `TLEPropagatorBuilder`.
    pub fn tle(world: World<'a>, factory: TleFactory) -> Result<Self, Error> {
        let drag = factory.drag.clone();
        let mut new = Self::of(world, Start::Tle(factory), Recipe::Tle, false)?;
        new.add(vec![drag])?;
        Ok(new)
    }

    /// `GNSSPropagatorBuilder`; `frame` is that of the factory in the tree of the world.
    pub fn navigation(world: World<'a>, frame: Frame, factory: gnss::Factory) -> Result<Self, Error> {
        if (frame == Tree::GCRF) != (factory.frame == Inertial::Gcrf) { return Err(elsewhere()); }
        let of = |k: usize| { let kind = &factory.kinds()[k]; Driver::of(kind.name, factory.references()[k], kind.scale, kind.limits).with(factory.values()[k]) };
        let (six, others) = (from_fn(of), (TIME..gnss::ALL).map(of).collect());
        let mut new = Self::of(world, Start::Message(factory, six, frame), Recipe::Navigation, false)?;
        new.add(others)?;
        Ok(new)
    }

    /// `EphemerisPropagatorBuilder`, given the first state from which the table was made. The numbers, which are not selected here, have no effect on the propagator. Without a law the table has
    /// attitudes of its own, in copies of the builder too.
    pub fn stored(world: World<'a>, frame: Frame, table: Arc<dyn Stored + Send + Sync>, first: (Epoch, &Orbit), law: Option<Law>) -> Result<Self, Error> {
        let factory = OrbitFactory::new(first.1, Anomaly::True, frame, first.0, 10.0)?;
        let first = Box::new(factory.clone());
        let mut new = Self::of(world, Start::Orbit(factory), Recipe::Stored { table, law: law.clone(), first }, false)?;
        new.deselect();
        if let Some(law) = law { new.law = law; }
        Ok(new)
    }

    /// `NumericalPropagatorBuilder`, in the variables of the factory, whose frame has to be GCRF. Here `forces.mu` only is the constant with which relativity comes: the attraction of the centre is a parameter of its own.
    /// It begins as that of the last of the gravity field, relativity, the tides and the dragging of space that is there, or else as that of the orbit. Forces that have several values, one after the other, are refused.
    pub fn numerical(world: World<'a>, factory: OrbitFactory, steps: IntegratorBuilder, forces: Forces<'a>, names: Names) -> Result<Self, Error> {
        if factory.frame != Tree::GCRF { return Err(elsewhere()); }
        let mut drivers = Vec::new();
        Settled::new(&forces).settle(&names, &mut |now: Driver| { let value = now.value(); drivers.push(now); value })?;
        let mut new = Self::of(world, Start::Orbit(factory), Recipe::Numerical { forces, names, steps }, true)?;
        new.add(drivers)?;
        Ok(new)
    }

    /// `DSSTPropagatorBuilder`, for equinoctial elements of the given kind in GCRF. All fields of `forces` have the attraction with which they come, and all other forces `forces.mu`, until the last of these is that of all. The square of J2 has no parameter and takes that of the centre.
    pub fn mean(world: World<'a>, factory: OrbitFactory, steps: IntegratorBuilder, forces: dsst::Forces<'a>, given: Kind, wanted: Kind) -> Result<Self, Error> {
        if factory.frame != Tree::GCRF { return Err(elsewhere()); }
        if !matches!(factory.variables(), Variables::Equinoctial(_)) { return Err(no_builder()); }
        let mut drivers = Vec::new();
        averaged(&forces, &mut |now: Driver| { let value = now.value(); drivers.push(now); value });
        let mut new = Self::of(world, Start::Orbit(factory), Recipe::Mean { forces, steps, given, wanted }, true)?;
        new.add(drivers)?;
        Ok(new)
    }

    fn six_mut(&mut self) -> &mut [Driver; 6] { match &mut self.start { Start::Orbit(f) => &mut f.drivers, Start::Tle(f) => &mut f.drivers, Start::Message(_, six, _) => six } }

    /// The parameters of the orbit.
    pub fn orbital(&self) -> &[Driver; 6] { match &self.start { Start::Orbit(f) => &f.drivers, Start::Tle(f) => &f.drivers, Start::Message(_, six, _) => six } }
    /// Those of the propagation.
    pub fn others(&self) -> impl Iterator<Item = &Driver> { self.all.of(&self.list).map(|id| &self.all[id]) }
    /// All, first those of the orbit.
    pub fn parameters(&self) -> impl Iterator<Item = &Driver> { self.orbital().iter().chain(self.others()) }
    pub fn parameter(&self, name: &str) -> Option<&Driver> { self.parameters().find(|d| d.name == name) }

    /// Changes one of the orbit by the first function, or else one of the propagation by the second one.
    fn change<T>(&mut self, name: &str, six: impl FnOnce(&mut Driver) -> T, other: impl FnOnce(&mut Drivers, usize) -> T) -> Result<T, Error> {
        if let Some(d) = self.six_mut().iter_mut().find(|d| d.name == name) { return Ok(six(d)); }
        let id = self.all.find(&self.list, name).ok_or_else(|| Error::unchecked(format!("there is no parameter {name}")))?;
        let before: Vec<[f64; 4]> = self.dated.iter().map(|four| four.map(|id| self.all[id].value())).collect();
        let done = other(&mut self.all, id);
        self.keep_together(id, &before);
        Ok(done)
    }

    /// When a selected date or duration of a burn has changed, those that are not selected follow, as in [`Driven`](crate::events::Driven).
    fn keep_together(&mut self, id: usize, before: &[[f64; 4]]) {
        for (four, before) in self.dated.clone().into_iter().zip(before) {
            let Some(k) = (0..4).find(|&k| self.all.members(id).contains(&four[k])) else { continue };
            let changed = &self.all[four[k]];
            let delta = changed.value() - before[k];
            if delta == 0.0 || !changed.selected { continue; }
            for (other, share) in match k {
                0 => [(2, 0.5 * delta), (3, -delta)],
                1 => [(2, 0.5 * delta), (3, delta)],
                2 => [(0, delta), (1, delta)],
                _ => [(0, -(0.5 * delta)), (1, 0.5 * delta)],
            } {
                let value = self.all[four[other]].value() + share;
                self.all.set(four[other], value);
            }
        }
    }

    /// Gives a parameter another value, or the nearest that is possible.
    pub fn set(&mut self, name: &str, value: f64) -> Result<(), Error> { self.change(name, |d| d.set(value), |all, id| all.set(id, value))?; self.told(name); Ok(()) }
    pub fn set_normalized(&mut self, name: &str, normalized: f64) -> Result<(), Error> { self.change(name, |d| d.set_normalized(normalized), |all, id| all.set_normalized(id, normalized))?; self.told(name); Ok(()) }
    /// From where the normalized value is counted. The value stays.
    pub fn set_reference(&mut self, name: &str, reference: f64) -> Result<(), Error> { self.change(name, |d| d.reference = reference, |all, id| all.set_reference(id, reference)) }
    pub fn set_scale(&mut self, name: &str, scale: f64) -> Result<(), Error> { self.change(name, |d| d.scale = scale, |all, id| all.set_scale(id, scale)) }
    /// Whether [`Self::build`] takes a number for it. If one of the dates or the duration of a burn is selected, the others follow a change of it, so that not all of them can be selected at once.
    pub fn select(&mut self, name: &str, selected: bool) -> Result<(), Error> {
        if let Some(id) = self.all.find(&self.list, name) {
            let on = |raw: usize| if self.all.members(id).contains(&raw) { selected } else { self.all[raw].selected };
            if let Some(four) = self.dated.iter().find(|&&[start, stop, median, duration]| (on(start) || on(stop)) && (on(median) || on(duration))) {
                return Err(Error::new(Orekit::InconsistentSelection, four.map(|k| self.all[k].name.as_str().into())));
            }
        }
        self.change(name, |d| d.selected = selected, |all, id| all.select(id, selected))
    }
    /// Between what the value stays.
    pub fn set_least(&mut self, name: &str, least: f64) -> Result<(), Error> { self.limit(name, |s| s.change(name, |d| d.set_least(least), |all, id| all.set_least(id, least))?) }
    pub fn set_most(&mut self, name: &str, most: f64) -> Result<(), Error> { self.limit(name, |s| s.change(name, |d| d.set_most(most), |all, id| all.set_most(id, most))?) }

    fn limit(&mut self, name: &str, change: impl FnOnce(&mut Self) -> Result<(), Error>) -> Result<(), Error> {
        let value = |s: &Self| s.parameter(name).map(|d| d.value().to_bits());
        let before = value(self);
        change(self)?;
        if value(self) != before { self.told(name); }
        Ok(())
    }
    /// Selects no parameter at all.
    pub fn deselect(&mut self) {
        for d in self.six_mut() { d.selected = false; }
        let ids: Vec<_> = self.all.of(&self.list).collect();
        for id in ids { self.all.select(id, false); }
    }

    /// What depends on a parameter hears of its new value.
    fn told(&mut self, name: &str) {
        if name == CENTRE { self.follow(); }
        let Some(value) = self.parameter(name).map(Driver::value) else { return };
        if let Start::Message(f, ..) = &mut self.start && let Some(k) = f.kinds().iter().position(|k| k.name == name) { f.set(k, value); }
        if let Start::Tle(f) = &mut self.start && f.drag.name == name { f.drag.set(value); }
    }

    /// The orbit takes the attraction of the centre.
    fn follow(&mut self) { if let Some(id) = self.centre { self.set_mu(self.all[id].value()); } }

    fn set_mu(&mut self, mu: f64) { match &mut self.start { Start::Orbit(f) => f.mu = mu, Start::Tle(f) => f.mu = mu, Start::Message(f, ..) => f.mu = mu } }
    /// The attraction that orbits get (m^3/s^2). A new value of the parameter changes it, but a new orbit does not change the parameter.
    pub fn mu(&self) -> f64 { match &self.start { Start::Orbit(f) => f.mu, Start::Tle(f) => f.mu, Start::Message(f, ..) => f.mu } }
    /// The frame of the propagators.
    pub fn frame(&self) -> Frame { match &self.start { Start::Orbit(f) => f.frame, Start::Tle(f) => f.frame, Start::Message(.., frame) => *frame } }

    /// The date for which the numbers of the orbit hold; none for a message without a week.
    pub fn date(&self) -> Option<Epoch> { match &self.start { Start::Orbit(f) => Some(f.date), Start::Tle(f) => Some(f.date), Start::Message(f, ..) => f.message().map(|m| m.message.toe.date) } }
    /// The same numbers at another date. A message counts the seconds of its week anew.
    pub fn set_date(&mut self, date: Epoch) {
        match &mut self.start { Start::Orbit(f) => f.date = date, Start::Tle(f) => f.date = date, Start::Message(f, ..) => {
            // the parameter may have other limits than at first, and then the date is not quite this one
            let Some(id) = self.all.find(&self.list, f.kinds()[TIME].name) else { return f.set_date(date) };
            f.set_date_within(date, |seconds| { self.all.set(id, seconds); self.all[id].value() });
            let seconds = f.values()[TIME];
            self.all.set(id, seconds);
        } }
    }

    /// Another orbit in some frame: its numbers are the references and the values from now on. The scales, the selection and all other parameters stay.
    pub fn reset(&mut self, orbit: &Orbit, frame: Frame, date: Epoch) -> Result<(), Error> {
        let World { tree, earth, .. } = self.world;
        match &mut self.start {
            Start::Orbit(f) => f.reset(orbit, frame, date, tree)?,
            Start::Tle(f) => f.reset(orbit, frame, date, tree, &earth.utc)?,
            Start::Message(f, six, own) => {
                let own = *own;
                orbit.acceleration()?;
                // straight into the stopped frame, not by the inertial one above it
                f.reset_by(orbit, earth, |last| {
                    let last = FullTransform { turn: Motion::still(last.rotation), ..FullTransform::IDENTITY };
                    tree.transform_below::<Transform>(frame, own, last, date).position_velocity(orbit.position, orbit.velocity)
                }).ok_or_else(no_builder)?;
                for (k, d) in six.iter_mut().enumerate() { d.reference = f.references()[k]; d.set(f.values()[k]); f.set(k, d.value()); }
                self.set_date(date);
            }
        }
        Ok(())
    }

    /// The same for mean elements, whose new orbit may be of another kind.
    pub fn reset_mean(&mut self, orbit: &Orbit, frame: Frame, date: Epoch, new: Kind) -> Result<(), Error> {
        if let Recipe::Mean { given, .. } = &mut self.recipe { *given = new; }
        self.reset(orbit, frame, date)
    }

    /// The two-line elements for the values as they are now, if the builder is one for them.
    pub fn elements(&self) -> Option<Tle> { if let Start::Tle(f) = &self.start { Some(f.tle(&self.world.earth.utc)) } else { None } }

    /// The normalized values of the selected parameters.
    pub fn numbers(&self) -> Vec<f64> { self.parameters().filter(|d| d.selected).map(Driver::normalized).collect() }

    /// Gives the selected parameters other values.
    pub fn set_numbers(&mut self, numbers: &[f64]) -> Result<(), Error> {
        let names: Vec<_> = self.parameters().filter(|d| d.selected).map(|d| d.name.clone()).collect();
        if names.len() != numbers.len() { return Err(Error::new(Hipparchus::DimensionsMismatch, [numbers.len().into(), names.len().into()])); }
        names.iter().zip(numbers).try_for_each(|(name, &x)| self.set_normalized(name, x))
    }

    /// Makes a propagator for the values as they are now, or for these normalized values of the selected parameters, which the builder then keeps.
    ///
    /// It starts at the date of the orbit with the attitude that the law gives there. The first time, a parameter for the attraction of the centre as a force is added in numerical propagation and that of mean elements, with the attraction of the orbit.
    pub fn build(&mut self, numbers: Option<&[f64]>) -> Result<Box<dyn Propagator<'a> + 'a>, Error> {
        // what is stored needs no numbers, and Orekit does not look at them
        if let Recipe::Stored { table, law, .. } = &self.recipe { return Ok(Box::new(Analytical::stored(self.world, self.frame(), table.clone(), law.clone())?)); }
        // Orekit sets the values to what they are, too, which can change their last bits
        match numbers { Some(numbers) => self.set_numbers(numbers)?, None => self.set_numbers(&self.numbers())? }
        self.make(true)
    }

    /// The same for the values just as they are; also one whose first state is not a number, unless it has to be `sure`.
    pub(crate) fn make(&mut self, sure: bool) -> Result<Box<dyn Propagator<'a> + 'a>, Error> {
        fn checked<'a, F: Formula + Clone + 'a>(made: Analytical<'a, F>, sure: bool) -> Result<Analytical<'a, F>, Error> { if sure { made.sure() } else { Ok(made) } }
        let (world, frame, law, mass) = (self.world, self.frame(), self.law.clone(), self.mass);
        Ok(match (&self.start, &self.recipe) {
            (Start::Message(f, ..), _) => {
                let satellite = f.message().ok_or_else(no_builder)?;
                // Orekit first makes an orbit of the elements, which not all of them have
                Orbit::new(Variables::Keplerian(Anomaly::Mean), satellite.message.elements, satellite.mu)?;
                Box::new(checked(Analytical::navigation(world, frame, satellite, law, mass)?, sure)?)
            }
            (Start::Tle(f), _) => self.impelled(checked(Analytical::tle(world, frame, Sgp4::new(f.tle(&world.earth.utc)), law, mass)?, sure)?),
            (Start::Orbit(f), recipe) => {
                let theory = match recipe {
                    Recipe::EcksteinHechler(field) => Theory::EcksteinHechler(*field),
                    Recipe::BrouwerLyddane(field) => Theory::BrouwerLyddane(*field, self.parameter("M2").map_or(0.0, Driver::value)),
                    Recipe::Numerical { .. } | Recipe::Mean { .. } => return self.integrated(),
                    _ => Theory::Kepler(f.mu),
                };
                self.impelled(checked(Analytical::new(world, frame, theory, f.date, &f.orbit()?, law, mass)?, sure)?)
            }
        })
    }

    /// The angle among the numbers of the orbit.
    pub(crate) fn angle(&self) -> Anomaly { if let Start::Orbit(f) = &self.start { f.variables().angle().unwrap_or(Anomaly::Eccentric) } else { Anomaly::Mean } }

    /// A column of the matrices for each selected parameter of a propagator by formula; `None` if it cannot give one.
    pub(crate) fn columns(&self) -> Option<Vec<Column>> {
        self.others().filter(|d| d.selected).map(|d| {
            let k = match (&self.recipe, &self.start) {
                (Recipe::BrouwerLyddane(_), _) if d.name != *CENTRE => 0,
                (Recipe::Tle, _) => 0,
                // the propagator of a message does not hear in Orekit that one is selected (F302 in docs/UPSTREAM-FINDINGS.md)
                _ => return None,
            };
            Some(Column { name: d.name.to_string(), by: By::Model(k), first: None })
        }).collect()
    }

    /// Derivatives of position and velocity by the numbers of the orbit, if these are no elements of the orbit that the propagator follows (`getStateJacobianVsBuilderParameters`).
    pub(crate) fn by_numbers(&self) -> Result<Option<Matrix6>, Error> {
        Ok(match &self.start {
            Start::Orbit(_) => None,
            Start::Tle(f) => Some(f.tle(&self.world.earth.utc).by_elements(&self.world.earth.utc)?),
            Start::Message(f, ..) => Some(f.jacobians(self.world.earth).ok_or_else(|| Error::unchecked("the numbers of the message have no derivatives"))?.0),
        })
    }

    fn impelled(&self, flight: Analytical<'a, Flight>) -> Box<dyn Propagator<'a> + 'a> {
        if self.impulses.is_empty() { Box::new(flight) } else { Box::new(Impelled { flight, scene: self.scene, impulses: self.impulses.clone() }) }
    }

    fn integrated(&mut self) -> Result<Box<dyn Propagator<'a> + 'a>, Error> {
        let Start::Orbit(f) = &self.start else { return Err(no_builder()) };
        let (orbit, date) = (f.orbit()?, f.date);
        let (world, law) = (self.world, self.law.clone());
        let first = placed(&law, world, f.frame, date, &orbit, self.mass)?;
        let variables = if let Recipe::Mean { .. } = self.recipe { Variables::Equinoctial(Anomaly::Mean) } else { f.variables() };
        let (Recipe::Numerical { steps, .. } | Recipe::Mean { steps, .. }) = &self.recipe else { return Err(no_builder()) };
        let steps = steps.for_orbit(&orbit, variables)?;
        if self.newton.is_none() {
            let id = self.insert(central(orbit.mu))?;
            self.follow();
            self.newton = Some(id);
        }
        let mu = self.newton.map_or(orbit.mu, |id| self.all[id].value());
        let mut ids = self.own.iter();
        let mut ask = |now: Driver| ids.next().map_or(now.value(), |&id| self.all[id].value());
        Ok(match &self.recipe {
            Recipe::Mean { forces, given, wanted, .. } => {
                let (forces, bodies) = averaged(forces, &mut ask);
                let mut p = Integrated::mean(world, Averaging::new(forces, steps, *given, *wanted).attracted(mu, bodies), law);
                p.reset(&first)?;
                Box::new(p)
            }
            Recipe::Numerical { forces, names, .. } => {
                let mut settled = Settled::new(forces);
                settled.settle(names, &mut ask)?;
                let mut p = Integrated::of(world, Tree::GCRF, Own { forces: settled.attracted(mu), variables, steps }, law);
                p.reset(&first)?;
                Box::new(p)
            }
            _ => return Err(no_builder()),
        })
    }

    /// What `clone` gives in Orekit, while Rust's `Clone` keeps all as it is. The numbers of the orbit are the references then, all of them are selected, and so are parameters of forces that were; there are no impulses but
    /// those of forces. The attraction of the centre begins as that of the orbit now, and again as that of the last force. Only the drag of a theory or of two-line elements keeps whether it was selected, and so does the attraction then.
    pub fn renewed(&self) -> Result<Self, Error> {
        if let Start::Message(..) = self.start { return Ok(self.clone()); }
        let mut start = self.start.clone();
        match &mut start {
            // a table begins with its first state again
            Start::Orbit(f) => if !matches!(self.recipe, Recipe::Stored { .. }) { f.drivers = renewed(&f.drivers)?; }
            // its scale and its limits may have changed
            Start::Tle(f) => { if let Some(drag) = self.parameter(&f.drag.name) { f.drag = drag.clone(); } *f = f.renewed()?; }
            Start::Message(..) => {}
        }
        let (world, law) = (self.world, self.law.clone());
        let mut new = match (start, &self.recipe) {
            (Start::Orbit(f), Recipe::Kepler) => Self::kepler(world, f)?,
            (Start::Orbit(f), Recipe::EcksteinHechler(field)) => Self::eckstein_hechler(world, f, *field)?,
            (Start::Orbit(f), Recipe::BrouwerLyddane(field)) => Self::brouwer_lyddane(world, f, *field, self.parameter("M2").map_or(0.0, Driver::value))?,
            (Start::Tle(f), _) => Self::tle(world, f)?,
            (_, Recipe::Stored { table, law: given, first }) => {
                // from the first state again
                let mut new = Self::of(world, Start::Orbit((**first).clone()), Recipe::Stored { table: table.clone(), law: given.as_ref().map(|_| law.clone()), first: first.clone() }, false)?;
                new.deselect();
                new
            }
            (start, recipe) => {
                // the parameters of the forces stay together with all that they were joined with, so that the common one of the attraction takes over only the selection
                let mut new = Self::of(world, start, recipe.clone(), false)?;
                new.all = self.all.clone();
                new.centre = Some(new.insert(central(new.mu()))?);
                (new.own, new.newton, new.dated) = (self.own.clone(), self.newton, self.dated.clone());
                for &id in self.own.iter().chain(&self.newton) { new.all.add(&mut new.list, id)?; }
                new.all.sort(&mut new.list);
                new
            }
        };
        if let Recipe::BrouwerLyddane(_) | Recipe::Tle = self.recipe {
            for d in self.others() { new.select(&d.name, d.selected)?; }
        }
        (new.law, new.mass, new.scene) = (law, self.mass, self.scene);
        Ok(new)
    }
}
