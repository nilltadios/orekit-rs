//! Semi-analytical propagation as by Orekit's `DSSTPropagator`: mean equinoctial elements change slowly, so their rates, averaged over an
//! orbit, can be integrated in steps of many hours. They are given in GCRF or another inertial frame of a tree.
mod coefficients;
mod course;
pub(crate) mod field;
mod follow;
mod hansen;
mod named;
mod observed;
pub(crate) mod osculating;
mod push;
mod quadrature;
mod roots;
pub(crate) mod surface;
pub(crate) mod term;
pub(crate) mod tesseral;
pub(crate) mod third_body;
pub(crate) mod zonal;
pub use field::Harmonics;
pub use named::{Central, Named};
pub use osculating::{mean_elements, osculating_elements, short_period_coefficients, ShortPeriods};
pub(crate) use push::position_velocity;
pub(crate) use follow::{times, Passing};
pub(crate) use observed::{averaged, made, travel, Way};
pub(crate) use osculating::{high_enough, mean_orbit, RADIUS, ChangingTerms, Orbit, Slots};
use tesseral::Tesseral;
use third_body::ThirdBody;
use zonal::Zonal;

use crate::atmosphere::Drag;
use crate::bodies::{Body, Ephemeris, Moment};
use crate::errors::{Error, Hipparchus};
use crate::frames::{Earth, Spin, StaticTransform};
use crate::math::fast::normalize_angle;
use crate::math::gradient::{Gradient, Triple};
use crate::math::matrix::{dot, multiply, Matrix6};
use crate::math::{Rotation, Vector3};
use crate::orbits::argument;
use crate::orbits::smooth::{no_argument, Origin};
use crate::propagation::{self, integrate, Failure, Parameter, Problem, Step, Steps, Sunlight};
use crate::time::Epoch;
use std::cell::RefCell;
use std::collections::VecDeque;
use std::rc::Rc;
use std::f64::consts::PI;
use field::Field;
use course::Course;
pub use course::{Equations, Watched};
use osculating::Terms;
use push::{parameter, Pushed};
use surface::{Place, Surface};
pub(crate) use term::Term;

/// Mean equinoctial elements: semi-major axis (m), eccentricity vector (k along ex, h along ey), inclination vector (q along hx, p along
/// hy) and mean longitude argument (rad), in this order.
pub type Elements = [f64; 6];

/// Forces on a satellite, in GCRF unless `seen` says something else. Of the Earth's gravity, besides the attraction of its centre, those parts that a field is given for.
#[derive(Clone, Copy)]
pub struct Forces<'a> {
    pub mu: f64,
    pub zonal: Option<&'a Harmonics>,
    /// With the turning rate of the Earth (rad/s), which decides what is in resonance.
    pub tesseral: Option<(&'a Harmonics, f64)>,
    /// Effect of the square of J2 of this field.
    pub j2_squared: Option<&'a Harmonics>,
    /// Without it, the axis of the gravity field is that of the orbit's frame.
    pub earth: Option<&'a Earth>,
    /// Attraction of other bodies, with the gravitational coefficient of each.
    pub bodies: Option<(&'a Ephemeris, &'a [(Body, f64)])>,
    /// Pressure of sunlight, with an ephemeris that has the Sun.
    pub sunlight: Option<(Sunlight, &'a Ephemeris)>,
    pub drag: Option<Drag<'a>>,
    /// See [`Named`] for all parameters.
    pub central: Central<'a>,
    /// The inertial frame of a tree in which the orbit is given, and the one that is fixed to its central body. Derivatives are known in GCRF only.
    pub seen: Option<propagation::Seen<'a>>,
    pub grid: Grid,
}

/// At how many dates of each step, at equal distances and at least two, the short-period terms are computed. Between these they come from the three nearest.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Grid {
    /// So many (`setInterpolationGridToFixedNumberOfPoints`). Usual are 3.
    Points(usize),
    /// As many as there are such spans (s) in the step (`setInterpolationGridToMaxTimeGap`). As in Orekit the dates are farther from each other than that, because they include both ends.
    Gap(f64),
}

impl Default for Grid { fn default() -> Self { Self::Points(3) } }

impl Grid {
    pub(crate) fn points(self, start: f64, end: f64) -> usize { match self { Self::Points(n) => n, Self::Gap(gap) => (((end - start).abs() / gap).ceil() as usize).max(2) } }
}

/// How the axes that are fixed to the central body turn. Without `earth` they are those of the orbit.
#[derive(Clone, Copy)]
pub(super) struct Turning<'a> { earth: Option<&'a Earth>, seen: Option<propagation::Seen<'a>> }

impl Turning<'_> {
    /// The axes in the frame of the orbit.
    pub(super) fn axes<T: Term>(self, date: Epoch) -> [Triple<T>; 3] {
        let to_inertial = self.to_inertial(date);
        [Vector3::PLUS_I, Vector3::PLUS_J, Vector3::PLUS_K].map(|v| to_inertial.apply(v).into())
    }

    /// To the frame of the orbit.
    fn to_inertial(self, date: Epoch) -> Rotation {
        let (Some(earth), Some(seen)) = (self.earth, self.seen) else { return self.earth.map_or(Rotation::IDENTITY, |e| e.gcrf_to_itrf(date, None).rotation.revert()) };
        let spin = if seen.needs_earth() { earth.gcrf_to_itrf(date, None) } else { Spin::IDENTITY };
        seen.from_ground::<StaticTransform>(date, spin).rotation
    }
}

/// The averaged equations for orbits near one of them, which decides how many terms count.
pub struct Averaged<'a> { forces: Forces<'a>, zonal: Option<Zonal<'a>>, tesseral: Option<Tesseral<'a>>, j2_squared: Option<Field<'a>>,
    /// The attraction of each body and that of the Earth with it.
    bodies: Vec<(Body, [f64; 2], ThirdBody)>, surface: Vec<Surface<'a>>,
    /// Attraction of the Earth in the zonal and in the tesseral terms.
    central: [f64; 2] }

impl<'a> Forces<'a> {
    /// The central attraction of each force, with that of the gravity fields.
    fn given(&self) -> Central<'a> { Central { zonal: self.central.zonal.or(self.zonal.map(|f| f.mu)), tesseral: self.central.tesseral.or(self.tesseral.map(|f| f.0.mu)), ..self.central } }

    /// All with the same central attraction, that of the Newtonian attraction, as Orekit does when it is asked for matrices.
    fn joined(self) -> Self {
        let mu = self.central.newtonian.unwrap_or(self.mu);
        Self { mu, central: Central { zonal: Some(mu), tesseral: Some(mu), ..Default::default() }, ..self }
    }

    /// The central attraction that counts for the effect of another body.
    fn by_body(&self, i: usize) -> f64 { self.central.bodies.map_or(self.mu, |all| all[i]) }

    pub(super) fn turning(&self) -> Turning<'a> { Turning { earth: self.earth, seen: self.seen } }

    /// Position of a body in the frame of the orbit.
    pub(super) fn position(&self, ephemeris: &Ephemeris, body: Body, moment: Moment, date: Epoch) -> Vector3 { self.seen.map_or_else(|| ephemeris.position(body, moment), |seen| seen.body(body, date)) }

    /// Whether rates have derivatives with respect to these parameters.
    pub fn have_derivatives(&self, parameters: &[Parameter]) -> bool {
        self.seen.is_none() && parameters.len() <= MOST_PARAMETERS && parameters.iter().all(|&p| self.value(p).is_some())
    }

    /// The value of a parameter, if a force depends on it.
    pub fn value(&self, parameter: Parameter) -> Option<f64> {
        match parameter {
            Parameter::CentralAttraction => Some(self.mu),
            Parameter::DragCoefficient => self.drag.map(|d| d.coefficient),
            Parameter::DragFactor => self.drag.map(|d| d.factor),
            Parameter::ReflectionCoefficient => self.sunlight.map(|s| s.0.reflection),
            Parameter::LightFactor => self.sunlight.map(|s| s.0.factor),
            Parameter::Attraction(body) => self.bodies?.1.iter().find(|b| b.0 == body).map(|b| b.1),
            _ => None,
        }
    }
}

impl<'a> Averaged<'a> {
    /// `short` if osculating elements are wanted too. An error if the orbit is not an ellipse.
    pub fn new(forces: Forces<'a>, date: Epoch, first: &State, short: bool) -> Result<Self, Error> { Self::with(forces, date, first).again(date, first, short) }

    /// Without the gravity fields, for which [`Self::again`] is needed.
    pub(crate) fn with(forces: Forces<'a>, date: Epoch, first: &State) -> Self {
        let x = Auxiliary::of(first);
        let (own, mu) = (forces.given(), forces.central.newtonian.unwrap_or(forces.mu));
        Self { forces: Forces { mu, ..forces }, zonal: None, tesseral: None, j2_squared: forces.j2_squared.map(Field::new),
            central: [own.zonal, own.tesseral].map(|gm| gm.unwrap_or(mu)),
            bodies: forces.bodies.map_or(Vec::new(), |(e, bodies)| bodies.iter().enumerate().map(|(i, &(b, gm))| (b, [gm, forces.by_body(i)], ThirdBody::new(gm, &x, forces.position(e, b, Moment::new(date), date)))).collect()),
            surface: [forces.sunlight.zip(forces.earth).map(|((light, e), earth)| propagation::Forces { mu: own.sunlight.unwrap_or(forces.mu), sunlight: Some((light, e, earth)), seen: forces.seen, ..Default::default() }),
                forces.drag.map(|drag| propagation::Forces { mu: own.drag.unwrap_or(forces.mu), drag: Some(drag), seen: forces.seen, ..Default::default() })].into_iter().flatten().map(Surface::new).collect() }
    }

    /// Gives the bodies other attractions, in their order, which then also decide how many terms count.
    pub(crate) fn attracted(mut self, attractions: &[f64], date: Epoch, first: &State) -> Self {
        let (x, forces) = (Auxiliary::of(first), self.forces);
        let Some((e, _)) = forces.bodies else { return self };
        for ((body, [gm, _], terms), &new) in self.bodies.iter_mut().zip(attractions) { (*gm, *terms) = (new, ThirdBody::new(new, &x, forces.position(e, *body, Moment::new(date), date))); }
        self
    }

    /// The same for another orbit. As in Orekit, what was decided about other bodies stays.
    fn again(mut self, date: Epoch, first: &State, short: bool) -> Result<Self, Error> { self.restart(date, first, short).map(|()| self) }

    pub(crate) fn restart(&mut self, date: Epoch, first: &State, short: bool) -> Result<(), Error> { self.restart_from(date, Auxiliary::of(first), short) }

    fn restart_from(&mut self, date: Epoch, x: Auxiliary, short: bool) -> Result<(), Error> {
        let (Forces { zonal, tesseral, .. }, central) = (self.forces, self.central);
        x.closed()?;
        if self.forces.seen.is_some_and(|seen| !seen.has_orbits()) { return Err(Error::refused("an orbit needs an inertial frame")); }
        // there is no direction to the Sun around itself, where Orekit throws
        if self.forces.sunlight.is_some() && self.forces.seen.is_some_and(|seen| seen.body(Body::Sun, date) == Vector3::ZERO) { return Err(Hipparchus::CannotNormalizeAZeroNormVector.into()); }
        self.zonal = zonal.map(|f| Zonal::new(f, date, &x, central[0], self.forces.turning().axes(date)[2], short));
        self.tesseral = tesseral.map(|(f, rate)| Tesseral::new(f, rate, &x, central[1], short));
        Ok(())
    }

    /// What the gravity fields have for derivatives.
    fn reach(&self) -> (Option<usize>, Option<i32>) { (self.zonal.as_ref().map(|z| z.reach), self.tesseral.as_ref().map(Tesseral::squares)) }

    /// Keeps that for another orbit after an event: Orekit makes only what the elements need anew, and fails where derivatives then need more.
    fn keep_reach(&mut self, (zonal, tesseral): (Option<usize>, Option<i32>)) {
        if let (Some(z), Some(reach)) = (&mut self.zonal, zonal) { z.reach = reach; }
        if let (Some(t), Some(most)) = (&mut self.tesseral, tesseral) { t.keep_squares(most); }
    }

    /// Changes the value of a parameter for all forces.
    pub(crate) fn set(&mut self, parameter: Parameter, value: f64) {
        let central = parameter == Parameter::CentralAttraction;
        if central { (self.forces.mu, self.central) = (value, [value; 2]); }
        for (body, [gm, mu], _) in &mut self.bodies { if central { *mu = value; } else if parameter == Parameter::Attraction(*body) { *gm = value; } }
        for s in &mut self.surface { s.set(parameter, value); }
    }

    /// Whether there is any force besides the central attraction.
    fn has_terms(&self) -> bool { self.forces.zonal.is_some() || self.forces.tesseral.is_some() || self.j2_squared.is_some() || !self.bodies.is_empty() || !self.surface.is_empty() }

    /// Why there are no rates at a state, for the first force that has none; `None` if it is not known.
    #[cold]
    fn fault(&mut self, date: Epoch, state: &State) -> Option<Error> { self.faults(&[(date, *state)], None, false) }

    /// The same for several states, for the rates or the short-period terms. Orekit asks one force after the other, each of them for all states.
    /// The search for mean elements has the true longitude argument, and does not solve Kepler's equation for it.
    #[cold]
    fn faults(&mut self, states: &[(Epoch, State)], known: Option<f64>, short: bool) -> Option<Error> {
        let (ephemeris, mut first) = (self.forces.bodies.map(|b| b.0), true);
        let mut each = |own: &mut dyn FnMut(&Place<f64>) -> Option<Error>| states.iter().find_map(|(date, state)| {
            let x = Auxiliary::of(state);
            // later forces have the same states
            if first {
                if let Err(why) = x.closed() { return Some(why); }
                if known.is_none() && !argument::solvable(state[1], state[2], state[5]) { return Some(no_argument(Origin::Longitude)); }
            }
            own(&Place { x: &x, longitude: state[5], date: *date, mass: state[6], parameters: &[] })
        }).or_else(|| { first = false; None });
        for field in [self.zonal.as_mut().map(|z| &mut z.field), self.tesseral.as_mut().map(|t| &mut t.field), self.j2_squared.as_mut()].into_iter().flatten() {
            if let Some(why) = each(&mut |at| field.fault(at.date)) { return Some(why); }
        }
        for (body, ..) in &self.bodies { if let Some(why) = each(&mut |at| ephemeris?.fault(*body, Moment::new(at.date))) { return Some(why); } }
        for s in &mut self.surface { if let Some(why) = each(&mut |at| s.fault(at, known, short)) { return Some(why); } }
        // without any force the orbit alone may be the reason
        each(&mut |_| None)
    }

    /// Whether a gravity field had no coefficients for the latest date.
    fn outside(&self) -> bool { [self.zonal.as_ref().map(|z| &z.field), self.tesseral.as_ref().map(|t| &t.field), self.j2_squared.as_ref()].into_iter().flatten().any(|f| f.outside) }

    /// How the mean elements change in a second. Not numbers if the orbit is not an ellipse, or if the longitude is so large that Orekit cannot solve Kepler's equation, though nothing here needs that.
    pub fn rates(&mut self, date: Epoch, state: &State) -> Elements {
        let mut rates = self.perturbations(date, state);
        for (r, n) in rates.iter_mut().zip(newtonian(&Auxiliary::of(state), self.forces.mu)) { *r += n; }
        rates
    }

    /// The same by all but the central attraction.
    pub fn perturbations(&mut self, date: Epoch, state: &State) -> Elements {
        let x = Auxiliary::of(state);
        if !x.is_elliptic() || !argument::solvable(state[1], state[2], state[5]) { return [f64::NAN; 6]; }
        let mut sum = [0.0; 6];
        let mut add = |_: Source, rates: Elements| for (s, r) in sum.iter_mut().zip(rates) { *s += r; };
        self.all(&Place { x: &x, longitude: state[5], date, mass: state[6], parameters: &[] }, &mut add);
        if self.outside() { [f64::NAN; 6] } else { sum }
    }

    /// Derivatives of the rates by all forces.
    pub fn partials(&mut self, date: Epoch, state: &State, parameters: &[Parameter]) -> Partials {
        // each group finds the quadratures as they were
        let rules: Vec<_> = self.surface.iter().map(|s| s.rule).collect();
        in_groups(parameters, |some| {
            for (s, &rule) in self.surface.iter_mut().zip(&rules) { s.rule = rule; }
            match some.len() {
                0 => self.partials_of::<6>(date, state, some),
                1..=3 => self.partials_of::<9>(date, state, some),
                _ => self.partials_of::<14>(date, state, some),
            }
        })
    }

    fn partials_of<const N: usize>(&mut self, date: Epoch, state: &State, parameters: &[Parameter]) -> Partials {
        if !Auxiliary::of(state).is_elliptic() || self.zonal.as_ref().is_some_and(|z| z.powers > z.reach) { return Partials::nothing(parameters.len(), f64::NAN); }
        let v = variables::<N>(state);
        let x = Auxiliary::new(v);
        let mut sum = Partials::nothing(parameters.len(), 0.0);
        let mut add = |of: Source, rates: [Gradient<N>; 6]| sum.add(&rates, of, parameters);
        self.all(&Place { x: &x, longitude: v[5], date, mass: state[6], parameters }, &mut add);
        if self.outside() { return Partials::nothing(parameters.len(), f64::NAN); }
        add(Source::Earth, newtonian(&x, parameter(Parameter::CentralAttraction, self.forces.mu, parameters)));
        sum
    }

    /// Rates by one force after the other, without the central attraction.
    fn all<T: Pushed>(&mut self, at: &Place<T>, add: &mut impl FnMut(Source, [T; 6])) {
        let (mu, &Place { x, date, parameters, .. }) = (self.forces.mu, at);
        let central = |own| parameter(Parameter::CentralAttraction, own, parameters);
        let [by_zonal, by_tesseral] = self.central;
        if self.zonal.is_some() || self.tesseral.is_some() {
            let axes = self.forces.turning().axes(date);
            if let Some(z) = &mut self.zonal { add(Source::Earth, z.rates(date, x, central(by_zonal), axes[2])); }
            if let Some(t) = &mut self.tesseral { add(Source::Earth, t.rates(date, x, central(by_tesseral), axes)); }
        }
        if let Some(f) = &mut self.j2_squared { add(Source::Square, j2_squared(x, mu, f.at(date, |m| m == 0))); }
        if let Some((e, _)) = self.forces.bodies {
            let moment = Moment::new(date);
            for (b, [gm, mu], t) in &self.bodies { add(Source::Body(*b), t.rates(x, parameter(Parameter::Attraction(*b), *gm, parameters), central(*mu), self.forces.position(e, *b, moment, date).into())); }
        }
        for s in &mut self.surface { add(s.source(), s.rates(at)); }
    }
}

/// Which force something comes from.
#[derive(Clone, Copy)]
enum Source { Earth, Body(Body), Light, Air,
    /// The square of the oblateness, whose attraction is no parameter.
    Square }

impl Source {
    fn has(self, p: Parameter) -> bool {
        match (self, p) {
            (Self::Square, _) => false,
            (_, Parameter::CentralAttraction) => true,
            (Self::Body(b), Parameter::Attraction(of)) => b == of,
            (Self::Light, Parameter::ReflectionCoefficient | Parameter::LightFactor) | (Self::Air, Parameter::DragCoefficient | Parameter::DragFactor) => true,
            _ => false,
        }
    }
}

/// Derivatives of six numbers, one for each element, with respect to the mean elements (row i belongs to number i) and to parameters of the forces.
#[derive(Clone, Debug)]
pub struct Partials { pub elements: Matrix6, pub parameters: Vec<Elements> }

impl Partials {
    pub(crate) fn nothing(parameters: usize, x: f64) -> Self { Self { elements: [[x; 6]; 6], parameters: vec![[x; 6]; parameters] } }

    /// Adds what one force does. As in Orekit it changes only the columns of its own parameters, since derivatives that are no numbers would show in the others.
    fn add<const N: usize>(&mut self, numbers: &[Gradient<N>; 6], of: Source, parameters: &[Parameter]) {
        // where a force has no value, Orekit gives up
        if numbers.iter().any(|x| x.v.is_nan()) { *self = Self::nothing(parameters.len(), f64::NAN); }
        for (i, x) in numbers.iter().enumerate() {
            for (s, d) in self.elements[i].iter_mut().zip(x.d) { *s += d; }
            for ((s, d), &p) in self.parameters.iter_mut().zip(&x.d[6..]).zip(parameters) { if of.has(p) { s[i] += d; } }
        }
    }
}

/// For at most eight parameters at a time.
fn in_groups(parameters: &[Parameter], mut of: impl FnMut(&[Parameter]) -> Partials) -> Partials {
    let mut groups = parameters.chunks(8);
    let mut all = of(groups.next().unwrap_or(&[]));
    for some in groups { all.parameters.extend(of(some).parameters); }
    all
}

/// The elements as variables.
fn variables<const N: usize>(state: &State) -> [Gradient<N>; 6] { std::array::from_fn(|i| Gradient::variable(i, state[i])) }

/// Mean elements and mass after propagation.
pub type State = [f64; 7];

/// Whether elements are averaged.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Kind { Mean, Osculating }

struct Motion<'a, 's> {
    averaged: Averaged<'a>, start: Epoch, short: Option<Rc<RefCell<Terms<'a>>>>, parameters: &'s [Parameter],
    /// What the points of a step had in common.
    seen: Points,
    /// Why it cannot go on, for the first of such reasons.
    why: Option<Error>,
}

/// The least and the greatest time at points of a step, and rate of both components of the eccentricity there.
struct Points([[f64; 2]; 3]);

impl Points {
    const NONE: Self = Self([[f64::INFINITY, f64::NEG_INFINITY]; 3]);
    fn add(&mut self, now: [f64; 3]) { for ([low, high], x) in self.0.iter_mut().zip(now) { (*low, *high) = (low.min(x), high.max(x)); } }
    /// How far the eccentricity can get at the other points from where it is at the start: the weights of the slopes add up to less than 1, but without their signs to 29.4 for the last point.
    fn reach(&self) -> f64 {
        let [time, x, y] = self.0;
        let far = |[low, high]: [f64; 2]| low.abs().max(high.abs()) + 30.0 * (high - low);
        1.1 * (time[1] - time[0]) * far(x).hypot(far(y))
    }
}

/// The elements and the mass, and then perhaps by rows how the elements change with those at the start, and by columns how they change with the parameters.
impl<const N: usize> Problem<N> for Motion<'_, '_> {
    const CONTROLLED: usize = 7;
    fn slope(&mut self, t: f64, y: &[f64; N]) -> [f64; N] {
        let (date, state) = (self.start.shifted(t), first(y));
        let mut slope = [0.0; N];
        let rates = self.averaged.rates(date, &state);
        self.look(date, &state, &rates);
        slope[..6].copy_from_slice(&rates);
        self.seen.add([t, slope[1], slope[2]]);
        if let Some(change) = matrix(y) {
            let partials = self.averaged.partials(date, &state, self.parameters);
            slope[7..FIXED].copy_from_slice(multiply(&partials.elements, &change).as_flattened());
            for ((slope, y), own) in slope[FIXED..].chunks_exact_mut(6).zip(y[FIXED..].chunks_exact(6)).zip(&partials.parameters) {
                for i in 0..6 { slope[i] = dot(&partials.elements[i], y) + own[i]; }
            }
        }
        slope
    }
    /// The quadrature depends on where a force acts for the first time.
    fn every_point(&self) -> bool { self.averaged.surface.iter().any(Surface::undecided) }
    /// Close to a parabola, or where the step is much too long, some point of it may not be on an ellipse.
    fn doubts(&mut self, y: &[f64; N]) -> bool {
        let (e2, reach) = (y[1] * y[1] + y[2] * y[2], std::mem::replace(&mut self.seen, Points::NONE).reach());
        e2 >= 0.9 || e2.sqrt() + reach >= 1.0
    }
    fn stepped(&mut self, step: &mut Step<N>) {
        if self.short.is_none() { return; }
        let points = points_of(step, self.averaged.forces.grid, self);
        // without them the next slope is no number either
        if let Err(why) = self.renew(&points) { self.why.get_or_insert(why); }
    }
}

/// Times and states at the start, in between and at the end of a step.
fn points_of<const N: usize>(step: &mut Step<N>, grid: Grid, problem: &mut impl Problem<N>) -> Vec<(f64, State)> {
    let count = grid.points(step.t0, step.t1);
    let part = (step.t1 - step.t0) / (count as f64 - 1.0);
    (0..count).map(|i| {
        let t = part * i as f64 + step.t0;
        (t, first(&step.at(t, problem).1))
    }).collect()
}

impl Motion<'_, '_> {
    /// What the integrator says, unless something is known to be the reason.
    fn reason(&mut self, said: Failure) -> Failure { self.why.take().map_or(said, Failure::Because) }

    /// Looks for the reason of rates that are no numbers.
    fn look(&mut self, date: Epoch, state: &State, rates: &Elements) {
        if self.why.is_none() && rates.iter().any(|r| r.is_nan()) {
            let unsolved = || (!argument::solvable(state[1], state[2], state[5])).then(|| no_argument(Origin::Longitude));
            self.why = self.averaged.fault(date, state).or_else(unsolved);
        }
    }

    /// Makes the short-period terms of a step from its [`points_of`]. An error if Orekit finds none, since there is no ellipse somewhere or Kepler's equation has no solution there (see [`Averaged::rates`]).
    fn renew(&mut self, points: &[(f64, State)]) -> Result<(), Error> {
        let Some(short) = &self.short else { return Ok(()) };
        let Averaged { zonal, tesseral, bodies, surface, .. } = &self.averaged;
        let any = zonal.is_some() || tesseral.is_some() || !bodies.is_empty() || !surface.is_empty();
        for (_, y) in points { if y[1] * y[1] + y[2] * y[2] >= 1.0 { return Err(crate::orbits::not_closed("EquinoctialOrbit")); } }
        let states = |start: Epoch| points.iter().map(|(t, y)| (start.shifted(*t), *y)).collect::<Vec<_>>();
        if any && points.iter().any(|(_, y)| !argument::solvable(y[1], y[2], y[5])) {
            return Err(self.averaged.faults(&states(self.start), None, true).unwrap_or_else(|| no_argument(Origin::Longitude)));
        }
        let given: Vec<_> = points.iter().map(|(t, y)| (self.start.shifted(*t), Orbit::mean(y), y[6])).collect();
        let terms = self.averaged.short_periods(&given);
        let lost = terms.is_lost();
        short.borrow_mut().put([given[0].0, given[given.len() - 1].0], terms);
        if lost && let Some(why) = self.averaged.faults(&states(self.start), None, true) { return Err(why); }
        Ok(())
    }
}

/// Where the columns start.
pub(crate) const FIXED: usize = 7 + 36;

fn first<const N: usize>(y: &[f64; N]) -> State { std::array::from_fn(|i| y[i]) }

/// How the elements change with those at the start, if a state of this length has that.
fn matrix<const N: usize>(y: &[f64; N]) -> Option<Matrix6> { (N > 7).then(|| std::array::from_fn(|i| std::array::from_fn(|j| y[7 + 6 * i + j]))) }

/// How the elements change with parameter `k`.
fn column<const N: usize>(y: &[f64; N], k: usize) -> Elements { std::array::from_fn(|i| y[FIXED + 6 * k + i]) }

/// All of these for `count` parameters.
pub(crate) fn changes<const N: usize>(y: &[f64; N], count: usize) -> Partials { Partials { elements: matrix(y).expect("has derivatives"), parameters: (0..count).map(|k| column(y, k)).collect() } }

/// A mean orbit that can be followed step by step, with 43 numbers also its change with the elements at the start, and with 6 more for each parameter that with the parameters.
pub(crate) struct Mean<'a, const N: usize> { motion: Motion<'a, 'a>, state: [f64; N] }

struct Walk<'a, F> { motion: Motion<'a, 'a>, see: F, begun: bool, stopped: bool }

/// A step on the way.
pub(crate) struct Seen<'s, 'a, const N: usize> {
    /// When it ends.
    pub end: Epoch,
    motion: &'s mut Motion<'a, 'a>, step: &'s mut Step<N> }

impl<'a, const N: usize> Seen<'_, 'a, N> {
    /// The short-period terms at the end.
    pub fn terms(&mut self) -> ShortPeriods<'a> {
        let state = first(&self.step.y1);
        self.motion.averaged.short_periods(&[(self.end, Orbit::mean(&state), state[6])])
    }

    /// Those with derivatives at the end.
    pub fn last_changing_terms(&mut self) -> ChangingTerms<'a> { self.motion.averaged.changing_terms(self.end, &first(&self.step.y1), self.motion.parameters) }

    /// Those at the beginning, from where Orekit takes them for all dates but the end (F219 in docs/UPSTREAM-FINDINGS.md), when the parameters had other values than now.
    pub fn changing_terms(&mut self, [then, now]: [&[f64]; 2]) -> ChangingTerms<'a> {
        self.set(then);
        let terms = self.motion.averaged.changing_terms(self.motion.start.shifted(self.step.t0), &first(&self.step.y0), self.motion.parameters);
        self.set(now);
        terms
    }

    /// Gives the parameters other values, for the steps to come.
    pub fn set(&mut self, values: &[f64]) { for (&p, &v) in self.motion.parameters.iter().zip(values) { self.motion.averaged.set(p, v); } }

    /// That date after rounding, and the state then with its slope.
    pub fn at(&mut self, date: Epoch) -> (Epoch, [f64; N], [f64; N]) {
        let start = self.motion.start;
        // a step that is too short to interpolate is all at its end
        let (t, y) = self.step.at(date.since(start), self.motion);
        (start.shifted(t), y, self.step.rates(t))
    }
}

impl<'a, const N: usize, F: FnMut(&mut Seen<'_, 'a, N>) -> bool> Problem<N> for Walk<'a, F> {
    const CONTROLLED: usize = 7;
    fn slope(&mut self, t: f64, y: &[f64; N]) -> [f64; N] {
        if self.stopped { return [f64::NAN; N]; }
        let slope = self.motion.slope(t, y);
        // Orekit's filters ask for the short-period terms only after the first slope, which changes the Hansen coefficients
        if !self.begun { (self.begun, self.stopped) = (true, self.motion.averaged.restart(self.motion.start, &first(y), true).is_err()); }
        slope
    }
    fn every_point(&self) -> bool { Problem::<N>::every_point(&self.motion) }
    fn doubts(&mut self, y: &[f64; N]) -> bool { self.motion.doubts(y) }
    fn accepted(&mut self, step: &mut Step<N>) {
        let Self { motion, see, stopped, .. } = self;
        if !*stopped { *stopped = !see(&mut Seen { end: motion.start.shifted(step.t1), motion, step }); }
    }
}

impl<'a, const N: usize> Mean<'a, N> {
    pub fn new(forces: Forces<'a>, parameters: &'a [Parameter], given: Kind, date: Epoch, state: &State) -> Result<Self, Failure> {
        Self::starting(Averaged::with(forces.joined(), date, state), parameters, [given, Kind::Mean], date, Orbit::mean(state), state[6])
    }

    fn starting(averaged: Averaged<'a>, parameters: &'a [Parameter], [given, kind]: [Kind; 2], date: Epoch, orbit: Orbit, mass: f64) -> Result<Self, Failure> {
        let (first, averaged) = begin(averaged, given, date, orbit, mass, kind == Kind::Osculating)?;
        // changes start from none
        let mut all = std::array::from_fn(|i| if (7..FIXED).contains(&i) && (i - 7) % 7 == 0 { 1.0 } else { 0.0 });
        all[..7].copy_from_slice(&first.state(mass));
        Ok(Self { motion: Motion { averaged, start: date, short: None, parameters, seen: Points::NONE, why: None }, state: all })
    }

    pub fn state(&self) -> &[f64; N] { &self.state }

    /// Goes to the end, or to where an event stops it; its state is of the given kind and comes with the mean one, as do those that `output` gets.
    #[expect(clippy::too_many_arguments)]
    fn follow(&mut self, kind: Kind, end: Epoch, steps: &Steps<7>, wanted: &[Epoch], watched: Option<Watched<'_, 'a>>, equations: Option<&mut Equations<N>>,
        mut output: impl FnMut(usize, &State, &[f64; N])) -> Result<(Epoch, State, [f64; N]), Failure> {
        if watched.is_some() && self.motion.averaged.forces.seen.is_some() { return Err(Error::refused("detectors watch mean elements in GCRF only").into()); }
        let (start, duration) = (self.motion.start, end.since(self.motion.start));
        let here = [(start, Orbit::mean(&first(&self.state)), self.state[6])];
        let near = (kind == Kind::Osculating).then(|| Rc::new(RefCell::new(Terms::new(self.motion.averaged.short_periods(&here), start, duration >= 0.0))));
        self.motion.short = near.clone();
        let to_kind = |date, y: &[f64; N]| near.as_ref().map_or(first(y), |n| n.borrow().add_to(date, &first(y)));
        let times: Vec<f64> = wanted.iter().map(|d| d.since(start)).collect();
        let shown = RefCell::new(VecDeque::new());
        let mut course = Course::new(&mut self.motion, watched, equations, duration).showing(wanted, &shown);
        let done = integrate(&mut course, &self.state, duration, &wide(steps), &times, |i, y, _| { let state = shown.borrow_mut().pop_front(); output(i, &state.unwrap_or_else(|| to_kind(wanted[i], y)), y) });
        let done = course.finish(done)?;
        let date = if done.t == duration { end } else { start.shifted(done.t) };
        Ok((date, to_kind(date, &done.y), done.y))
    }

    /// How the elements change, given what was integrated. The terms are those that Orekit makes for the state itself.
    fn derivatives(&mut self, kind: Kind, date: Epoch, y: &[f64; N]) -> Derivatives {
        let Motion { averaged, parameters, .. } = &mut self.motion;
        let (state, count) = (first(y), parameters.len());
        let terms = (kind == Kind::Osculating).then(|| if averaged.restart(date, &state, true).is_ok() { averaged.changing_terms(date, &state, parameters).partials(date, &state) } else { Partials::nothing(count, f64::NAN) });
        Derivatives { mean: changes(y, count), terms }
    }

    /// Goes to another date.
    pub fn advance(&mut self, date: Epoch, steps: &Steps<7>) -> Result<(), Failure> {
        let duration = date.since(self.motion.start);
        let done = integrate(&mut self.motion, &self.state, duration, &wide(steps), &[], |_, _, _| ());
        self.state = done.map_err(|e| self.motion.reason(e))?.y;
        self.motion.start = date;
        Ok(())
    }

    /// Shows each step up to `end`. Stops when `see` returns false.
    pub fn walk(self, end: Epoch, steps: &Steps<7>, see: impl FnMut(&mut Seen<'_, 'a, N>) -> bool) -> Result<(), Failure> {
        let Motion { averaged, start, parameters, .. } = self.motion;
        let averaged = averaged.again(start, &first(&self.state), false)?;
        let mut walk = Walk { motion: Motion { averaged, start, short: None, parameters, seen: Points::NONE, why: None }, see, begun: false, stopped: false };
        match integrate(&mut walk, &self.state, end.since(start), &wide(steps), &[], |_, _, _| ()) { Err(e) if !walk.stopped => Err(walk.motion.reason(e)), _ => Ok(()) }
    }
}

/// For elements that are not those of an ellipse. Orekit makes an orbit of those that are not numbers, but finds no angle then.
#[cold]
fn not_closed(e2: f64, class: &str) -> Error { if e2.is_nan() { no_argument(Origin::Longitude) } else { crate::orbits::not_closed(class) } }

/// Only the elements and the mass decide about the steps.
fn wide<const N: usize>(steps: &Steps<7>) -> Steps<N> {
    let [absolute, relative] = [steps.absolute, steps.relative].map(|t| std::array::from_fn(|i| t.get(i).copied().unwrap_or(f64::INFINITY)));
    Steps { min: steps.min, max: steps.max, absolute, relative }
}

/// The mean orbit at the start and the averaged equations for it, with short-period terms if they are wanted.
fn begin<'a>(averaged: Averaged<'a>, given: Kind, start: Epoch, orbit: Orbit, mass: f64, short: bool) -> Result<(Orbit, Averaged<'a>), Failure> {
    let (first, averaged) = if given == Kind::Osculating {
        let mut averaged = averaged;
        let orbit = osculating::converted(&mut averaged, start, orbit, mass, osculating::SEARCH)?;
        let averaged = averaged.again(start, &orbit.state(mass), short);
        (orbit, averaged)
    } else { (orbit, averaged.again(start, &orbit.state(mass), short)) };
    Ok((first, averaged?))
}

/// Integrates mean elements (Dormand-Prince 8(5,3)). The state holds elements of the first kind; the result, and those `output` gets at the dates `wanted`, which go from the
/// start towards the end, are of the second.
#[allow(clippy::too_many_arguments)]
pub fn propagate(forces: Forces, kinds: [Kind; 2], start: Epoch, state: &State, end: Epoch, steps: &Steps<7>, wanted: &[Epoch], mut output: impl FnMut(usize, &State)) -> Result<State, Failure> {
    let mut mean = Mean::<7>::starting(Averaged::with(forces, start, state), &[], kinds, start, Orbit::mean(state), state[6])?;
    mean.follow(kinds[1], end, steps, wanted, None, None, |i, y, _| output(i, y)).map(|(_, state, _)| state)
}

/// The same from elements with any longitude and with equations that are kept for the next propagation: what they have decided about bodies, sunlight and drag stays, as in Orekit.
pub(crate) fn propagate_again<'a>(averaged: Averaged<'a>, kinds: [Kind; 2], start: Epoch, orbit: Orbit, mass: f64, end: Epoch, steps: &Steps<7>) -> Result<(State, Averaged<'a>), Failure> {
    let mut mean = Mean::<7>::starting(averaged, &[], kinds, start, orbit, mass)?;
    let (_, state, _) = mean.follow(kinds[1], end, steps, &[], None, None, |_, _, _| ())?;
    Ok((state, mean.motion.averaged))
}

/// The same while detectors look for events, which may change the state on the way or stop the propagation: what they find is left in `watched`. Gives the date of the end too.
#[allow(clippy::too_many_arguments)]
pub fn propagate_watching<'a>(forces: Forces<'a>, kinds: [Kind; 2], start: Epoch, state: &State, end: Epoch, steps: &Steps<7>, wanted: &[Epoch], mut output: impl FnMut(usize, &State), watched: Watched<'_, 'a>) -> Result<(Epoch, State), Failure> {
    let mut mean = Mean::<7>::starting(Averaged::with(forces, start, state), &[], kinds, start, Orbit::mean(state), state[6])?;
    mean.follow(kinds[1], end, steps, wanted, Some(watched), None, |i, y, _| output(i, y)).map(|(date, state, _)| (date, state))
}

/// The same with other equations beside the mean elements, as Orekit's `AdditionalDerivativesProvider`: `N` is 7 and one more for each number that they integrate, whose values at
/// the start follow the elements and the mass in `state`. The numbers have no part in the size of the steps, and stay as they are where an event changes the state.
#[allow(clippy::too_many_arguments)]
pub fn propagate_with_equations<'a, const N: usize>(forces: Forces<'a>, equations: &mut Equations<N>, kinds: [Kind; 2], start: Epoch, state: &[f64; N], end: Epoch, steps: &Steps<7>, wanted: &[Epoch],
    mut output: impl FnMut(usize, &[f64; N]), watched: Option<Watched<'_, 'a>>) -> Result<(Epoch, [f64; N]), Failure> {
    let given = first(state);
    let mut mean = Mean::<N>::starting(Averaged::with(forces, start, &given), &[], kinds, start, Orbit::mean(&given), given[6])?;
    mean.state[7..].copy_from_slice(&state[7..]);
    let with = |state: &State, y: &[f64; N]| std::array::from_fn(|i| if i < 7 { state[i] } else { y[i] });
    mean.follow(kinds[1], end, steps, wanted, watched, Some(equations), |i, state, y| output(i, &with(state, y))).map(|(date, state, y)| (date, with(&state, &y)))
}

/// The most parameters that a propagation takes.
pub const MOST_PARAMETERS: usize = 16;

/// How elements after a propagation change with the mean elements at its start and with parameters of the forces.
#[derive(Clone, Debug)]
pub struct Derivatives {
    /// Of the mean elements.
    pub mean: Partials,
    /// Of the short-period terms with respect to the mean elements at the same date and to the parameters, if osculating elements are wanted.
    pub terms: Option<Partials>,
}

impl Derivatives {
    /// As `DSSTHarvester` gives those of osculating elements: it adds both matrices and the columns of both, though the terms change with the mean
    /// elements at their date and not with those at the start.
    pub fn added(&self) -> Partials {
        let mut sum = self.mean.clone();
        let Some(terms) = &self.terms else { return sum };
        for (s, t) in sum.elements.iter_mut().chain(&mut sum.parameters).zip(terms.elements.iter().chain(&terms.parameters)) { for (s, t) in s.iter_mut().zip(t) { *s += t; } }
        sum
    }

    /// Those of the elements that were wanted, by the chain rule.
    pub fn whole(&self) -> Partials {
        let Partials { elements, parameters } = &self.mean;
        let Some(terms) = &self.terms else { return self.mean.clone() };
        let change = multiply(&terms.elements, elements);
        Partials {
            elements: std::array::from_fn(|i| std::array::from_fn(|j| elements[i][j] + change[i][j])),
            parameters: parameters.iter().zip(&terms.parameters).map(|(p, own)| std::array::from_fn(|i| p[i] + dot(&terms.elements[i], p) + own[i])).collect(),
        }
    }
}

/// Integrates mean elements that start from those of an orbit of the first kind, together with their derivatives with respect to the mean elements at the start and to some
/// parameters of the forces. Gives elements of the second kind. `output` gets them as in [`propagate`], but only at the end. Fails if the forces do not depend on one of the parameters.
#[allow(clippy::too_many_arguments)]
pub fn propagate_with_partials(forces: Forces, kinds: [Kind; 2], start: Epoch, state: &State, end: Epoch, steps: &Steps<7>, wanted: &[Epoch], parameters: &[Parameter],
    mut output: impl FnMut(usize, &State, &Derivatives)) -> Result<(State, Derivatives), Failure> {
    if !forces.have_derivatives(parameters) { return Err(Failure::NoDerivatives); }
    fn run<const N: usize>(mut mean: Mean<N>, kind: Kind, end: Epoch, steps: &Steps<7>, wanted: &[Epoch], output: &mut dyn FnMut(usize, &State, &Derivatives)) -> Result<(State, Derivatives), Failure> {
        let mut passed = Vec::with_capacity(wanted.len());
        let (_, last, y) = mean.follow(kind, end, steps, wanted, None, None, |i, state, y| passed.push((i, *state, *y)))?;
        for (i, state, y) in &passed { output(*i, state, &mean.derivatives(kind, wanted[*i], y)); }
        Ok((last, mean.derivatives(kind, end, &y)))
    }
    // Orekit gives parameters with the same name the same value
    let averaged = Averaged::with(forces.joined(), start, state);
    macro_rules! with { ($count:expr) => { run(Mean::<{ FIXED + 6 * $count }>::starting(averaged, parameters, kinds, start, Orbit::mean(state), state[6])?, kinds[1], end, steps, wanted, &mut output) } }
    match parameters.len() { 0 => with!(0), 1 => with!(1), 2 => with!(2), 3 => with!(3), 4 => with!(4), 5..=8 => with!(8), _ => with!(MOST_PARAMETERS) }
}

/// Numbers that depend on the elements only.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Auxiliary<T = f64> {
    pub a: T, pub k: T, pub h: T, pub q: T, pub p: T, pub longitude: T,
    pub e: T,
    /// sqrt(1 - e^2) and 1 + p^2 + q^2.
    pub b: T, pub c: T,
    /// Equinoctial frame.
    pub f: Triple<T>, pub g: Triple<T>, pub w: Triple<T>,
}

impl<T: Term> Auxiliary<T> {
    pub(crate) fn new([a, k, h, q, p, longitude]: [T; 6]) -> Self {
        let (k2, h2, q2, p2) = (k * k, h * h, q * q, p * p);
        let one = T::ONE;
        let c = T::either(|| one + q2 + p2, || q2 + p2 + one);
        let (px2, qx2) = (p * 2.0, q * 2.0);
        let pq2 = px2 * q;
        let axis = |x, y, z| Triple([x, y, z]).scale(c.inverse());
        Self { a, k, h, q, p, longitude: longitude.moved_to(normalize_angle(longitude.value(), PI)), e: (k2 + h2).sqrt(), b: T::either(|| one - k2 - h2, || -(k2 + h2) + one).sqrt(), c,
            f: axis(one - p2 + q2, pq2, -px2), g: axis(pq2, one + p2 - q2, qx2), w: axis(px2, -qx2, T::either(|| one - p2 - q2, || -(p2 + q2) + one)) }
    }

    /// sqrt(mu / a^3)
    fn mean_motion(&self, mu: T) -> T {
        let a = self.a.abs();
        (mu / a).sqrt() / a
    }
}

impl<T: Term> Auxiliary<T> {
    /// The same without derivatives.
    pub(crate) fn values(&self) -> Auxiliary {
        let triple = |t: Triple<T>| Triple(t.0.map(T::value));
        Auxiliary { a: self.a.value(), k: self.k.value(), h: self.h.value(), q: self.q.value(), p: self.p.value(), longitude: self.longitude.value(), e: self.e.value(), b: self.b.value(), c: self.c.value(),
            f: triple(self.f), g: triple(self.g), w: triple(self.w) }
    }
}

impl Auxiliary {
    fn of(state: &State) -> Self { Self::new(std::array::from_fn(|i| state[i])) }

    /// The same, but with the eccentricity and the mean longitude as an orbit in other variables gives them, which are rounded in another way.
    fn seen_in(orbit: &crate::orbits::Orbit, state: &State) -> Result<Self, Error> {
        Ok(Self { e: orbit.shape()?[1], longitude: normalize_angle(orbit.mean_longitude()?, PI), ..Self::of(state) })
    }

    /// Orekit lets a be negative, as it may become for a while in the search for mean elements.
    fn is_elliptic(&self) -> bool { self.k * self.k + self.h * self.h < 1.0 }
    fn closed(&self) -> Result<(), Error> { if self.is_elliptic() { Ok(()) } else { Err(not_closed(self.k * self.k + self.h * self.h, "EquinoctialOrbit")) } }
}

/// What the models of the Earth's gravity need besides.
#[derive(Clone, Copy, Debug)]
struct Context<T> {
    chi: T, chi2: T,
    ax2_a: T, b_a: T, o_ab: T, c_2ab: T, b_ab1: T, mu_a: T, r_a: T,
    /// Direction of the Earth's axis in the equinoctial frame.
    alpha: T, beta: T, gamma: T,
}

impl<T: Term> Context<T> {
    fn new(x: &Auxiliary<T>, mu: T, radius: f64, pole: Triple<T>) -> Self {
        let (big_a, chi) = ((x.a.abs() * mu).sqrt(), x.b.inverse());
        let (b_a, o_ab) = (x.b / big_a, (big_a * x.b).inverse());
        Self { chi, chi2: chi * chi, ax2_a: x.a * 2.0 / big_a, b_a, o_ab, c_2ab: x.c * o_ab / 2.0,
            b_ab1: b_a / (x.b + T::ONE), mu_a: mu / x.a, r_a: T::either(|| T::constant(radius) / x.a, || (x.a / radius).inverse()),
            alpha: pole.dot(x.f), beta: pole.dot(x.g), gamma: pole.dot(x.w) }
    }
}

/// Rates by the central attraction alone.
pub(crate) fn newtonian<T: Term>(x: &Auxiliary<T>, mu: T) -> [T; 6] { [T::ZERO, T::ZERO, T::ZERO, T::ZERO, T::ZERO, x.mean_motion(mu)] }

/// Rates by the square of J2, by Zeis' model.
pub(crate) fn j2_squared<T: Term>(x: &Auxiliary<T>, mu: f64, field: &Harmonics) -> [T; 6] {
    let (s, c) = ((x.q.square() + x.p.square()).sqrt().atan() * 2.0).sin_cos();
    let (s2, a2, one) = (s * s, x.a * x.a, T::ONE);
    let r2 = field.radius * field.radius;
    let eta = T::either(|| one - x.e * x.e, || -(x.e * x.e) + one).sqrt();
    let size = T::either(|| x.mean_motion(T::constant(mu)) * (0.75 * (r2 * r2)), || (x.a.abs().inverse() * mu).sqrt() / x.a.abs() * (r2 * r2) * 0.75) / (a2.square() * eta);
    let (m, i) = (s2 * 19.0 - T::constant(15.0), s2 + c - one);
    let last = T::either(|| s2 * 19.0 * s2, || s2 * s2 * 19.0) - s2 * 30.0 + T::constant(12.0);
    let j2 = -field.c[2][0];
    let half = 0.5 * j2 * j2;
    [T::ZERO, -(size * x.h * m * i) * half, size * x.k * m * i * half, -(size * c * x.p * m) * half, size * c * x.q * m * half,
        size * 0.5 * (m * i * 2.0 + T::either(|| last * 5.0 * eta, || last * eta * 5.0)) * half]
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::frames::{Conventions, Eop};
    use crate::time::Utc;

    #[test]
    fn j2_turns_the_node_and_the_perigee_as_textbooks_say() {
        let (mu, radius, j2) = (3.986e14, 6378e3, 1.0826e-3);
        let mut c = vec![vec![0.0; 3]; 3];
        c[2][0] = -j2;
        let field = Harmonics { mu, radius, degree: 2, order: 0, s: vec![vec![0.0; 3]; 3], c, varying: None };
        let (a, e, i, perigee, node): (f64, f64, f64, f64, f64) = (7.8e6, 0.1, 1.1, 0.7, 2.0);
        let t = (i / 2.0).tan();
        let x = Auxiliary::new([a, e * (perigee + node).cos(), e * (perigee + node).sin(), t * node.cos(), t * node.sin(), 0.3]);
        let [da, dk, dh, dq, dp, _] = Zonal::new(&field, Epoch::J2000, &x, mu, Vector3::PLUS_K.into(), false).rates(Epoch::J2000, &x, mu, Vector3::PLUS_K.into());
        let size = 1.5 * (mu / a).sqrt() / a * j2 * (radius / (a * (1.0 - e * e))).powi(2);
        let (node_rate, perigee_rate) = ((x.q * dp - x.p * dq) / (t * t), (x.k * dh - x.h * dk) / (e * e));
        assert_eq!(da, 0.0);
        assert!((node_rate / (-size * i.cos()) - 1.0).abs() < 1e-12);
        assert!((perigee_rate / (size * (2.0 - 2.5 * i.sin().powi(2)) - size * i.cos()) - 1.0).abs() < 1e-12);
    }

    #[test]
    fn an_event_changes_the_orbit_and_another_one_stops_it() {
        use crate::events::{Detector, Effect, Fleet, Interval, Measure, Response, Scene, Watching};
        let utc = Utc::parse_tai_utc_dat(" 2017 JAN  1 =JD 2457754.5  TAI-UTC=  37.0       S + (MJD - 41317.) X 0.0      S").unwrap();
        let earth = Earth { utc, eop: Eop::uncorrected(Conventions::Iers2010) };
        let scene = Scene { earth: &earth, grids: None, ellipsoid: crate::ellipsoid::Ellipsoid::WGS84, ephemeris: None, others: Fleet::NONE, attitude: crate::attitude::Attitude::Fixed(crate::math::Rotation::IDENTITY), magnetic: [None; 2] };
        let forces = Forces { mu: 3.986e14, zonal: None, tesseral: None, j2_squared: None, earth: None, bodies: None, sunlight: None, drag: None, central: Default::default(), seen: None, grid: Default::default() };
        let (start, state) = (Epoch::J2000, [7.8e6, 0.01, -0.02, 0.3, 0.4, 5.0, 500.0, 2.0]);
        let steps = Steps { min: 100.0, max: 100.0, absolute: [1.0; 7], relative: [0.0; 7] };
        let detectors = [3000.0, 5000.0].map(|t| Detector { measure: Measure::Date(start.shifted(t)), interval: Interval::Constant(1000.0), threshold: 1e-9, max_calls: 100, response: Response::Stop });
        let push = Vector3 { x: 10.0, y: -20.0, z: 5.0 };
        let effects = [Some(Effect::Add { position: Vector3::ZERO, velocity: push, mass: -5.0 }), None];
        let mut watching = Watching::new(&scene, None, &detectors).unwrap();
        let mut clock = |_: Epoch, _: &[f64; 8]| { let mut rates = [0.0; 8]; rates[7] = 1.0; rates };
        let (end, last) = propagate_with_equations(forces, &mut clock, [Kind::Osculating; 2], start, &state, start.shifted(9000.0), &steps, &[], |_, _| (), Some(Watched { watching: &mut watching, effects: &effects })).unwrap();
        assert!((end.since(start) - 5000.0).abs() < 1e-8 && (last[7] - 5002.0).abs() < 1e-7);
        assert_eq!(last[6], 495.0);
        let mut there = first(&state);
        there[5] += (3.986e14_f64 / 7.8e6_f64.powi(3)).sqrt() * 3000.0;
        let [x, y, z, vx, vy, vz, _] = crate::propagation::Variables::Equinoctial(crate::orbits::Anomaly::Mean).to_cartesian(&there, 3.986e14).unwrap();
        let (r, v) = (Vector3 { x, y, z }.norm(), Vector3 { x: vx + push.x, y: vy + push.y, z: vz + push.z }.norm());
        assert!((last[0] * (2.0 / r - v * v / 3.986e14) - 1.0).abs() < 1e-9);
    }

    /// A field with some harmonics.
    fn field() -> Harmonics {
        let mut c: Vec<Vec<f64>> = (0..5).map(|n| vec![0.0; n + 1]).collect();
        let mut s = c.clone();
        (c[2][0], c[2][2], s[3][1], c[4][0]) = (-1.08e-3, 1.6e-6, 2.7e-7, 1.6e-6);
        Harmonics { mu: 3.986e14, radius: 6378e3, degree: 4, order: 4, c, s, varying: None }
    }

    #[test]
    fn derivatives_are_those_of_finite_differences() {
        let utc = Utc::parse_tai_utc_dat(" 2017 JAN  1 =JD 2457754.5  TAI-UTC=  37.0       S + (MJD - 41317.) X 0.0      S").unwrap();
        let (earth, field) = (Earth { utc, eop: Eop::uncorrected(Conventions::Iers2010) }, field());
        let forces = Forces { mu: 3.986e14, zonal: Some(&field), tesseral: Some((&field, 7.292e-5)), j2_squared: Some(&field), earth: Some(&earth), bodies: None, sunlight: None, drag: None, central: Default::default(), seen: None, grid: Default::default() };
        // once a day around the Earth, in resonance
        let (date, state) = (Epoch::J2000, [4.2241e7, 0.01, -0.02, 0.3, 0.4, 5.0, 500.0]);
        let (mut mean, mut short) = (Averaged::new(forces, date, &state, false).unwrap(), Averaged::new(forces, date, &state, true).unwrap());
        let (rates, terms) = (mean.partials(date, &state, &[]).elements, short.changing_terms(date, &state, &[]).partials(date, &state).elements);
        for k in 0..6 {
            let step = if k == 0 { 100.0 } else { 1e-5 };
            let [before, after] = [-step, step].map(|d| {
                let mut y = state;
                y[k] += d;
                let orbit = Orbit::mean(&y);
                (mean.rates(date, &y), short.short_periods(&[(date, orbit, y[6])]).differences(date, &orbit))
            });
            for i in 0..6 {
                let near = |found: f64, [before, after]: [f64; 2], scale: f64| assert!((found - (after - before) / (2.0 * step)).abs() * step < 1e-6 * scale, "{i} {k}: {found}, {}", (after - before) / (2.0 * step));
                let size = if i == 0 { state[0] } else { 1.0 };
                near(rates[i][k], [before.0[i], after.0[i]], 1e-10 * size);
                near(terms[i][k], [before.1[i], after.1[i]], 1e-5 * size);
            }
        }
    }

    #[test]
    fn propagated_derivatives_are_those_of_finite_differences() {
        let field = field();
        let forces = Forces { mu: 3.986e14, zonal: Some(&field), tesseral: None, j2_squared: Some(&field), earth: None, bodies: None, sunlight: None, drag: None, central: Default::default(), seen: None, grid: Default::default() };
        let (start, state) = (Epoch::J2000, [7.8e6, 0.01, -0.02, 0.3, 0.4, 5.0, 500.0]);
        let (end, steps) = (start.shifted(1e5), Steps { min: 1e4, max: 1e4, absolute: [1.0; 7], relative: [0.0; 7] });
        let to_end = |forces, state: &State| propagate(forces, [Kind::Mean; 2], start, state, end, &steps, &[], |_, _| ()).unwrap();
        let (last, partials) = propagate_with_partials(forces, [Kind::Mean; 2], start, &state, end, &steps, &[], &[Parameter::CentralAttraction], |_, _, _| ()).unwrap();
        assert_eq!(last, to_end(forces, &state));
        let near = |found: f64, [before, after]: [State; 2], i: usize, step: f64| {
            let (wanted, size) = ((after[i] - before[i]) / (2.0 * step), if i == 0 { state[0] } else { 1.0 });
            assert!((found - wanted).abs() * step < 1e-7 * size, "{i}: {found}, {wanted}");
        };
        for k in 0..6 {
            let step = if k == 0 { 1.0 } else { 1e-6 };
            let moved = [-step, step].map(|d| { let mut y = state; y[k] += d; to_end(forces, &y) });
            for i in 0..6 { near(partials.mean.elements[i][k], moved, i, step); }
        }
        // the field and the square of J2 keep theirs
        let step = 1e8;
        let fields = [-step, step].map(|d| Harmonics { mu: field.mu + d, ..field.clone() });
        let changed = fields.each_ref().map(|f| propagate(Forces { mu: f.mu, zonal: Some(f), ..forces }, [Kind::Mean; 2], start, &state, end, &steps, &[], |_, _| ()).unwrap());
        for i in 0..6 { near(partials.mean.parameters[0][i], changed, i, step); }
        assert!(matches!(propagate_with_partials(forces, [Kind::Mean; 2], start, &state, end, &steps, &[], &[Parameter::DragCoefficient], |_, _, _| ()), Err(Failure::NoDerivatives)));
    }

    #[test]
    fn osculating_derivatives_are_those_of_finite_differences() {
        let field = field();
        let forces = Forces { mu: field.mu, zonal: Some(&field), tesseral: None, j2_squared: None, earth: None, bodies: None, sunlight: None, drag: None, central: Default::default(), seen: None, grid: Default::default() };
        let (start, state) = (Epoch::J2000, [7.8e6, 0.01, -0.02, 0.3, 0.4, 5.0, 500.0]);
        let (end, steps) = (start.shifted(1e5), Steps { min: 1e4, max: 1e4, absolute: [1.0; 7], relative: [0.0; 7] });
        let kinds = [Kind::Mean, Kind::Osculating];
        let to_end = |forces, state: &State| propagate(forces, kinds, start, state, end, &steps, &[], |_, _| ()).unwrap();
        let (last, partials) = propagate_with_partials(forces, kinds, start, &state, end, &steps, &[], &[Parameter::CentralAttraction], |_, _, _| ()).unwrap();
        assert_eq!(last, to_end(forces, &state));
        let (whole, added) = (partials.whole(), partials.added());
        // the terms are interpolated and made at the date itself, which differs a little
        let near = |found: f64, [before, after]: [State; 2], i: usize, step: f64| (found - (after[i] - before[i]) / (2.0 * step)).abs() * step / if i == 0 { state[0] } else { 1.0 };
        let mut worst = [0.0f64; 2];
        for k in 0..6 {
            let step = if k == 0 { 1.0 } else { 1e-6 };
            let moved = [-step, step].map(|d| { let mut y = state; y[k] += d; to_end(forces, &y) });
            for i in 0..6 { worst = [&whole, &added].iter().zip(worst).map(|(p, w)| w.max(near(p.elements[i][k], moved, i, step))).collect::<Vec<_>>().try_into().unwrap(); }
        }
        assert!(worst[0] < 1e-9 && worst[1] > 1e-8, "{worst:?}");
        let step = 1e8;
        let changed = [-step, step].map(|d| Harmonics { mu: field.mu + d, ..field.clone() });
        let changed = changed.each_ref().map(|f| propagate(Forces { mu: f.mu, zonal: Some(f), ..forces }, kinds, start, &state, end, &steps, &[], |_, _| ()).unwrap());
        for i in 0..6 { assert!(near(whole.parameters[0][i], changed, i, step) < 1e-8); }
    }

    #[test]
    fn osculating_elements_come_back_from_mean_ones() {
        let utc = Utc::parse_tai_utc_dat(" 2017 JAN  1 =JD 2457754.5  TAI-UTC=  37.0       S + (MJD - 41317.) X 0.0      S").unwrap();
        let earth = Earth { utc, eop: Eop::uncorrected(Conventions::Iers2010) };
        let field = field();
        let forces = Forces { mu: 3.986e14, zonal: Some(&field), tesseral: Some((&field, 7.292e-5)), j2_squared: None, earth: Some(&earth), bodies: None, sunlight: None, drag: None, central: Default::default(), seen: None, grid: Default::default() };
        let osculating = [7.8e6, 0.01, -0.02, 0.3, 0.4, 5.0, 500.0];
        let mean = mean_elements(forces, Epoch::J2000, &osculating).unwrap();
        assert!((1e3..2e4).contains(&(mean[0] - osculating[0]).abs()));
        let again = osculating_elements(forces, Epoch::J2000, &mean).unwrap();
        for (a, b) in again.iter().zip(osculating) { assert!((a - b).abs() < 1e-12 * b.abs().max(1.0)); }
    }

    #[test]
    fn unusable_orbits_give_no_numbers() {
        assert!(!Auxiliary::new([7e6, 0.8, 0.7, 0.0, 0.0, 0.0]).is_elliptic());
        assert!(coefficients::jacobi(200, 3, 4).is_none());
    }
}
