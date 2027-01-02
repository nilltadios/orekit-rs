//! Matrices with the mass, any derivatives at the start, dates of burns among the parameters, and more parameters than usual. They go
//! a way of their own, so that the usual matrices stay as fast as they are.
use super::super::maneuvers::{Burn, THRESHOLD};
use super::super::{integrate, Action, Event, Failure, Forces, Motion, Occurrence, Outcome, Problem, Source, State, Steps, Variables, Work};
use super::{add_jump, multiply, orbit, widened, Parameter, Partials, Snapshot, Tangent};
use crate::attitude::{facing, Attitude, Motion as Turning, State as Moving, Target};
use crate::events::Limit;
use crate::forces::{Engine, Force, Ground, Satellite};
use crate::frames::{Earth, Spin};
use crate::math::matrix::{least_squares, solve, Matrix6};
use crate::math::{Rotation, Vector3};
use crate::orbits::Orbit;
use crate::time::Epoch;
use std::array::from_fn;

/// What burns between two dates.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Burner {
    /// The burn with this number.
    Burn(usize),
    /// The less common force with this number, an engine that a detector for two dates starts and stops.
    Engine(usize),
}

/// Derivatives of a Cartesian state and perhaps of the mass at the start: a matrix by rows, and a column for each parameter.
pub struct Beginning { with_mass: bool, matrix: Vec<f64>, columns: Vec<f64>,
    /// Derivatives of the variables with respect to Cartesian coordinates.
    jacobian: Matrix6 }

impl Beginning {
    /// The same from the derivatives of the Cartesian state, with nothing for the parameters.
    pub(super) fn of_cartesian(jacobian: Matrix6, first: &Matrix6, count: usize) -> Self { Self { with_mass: false, matrix: first.as_flattened().to_vec(), columns: vec![0.0; 6 * count], jacobian } }

    /// For derivatives of the variables, given those of the variables with respect to Cartesian coordinates, as `setInitialStateTransitionMatrix` and `setInitialColumn`: a
    /// matrix by rows, with a row and a column for the mass if that is wanted, or else the identity; and a column for each of `count` parameters, or else zeros.
    /// `None` if the variables are singular there.
    pub fn new(jacobian: &Matrix6, with_mass: bool, matrix: Option<&[f64]>, count: usize, columns: Option<&[f64]>) -> Option<Self> {
        let d = 6 + with_mass as usize;
        let of_variables = || -> Vec<[f64; 7]> { (0..d).map(|j| from_fn(|i| if i < 6 && j < 6 { jacobian[i][j] } else if i == j { 1.0 } else { 0.0 })).collect() };
        let mut rows: Vec<Vec<f64>> = match matrix {
            Some(m) => m.chunks_exact(d).map(<[f64]>::to_vec).collect(),
            None => crate::math::matrix::identity(d),
        };
        if !solve(&mut of_variables().iter_mut().map(|c| &mut c[..d]).collect::<Vec<_>>(), &mut rows, f64::MIN_POSITIVE) { return None; }
        let mut found = vec![0.0; d * count];
        for (x, y) in found.chunks_exact_mut(d).zip(columns.into_iter().flat_map(|c| c.chunks_exact(d))) {
            if !least_squares(&mut of_variables().iter_mut().map(|c| &mut c[..d]).collect::<Vec<_>>(), &mut y.to_vec(), x, f64::MIN_POSITIVE) { return None; }
        }
        Some(Self { with_mass, matrix: rows.concat(), columns: found, jacobian: *jacobian })
    }
}

/// The start or the stop of an engine, on which derivatives depend (`TriggerDate`).
struct Edge { burner: Burner, starts: bool,
    /// Where the derivatives with respect to the flow of propellant are (`MassDepletionDelay`): only without the mass in the matrix, and if they are followed in this direction.
    lighter: Option<usize>,
    found: Option<Found> }

/// What a later start or stop does at its date: how the state at the start would have to change for the same effect, and how the flow changes.
/// The time counts from the start of a [`Leg`].
#[derive(Clone, Copy)]
struct Found { t: f64, date: Epoch, change: [f64; 7], flow: f64 }

impl Edge {
    /// Derivatives of the state at a time, for the matrix there. A stop later by less than the accuracy of a date is still to come for what Orekit shows on the way.
    /// With `before`, what happens exactly then is still to come too: Orekit shows a measurement at that date before it knows the change.
    fn at(&self, (t, date, before): (f64, Epoch, bool), forward: bool, d: usize, y: &[f64]) -> [f64; 7] {
        let Some(f) = self.found.filter(|f| if forward { f.t <= t && !(before && f.t == t) } else { date < f.date }) else { return [0.0; 7] };
        let mut effect = from_fn(|i| if i < d { (0..d).fold(0.0, |sum, j| sum + y[7 + d * i + j] * f.change[j]) } else { 0.0 });
        if let Some(from) = self.lighter { for i in 0..6 { effect[i] += y[from + i] * f.flow; } }
        effect
    }
}

/// Where the derivatives for a parameter come from.
#[derive(Clone, Copy)]
enum Column { Followed(usize), Edge(usize), Sum(usize, usize), HalfDifference(usize, usize) }

/// How the values that are integrated are arranged: the orbit, the matrix, the parameters that are followed, and what [`Edge::lighter`] needs.
struct Plan { d: usize, followed: Vec<Parameter>, edges: Vec<Edge>, columns: Vec<Column>, size: usize,
    /// See [`shown`](super::shown) and [`Problem::overdue`].
    shown: Vec<bool>, overdue: bool }

/// Whether not both the start or the stop of a burn and its middle or its duration are among some parameters.
pub(crate) fn consistent(burner: Burner, parameters: &[Parameter]) -> bool {
    let has = |timing| parameters.contains(&Parameter::Timing(burner, timing));
    !((has(Limit::Start) || has(Limit::Stop)) && (has(Limit::Median) || has(Limit::Duration)))
}

impl Plan {
    fn new(forces: &Forces, parameters: &[Parameter], with_mass: bool, forward: bool) -> Result<Self, Failure> {
        let d = 6 + with_mass as usize;
        let (mut followed, mut edges) = (Vec::new(), Vec::<Edge>::new());
        let mut edge = |burner, starts| edges.iter().position(|e| e.burner == burner && e.starts == starts).unwrap_or_else(|| {
            edges.push(Edge { burner, starts, lighter: None, found: None });
            edges.len() - 1
        });
        let mut columns = Vec::new();
        for &p in parameters {
            columns.push(if let Parameter::Timing(b, timing) = p {
                if b.dates(forces).is_none() { return Err(Failure::NoDerivatives); }
                if !consistent(b, parameters) { return Err(Failure::Inconsistent); }
                match timing {
                    Limit::Start => Column::Edge(edge(b, true)),
                    Limit::Stop => Column::Edge(edge(b, false)),
                    Limit::Median => Column::Sum(edge(b, true), edge(b, false)),
                    Limit::Duration => Column::HalfDifference(edge(b, true), edge(b, false)),
                }
            } else {
                followed.push(p);
                Column::Followed(followed.len() - 1)
            });
        }
        let mut size = 7 + d * d + d * followed.len();
        if !with_mass { for e in edges.iter_mut().filter(|e| e.starts == forward) { e.lighter = Some(size); size += 6; } }
        if with_mass { followed.push(Parameter::Mass); }
        Ok(Self { d, followed, edges, columns, size, shown: Vec::new(), overdue: false })
    }

    /// Where the parameters are that are followed.
    fn parts(&self) -> impl Iterator<Item = usize> + use<> {
        let (first, d) = (7 + self.d * self.d, self.d);
        (0..self.followed.len() - (d - 6)).map(move |k| first + d * k)
    }
}

struct Whole<'a, 'w, 'p, const P: usize> { motion: Motion<'a, 'w>, partials: Partials<'p, P>, d: usize, first: usize, last: usize, edges: Vec<Edge>,
    /// Whether what is wanted at the date of an event comes from before it, as for measurements in orbit determination.
    shown: Vec<bool>, overdue: bool }

impl<const N: usize, const P: usize> Problem<N> for Whole<'_, '_, '_, P> {
    const CONTROLLED: usize = 7;
    fn slope(&mut self, t: f64, y: &[f64; N]) -> [f64; N] {
        self.partials.reset();
        let motion = self.motion.slope_along(t, orbit(y), &mut self.partials);
        self.motion.left_range |= self.partials.inside;
        let mut slope = [0.0; N];
        slope[..7].copy_from_slice(&motion);
        let (d, factor) = (self.d, &self.partials.factor);
        if d == 6 { multiply::<6>(factor, &y[7..], &mut slope[7..]); } else { with_mass::<7>(factor, self.partials.last(), &y[7..], &mut slope[7..]); }
        for (k, from) in (self.first..self.last).step_by(d).enumerate() {
            let (c, slope, extra) = (&y[from..from + d], &mut slope[from..from + d], &self.partials.columns[k]);
            if d == 6 { multiply::<1>(factor, c, slope); } else {
                with_mass::<1>(factor, self.partials.last(), c, slope);
                slope[6] += self.partials.flow[k];
            }
            for i in 0..3 { slope[3 + i] += extra[i]; }
        }
        if self.edges.iter().any(|e| e.lighter.is_some()) { self.lighten(t, y, &mut slope); }
        slope
    }
    fn events(&self) -> Vec<Event> { self.motion.events() }
    fn switch(&mut self, event: usize, t: f64, y: &[f64; N]) -> f64 { self.motion.switch(event, t, orbit(y)) }
    fn max_check(&mut self, event: usize, t: f64, y: &[f64; N]) -> Option<f64> { self.motion.max_check(event, t, orbit(y)) }
    fn sign(&mut self, event: usize, t: f64, y: &[f64; N]) -> Option<f64> { self.motion.sign(event, t, orbit(y)) }
    fn exact(&mut self, event: usize, t: f64) -> Option<f64> { self.motion.exact(event, t) }
    fn respond(&mut self, event: &Occurrence, y: &[f64; N], action: Action) -> Action { self.motion.respond(event, orbit(y), action) }
    fn meets(&mut self, rates: impl FnOnce() -> [f64; N]) { if !self.edges.is_empty() || self.motion.has_watchers() { self.motion.slope = *orbit(&rates()); } }
    fn restart(&mut self, event: &Occurrence, y: &[f64; N]) -> (f64, [f64; N]) {
        let crossing = self.motion.crossed(event.event, event.t, orbit(y));
        let (mut t, state) = self.motion.restart(event, orbit(y));
        self.meet(event, y);
        let mut y = *y;
        y[..7].copy_from_slice(&state);
        if let Some(crossing) = crossing {
            let (date, jump) = self.motion.corrected(&crossing, t, &state);
            t = date;
            let (old, d) = (y, self.d);
            // Orekit leaves the derivatives by the flow of propellant as they were
            for (from, width) in std::iter::once((7, d)).chain((self.first..self.last).step_by(d).map(|c| (c, 1))) { add_jump(&jump, d - 3, &old[from..], width, &mut y[from..]); }
        }
        (t, y)
    }
    fn every_point(&self) -> bool { self.motion.every_point() }
    fn doubts(&mut self, y: &[f64; N]) -> bool { self.motion.doubts(orbit(y)) }
    fn may_refuse(&self) -> bool { self.motion.may_refuse() }
    fn shows_end(&self, wanted: usize) -> bool { self.shown.get(wanted) == Some(&true) }
    fn overdue(&self) -> bool { self.overdue }
}

impl<const P: usize> Whole<'_, '_, '_, P> {
    /// How the state changes with the flow of propellant of each engine since the start, as if nothing but the mass changed its acceleration.
    fn lighten(&mut self, t: f64, y: &[f64], slope: &mut [f64]) {
        let motion = &mut self.motion;
        let (forces, date) = (motion.forces, motion.start.shifted(t));
        let Ok(state) = motion.variables.to_cartesian(orbit(y), forces.mu) else { motion.left_range = true; return };
        let pushed = forces.pushed(date, &state, &mut motion.work);
        for e in &self.edges {
            let Some(from) = e.lighter else { continue };
            let a = pushed.into_iter().flatten().fold(e.burner.acceleration(forces, date, &state, &mut motion.work), |sum, a| sum + a);
            let ratio = -1.0 / state[6];
            for i in 0..3 { slope[from + i] = y[from + 3 + i]; }
            for (i, a) in [a.x, a.y, a.z].into_iter().enumerate() { slope[from + 3 + i] = ratio * a; }
        }
    }

    /// Finds what a change of the date of a start or stop does there.
    fn meet(&mut self, event: &Occurrence, y: &[f64]) {
        if self.edges.is_empty() { return; }
        let Err(number) = self.motion.watched(event.event) else { return };
        let burner = match self.motion.source(number) { Source::Burn(_, i) => Burner::Burn(i), Source::More(more, i, 0) if matches!(more.forces[i], Force::Engine(_)) => Burner::Engine(i), _ => return };
        let (d, forward) = (self.d, self.motion.forward);
        let date = self.motion.start.shifted(event.t);
        let Some(k) = self.edges.iter().position(|e| e.burner == burner && e.starts == event.increasing) else { return };
        let starts = self.edges[k].starts;
        let motion = &mut self.motion;
        let slope = motion.slope;
        let Some((a, flow)) = burner.nearby(motion.forces, motion.variables, date, orbit(y), &slope, starts, &mut motion.work) else { motion.left_range = true; return };
        let sign = if forward == starts { -1.0 } else { 1.0 };
        let flow = sign * flow;
        let mut effect = [0.0, 0.0, 0.0, sign * a.x, sign * a.y, sign * a.z, flow];
        let mut columns: Vec<[f64; 7]> = (0..d).map(|j| from_fn(|i| if i < d { y[7 + d * i + j] } else { 0.0 })).collect();
        let mut change = [0.0; 7];
        // a matrix that is almost singular ends the propagation in Orekit
        if !least_squares(&mut columns.iter_mut().map(|c| &mut c[..d]).collect::<Vec<_>>(), &mut effect[..d], &mut change[..d], 1.0e-10) { motion.left_range = true; return; }
        self.edges[k].found = Some(Found { t: event.t, date, change, flow });
    }
}

/// The same as [`multiply`] for derivatives with a row for the mass, which itself does not change with the state.
#[inline(always)]
fn with_mass<const W: usize>(factor: &[[f64; 6]; 3], by_mass: &[f64; 3], x: &[f64], out: &mut [f64]) {
    multiply::<W>(factor, x, out);
    let mass = &x[6 * W..7 * W];
    for (f, out) in by_mass.iter().zip(out[3 * W..6 * W].chunks_exact_mut(W)) { for (o, m) in out.iter_mut().zip(mass) { *o += f * m; } }
}

impl Burner {
    /// The dates that start and stop it, if Orekit has parameters for them.
    pub(crate) fn dates(self, forces: &Forces) -> Option<[Epoch; 2]> {
        match self {
            Self::Burn(i) => forces.maneuvers?.burns.get(i).map(Burn::dates),
            Self::Engine(i) => if let Force::Engine(e) = forces.more?.forces.get(i)? { e.dates() } else { None },
        }
    }

    /// Its thrust over the mass if it is on, for a Cartesian state whose attitude is found with its rate.
    fn acceleration(self, forces: &Forces, date: Epoch, y: &State, work: &mut Work) -> Vector3 {
        if !self.on(date, work) { return Vector3::ZERO; }
        let own = self.own(forces).map(|(law, earth)| forces.attitude(law, true, date, halves(y), earth, work));
        self.push(forces, date, y, own, work)
    }

    fn on(self, date: Epoch, work: &Work) -> bool {
        match self { Self::Burn(i) => work.firing[i].on(date), Self::Engine(i) => work.engines.get(i).and_then(Option::as_ref).is_some_and(|f| f.on(date)) }
    }

    /// The attitude of the satellite, if that is the one of the engine.
    fn own<'a>(self, forces: &'a Forces) -> Option<(&'a Attitude, &'a Earth)> {
        match self {
            Self::Burn(i) => forces.maneuvers.and_then(|m| Some((m.burns[i].attitude.as_ref().filter(|_| m.burns[i].own)?, m.earth))),
            Self::Engine(_) => self.engine(forces).filter(|e| e.attitude.is_none()).and(forces.more).map(|m| (&m.scene.attitude, m.scene.earth)),
        }
    }

    fn burn<'a>(self, forces: &'a Forces) -> Option<&'a Burn> { if let Self::Burn(i) = self { forces.maneuvers.map(|m| &m.burns[i]) } else { None } }
    fn engine<'a>(self, forces: &'a Forces) -> Option<&'a Engine> {
        let Self::Engine(i) = self else { return None };
        forces.more.and_then(|m| if let Force::Engine(e) = &m.forces[i] { Some(e) } else { None })
    }

    /// The same, given the attitude of the satellite if it is that of the engine.
    fn push(self, forces: &Forces, date: Epoch, y: &State, own: Option<Rotation>, work: &mut Work) -> Vector3 {
        let mut turned = |law: &Attitude, earth: &Earth| forces.attitude(law, false, date, halves(y), earth, work);
        if let Some((b, m)) = self.burn(forces).zip(forces.maneuvers) { return b.push(own.unwrap_or_else(|| b.attitude.as_ref().map_or(Rotation::IDENTITY, |law| turned(law, m.earth))), y[6]); }
        let Some((e, more)) = self.engine(forces).zip(forces.more) else { return Vector3::ZERO };
        let q = own.unwrap_or_else(|| e.attitude.as_ref().map_or(Rotation::IDENTITY, |law| turned(law, more.scene.earth)));
        e.acceleration(date, y[6], q)
    }

    /// Its acceleration right after a start or before a stop at `date`, and its flow of propellant (kg/s). Orekit moves on the orbit with its acceleration, the attitude with its rate, and the mass.
    #[allow(clippy::too_many_arguments)]
    fn nearby(self, forces: &Forces, variables: Variables, date: Epoch, y: &State, slope: &State, starts: bool, work: &mut Work) -> Option<(Vector3, f64)> {
        let threshold = self.engine(forces).map_or(THRESHOLD, Engine::accuracy);
        let dt = if starts { 2.0 } else { -2.0 } * threshold;
        let flow = match self.engine(forces) { Some(e) => e.flow(date), None => self.burn(forces)?.flow() };
        let [a, b, c, d, e, f, mass] = *y;
        let [da, db, dc, dd, de, df, lost] = *slope;
        let now = Orbit::with_rates(variables, [a, b, c, d, e, f], [da, db, dc, dd, de, df], forces.mu).ok()?;
        let then = now.shifted(dt).ok()?;
        let there = date.shifted(dt);
        if !self.on(there, work) { return Some((Vector3::ZERO, flow)); }
        let own = match self.own(forces) {
            None => None,
            Some((law, earth)) => Some(turning(forces, law, earth, date, Moving { position: now.position, velocity: now.velocity, acceleration: now.acceleration().ok()? }, work)?.shifted(dt).rotation),
        };
        // a law of the engine's own asks the orbit for its state once more
        let seen = if own.is_some() { then } else { then.shifted(0.0).ok()? };
        let (p, v) = (seen.position, seen.velocity);
        Some((self.push(forces, there, &[p.x, p.y, p.z, v.x, v.y, v.z, mass + dt * lost], own, work), flow))
    }
}

fn halves(y: &State) -> [Vector3; 2] { [Vector3::new(y[0], y[1], y[2]), Vector3::new(y[3], y[4], y[5])] }

/// The attitude of a satellite with its rate and acceleration.
fn turning(forces: &Forces, law: &Attitude, earth: &Earth, date: Epoch, s: Moving, work: &mut Work) -> Option<Turning> {
    Some(match law {
        Attitude::Fixed(q) => Turning::still(*q),
        Attitude::Local(axes, offset) => Turning::still(*offset).after(axes.motion(s.position, s.velocity, s.acceleration)),
        Attitude::Nadir(e) => {
            // Orekit takes the Earth from a date with derivatives for the point right below
            let spin = Spin { rotation: earth.turning_to_itrf(false, date).now(), ..forces.to_earth_fixed(earth, date, work) };
            facing(s, Target::Nadir(*e).state(s, spin).ok()?).ok()?
        }
        Attitude::Centre(e) => facing(s, Target::Centre(*e).state(s, forces.to_earth_fixed(earth, date, work)).ok()?).ok()?,
    })
}

impl Forces<'_> {
    /// What the air and the light do that Orekit counts when a burn makes a satellite lighter: the first force of each kind.
    fn pushed(&self, date: Epoch, y: &State, work: &mut Work) -> [Option<Vector3>; 2] {
        let [p, v] = halves(y);
        let first = |which: fn(&Force) -> bool| self.more.and_then(|m| m.forces.iter().position(which));
        let mut air = self.drag.as_ref().map(|d| {
            let ground = self.ground(d.earth, [true, false, true], date, work);
            super::forces::Along::drag(&mut (), d, &Satellite { date, p, v, mass: y[6], attitude: Rotation::IDENTITY, seen: self.seen.as_ref() }, &ground, &mut work.seasons)
        });
        let mut light = self.sunlight.as_ref().map(|(light, ephemeris, earth)| {
            let sun = ephemeris.position(crate::bodies::Body::Sun, crate::bodies::Moment::new(date));
            let q = self.to_earth_fixed(earth, date, work).rotation;
            light.acceleration(p, sun, &light.angles(q.apply(p), q.apply(sun)), y[6])
        });
        let mut other = |i: usize| self.more.map(|more| {
            let force = &more.forces[i];
            let attitude = if force.oriented() { self.attitude(&more.scene.attitude, true, date, [p, v], more.scene.earth, work) } else { Rotation::IDENTITY };
            let earth = more.scene.earth;
            let ground = if more.turns_with(force) { self.ground(earth, force.asks(), date, work) } else { Ground::plain(earth, Spin::IDENTITY) };
            force.acceleration(&Satellite { date, p, v, mass: y[6], attitude, seen: self.seen.as_ref() }, &ground, &mut work.seasons)
        });
        if air.is_none() { air = first(|f| matches!(f, Force::Air { .. })).and_then(&mut other); }
        if light.is_none() { light = first(|f| matches!(f, Force::Light(_) | Force::Solar(_))).and_then(&mut other); }
        [air, light]
    }
}

/// What was found on the way: times, values and their slopes.
struct Leg { t: f64, y: Vec<f64>, slope: Vec<f64>, calls: u32, events: Vec<Occurrence>, changes: Vec<(Occurrence, State)>, seen: Vec<(usize, Vec<f64>, Vec<f64>)> }

/// How many parameters can be followed, with the mass.
pub(super) const MOST: usize = 65;

impl Plan {
    /// The values to start with, zeros for the parameters without columns.
    fn begin(&self, state: &State, matrix: &[f64], columns: &[f64]) -> Vec<f64> {
        let mut y = vec![0.0; self.size];
        y[..7].copy_from_slice(state);
        y[7..7 + self.d * self.d].copy_from_slice(matrix);
        let parts: Vec<usize> = self.parts().collect();
        for (column, given) in self.columns.iter().zip(columns.chunks_exact(self.d)) { if let Column::Followed(k) = column { y[parts[*k]..][..self.d].copy_from_slice(given); } }
        y
    }

    /// Goes on for `span` seconds from `y`. The number of values is rounded up to one of a few sizes.
    fn travel(&mut self, motion: Motion, y: &[f64], span: f64, steps: &Steps<7>, wanted: &[f64]) -> Result<Leg, Failure> {
        match (self.followed.len(), self.size) {
            (..=16, ..=72) => self.travel_with::<72, 16>(motion, y, span, steps, wanted),
            (..=16, ..=140) => self.travel_with::<140, 16>(motion, y, span, steps, wanted),
            (..=16, ..=224) => self.travel_with::<224, 16>(motion, y, span, steps, wanted),
            (..=MOST, ..=512) => self.travel_with::<512, MOST>(motion, y, span, steps, wanted),
            _ => Err(Failure::TooManyParameters),
        }
    }

    fn travel_with<const N: usize, const P: usize>(&mut self, mut motion: Motion, y: &[f64], span: f64, steps: &Steps<7>, wanted: &[f64]) -> Result<Leg, Failure> {
        motion.begin(orbit(y));
        motion.work.turning = true;
        let mut start = [0.0; N];
        start[..self.size].copy_from_slice(y);
        let mut partials = Partials::<P>::new(&self.followed, false);
        partials.with_mass = self.d == 7;
        let first = 7 + self.d * self.d;
        let mut whole = Whole { motion, partials, d: self.d, first, last: first + self.d * self.parts().count(), edges: std::mem::take(&mut self.edges), shown: self.shown.clone(), overdue: self.overdue };
        let mut seen = Vec::new();
        let outcome = integrate(&mut whole, &start, span, &widened::<N>(steps), wanted, |i, y, slope| seen.push((i, y[..self.size].to_vec(), slope()[..self.size].to_vec())));
        self.edges = whole.edges;
        if let Some(failure) = whole.motion.failure(&outcome) { return Err(failure); }
        let Outcome { t, y, slope, calls, events, changes } = outcome?;
        let changes = changes.iter().map(|(e, y)| (*e, *orbit(y))).collect();
        Ok(Leg { t, y: y[..self.size].to_vec(), slope: slope[..self.size].to_vec(), calls, events, changes, seen })
    }

    /// Derivatives of the integrated coordinates by the parameter with number `k`, which must be a date or duration, for the values at a time.
    fn by_date(&self, column: Column, time: (f64, Epoch, bool), forward: bool, y: &[f64]) -> [f64; 7] {
        let at = |k: usize| self.edges[k].at(time, forward, self.d, y);
        match column {
            Column::Edge(k) => at(k),
            Column::Sum(a, b) => { let (a, b) = (at(a), at(b)); from_fn(|i| a[i] + b[i]) }
            Column::HalfDifference(a, b) => { let (a, b) = (at(a), at(b)); from_fn(|i| 0.5 * (b[i] - a[i])) }
            Column::Followed(_) => [0.0; 7],
        }
    }

    /// Derivatives of the variables, in the order of the parameters; `given` is there for the date of the start itself.
    fn derivatives(&self, variables: Variables, mu: f64, given: Option<&Beginning>, time: (f64, Epoch, bool), forward: bool, y: &[f64]) -> Option<Vec<f64>> {
        let d = self.d;
        let jacobian = match given { _ if variables == Variables::Cartesian => None, Some(first) => Some(first.jacobian), None => Some(variables.jacobian(orbit(y), mu).ok()?) };
        let whole: Vec<[f64; 7]> = (0..d).map(|i| from_fn(|k| match &jacobian { Some(j) if i < 6 && k < 6 => j[i][k], _ => (i == k) as u8 as f64 })).collect();
        let turned = |x: &[f64], width: usize, out: &mut Vec<f64>| for row in &whole { for c in 0..width { out.push((0..d).fold(0.0, |sum, k| sum + row[k] * x[k * width + c])); } };
        let mut out = Vec::with_capacity(d * d + d * self.columns.len());
        // Orekit multiplies the columns also for Cartesian coordinates, which makes 0 of -0
        if jacobian.is_some() { turned(&y[7..7 + d * d], d, &mut out); } else { out.extend_from_slice(&y[7..7 + d * d]); }
        let parts: Vec<usize> = self.parts().collect();
        for &column in &self.columns {
            match column {
                Column::Followed(k) => turned(&y[parts[k]..][..d], 1, &mut out),
                _ => turned(&self.by_date(column, time, forward, y)[..d], 1, &mut out),
            }
        }
        Some(out)
    }

    /// The first six rows of all derivatives as in [`Tangent`], and their rates. Orekit does not know those of the derivatives by dates.
    fn tangents(&self, time: (f64, Epoch, bool), forward: bool, y: &[f64], slope: &[f64]) -> [Vec<f64>; 2] {
        let d = self.d;
        let parts: Vec<usize> = self.parts().collect();
        [(y, true), (slope, false)].map(|(x, values)| {
            let mut out: Vec<f64> = (0..36).map(|i| x[7 + d * (i / 6) + i % 6]).collect();
            for &column in &self.columns {
                match column {
                    Column::Followed(k) => out.extend_from_slice(&x[parts[k]..][..6]),
                    _ if values => out.extend_from_slice(&self.by_date(column, time, forward, y)[..6]),
                    _ => out.extend([0.0; 6]),
                }
            }
            out
        })
    }
}

/// Whether the derivatives by the dates of burns are known in other frames than GCRF: not with sunlight, and not if the attitude of the satellite itself, with its rate, is that of the burn.
fn in_any_frame(forces: &Forces, parameters: &[Parameter]) -> bool {
    forces.sunlight.is_none() && parameters.iter().all(|p| if let Parameter::Timing(burner, _) = p { burner.own(forces).is_none() } else { true })
}

/// Follows an orbit through `ends` one after the other, as [`follow`](super::follow) and [`reach`](super::reach) do, with dates or durations of burns among the parameters. Orekit's estimators
/// ask for the derivatives with the mass. `output` gets the dates `wanted` on the way to the last end, or without any the last end itself.
#[allow(clippy::too_many_arguments)]
pub(super) fn follow(forces: &Forces, parameters: &[Parameter], start: Epoch, state: &State, ends: &[Epoch], steps: &Steps<7>, wanted: Option<&[Epoch]>,
    mut output: impl FnMut(usize, Epoch, Snapshot)) -> Result<(), Failure> {
    if !forces.differentiable() || forces.seen.is_some_and(|seen| seen.in_tree()) { return Err(Failure::NoDerivatives); }
    let matrix: Vec<f64> = (0..7).flat_map(|i| (0..7).map(move |j| if i == j { 1.0 } else { -0.0 })).collect();
    let burns = super::burns_alone(forces);
    let calm = Forces { maneuvers: burns.as_ref().or(forces.maneuvers), ..*forces };
    let (mut date, mut forward) = (start, true);
    let mut plan = Plan::new(forces, parameters, true, forward)?;
    let mut y = plan.begin(state, &matrix, &[]);
    let mut slope = vec![0.0; y.len()];
    let mut show = |plan: &Plan, i: usize, time: (f64, Epoch, bool), forward: bool, y: &[f64], slope: &[f64]| {
        let [tangent, tangent_slope] = plan.tangents(time, forward, y, slope);
        output(i, time.1, Snapshot { state: orbit(y), slope: orbit(slope), tangent: Tangent(&tangent), tangent_slope: Tangent(&tangent_slope) });
    };
    for (k, &end) in ends.iter().enumerate() {
        if end == date { continue; }
        // what was found counts until the direction changes
        if forward != (end >= date) { for e in &mut plan.edges { e.found = None; } }
        forward = end >= date;
        let wanted = wanted.filter(|_| k + 1 == ends.len()).unwrap_or(&[]);
        let times: Vec<f64> = wanted.iter().map(|d| d.since(date)).collect();
        plan.shown = super::shown(date, wanted, &times, forward);
        let span = end.since(date);
        let leg = plan.travel(Motion::new(if k + 1 < ends.len() { &calm } else { forces }, Variables::Cartesian, date, forward, None)?, &y, span, steps, &times)?;
        for (i, y, slope) in &leg.seen { show(&plan, *i, (times[*i], date.shifted(times[*i]), plan.shown[*i]), forward, y, slope); }
        date = if leg.t == span { end } else { date.shifted(leg.t) };
        (y, slope) = (leg.y, leg.slope);
        for f in plan.edges.iter_mut().filter_map(|e| e.found.as_mut()) { f.t -= leg.t; }
    }
    if wanted.is_none() { show(&plan, 0, (0.0, date, false), forward, &y, &slope); }
    Ok(())
}

/// Propagates like [`propagate_with_partials`](super::propagate_with_partials) from any derivatives at the start, and with those of the mass if they start with them. `output`
/// and `last` get the derivatives of the variables, with the mass as the last one: a matrix by rows, and then a column for each parameter. At most 64 parameters, and
/// not the date of the start.
#[allow(clippy::too_many_arguments)]
pub fn propagate_from_partials(forces: &Forces, variables: Variables, start: Epoch, state: &State, first: &Beginning, parameters: &[Parameter],
    end: Epoch, steps: &Steps<7>, wanted: &[Epoch], output: impl FnMut(usize, &State, &[f64]), last: impl FnOnce(&State, &[f64])) -> Result<Outcome<7>, Failure> {
    pass(false, forces, variables, start, state, first, parameters, end, steps, wanted, output, last)
}

/// The same, if `fits` with [`shown`](super::shown) and [`Problem::overdue`].
#[allow(clippy::too_many_arguments)]
pub(super) fn pass(fits: bool, forces: &Forces, variables: Variables, start: Epoch, state: &State, first: &Beginning, parameters: &[Parameter],
    end: Epoch, steps: &Steps<7>, wanted: &[Epoch], mut output: impl FnMut(usize, &State, &[f64]), last: impl FnOnce(&State, &[f64])) -> Result<Outcome<7>, Failure> {
    if !forces.differentiable() || forces.seen.is_some_and(|seen| seen.in_tree()) && !(fits && in_any_frame(forces, parameters)) { return Err(Failure::NoDerivatives); }
    // Orekit has these in another way, with equations of their own
    if parameters.contains(&Parameter::Epoch) { return Err(Failure::NoDerivatives); }
    let (forward, span) = (end >= start, end.since(start));
    let mut plan = Plan { overdue: fits, ..Plan::new(forces, parameters, first.with_mass, forward)? };
    let y = plan.begin(state, &first.matrix, &first.columns);
    let times: Vec<f64> = wanted.iter().map(|d| d.since(start)).collect();
    if fits { plan.shown = super::shown(start, wanted, &times, true); }
    let leg = plan.travel(Motion::new(forces, variables, start, forward, None)?, &y, span, steps, &times)?;
    let given = (start == end).then_some(first);
    let derivatives = |t: f64, before: bool, y: &[f64]| plan.derivatives(variables, forces.mu, given, (t, if t == span { end } else { start.shifted(t) }, before), forward, y).ok_or(Failure::Singular);
    for (i, y, _) in &leg.seen { output(*i, orbit(y), &derivatives(times[*i], plan.shown.get(*i) == Some(&true), y)?); }
    last(orbit(&leg.y), &derivatives(leg.t, false, &leg.y)?);
    Ok(Outcome { t: leg.t, y: *orbit(&leg.y), slope: *orbit(&leg.slope), calls: leg.calls, events: leg.events, changes: leg.changes })
}

#[cfg(test)]
mod tests {
    use super::super::super::{propagate, Cost, Maneuvers};
    use super::*;
    use crate::frames::Eop;
    use crate::time::Utc;

    const STATE: State = [7e6, 1e5, 2e5, 100.0, 5e3, 5.6e3, 1000.0];
    const STEPS: Steps<7> = Steps { min: 1e-3, max: 60.0, absolute: [1e-7; 7], relative: [1e-13; 7] };

    /// Where a satellite is after 6000 s that burns between these times, and what happens to `parameters`.
    fn fly(times: [f64; 2], parameters: &[Parameter]) -> Result<(State, Vec<f64>), Failure> {
        let utc = Utc::parse_tai_utc_dat(" 1972 JAN  1 =JD 2441317.5  TAI-UTC=  10.0       S + (MJD - 41317.) X 0.0      S").unwrap();
        let (earth, start) = (Earth { utc, eop: Eop::EMPTY }, Epoch::J2000);
        let burn = Burn::new(start.shifted(times[0]), times[1] - times[0], 400.0, 300.0, Vector3::new(0.0, 1.0, 0.0), Cost::Norm, Attitude::Fixed(Rotation::IDENTITY));
        let maneuvers = Maneuvers { burns: vec![burn], names: vec![], impulses: vec![], earth: &earth };
        let forces = Forces { mu: 3.986004415e14, maneuvers: Some(&maneuvers), ..Forces::default() };
        let end = start.shifted(6000.0);
        if parameters.is_empty() { return propagate(&forces, Variables::Cartesian, start, &STATE, end, &STEPS, &[], |_, _| {}).map(|o| (o.y, vec![])); }
        let first = Beginning::new(&from_fn(|i| from_fn(|j| (i == j) as u8 as f64)), true, None, parameters.len(), None).unwrap();
        let mut found = vec![];
        let last = propagate_from_partials(&forces, Variables::Cartesian, start, &STATE, &first, parameters, end, &STEPS, &[], |_, _, _| {}, |_, d| found = d.to_vec())?;
        Ok((last.y, found))
    }

    fn timing(limit: Limit) -> Parameter { Parameter::Timing(Burner::Burn(0), limit) }

    #[test]
    fn dates_of_a_burn_change_the_orbit_as_differences_say() {
        let h = 0.01;
        for (limits, moves) in [([Limit::Start, Limit::Stop], [[h, 0.0], [0.0, h]]), ([Limit::Median, Limit::Duration], [[h, h], [-h / 2.0, h / 2.0]])] {
            let (_, found) = fly([1000.0, 1600.0], &limits.map(timing)).unwrap();
            for (k, [a, b]) in moves.into_iter().enumerate() {
                let [(later, _), (sooner, _)] = [1.0, -1.0].map(|s| fly([1000.0 + s * a, 1600.0 + s * b], &[]).unwrap());
                let column = &found[49 + 7 * k..][..7];
                let size = column[..3].iter().fold(0.0, |m: f64, x| m.max(x.abs()));
                for i in 0..3 { assert!((column[i] - (later[i] - sooner[i]) / (2.0 * h)).abs() < 1e-5 * size, "{:?} {i}: {} {}", limits[k], column[i], (later[i] - sooner[i]) / (2.0 * h)); }
                assert!((column[6] - (later[6] - sooner[6]) / (2.0 * h)).abs() < 1e-8);
            }
        }
    }

    #[test]
    fn a_start_and_a_duration_do_not_go_together() {
        assert!(matches!(fly([1000.0, 1600.0], &[timing(Limit::Start), timing(Limit::Duration)]), Err(Failure::Inconsistent)));
    }

    #[test]
    fn a_burn_from_the_beginning_has_no_derivative_by_its_start() {
        let (_, found) = fly([0.0, 600.0], &[timing(Limit::Start)]).unwrap();
        assert!(found[49..].iter().all(|x| *x == 0.0));
    }
}
