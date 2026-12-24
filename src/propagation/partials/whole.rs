//! Matrices with the mass, any derivatives at the start, dates of burns among the parameters, and more parameters than usual. They go
//! a way of their own, so that the usual matrices stay as fast as they are.
use super::super::maneuvers::{Burn, THRESHOLD};
use super::super::{integrate, Action, Event, Failure, Forces, Motion, Occurrence, Outcome, Problem, Source, State, Steps, Variables, Work};
use super::{add_jump, multiply, orbit, widened, Parameter, Partials};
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
pub struct Beginning { with_mass: bool, matrix: Vec<f64>, columns: Vec<f64> }

impl Beginning {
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
        Some(Self { with_mass, matrix: rows.concat(), columns: found })
    }

}

/// The start or the stop of an engine, on which derivatives depend (`TriggerDate`).
struct Edge { burner: Burner, starts: bool,
    /// Where the derivatives with respect to the flow of propellant are (`MassDepletionDelay`): only without the mass in the matrix, and if they are followed in this direction.
    lighter: Option<usize>,
    found: Option<Found> }

/// What a later start or stop does at its date: how the state at the start would have to change for the same effect, and how the flow changes.
#[derive(Clone, Copy)]
struct Found { date: Epoch, change: [f64; 7], flow: f64 }

impl Edge {
    /// Derivatives of the state at a date, for the matrix there.
    fn at(&self, date: Epoch, forward: bool, d: usize, y: &[f64]) -> [f64; 7] {
        let Some(f) = self.found.filter(|f| if forward { f.date <= date } else { date < f.date }) else { return [0.0; 7] };
        let mut effect = from_fn(|i| if i < d { (0..d).fold(0.0, |sum, j| sum + y[7 + d * i + j] * f.change[j]) } else { 0.0 });
        if let Some(from) = self.lighter { for i in 0..6 { effect[i] += y[from + i] * f.flow; } }
        effect
    }
}

/// Where the derivatives for a parameter come from.
#[derive(Clone, Copy)]
enum Column { Followed(usize), Edge(usize), Sum(usize, usize), HalfDifference(usize, usize) }

/// How the values that are integrated are arranged: the orbit, the matrix, the parameters that are followed, and what [`Edge::lighter`] needs.
struct Plan { d: usize, followed: Vec<Parameter>, edges: Vec<Edge>, columns: Vec<Column>, size: usize }

impl Plan {
    fn new(forces: &Forces, parameters: &[Parameter], with_mass: bool, forward: bool) -> Result<Self, Failure> {
        let d = 6 + with_mass as usize;
        let (mut followed, mut edges) = (Vec::new(), Vec::<Edge>::new());
        let mut edge = |burner, starts| edges.iter().position(|e| e.burner == burner && e.starts == starts).unwrap_or_else(|| {
            edges.push(Edge { burner, starts, lighter: None, found: None });
            edges.len() - 1
        });
        let has = |burner, timing| parameters.contains(&Parameter::Timing(burner, timing));
        let mut columns = Vec::new();
        for &p in parameters {
            columns.push(if let Parameter::Timing(b, timing) = p {
                if !dated(forces, b) { return Err(Failure::NoDerivatives); }
                if (has(b, Limit::Start) || has(b, Limit::Stop)) && (has(b, Limit::Median) || has(b, Limit::Duration)) { return Err(Failure::Inconsistent); }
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
        Ok(Self { d, followed, edges, columns, size })
    }

    /// Where the parameters are that are followed.
    fn parts(&self) -> impl Iterator<Item = usize> + use<> {
        let (first, d) = (7 + self.d * self.d, self.d);
        (0..self.followed.len() - (d - 6)).map(move |k| first + d * k)
    }
}

/// Whether two dates start and stop an engine, so that Orekit has parameters for them.
fn dated(forces: &Forces, burner: Burner) -> bool {
    match burner {
        Burner::Burn(i) => forces.maneuvers.is_some_and(|m| i < m.burns.len()),
        Burner::Engine(i) => forces.more.is_some_and(|m| matches!(m.forces.get(i), Some(Force::Engine(e)) if e.dates().is_some())),
    }
}

struct Whole<'a, 'w, 'p, const P: usize> { motion: Motion<'a, 'w>, partials: Partials<'p, P>, d: usize, first: usize, last: usize, edges: Vec<Edge>,
    /// Slope of the state at an event, as interpolated.
    slope: State }

impl<const N: usize, const P: usize> Problem<N> for Whole<'_, '_, '_, P> {
    const CONTROLLED: usize = 7;
    fn slope(&mut self, t: f64, y: &[f64; N]) -> [f64; N] {
        self.partials.reset();
        let motion = self.motion.slope_along(t, orbit(y), &mut self.partials);
        self.motion.left_range |= self.partials.inside;
        let mut slope = [0.0; N];
        slope[..7].copy_from_slice(&motion);
        let (d, factor) = (self.d, &self.partials.factor);
        if d == 6 { multiply::<6>(factor, &y[7..], &mut slope[7..]); } else { with_mass::<7>(factor, &self.partials.last(), &y[7..], &mut slope[7..]); }
        for (k, from) in (self.first..self.last).step_by(d).enumerate() {
            let (c, slope, extra) = (&y[from..from + d], &mut slope[from..from + d], &self.partials.columns[k]);
            if d == 6 { multiply::<1>(factor, c, slope); } else {
                with_mass::<1>(factor, &self.partials.last(), c, slope);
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
    fn respond(&mut self, event: &Occurrence, y: &[f64; N], action: Action) -> Action { self.motion.respond(event, orbit(y), action) }
    fn meets(&mut self, rates: impl FnOnce() -> [f64; N]) { if !self.edges.is_empty() { self.slope = *orbit(&rates()); } }
    fn restart(&mut self, event: &Occurrence, y: &[f64; N]) -> (f64, [f64; N]) {
        let (mut t, state) = self.motion.restart(event, orbit(y));
        self.meet(event, y);
        let mut y = *y;
        y[..7].copy_from_slice(&state);
        if let Some((date, jump)) = self.motion.shadow_ends(event.event, t, &state) {
            t = date;
            let (old, d) = (y, self.d);
            // Orekit leaves the derivatives by the flow of propellant as they were
            for (from, width) in std::iter::once((7, d)).chain((self.first..self.last).step_by(d).map(|c| (c, 1))) { add_jump(&jump, d - 3, &old[from..], width, &mut y[from..]); }
        }
        (t, y)
    }
    fn every_point(&self) -> bool { self.motion.every_point() }
}

impl<const P: usize> Whole<'_, '_, '_, P> {
    /// How the state changes with the flow of propellant of each engine since the start, as if nothing but the mass changed its acceleration.
    fn lighten(&mut self, t: f64, y: &[f64], slope: &mut [f64]) {
        let motion = &mut self.motion;
        let (forces, date) = (motion.forces, motion.start.shifted(t));
        let Some(state) = motion.variables.to_cartesian(orbit(y), forces.mu) else { motion.left_range = true; return };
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
        let Some((a, flow)) = burner.nearby(motion.forces, motion.variables, date, orbit(y), &self.slope, starts, &mut motion.work) else { motion.left_range = true; return };
        let sign = if forward == starts { -1.0 } else { 1.0 };
        let flow = sign * flow;
        let mut effect = [0.0, 0.0, 0.0, sign * a.x, sign * a.y, sign * a.z, flow];
        let mut columns: Vec<[f64; 7]> = (0..d).map(|j| from_fn(|i| if i < d { y[7 + d * i + j] } else { 0.0 })).collect();
        let mut change = [0.0; 7];
        // a matrix that is almost singular ends the propagation in Orekit
        if !least_squares(&mut columns.iter_mut().map(|c| &mut c[..d]).collect::<Vec<_>>(), &mut effect[..d], &mut change[..d], 1.0e-10) { motion.left_range = true; return; }
        self.edges[k].found = Some(Found { date, change, flow });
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
            Self::Burn(i) => forces.maneuvers.and_then(|m| m.burns[i].own.then_some((&m.burns[i].attitude, m.earth))),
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
        if let Some((b, m)) = self.burn(forces).zip(forces.maneuvers) { return b.push(own.unwrap_or_else(|| turned(&b.attitude, m.earth)), y[6]); }
        let Some((e, more)) = self.engine(forces).zip(forces.more) else { return Vector3::ZERO };
        let q = own.unwrap_or_else(|| e.attitude.as_ref().map_or(Rotation::IDENTITY, |law| turned(law, more.scene.earth)));
        e.acceleration(date, y[6], q)
    }

    /// Its acceleration right after a start or before a stop at `date`, and its flow of propellant (kg/s). Orekit moves on the orbit with its acceleration, the attitude with its rate, and the mass.
    fn nearby(self, forces: &Forces, variables: Variables, date: Epoch, y: &State, slope: &State, starts: bool, work: &mut Work) -> Option<(Vector3, f64)> {
        let threshold = self.engine(forces).map_or(THRESHOLD, Engine::accuracy);
        let dt = if starts { 2.0 } else { -2.0 } * threshold;
        let flow = match self.engine(forces) { Some(e) => e.flow(date), None => self.burn(forces)?.flow() };
        let [a, b, c, d, e, f, mass] = *y;
        let [da, db, dc, dd, de, df, lost] = *slope;
        let now = Orbit::with_rates(variables, [a, b, c, d, e, f], [da, db, dc, dd, de, df], forces.mu)?;
        let then = now.shifted(dt)?;
        let there = date.shifted(dt);
        if !self.on(there, work) { return Some((Vector3::ZERO, flow)); }
        let own = match self.own(forces) {
            None => None,
            Some((law, earth)) => Some(turning(forces, law, earth, date, Moving { position: now.position, velocity: now.velocity, acceleration: now.acceleration()? }, work)?.shifted(dt).rotation),
        };
        // a law of the engine's own asks the orbit for its state once more
        let seen = if own.is_some() { then } else { then.shifted(0.0)? };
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
            facing(s, Target::Nadir(*e).state(s, spin)?)?
        }
        Attitude::Centre(e) => facing(s, Target::Centre(*e).state(s, forces.to_earth_fixed(earth, date, work))?)?,
    })
}

impl Forces<'_> {
    /// What the air and the light do that Orekit counts when a burn makes a satellite lighter: the first force of each kind.
    fn pushed(&self, date: Epoch, y: &State, work: &mut Work) -> [Option<Vector3>; 2] {
        let [p, v] = halves(y);
        let first = |which: fn(&Force) -> bool| self.more.and_then(|m| m.forces.iter().position(which));
        let mut air = self.drag.as_ref().map(|d| {
            let spin = self.to_earth_fixed(d.earth, date, work);
            d.acceleration(date, p, v, y[6], &spin, &mut work.seasons)
        });
        let mut light = self.sunlight.as_ref().map(|(light, ephemeris, earth)| {
            let sun = ephemeris.position(crate::bodies::Body::Sun, crate::bodies::Moment::new(date));
            let q = self.to_earth_fixed(earth, date, work).rotation;
            light.acceleration(p, sun, &light.angles(q.apply(p), q.apply(sun)), y[6])
        });
        let mut other = |i: usize| self.more.map(|more| {
            let force = &more.forces[i];
            let attitude = if force.oriented() { self.attitude(&more.scene.attitude, true, date, [p, v], more.scene.earth, work) } else { Rotation::IDENTITY };
            let ground = Ground { earth: more.scene.earth, spin: self.spin_for(more, more.turns_with(force), date, work) };
            force.acceleration(&Satellite { date, p, v, mass: y[6], attitude, seen: self.seen.as_ref() }, &ground, &mut work.seasons)
        });
        if air.is_none() { air = first(|f| matches!(f, Force::Air { .. })).and_then(&mut other); }
        if light.is_none() { light = first(|f| matches!(f, Force::Light(_) | Force::Solar(_))).and_then(&mut other); }
        [air, light]
    }
}

/// What to follow the derivatives with, whose number of values is rounded up to one of a few sizes.
#[allow(clippy::too_many_arguments)]
pub(super) fn run(motion: Motion, state: &State, first: &Beginning, parameters: &[Parameter], end: Epoch, steps: &Steps<7>, wanted: &[Epoch],
    output: impl FnMut(usize, &State, &[f64]), last: impl FnOnce(&State, &[f64])) -> Result<Outcome<7>, Failure> {
    let plan = Plan::new(motion.forces, parameters, first.with_mass, motion.forward)?;
    // Orekit has these in another way, with equations of their own
    if parameters.contains(&Parameter::Epoch) { return Err(Failure::NoDerivatives); }
    match (plan.followed.len(), plan.size) {
        (..=16, ..=72) => run_sized::<72, 16>(motion, state, first, plan, end, steps, wanted, output, last),
        (..=16, ..=140) => run_sized::<140, 16>(motion, state, first, plan, end, steps, wanted, output, last),
        (..=16, ..=224) => run_sized::<224, 16>(motion, state, first, plan, end, steps, wanted, output, last),
        (..=MOST, ..=512) => run_sized::<512, MOST>(motion, state, first, plan, end, steps, wanted, output, last),
        _ => Err(Failure::TooManyParameters),
    }
}

/// How many parameters can be followed, with the mass.
pub(super) const MOST: usize = 65;

#[allow(clippy::too_many_arguments)]
fn run_sized<const N: usize, const P: usize>(motion: Motion, state: &State, first: &Beginning, plan: Plan, end: Epoch, steps: &Steps<7>, wanted: &[Epoch],
    mut output: impl FnMut(usize, &State, &[f64]), last: impl FnOnce(&State, &[f64])) -> Result<Outcome<7>, Failure> {
    let (d, start, variables, mu, forward) = (plan.d, motion.start, motion.variables, motion.forces.mu, motion.forward);
    let mut y = [0.0; N];
    y[..7].copy_from_slice(state);
    y[7..7 + d * d].copy_from_slice(&first.matrix);
    let parts: Vec<usize> = plan.parts().collect();
    for (column, given) in plan.columns.iter().zip(first.columns.chunks_exact(d)) { if let Column::Followed(k) = column { y[parts[*k]..][..d].copy_from_slice(given); } }
    let Plan { followed, edges, columns, .. } = plan;
    let mut partials = Partials::<P>::new(&followed, false);
    partials.with_mass = d == 7;
    let (from, to) = (7 + d * d, 7 + d * d + d * parts.len());
    let mut whole = Whole { motion, partials, d, first: from, last: to, edges, slope: [f64::NAN; 7] };
    // the derivatives in the order of the parameters; at the start itself, those that were given
    let still = start == end;
    let derivatives = |edges: &[Edge], date: Epoch, y: &[f64; N]| -> Option<Vec<f64>> {
        let jacobian = if variables == Variables::Cartesian { None } else { Some(variables.jacobian(orbit(y), mu)?) };
        let turned = |x: &[f64], width: usize, out: &mut Vec<f64>| {
            let Some(j) = &jacobian else { return out.extend_from_slice(x) };
            for row in j { for c in 0..width { out.push((0..6).fold(0.0, |sum, k| sum + row[k] * x[k * width + c])); } }
            out.extend_from_slice(&x[6 * width..]);
        };
        let mut out = Vec::with_capacity(d * d + d * columns.len());
        turned(&y[7..from], d, &mut out);
        let at = |k: usize| edges[k].at(date, forward, d, y);
        for (column, given) in columns.iter().zip(first.columns.chunks_exact(d)) {
            let edge = match *column {
                Column::Followed(k) => { turned(&y[parts[k]..][..d], 1, &mut out); continue }
                _ if still => { turned(given, 1, &mut out); continue }
                Column::Edge(k) => at(k),
                Column::Sum(a, b) => { let (a, b) = (at(a), at(b)); from_fn(|i| a[i] + b[i]) }
                Column::HalfDifference(a, b) => { let (a, b) = (at(a), at(b)); from_fn(|i| 0.5 * (b[i] - a[i])) }
            };
            turned(&edge[..d], 1, &mut out);
        }
        Some(out)
    };
    // those for the dates of burns are wanted while they are found
    let mut seen: Vec<(usize, [f64; N])> = Vec::new();
    let times: Vec<f64> = wanted.iter().map(|d| d.since(start)).collect();
    let outcome = integrate(&mut whole, &y, end.since(start), &widened::<N>(steps), &times, |i, y, _| seen.push((i, *y)));
    if whole.motion.lost() { return Err(Failure::Singular); }
    let Outcome { t, y, slope, calls, events } = outcome?;
    for (i, y) in &seen { output(*i, orbit(y), &derivatives(&whole.edges, start.shifted(times[*i]), y).ok_or(Failure::Singular)?); }
    last(orbit(&y), &derivatives(&whole.edges, if t == end.since(start) { end } else { start.shifted(t) }, &y).ok_or(Failure::Singular)?);
    Ok(Outcome { t, y: *orbit(&y), slope: *orbit(&slope), calls, events })
}

/// Propagates like [`propagate_with_partials`](super::propagate_with_partials) from any derivatives at the start, and with those of the mass if they start with them. `output`
/// and `last` get the derivatives of the variables, with the mass as the last one: a matrix by rows, and then a column for each parameter. At most 64 parameters, and
/// not the date of the start.
#[allow(clippy::too_many_arguments)]
pub fn propagate_from_partials(forces: &Forces, variables: Variables, start: Epoch, state: &State, first: &Beginning, parameters: &[Parameter],
    end: Epoch, steps: &Steps<7>, wanted: &[Epoch], output: impl FnMut(usize, &State, &[f64]), last: impl FnOnce(&State, &[f64])) -> Result<Outcome<7>, Failure> {
    if !forces.differentiable() { return Err(Failure::NoDerivatives); }
    let mut motion = Motion::new(forces, variables, start, end >= start, None)?;
    motion.begin(state);
    motion.work.turning = true;
    run(motion, state, first, parameters, end, steps, wanted, output, last)
}
