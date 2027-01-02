//! Orbits from measurements with the propagators of any [`PropagatorBuilder`] that goes by a formula: batch least squares ([`fit_built`]) and Kalman filters ([`BuiltFilter`]), as Orekit's estimators take
//! a `KeplerianPropagatorBuilder`, `EcksteinHechlerPropagatorBuilder`, `BrouwerLyddanePropagatorBuilder`, `TLEPropagatorBuilder` or `GNSSPropagatorBuilder`.
use super::batch::{search, Fit, Limits, Method, Sight, Way};
use super::filter::{add, Matrices, Matrix};
use super::mean::scaled;
use super::noise::is_square;
use super::several::{about, Numbers};
use super::{rounded, Errors, Estimates, Filtered, Guess, Measurement, Noise, Observation, Quantity, Spread, Unfit};
use crate::builders::PropagatorBuilder;
use crate::covariance::Place;
use crate::frames::{Earth, Tree};
use crate::math::matrix::{by_transposed, dot, dot_in_pieces, identity, inverse, multiply, product, solve, transposed, Matrix6, IDENTITY};
use crate::math::Vector3;
use crate::measurements::{Clock, Satellite};
use crate::orbits::{Anomaly, Elements, Equinoctial, Orbit};
use crate::propagation::{Failure, Variables};
use crate::propagator::{Along, Error, Harvester, Propagator, State, Step, StepHandler, Wanted};
use crate::time::Epoch;
use crate::tle::Tle;

const NAME: &str = "derivatives";

/// The propagator of a satellite with its matrices.
struct Ready<'a> {
    propagator: Box<dyn Propagator<'a> + 'a>, matrices: Box<dyn Harvester + 'a>,
    /// The two-line elements, if it goes by some: these, not position and velocity, are looked for then.
    tle: Option<Tle>,
    /// Derivatives of position and velocity at the start by what is looked for, if that is something else than the elements of the orbit.
    /// Nothing at all if there are none, which matters only when they are asked for.
    first: Option<Option<Matrix6>>,
}

/// What a filter can do no more with, as an exception of Orekit.
fn unfit(e: Error) -> Unfit { if let Error::Integration(f) = e { Unfit::Propagation(f) } else { Unfit::Stuck } }

impl<'a> Ready<'a> {
    fn new(builder: &PropagatorBuilder<'a>, mut propagator: Box<dyn Propagator<'a> + 'a>) -> Result<Self, Unfit> {
        // Orekit fails without a column for each parameter that is looked for, such as the central attraction
        let columns = builder.columns().ok_or(Unfit::Propagation(Failure::NoDerivatives))?;
        let matrices = propagator.matrices(Wanted { name: NAME.into(), first: None, columns }).map_err(unfit)?;
        Ok(Self { propagator, matrices, tle: builder.elements(), first: builder.by_numbers() })
    }

    fn at_start(&self) -> Result<Option<Matrix6>, Unfit> { self.first.ok_or(Unfit::Stuck) }

    /// Derivatives of a state on the way by the numbers that would be looked for there.
    fn by_numbers(&self, state: &State) -> Result<Option<Matrix6>, Unfit> {
        let Some(tle) = &self.tle else { return self.at_start() };
        if state.date == tle.epoch { return self.at_start(); }
        let (orbit, utc) = (state.orbit().ok_or(Unfit::Stuck)?, &self.propagator.world().earth.utc);
        let there = Tle::from_orbit(tle, state.date, Some(orbit.semi_major_axis()), orbit.position, orbit.velocity, utc, Tle::SEARCH).map_err(|_| Unfit::Stuck)?;
        there.by_elements(utc).ok_or(Unfit::Stuck).map(Some)
    }
}

/// What the derivatives are about: the kind of the orbit, with the angle of the builder.
fn variables(orbit: &Orbit, angle: Anomaly) -> Variables { orbit.variables.with_angle(angle) }

/// The satellite for a measurement. Orekit shifts orbits by their elements, which measurements know only for some.
fn satellite<'c>(state: &State, o: &Observation, clock: Clock<'c>) -> Option<Satellite<'c>> {
    let orbit = state.orbit()?;
    if !is_direct(o) && let Variables::Equinoctial(kind) = orbit.variables {
        return if orbit.forced { Satellite::moving(orbit, state.date, clock) } else { Some(Satellite::on(Equinoctial::new(orbit.values, kind), state.date, orbit.mu, clock)) };
    }
    // a position alone comes from the elements, even if these were found from another one
    let position = if let Quantity::Position = o.quantity { orbit.position_alone() } else { orbit.position };
    Some(Satellite { date: state.date, position, velocity: orbit.velocity, acceleration: orbit.acceleration()?, mu: orbit.mu, clock, elements: None })
}

/// Whether a measurement only says where the satellite is, in whatever frame.
fn is_direct(o: &Observation) -> bool { matches!(o.quantity, Quantity::Position | Quantity::PositionVelocity) }

/// Whether the parts of a measurement can be told for these states.
fn can_measure(m: &Measurement, state: impl Fn(usize) -> Option<Variables>, frame: impl Fn(usize) -> crate::frames::Frame) -> Result<(), Unfit> {
    for o in m.parts().iter().filter(|o| !is_direct(o)) { for &k in o.satellites() {
        if frame(k) != Tree::GCRF { return Err(Unfit::Propagation(Failure::Frame("signals are followed in GCRF only"))); }
        if !matches!(state(k), Some(Variables::Cartesian | Variables::Equinoctial(_))) { return Err(Unfit::Propagation(Failure::Frame("signals are followed from orbits with Cartesian or equinoctial elements only"))); }
    } }
    Ok(())
}

fn estimates<'s>(earth: &Earth, m: &Measurement, others: &[f64], state: impl Fn(usize) -> &'s State) -> Option<Vec<Estimates>> {
    m.parts().iter().map(|o| {
        let all: Option<Vec<Satellite>> = o.satellites().iter().map(|&k| satellite(state(k), o, Clock::PERFECT)).collect();
        let all = all?;
        o.estimate(earth, others, |i, clock| all[i].with_clock(clock))
    }).collect()
}

/// Only what the parts should be.
fn values<'s>(earth: &Earth, m: &Measurement, others: &[f64], state: impl Fn(usize) -> &'s State) -> Option<Vec<[f64; 6]>> {
    m.parts().iter().map(|o| {
        let all: Option<Vec<Satellite>> = o.satellites().iter().map(|&k| satellite(state(k), o, Clock::PERFECT)).collect();
        let all = all?;
        o.value_between(earth, others, |i, clock| all[i].with_clock(clock))
    }).collect()
}

/// The state where the signal of an estimate was at the satellite, and the derivatives of the measurement by the elements there.
fn seen(state: &State, steps: [f64; 2], slopes: &Matrix6, angle: Anomaly) -> Option<(State, Matrix6)> {
    let there = steps.into_iter().filter(|dt| *dt != 0.0).try_fold(state.clone(), |s, dt| s.shifted(dt))?;
    let orbit = there.orbit()?;
    let kind = variables(orbit, angle);
    let by = if kind == Variables::Cartesian { IDENTITY } else { inverse(&orbit.jacobian(kind)?, 0.0)? };
    Some((there, multiply(slopes, &by)))
}

/// Where the numbers of a satellite are among the unknowns.
struct Own { orbit: Vec<(usize, usize)>, others: Vec<(String, usize)> }

/// What [`fit_built`] finds: the normalized numbers stay in the builders.
pub struct Built<'a> {
    /// Without states; the parameters are the numbers of the orbits, those of the propagators and those of the observations.
    pub fit: Fit,
    /// For the orbits that were found, one for each builder.
    pub propagators: Vec<Box<dyn Propagator<'a> + 'a>>,
}

/// Finds the values of all selected parameters of the builders with which the measurements fit best, starting from the present ones, and the `others` among the numbers of the observations.
///
/// Derivatives are those of Orekit. For elements other than Cartesian coordinates they are wrong (F481 in docs/UPSTREAM-FINDINGS.md), so that the search ends early, or slowly, or not at all. The measurements are to be in the frame of the
/// propagator if they are positions and velocities; all others need GCRF.
pub fn fit_built<'a>(earth: &Earth, builders: &mut [PropagatorBuilder<'a>], measurements: &[Measurement], others: &[Guess], method: Method, limits: Limits) -> Result<Built<'a>, Unfit> {
    let good = |m: &Measurement| !m.parts().is_empty() && m.satellites().iter().all(|&k| k < builders.len());
    if measurements.is_empty() || !measurements.iter().all(good) { return Err(Unfit::NoMeasurements); }
    let start = builders[0].date().ok_or(Unfit::Stuck)?;
    share(builders).map_err(|_| Unfit::Stuck)?;
    let mut unknowns = Vec::new();
    let mut own: Vec<Own> = builders.iter().map(|b| Own { others: Vec::new(), orbit: b.orbital().iter().enumerate().filter(|(_, d)| d.selected).map(|(i, d)| { unknowns.push(Guess::from(d)); (i, unknowns.len() - 1) }).collect() }).collect();
    let mut names: Vec<(String, usize)> = Vec::new();
    for (b, own) in builders.iter().zip(&mut own) { for d in b.others().filter(|d| d.selected) {
        if !names.iter().any(|n| n.0 == *d.name) { names.push((d.name.to_string(), unknowns.len())); unknowns.push(Guess::from(d)); }
        own.others.extend(names.iter().find(|n| n.0 == *d.name).cloned());
    } }
    let known = unknowns.len();
    unknowns.extend(others);
    let fit = search(Course { earth, builders, own: &own, known, measurements }, unknowns, start, measurements, method, limits)?;
    let propagators = builders.iter_mut().zip(&own).map(|(b, own)| { settle(b, own, &fit.parameters)?; b.make(false).map_err(|_| Unfit::Stuck) }).collect::<Result<_, _>>()?;
    Ok(Built { fit, propagators })
}

/// Parameters of one name become one, and all builders look for it if one does. The drag of two-line elements and of Brouwer-Lyddane is that of the first builder even if nobody looks for it (F482 in docs/UPSTREAM-FINDINGS.md).
fn share(builders: &mut [PropagatorBuilder]) -> Result<(), crate::builders::Error> {
    let mut all: Vec<(String, f64, bool)> = Vec::new();
    for d in builders.iter().flat_map(|b| b.others()) {
        match all.iter_mut().find(|n| n.0 == *d.name) { Some(n) => n.2 |= d.selected, None => all.push((d.name.to_string(), d.value(), d.selected)) }
    }
    for b in builders { for (name, value, selected) in &all {
        let Some(d) = b.others().find(|d| *d.name == **name) else { continue };
        let (other, off) = (d.value() != *value && ["BSTAR", "M2"].contains(&name.as_str()), *selected && !d.selected);
        if other { b.set(name, *value)?; }
        if off { b.select(name, true)?; }
    } }
    Ok(())
}

/// Gives a builder its values among those of all unknowns.
fn settle(builder: &mut PropagatorBuilder, own: &Own, values: &[f64]) -> Result<(), Unfit> {
    let six: Vec<_> = own.orbit.iter().map(|&(i, at)| (builder.orbital()[i].name.clone(), at)).collect();
    for (name, at) in &six { builder.set(name, values[*at]).map_err(|_| Unfit::Stuck)?; }
    for (name, at) in &own.others { builder.set(name, values[*at]).map_err(|_| Unfit::Stuck)?; }
    Ok(())
}

struct Course<'x, 'a> { earth: &'x Earth, builders: &'x mut [PropagatorBuilder<'a>], own: &'x [Own], known: usize, measurements: &'x [Measurement<'x>] }

/// Takes the states at some dates, which are in the order of the propagation.
struct Stops<'x> { dates: &'x [Epoch], states: Vec<State> }

impl StepHandler for Stops<'_> {
    fn step(&mut self, step: &dyn Step) -> Result<(), Error> {
        let end = step.current()?.date;
        while let Some(&date) = self.dates.get(self.states.len()) {
            if if step.forward() { date > end } else { date <= end } { break; }
            self.states.push(step.at(date)?);
        }
        Ok(())
    }
}

impl Way for Course<'_, '_> {
    fn follow(&mut self, values: &[f64], [from, to]: [Epoch; 2], next: &[(Epoch, usize)], see: &mut dyn FnMut(usize, Option<Sight>)) -> Result<(), Unfit> {
        let involved: Vec<Vec<usize>> = next.iter().map(|n| self.measurements[n.1].satellites()).collect();
        let mut ready = Vec::with_capacity(self.builders.len());
        for (k, (b, own)) in self.builders.iter_mut().zip(self.own).enumerate() {
            settle(b, own, values)?;
            let made = b.make(false).map_err(|_| Unfit::Stuck)?;
            let mut made = Ready::new(b, made)?;
            let dates: Vec<Epoch> = next.iter().zip(&involved).filter(|(_, of)| of.contains(&k)).map(|(n, _)| n.0).collect();
            let mut stops = Stops { dates: &dates, states: Vec::with_capacity(dates.len()) };
            made.propagator.run(from, to, Along { steps: Some(&mut stops), ..Along::default() }).map_err(unfit)?;
            if stops.states.len() < dates.len() { return Err(Unfit::Stuck); }
            ready.push((made, stops.states.into_iter(), b.angle(), b.frame()));
        }
        let mut now: Vec<Option<State>> = ready.iter().map(|_| None).collect();
        for (n, (&(_, i), of)) in next.iter().zip(&involved).enumerate() {
            for &k in of { now[k] = ready[k].1.next(); }
            let m = &self.measurements[i];
            let state = |k: usize| now[k].as_ref();
            can_measure(m, |k| state(k)?.orbit().map(|o| o.variables), |k| ready[k].3)?;
            if of.iter().any(|&k| state(k).is_none()) { return Err(Unfit::Stuck); }
            let all = |k: usize| now[k].as_ref().unwrap_or_else(|| unreachable!());
            let Some(estimates) = estimates(self.earth, m, &values[self.known..], all) else { see(n, None); continue };
            // for each part, the derivatives by the numbers of each satellite
            let mut rows: Vec<Vec<(usize, [f64; 6])>> = Vec::with_capacity(estimates.len());
            for (o, e) in m.parts().iter().zip(&estimates) {
                let mut columns = Vec::new();
                for &k in o.satellites() {
                    let (Some(e), (made, _, angle, _)) = (about(o, e, k), &ready[k]) else { continue };
                    let (there, by) = seen(all(k), e.steps, &e.slopes, *angle).ok_or(Unfit::Stuck)?;
                    if !self.own[k].orbit.is_empty() {
                        let matrix = made.matrices.matrix(&there).map_err(unfit)?.ok_or(Unfit::Stuck)?;
                        let by = multiply(&by, &matrix);
                        let by = made.at_start()?.map_or(by, |first| multiply(&by, &first));
                        columns.extend(self.own[k].orbit.iter().map(|&(j, at)| (at, by.map(|row| row[j]))));
                    }
                    if !self.own[k].others.is_empty() {
                        let all = made.matrices.columns(&there).map_err(unfit)?.ok_or(Unfit::Stuck)?;
                        columns.extend(self.own[k].others.iter().zip(all).map(|((_, at), c)| (*at, by.map(|row| dot(&row, &c)))));
                    }
                }
                rows.push(columns);
            }
            let partials = |p: usize, j: usize, tell: &mut dyn FnMut(usize, f64)| {
                for (at, column) in &rows[p] { tell(*at, column[j]); }
                for i in self.known..values.len() { tell(i, estimates[p].0.by_number(&m.parts()[p], j, i - self.known)); }
            };
            let first = all(of[0]).date;
            see(n, Some(Sight { when: estimates[0].0.when(first), values: estimates.iter().map(|e| e.0.value).collect(), partials: &partials }));
        }
        Ok(())
    }

    fn split(&self, values: Vec<f64>) -> (Vec<crate::propagation::State>, Vec<f64>) { (Vec::new(), values) }
}

/// A Kalman filter for the numbers of one builder, extended ([`Self::update`]) or unscented ([`Self::update_unscented`]), but always one of both.
///
/// After an error it is of no use any more.
pub struct BuiltFilter<'a, 'e> {
    earth: &'e Earth, builder: PropagatorBuilder<'a>, errors: Errors<'e>,
    /// Names of what is looked for, first the numbers of the orbit with their places there.
    six: Vec<(usize, String)>, own: Vec<String>,
    others: Vec<Guess>, numbers: Vec<f64>,
    ready: Option<Ready<'a>>, state: State,
    point: Vec<f64>, scales: Vec<f64>, covariance: Matrix, in_blocks: bool, count: usize,
    /// From where an unscented filter counts the numbers of the orbit.
    references: Vec<f64>,
    last: Option<(Matrices, Vec<f64>)>,
}

impl<'a, 'e> BuiltFilter<'a, 'e> {
    /// The errors are about the selected numbers of the orbit, the selected parameters of the propagator and the `others` of the observations, those that grow about the kind of orbit that the propagator gives.
    pub fn new(earth: &'e Earth, mut builder: PropagatorBuilder<'a>, others: &[Guess], errors: Errors<'e>) -> Result<Self, Unfit> {
        let six: Vec<(usize, String)> = builder.orbital().iter().enumerate().filter(|(_, d)| d.selected).map(|(i, d)| (i, d.name.to_string())).collect();
        let own: Vec<String> = builder.others().filter(|d| d.selected).map(|d| d.name.to_string()).collect();
        let state = builder.build(None).map_err(|_| Unfit::Stuck)?.initial().ok_or(Unfit::Stuck)?;
        let point: Vec<f64> = builder.numbers().into_iter().chain(others.iter().map(|g| g.start)).collect();
        let selected = || builder.parameters().filter(|d| d.selected);
        let scales: Vec<f64> = selected().map(|d| d.scale).chain(others.iter().map(|g| g.scale)).collect();
        let references = selected().take(six.len()).map(|d| d.reference).collect();
        if !is_square(errors.covariance, point.len()) || errors.noise.size() != Some(point.len()) { return Err(Unfit::Stuck); }
        let covariance = scaled(errors.covariance, &scales);
        Ok(Self { earth, builder, errors, six, own, others: others.to_vec(), numbers: others.iter().map(|g| g.at(g.start)).collect(), ready: None, state, point, scales, covariance, in_blocks: false, count: 0, references, last: None })
    }

    /// With the values that were found.
    pub fn builder(&self) -> &PropagatorBuilder<'a> { &self.builder }
    /// The state after the last measurement.
    pub fn state(&self) -> &State { &self.state }
    /// All that is looked for: numbers of the orbit, parameters, and numbers of the observations.
    pub fn values(&self) -> Vec<f64> { self.builder.parameters().filter(|d| d.selected).map(|d| d.value()).chain(self.numbers.iter().copied()).collect() }
    /// The covariance of their errors.
    pub fn covariance(&self) -> Matrix { self.covariance.iter().zip(&self.scales).map(|(row, a)| row.iter().zip(&self.scales).map(|(c, b)| c * a * b).collect()).collect() }
    /// What the last measurement did. `None` before the first one and after an outlier.
    pub fn matrices(&self) -> Option<Matrices> { self.last.as_ref().map(|(m, sigma)| m.unscaled(&self.scales, sigma)) }

    /// Makes the propagator for the present values.
    fn build(&mut self) -> Result<Box<dyn Propagator<'a> + 'a>, Unfit> {
        self.builder.set_numbers(&self.builder.numbers()).and_then(|()| self.builder.make(false)).map_err(|_| Unfit::Stuck)
    }
    fn initial(&mut self) -> Result<State, Unfit> { self.build()?.initial().ok_or(Unfit::Stuck) }

    fn ready(&mut self) -> Result<Ready<'a>, Unfit> { let made = self.build()?; Ready::new(&self.builder, made) }

    fn normalized(&self, name: &str) -> f64 { self.builder.parameter(name).map_or(f64::NAN, |d| d.normalized()) }

    /// Gives the parameters other normalized values, which come back as they are then.
    fn settle(&mut self, point: &mut [f64], unscented: bool) -> Result<(), Unfit> {
        let names: Vec<&String> = self.six.iter().map(|s| &s.1).chain(&self.own).collect();
        for (i, name) in names.into_iter().enumerate() {
            if unscented && i < self.six.len() { self.builder.set_reference(name, self.references[i]).map_err(|_| Unfit::Stuck)?; }
            self.builder.set_normalized(name, point[i]).map_err(|_| Unfit::Stuck)?;
            point[i] = self.normalized(name);
        }
        for ((x, g), now) in point[self.six.len() + self.own.len()..].iter_mut().zip(&self.others).zip(&mut self.numbers) { (*now, *x) = (g.at(*x), rounded(*x, g)); }
        Ok(())
    }

    /// What the covariance of a prediction gets for the time since the last measurement.
    fn noise(&self, now: &State) -> Result<Matrix, Unfit> {
        let orbit = now.orbit().ok_or(Unfit::Stuck)?;
        let (mut place, mut change) = (Place { position: orbit.position, velocity: orbit.velocity, acceleration: Vector3::ZERO }, None);
        // only this noise is about the orbit
        if let Noise::Growing(..) = self.errors.noise {
            place.acceleration = orbit.acceleration().ok_or(Unfit::Stuck)?;
            let kind = variables(orbit, self.builder.angle());
            if kind != Variables::Cartesian { change = Some(orbit.jacobian(kind).ok_or(Unfit::Stuck)?); }
        }
        Ok(scaled(&self.errors.noise.after(now.date.since(self.state.date), &place, orbit.mu, change.as_ref()), &self.scales))
    }

    fn check(&self, m: &Measurement, state: &State) -> Result<(), Unfit> {
        if m.parts().is_empty() || m.satellites() != [0] { return Err(Unfit::NoMeasurements); }
        can_measure(m, |_| state.orbit().map(|o| o.variables), |_| self.builder.frame())
    }

    /// The new orbit, and its mass, go into the builder.
    fn take(&mut self, state: &State) -> Result<(), Unfit> {
        self.builder.reset(state.orbit().ok_or(Unfit::Stuck)?, state.frame, state.date).map_err(|_| Unfit::Stuck)?;
        self.builder.mass = state.mass;
        Ok(())
    }

    /// Corrects all by a measurement.
    pub fn update(&mut self, m: &Measurement) -> Result<Vec<Filtered>, Unfit> {
        let mut ready = match self.ready.take() { Some(ready) => ready, None => self.ready()? };
        let predicted = ready.propagator.propagate(m.date()).map_err(unfit)?;
        self.check(m, &predicted)?;
        self.take(&predicted)?;
        let angle = self.builder.angle();
        for (x, (_, name)) in self.point.iter_mut().zip(&self.six) { *x = self.builder.parameter(name).map_or(f64::NAN, |d| d.normalized()); }

        // how the errors grow
        let (n, own, known) = (self.point.len(), self.own.len(), self.six.len() + self.own.len());
        let mut transition = identity(n);
        let mut now = None;
        if !self.six.is_empty() {
            now = ready.by_numbers(&predicted)?;
            let by_place = ready.matrices.matrix(&predicted).map_err(unfit)?.ok_or(Unfit::Stuck)?;
            // from position and velocity to the numbers that are looked for, if they are others
            let back = |rows: &mut Matrix| now.as_ref().is_none_or(|now: &Matrix6| solve(&mut transposed(&now.map(|r| r.to_vec())), rows, 0.0));
            let mut rows: Matrix = ready.at_start()?.map_or(by_place, |first| multiply(&by_place, &first)).iter().map(|r| r.to_vec()).collect();
            if !back(&mut rows) { return Err(Unfit::Singular); }
            let mut columns: Matrix = vec![Vec::new(); 6];
            if own > 0 {
                let all = ready.matrices.columns(&predicted).map_err(unfit)?.ok_or(Unfit::Stuck)?;
                columns = (0..6).map(|i| all.iter().map(|c| c[i]).collect()).collect();
                if !back(&mut columns) { return Err(Unfit::Singular); }
            }
            for (r, &(i, _)) in self.six.iter().enumerate() {
                // as in the filter for numerical propagation, only as many numbers count as are looked for (F89 in docs/UPSTREAM-FINDINGS.md)
                for (c, &(j, _)) in self.six.iter().enumerate().filter(|(_, s)| s.0 < self.six.len()) { transition[r][c] = rows[i][j]; }
                transition[r][self.six.len()..known].copy_from_slice(&columns[i]);
            }
        }
        for (row, a) in transition.iter_mut().zip(&self.scales) { for (x, b) in row.iter_mut().zip(&self.scales) { *x = *x * b / a; } }

        // what the measurement tells about them
        let estimates = estimates(self.earth, m, &self.numbers, |_| &predicted).ok_or(Unfit::Measurement(self.count))?;
        let numbers = m.numbers();
        let mut sight: Matrix = Vec::with_capacity(numbers.sigma.len());
        for (o, e) in m.parts().iter().zip(&estimates) {
            let (there, by) = seen(&predicted, e.0.steps, &e.0.slopes, angle).ok_or(Unfit::Stuck)?;
            let by_numbers = now.map_or(by, |now| multiply(&by, &now));
            let columns = if own > 0 { ready.matrices.columns(&there).map_err(unfit)?.ok_or(Unfit::Stuck)? } else { Vec::new() };
            for j in 0..o.quantity.width() {
                let sigma = numbers.sigma[sight.len()];
                let own = self.six.iter().map(|s| by_numbers[j][s.0]).chain(columns.iter().map(|c| dot(&by[j], c))).chain((0..self.others.len()).map(|i| e.0.by_number(o, j, i)));
                sight.push(own.zip(&self.scales).map(|(x, scale)| x / sigma * scale).collect());
            }
        }
        let expected: Vec<f64> = m.rows().map(|(p, j)| estimates[p].0.value[j]).collect();

        let cross = by_transposed(&self.covariance, &transition, if self.in_blocks { dot_in_pieces } else { dot });
        let mut covariance = product(&transition, &cross);
        add(&mut covariance, &self.noise(&predicted)?);
        let change = numbers.correct(&expected, &sight, &mut covariance, self.count + 1)?;
        let left_out = change.is_none();
        let (change, difference, gain) = change.unwrap_or_else(|| (vec![0.0; n], Vec::new(), Vec::new()));
        self.last = (!left_out).then_some((Matrices { transition: Some(transition), sight: Some(sight), difference, gain }, numbers.sigma));
        let mut point: Vec<f64> = self.point.iter().zip(change).map(|(x, c)| x + c).collect();
        self.settle(&mut point, false)?;
        (self.point, self.covariance, self.in_blocks, self.count) = (point, covariance, !left_out, self.count + 1);
        let ready = self.ready()?;
        self.state = ready.propagator.initial().ok_or(Unfit::Stuck)?;
        self.ready = Some(ready);
        // Orekit finds the derivatives here too, and with them some other values
        let corrected = self::estimates(self.earth, m, &self.numbers, |_| &self.state).map(|all| all.iter().map(|e| e.0.value).collect());
        self.finish(estimates.iter().map(|e| e.0.value).collect(), corrected, left_out)
    }

    /// The values after the correction. Orekit then makes the propagator once more for those who ask, which rounds the numbers again.
    fn finish(&mut self, predicted: Vec<[f64; 6]>, corrected: Option<Vec<[f64; 6]>>, left_out: bool) -> Result<Vec<Filtered>, Unfit> {
        // Orekit ends with an exception where the corrected orbit cannot be measured any more
        let corrected = corrected.ok_or(Unfit::Measurement(self.count - 1))?;
        self.builder.set_numbers(&self.builder.numbers()).map_err(|_| Unfit::Stuck)?;
        Ok(predicted.into_iter().zip(corrected).map(|(predicted, corrected)| Filtered { predicted, corrected, left_out }).collect())
    }

    /// The same by a spread of orbits instead of derivatives.
    pub fn update_unscented(&mut self, m: &Measurement, spread: &Spread) -> Result<Vec<Filtered>, Unfit> {
        let mut points = spread.points(&self.point, &self.covariance).ok_or(Unfit::Negative)?;
        for (i, point) in points.iter_mut().enumerate().rev() {
            self.settle(point, true)?;
            let mut propagator = self.build()?;
            let first = propagator.initial().ok_or(Unfit::Stuck)?;
            let there = propagator.propagate(m.date()).map_err(unfit)?;
            self.check(m, &there)?;
            self.take(&there)?;
            for (k, (_, name)) in self.six.iter().enumerate() {
                self.builder.set_reference(name, self.references[k]).map_err(|_| Unfit::Stuck)?;
                point[k] = self.normalized(name);
            }
            if i > 0 { self.builder.reset(first.orbit().ok_or(Unfit::Stuck)?, first.frame, first.date).map_err(|_| Unfit::Stuck)?; }
        }
        // from now on the numbers are counted from the orbit in the middle
        let (middle, around) = points.split_at_mut(1);
        for (k, (_, name)) in self.six.iter().enumerate() {
            self.builder.set_reference(name, self.references[k]).and_then(|()| self.builder.set_normalized(name, middle[0][k])).map_err(|_| Unfit::Stuck)?;
            self.references[k] = self.builder.parameter(name).map_or(f64::NAN, |d| d.value());
            for point in &mut *around { point[k] -= middle[0][k]; }
            middle[0][k] = 0.0;
        }
        let numbers = m.numbers();
        let mut mean = spread.mean(&points);
        let mut covariance = spread.covariance((&points, &mean), (&points, &mean));
        self.settle(&mut mean.clone(), true)?;
        let predicted = self.initial()?;
        let orbit = predicted.orbit().ok_or(Unfit::Stuck)?;
        // Orekit goes by position and velocity here
        let orbit = Orbit::from_motion(Variables::Cartesian, orbit.position, orbit.velocity, orbit.acceleration().ok_or(Unfit::Stuck)?, orbit.mu).ok_or(Unfit::Stuck)?;
        self.builder.reset(&orbit, predicted.frame, m.date()).map_err(|_| Unfit::Stuck)?;
        // the limits of a message can make an eccentricity of 1 of an orbit that is nearly a parabola; such a satellite has no velocity, which only growing noise asks for
        let noise = match self.initial() {
            Err(_) if self.builder.is_parabola() && let Noise::Constant(matrix) = self.errors.noise => scaled(matrix, &self.scales),
            there => self.noise(&there?)?,
        };
        add(&mut covariance, &noise);

        let points = spread.points(&mean, &covariance).ok_or(Unfit::Negative)?;
        let mut estimates: Matrix = Vec::with_capacity(points.len());
        for point in &points {
            self.settle(&mut point.clone(), true)?;
            estimates.push(self.measured(m, &numbers)?.iter().zip(&numbers.sigma).map(|(x, sigma)| x / sigma).collect());
        }
        let expected = spread.mean(&estimates);
        let mut difference = spread.covariance((&estimates, &expected), (&estimates, &expected));
        add(&mut difference, &numbers.noise);
        // Orekit compares with the last of the orbits, not with the prediction (F96 in docs/UPSTREAM-FINDINGS.md)
        let last = self.measured(m, &numbers)?;
        let predicted: Vec<f64> = expected.iter().zip(&numbers.sigma).map(|(x, sigma)| x * sigma).collect();
        let deviations: Vec<f64> = difference.iter().enumerate().map(|(j, row)| row[j].sqrt()).collect();
        let left_out = numbers.is_outlier(&last, self.count + 1, None) || numbers.is_outlier(&predicted, self.count + 1, Some(&deviations));
        self.last = None;
        if !left_out {
            let innovation: Vec<f64> = numbers.observed.iter().zip(&predicted).zip(&numbers.sigma).map(|((o, p), sigma)| (o - p) / sigma).collect();
            let gain = spread.correct(&points, (&mut mean, &mut covariance), (&estimates, &expected, &difference), &innovation)?;
            self.last = Some((Matrices { transition: None, sight: None, difference, gain }, numbers.sigma));
        }
        self.settle(&mut mean, true)?;
        (self.point, self.covariance, self.count) = (mean, covariance, self.count + 1);
        self.state = self.initial()?;
        let mut parts = vec![[f64::NAN; 6]; m.parts().len()];
        for ((p, j), x) in m.rows().zip(predicted) { parts[p][j] = x; }
        let corrected = values(self.earth, m, &self.numbers, |_| &self.state);
        self.finish(parts, corrected, left_out)
    }

    /// What the orbit now would give, all numbers of all parts.
    fn measured(&mut self, m: &Measurement, numbers: &Numbers) -> Result<Vec<f64>, Unfit> {
        let state = self.initial()?;
        let parts = values(self.earth, m, &self.numbers, |_| &state).ok_or(Unfit::Measurement(self.count))?;
        let all: Vec<f64> = m.rows().map(|(p, j)| parts[p][j]).collect();
        debug_assert_eq!(all.len(), numbers.sigma.len());
        Ok(all)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::builders::OrbitFactory;
    use crate::estimation::Threshold;
    use crate::frames::{Conventions, EarthFrame, Eop};
    use crate::measurements::PARAMETERS;
    use crate::propagator::World;
    use crate::time::Utc;
    use std::array::from_fn;

    #[test]
    fn positions_show_the_orbit() {
        let utc = Utc::parse_tai_utc_dat(" 1972 JAN  1 =JD 2441317.5  TAI-UTC=  10.0       S + (MJD - 41317.) X 0.0      S\n").unwrap();
        let earth = Earth { utc: utc.clone(), eop: Eop::uncorrected(Conventions::Iers2010) };
        let mut tree = Tree::new(&utc);
        let world = World { ground: tree.earth(&earth, EarthFrame::Itrf), tree: &tree, earth: &earth, ephemeris: None };
        let truth = [7e6, 1e5, 0.0, 0.0, 5e3, 5.6e3];
        let orbit = |values| Orbit::new(Variables::Cartesian, values, 3.986004415e14).unwrap();
        let builder = |values| PropagatorBuilder::kepler(world, OrbitFactory::new(&orbit(values), Anomaly::True, Tree::GCRF, Epoch::J2000, 10.0).unwrap()).unwrap();
        let mut real = builder(truth).build(None).unwrap();
        let observations: Vec<Observation> = (1..30).map(|i| {
            let date = Epoch::J2000.shifted(300.0 * f64::from(i));
            let p = real.propagate(date).unwrap().position();
            Observation { quantity: Quantity::Position, date, value: [p.x, p.y, p.z, 0.0, 0.0, 0.0], sigma: [1.0; 6], weight: [1.0; 6], covariance: None, of: [0; 2], clock: Clock::PERFECT, bias: [None; 6], found: [None; PARAMETERS], corrections: Default::default(), outlier: None }
        }).collect();
        let all: Vec<Measurement> = observations.iter().map(Measurement::One).collect();
        let guess: [f64; 6] = from_fn(|i| truth[i] + [90.0, -50.0, 70.0, 0.05, -0.08, 0.03][i]);

        let found = fit_built(&earth, &mut [builder(guess)], &all, &[], Method::GaussNewton, Limits { threshold: Threshold::Unknowns(1e-6), iterations: 20, evaluations: 20 }).unwrap();
        assert!((0..6).all(|i| (found.fit.parameters[i] - truth[i]).abs() < 1e-3), "{:?}", found.fit.parameters);
        assert!(found.propagators[0].initial().unwrap().position().distance(orbit(truth).position) < 1e-3);

        let diagonal = |p: f64, v: f64| (0..6).map(|i| (0..6).map(|j| if i != j { 0.0 } else if i < 3 { p * p } else { v * v }).collect()).collect::<Vec<Vec<f64>>>();
        let (first, noise) = (diagonal(100.0, 0.1), diagonal(1e-3, 1e-6));
        for spread in [None, Some(Spread::julier(6, 0.0))] {
            let mut filter = BuiltFilter::new(&earth, builder(guess), &[], Errors { covariance: &first, noise: Noise::Constant(&noise) }).unwrap();
            for m in &all { if let Some(s) = &spread { filter.update_unscented(m, s) } else { filter.update(m) }.unwrap(); }
            let last = all[28].date();
            assert!(filter.state().date == last && filter.state().position().distance(real.propagate(last).unwrap().position()) < 0.5);
            assert_eq!((filter.values().len(), filter.covariance().len()), (6, 6));
        }
    }
}
