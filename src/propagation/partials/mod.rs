//! State transition matrix and derivatives with respect to parameters of the forces, integrated along with the orbit.
//!
//! They follow the steps chosen for the orbit alone, as in Orekit, so asking for them does not change the orbit.
pub(crate) mod air;
mod beside;
mod forces;
pub(crate) mod pointing;
mod whole;
pub(crate) use whole::consistent;
pub use whole::{propagate_from_partials, Beginning, Burner};
pub(crate) use beside::Varied;
pub(super) use forces::Along;
pub(crate) use forces::of_force;
use forces::Partials;

use super::{integrate, Action, Event, Failure, Forces, Maneuvers, Motion, Occurrence, Outcome, Problem, Seen, Source, State, Steps, Sunlight, Variables, Work};
use crate::bodies::{Body, Moment};
use crate::errors::{Error, Hipparchus, Orekit};
use crate::events::{Limit, Path, Watching};
use crate::forces::{Force, Ground, More, Satellite};
use crate::frames::dual::Timed;
use crate::lof::Number;
use crate::math::gradient::{Gradient, Triple};
use crate::math::matrix::{Matrix6, IDENTITY};
use crate::math::{Rotation, Vector3};
use crate::time::Epoch;

/// How many parameters matrices can have a column for.
pub const MOST_PARAMETERS: usize = whole::MOST - 1;

/// A parameter to differentiate with respect to.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Parameter {
    /// Of the central body: of the Newtonian attraction, the gravity field, the tides and relativity together.
    CentralAttraction,
    DragCoefficient,
    ReflectionCoefficient,
    /// Factors for all drag and for all pressure of light on the satellite.
    DragFactor, LightFactor,
    /// Share of the light that a satellite absorbs.
    Absorption,
    /// Gravitational coefficient of another body.
    Attraction(Body),
    /// Gravitational coefficient of the pull with this number, for [`super::Pull::Absolute`] and [`super::Pull::Relative`].
    Pull(usize),
    /// Thrust (N) of the burn with this number, for a constant rate of change of the mass.
    Thrust(usize),
    /// Rate of change of the mass (kg/s) of the burn with this number. It changes the motion only by the mass, so that matrices without the mass have zeros for it.
    Flow(usize),
    /// Parameter `k`, in Orekit's order, of the less common force with this number alone.
    Own { force: usize, k: usize },
    /// When an engine burns. As in Orekit, the start and the stop cannot be combined with the middle and the duration for one engine. Not
    /// for [`propagate_with_partials`].
    Timing(Burner, Limit),
    /// Date of the start, on which the attraction of other bodies depends since they move. If it is one of the parameters, all derivatives are
    /// those of Orekit's `EpochDerivativesEquations`: of the Cartesian state whatever the variables, and without the jumps at the
    /// edges of the Earth's shadow.
    Epoch,
    /// The mass at each date, for the accelerations alone. A propagation has no column for it, but orbit determination needs it to follow the mass.
    Mass,
}

/// Derivatives at one date: how the variables that are integrated change with the start and with the parameters.
#[derive(Clone, Copy, Debug)]
pub struct Tangent<'a>(&'a [f64]);

impl Tangent<'_> {
    /// One row for each variable, one column for each starting value.
    pub fn matrix(&self) -> Matrix6 { std::array::from_fn(|i| std::array::from_fn(|j| self.0[6 * i + j])) }
    /// Derivative with respect to parameter `k`.
    pub fn column(&self, k: usize) -> [f64; 6] { std::array::from_fn(|i| self.0[36 + 6 * k + i]) }
}

/// Orbit, then the matrix by rows, then the columns of the parameters.
///
/// In orbit determination with engines, how the mass changes with the starting values and the parameters comes last. `mass` is then the number of
/// [`Parameter::Mass`], the last one, which has no column.
struct Variation<'a, 'w, const P: usize = 16> { motion: Motion<'a, 'w>, partials: Partials<'a, P>, epoch: bool, mass: Option<usize>,
    /// See [`shown`] and [`Problem::overdue`].
    shown: Vec<bool>, overdue: bool }

impl<'a, 'w, const P: usize> Variation<'a, 'w, P> {
    fn new(motion: Motion<'a, 'w>, parameters: &'a [Parameter]) -> Self {
        Self { partials: Partials::new(parameters, motion.free.is_some()), motion, epoch: parameters.contains(&Parameter::Epoch), mass: parameters.iter().position(|&p| p == Parameter::Mass), shown: Vec::new(), overdue: false }
    }
}

const fn size(parameters: usize) -> usize { 7 + 36 + 6 * parameters }
/// The same with the changes of the mass.
const fn full_size(parameters: usize) -> usize { size(parameters) + 6 + parameters }
/// Where the changes of the mass start.
const fn tail(size: usize) -> usize { 43 + 6 * ((size - full_size(0)) / 7) }

/// Where the matrix and each parameter start, and how many columns they have.
fn columns(end: usize) -> impl Iterator<Item = (usize, usize)> { std::iter::once((7, 6)).chain((43..end).step_by(6).map(|c| (c, 1))) }

fn orbit(y: &[f64]) -> &State { y.first_chunk().expect("the orbit comes first") }

impl Motion<'_, '_> {
    /// Goes no further where the derivatives of the forces cannot.
    fn ends_with<const P: usize>(&mut self, partials: &mut Partials<P>) {
        if !partials.inside { return; }
        self.left_range = true;
        if self.reason.is_none() { self.reason = partials.why.take(); }
    }
}

impl<const N: usize, const P: usize> Problem<N> for Variation<'_, '_, P> {
    const CONTROLLED: usize = 7;
    fn slope(&mut self, t: f64, y: &[f64; N]) -> [f64; N] {
        self.partials.reset();
        let motion = self.motion.slope_along(t, orbit(y), &mut self.partials);
        self.motion.ends_with(&mut self.partials);
        if self.motion.free.is_some_and(|free| free.undifferentiable(Vector3::new(y[0], y[1], y[2]), self.partials.whole)) { self.motion.leaves(no_direction()); }
        let mut slope = [0.0; N];
        slope[..7].copy_from_slice(&motion);
        let factor = &self.partials.factor;
        let (matrix, columns) = slope[7..].split_at_mut(36);
        let (m, c) = y[7..].split_at(36);
        multiply::<6>(factor, m, matrix);
        if let Some(mass) = self.mass {
            let ((c, m), by_mass) = (c.split_at(tail(N) - 43), self.partials.columns[mass]);
            let (columns, flow) = columns.split_at_mut(tail(N) - 43);
            for i in 0..3 { for j in 0..6 { matrix[6 * (3 + i) + j] += by_mass[i] * m[j]; } }
            for k in 0..mass {
                let (part, extra) = (6 * k..6 * k + 6, self.partials.columns[k]);
                let slope = &mut columns[part.clone()];
                multiply::<1>(factor, &c[part], slope);
                for i in 0..3 { slope[3 + i] = slope[3 + i] + by_mass[i] * m[6 + k] + extra[i]; }
                flow[6 + k] = self.partials.flow[k];
            }
            return slope;
        }
        for ((c, slope), extra) in c.chunks_exact(6).zip(columns.chunks_exact_mut(6)).zip(&self.partials.columns) {
            if self.epoch {
                slope[..3].copy_from_slice(&c[3..]);
                for i in 0..3 { slope[3 + i] = (0..6).fold(extra[i], |sum, k| sum + factor[i][k] * c[k]); }
                continue;
            }
            multiply::<1>(factor, c, slope);
            for i in 0..3 { slope[3 + i] += extra[i]; }
        }
        slope
    }
    fn events(&self) -> Vec<Event> { self.motion.events() }
    fn switch(&mut self, event: usize, t: f64, y: &[f64; N]) -> f64 { self.motion.switch(event, t, orbit(y)) }
    fn max_check(&mut self, event: usize, t: f64, y: &[f64; N]) -> Option<f64> { self.motion.max_check(event, t, orbit(y)) }
    fn sign(&mut self, event: usize, t: f64, y: &[f64; N]) -> Option<f64> { self.motion.sign(event, t, orbit(y)) }
    fn exact(&mut self, event: usize, t: f64) -> Option<f64> { self.motion.exact(event, t) }
    fn show(&mut self, slope: impl FnOnce() -> [f64; N]) { self.motion.show(|| *orbit(&slope())) }
    fn respond(&mut self, event: &Occurrence, y: &[f64; N], action: Action) -> Action { self.motion.respond(event, orbit(y), action) }
    fn meets(&mut self, slope: impl FnOnce() -> [f64; N]) { if !self.epoch && self.motion.has_watchers() { self.motion.slope = *orbit(&slope()); } }
    /// The derivatives change at the edges of shadows, and where engines start or stop by the state. They go on as they were through an impulse, as in
    /// Orekit, though its direction may depend on the state.
    fn restart(&mut self, event: &Occurrence, y: &[f64; N]) -> (f64, [f64; N]) {
        let crossing = if self.epoch { None } else { self.motion.crossed(event.event, event.t, orbit(y)) };
        let (mut t, state) = self.motion.restart(event, orbit(y));
        let mut y = *y;
        y[..7].copy_from_slice(&state);
        if let Some(crossing) = crossing {
            let (date, jump) = self.motion.corrected(&crossing, t, &state);
            t = date;
            let old = y;
            let tail = if self.mass.is_some() { tail(N) } else { N };
            for (from, width) in columns(tail) { add_jump(&jump, 3, &old[from..], width, &mut y[from..]); }
            for (mass, (from, width)) in y[tail..].iter_mut().zip((0..6).map(|j| (7 + j, 6)).chain((43..tail).step_by(6).map(|c| (c, 1)))) {
                *mass += (0..6).fold(0.0, |sum, k| sum + jump.0[3] * jump.1[k] * old[from + k * width]);
            }
        }
        (t, y)
    }
    fn every_point(&self) -> bool { self.motion.every_point() }
    fn doubts(&mut self, y: &[f64; N]) -> bool { self.motion.doubts(orbit(y)) }
    fn may_refuse(&self) -> bool { self.motion.may_refuse() }
    fn shows_end(&self, wanted: usize) -> bool { self.shown.get(wanted) == Some(&true) }
    fn overdue(&self) -> bool { self.overdue }
}

impl Motion<'_, '_> {
    /// The edge of a shadow, or the start or stop of an engine, that is met at an event: the first one of all forces whose function has the same value there, as in Orekit.
    /// Must be asked before [`Problem::restart`], after which filters around detectors answer otherwise.
    fn crossed(&mut self, event: usize, t: f64, y: &State) -> Option<Crossing> {
        let watching = self.watching.as_ref().map_or(0, |w| w.len());
        // the plane where a motion without a central body ends is none of them
        let plane = self.free.is_some_and(|f| f.stop.is_some()) as usize;
        let first = self.forces.maneuvers.map_or(0, |m| m.impulses.len()) + watching + plane;
        let events = Problem::events(self);
        let all: Vec<usize> = (first..events.len().min(self.guided_from)).filter(|&i| match self.source(i - watching) {
            Source::Sunlight(_) => true,
            Source::More(more, i, k) => match &more.forces[i] { Force::Light(_) | Force::Solar(_) => true, Force::Engine(e) => e.follows_state(k), _ => false },
            _ => false,
        }).collect();
        if !all.contains(&event) { return None; }
        for &i in &all { if let Source::More(_, i, k) = self.source(i - watching) && let Some(w) = &mut self.watchers[i] { w.stand(k); } }
        let g = self.switch(event, t, y);
        let date = self.start.shifted(t);
        // without an orbit, a satellite moves on with its velocity as it is
        let (at, free) = (if self.free.is_some() { *y } else { self.variables.to_cartesian(y, self.forces.mu).ok()? }, self.free.is_some());
        let (p, v) = (Vector3::new(at[0], at[1], at[2]), Vector3::new(at[3], at[4], at[5]));
        let s = Satellite { date, p, v: if free { v } else { v.scale(coasting(p, v, self.forces.mu)) }, mass: at[6], attitude: Rotation::IDENTITY, seen: self.forces.seen.as_ref() };
        all.into_iter().find_map(|i| {
            let edge = match self.source(i - watching) {
                // Orekit takes the position in its own frame for one that turns with the Earth, so that its value is another one (F233)
                Source::Sunlight(_) if free => None,
                Source::Sunlight(k) => self.forces.edge(k, &s, &mut self.work),
                Source::More(more, i, k) => match &more.forces[i] {
                    Force::Engine(_) => return self.switched(i, k, date, y, g),
                    force => force.edge(k, &s, &Ground::plain(more.scene.earth, self.forces.spin_for(more, force.turns(), date, &mut self.work))),
                },
                _ => None,
            }?;
            let [x, y, z, rate] = edge.d;
            ((edge.v - g).abs() < SAME).then_some(Crossing { threshold: events[i].threshold, gradient: [x, y, z, 0.0, 0.0, 0.0], rate })
        })
    }

    /// The same for detector `k` of the engine with number `i`, if its value with derivatives is `g`. Orekit has some detectors only for plain numbers. Then it divides by a rate of zero, and all
    /// derivatives are no numbers from there on: these are refused, except where matrices go along as numbers beside the motion, which goes on ([`Motion::blind`]).
    fn switched(&mut self, i: usize, k: usize, date: Epoch, y: &State, g: f64) -> Option<Crossing> {
        let (forward, slope) = (self.forward, self.slope);
        let ((at, a), orbit) = (self.cartesian(y)?, if self.free.is_some() { None } else { Some(self.orbit(y, Some(&slope))) });
        let place = match &orbit {
            Some(orbit) => orbit.as_ref().and_then(|o| Some([o.position, o.velocity, o.acceleration().ok()?])),
            None => Some([Vector3::new(y[0], y[1], y[2]), Vector3::new(y[3], y[4], y[5]), Vector3::new(slope[3], slope[4], slope[5])]),
        };
        let paths = place.and_then(|place| Some([Path::known(orbit.as_ref().and_then(Option::as_ref), date, place)?, Path::varying(orbit.is_some().then_some(self.forces.mu), date, place, forward)?]));
        let (Some([known, varying]), Some(w)) = (paths, &mut self.watchers[i]) else { self.left_range = true; return None };
        // not a number is never the same
        if !((w.varying(k, date, &at, a, &known).v - g).abs() < SAME) { return None; }
        let (threshold, [x, y, z, u, v, w, time]) = (w.threshold(k), w.varying(k, date, &at, a, &varying).d);
        let (gradient, rate) = ([x, y, z, u, v, w], if forward { time } else { -time });
        if !self.blind && gradient.iter().any(|d| !(d * (1.0 / rate)).is_finite()) && !self.is_orbitless() { (self.underivable, self.left_range) = (true, true); }
        Some(Crossing { threshold, gradient, rate })
    }

    /// Ends the propagation at such an edge if there is a central attraction without an orbit, for which Orekit asks there.
    fn is_orbitless(&mut self) -> bool {
        let asks = self.free.is_some_and(|f| f.central.is_some());
        if asks { self.leaves(Orekit::UndefinedOrbit.into()); }
        asks
    }

    /// When a propagation goes on after such an edge, since Orekit goes on from the date, and [`Self::jump`] there.
    fn corrected(&mut self, crossing: &Crossing, t: f64, state: &State) -> (f64, ([f64; 4], [f64; 6])) {
        self.is_orbitless();
        let date = self.start.shifted(t);
        (date.since(self.start), self.jump(crossing, date, state).unwrap_or(([0.0; 4], [0.0; 6])))
    }

    /// What happens to the derivatives where a shadow ends or an engine starts or stops, since a change of the start also changes when
    /// that is: the change of the acceleration and of the flow of propellant, and how much sooner the edge comes for a change of the state (s/m and s^2/m).
    ///
    /// Orekit takes the first over twice the accuracy of the date on both sides, so it is not zero though the force has no
    /// jump there.
    fn jump(&mut self, &Crossing { threshold, gradient, rate }: &Crossing, date: Epoch, y: &State) -> Option<([f64; 4], [f64; 6])> {
        let (forces, free) = (self.forces, self.free);
        let y = if free.is_some() { *y } else { self.variables.to_cartesian(y, forces.mu).ok()? };
        let (p, v) = (Vector3::new(y[0], y[1], y[2]), Vector3::new(y[3], y[4], y[5]));
        let twice = threshold * 2.0;
        let dt = if self.forward { -twice } else { twice };
        self.work.with_rate = true;
        let [before, after] = [dt, -dt].map(|dt| {
            let p = p + v.scale(dt);
            let (date, y) = (date.shifted(dt), [p.x, p.y, p.z, v.x, v.y, v.z, y[6]]);
            match free { None => forces.derivative_along(date, &y, &mut self.work, &mut ()), Some(f) => f.derivative_along(date, &y, &mut self.work, &mut ()) }
        });
        self.work.with_rate = false;
        Some((std::array::from_fn(|i| after[3 + i] - before[3 + i]), gradient.map(|d| d * (1.0 / rate))))
    }
}

/// How a function changes with the state and with time where its sign changes, which ends a shadow or a burn, and how exactly the date of that is known (s).
struct Crossing { threshold: f64, gradient: [f64; 6], rate: f64 }

/// How close to each other the plain value of a function and the one with derivatives must be for Orekit to take them for the same function.
const SAME: f64 = 1.0e-11;

/// Adds what [`Motion::jump`] does to `width` columns of derivatives, for the first `rows` rows after the position.
fn add_jump((jump, gradient): &([f64; 4], [f64; 6]), rows: usize, old: &[f64], width: usize, out: &mut [f64]) {
    for (i, jump) in jump[..rows].iter().enumerate() {
        for j in 0..width { out[(3 + i) * width + j] += (0..6).fold(0.0, |sum, k| sum + jump * gradient[k] * old[k * width + j]); }
    }
}

impl Maneuvers<'_> {
    /// Whether Orekit's derivatives of the attitudes during thrust are known in a frame.
    pub(crate) fn differentiable(&self, seen: &Seen) -> bool { self.burns.iter().filter_map(|b| b.attitude.as_ref()).all(|law| seen.differentiable(law)) }
}

/// Derivative of the Lagrange coefficient g at the start of a motion along a Kepler orbit. It is 1 but for rounding, and Orekit multiplies the velocity by it to find
/// how fast a satellite meets the edge of a shadow.
fn coasting(p: Vector3, v: Vector3, mu: f64) -> f64 {
    let whole = Gradient::<1>::constant;
    let dt = Gradient { v: 0.0, d: [1.0] };
    let (p, v, mu) = (Triple::<Gradient<1>>::from(p), Triple::from(v), whole(mu));
    let r = p.norm();
    let twice: Gradient<1> = r * v.norm_sq() / mu;
    let a = r / (-twice + whole(2.0));
    let sigma = p.dot(v) / mu.sqrt();
    let c = -(r / a) + Gradient::ONE;
    let size = if a.v >= 0.0 { a } else { -a };
    let s = sigma / size.sqrt();
    let mean = (mu / (size * size * size)).sqrt() * dt;
    // nothing has moved yet, but Newton's method goes on until the derivatives no longer change either
    let elliptic = a.v >= 0.0;
    let mut x = if elliptic { mean } else { mean.sinh_cosh().0 };
    for _ in 0..50 {
        let (f, slope) = if elliptic {
            let (sine, cosine) = x.sin_cos();
            (x + s * (-cosine + Gradient::ONE) - c * sine - mean, s * sine - c * cosine + Gradient::ONE)
        } else {
            let cosine = (x * x + Gradient::ONE).sqrt();
            (x.asinh() + s * (-cosine + Gradient::ONE) - c * x + mean, cosine.inverse() - s * x / cosine - c)
        };
        let step = f / slope;
        x = x - step;
        if step.v.abs() + step.d[0].abs() <= 1.0e-10 || step.d[0].abs() <= (x.d[0] * 1.0e-13).abs() { break; }
    }
    let (sine, cosine) = if elliptic { x.sin_cos() } else { x.asinh().sinh_cosh() };
    let less = -cosine + Gradient::ONE;
    (a * sigma / mu.sqrt() * less + r * (size / mu).sqrt() * sine).d[0]
}

impl Forces<'_> {
    /// See [`Force::edge`].
    fn edge(&self, k: usize, s: &Satellite, work: &mut Work) -> Option<Gradient<4>> {
        let (light, ephemeris, earth) = self.sunlight.as_ref()?;
        let spin = self.to_earth_fixed(earth, s.date, work);
        let (sun, moving) = ephemeris.varied(Body::Sun, Moment::new(s.date));
        let satellite = Triple::moving(s.p, [Vector3::PLUS_I, Vector3::PLUS_J, Vector3::PLUS_K], s.v);
        Some(Sunlight::switch(k, &light.angles_of(satellite.seen_in(&spin), Triple::moving(sun, [Vector3::ZERO; 3], moving).seen_in(&spin))))
    }

    /// Whether Orekit's derivatives are known here. In a tree the edge of a shadow would need changes of frame with derivatives by the date, and the less common forces are missing.
    fn differentiable(&self) -> bool {
        self.more.is_none_or(More::differentiable) && self.seen.filter(|seen| seen.in_tree()).is_none_or(|seen| self.more.is_none() && self.sunlight.is_none()
            && self.maneuvers.is_none_or(|m| m.differentiable(&seen)))
    }
}

/// Orbit, then the matrix by rows, then the derivatives with respect to the date of the start.
pub(super) struct EpochVariation<'a, 'w> {
    pub motion: Motion<'a, 'w>,
    partials: Partials<'a>,
    centre: Option<(crate::ellipsoid::Ellipsoid, &'a crate::frames::Earth)>,
}

impl<'a, 'w> EpochVariation<'a, 'w> {
    pub fn new(motion: Motion<'a, 'w>) -> Self {
        let centre = motion.free.and_then(|f| f.centre());
        Self { motion, partials: Partials::new(&[], true).whole(), centre }
    }
}

impl Problem<49> for EpochVariation<'_, '_> {
    const CONTROLLED: usize = 7;
    fn slope(&mut self, t: f64, y: &[f64; 49]) -> [f64; 49] {
        // If a previous stage gave infinite drag, NumericalTimeDerivativesEquations multiplied it by zero
        // in the position rows too. The next stage then has no position and NRLMSISE00.densu throws
        // before the error estimate (distinct from an infinity at the last stage, F290).
        if matches!(self.motion.forces.drag.as_ref().map(|d| &d.atmosphere), Some(crate::atmosphere::Atmosphere::Nrlmsise00(_) | crate::atmosphere::Atmosphere::Nrlmsise00By(..))) && y[3..6].iter().any(|v| v.is_infinite()) {
            self.motion.leaves(Orekit::InfiniteNrlmsise00Density.into());
            return [f64::NAN; 49];
        }
        self.partials.reset();
        let motion = self.motion.slope_along(t, orbit(y), &mut self.partials);
        self.motion.ends_with(&mut self.partials);
        if self.motion.free.is_some_and(|free| free.undifferentiable(Vector3::new(y[0], y[1], y[2]), self.partials.whole)) { self.motion.leaves(no_direction()); }
        if let Some((shape, earth)) = self.centre {
            let satellite = crate::attitude::State { position: Vector3::new(y[0], y[1], y[2]), velocity: Vector3::new(y[3], y[4], y[5]), acceleration: Vector3::new(motion[3], motion[4], motion[5]) };
            let spin = self.motion.forces.to_earth_fixed(earth, self.motion.start.shifted(t), &mut self.motion.work);
            if let Err(why) = super::free::has_rates(shape, satellite, spin) {
                self.motion.leaves(why);
                return [f64::NAN; 49];
            }
        }
        let mut slope = [0.0; 49];
        slope[..7].copy_from_slice(&motion);
        multiply::<6>(&self.partials.factor, &y[7..], &mut slope[7..]);
        let c = &y[43..];
        slope[43..46].copy_from_slice(&c[3..]);
        for i in 0..3 { slope[46 + i] = (0..6).fold(self.partials.epoch[i], |sum, k| sum + self.partials.factor[i][k] * c[k]); }
        slope
    }
    fn doubts(&mut self, y: &[f64; 49]) -> bool { self.motion.doubts(orbit(y)) }
    fn every_point(&self) -> bool { self.centre.is_some() }
    fn may_refuse(&self) -> bool { self.motion.may_refuse() }
    fn events(&self) -> Vec<Event> { self.motion.events() }
    fn switch(&mut self, event: usize, t: f64, y: &[f64; 49]) -> f64 { self.motion.switch(event, t, orbit(y)) }
    fn max_check(&mut self, event: usize, t: f64, y: &[f64; 49]) -> Option<f64> { self.motion.max_check(event, t, orbit(y)) }
    fn sign(&mut self, event: usize, t: f64, y: &[f64; 49]) -> Option<f64> { self.motion.sign(event, t, orbit(y)) }
    fn exact(&mut self, event: usize, t: f64) -> Option<f64> { self.motion.exact(event, t) }
    fn respond(&mut self, event: &Occurrence, y: &[f64; 49], action: Action) -> Action { self.motion.respond(event, orbit(y), action) }
    /// Orekit does not correct these derivatives after an event.
    fn restart(&mut self, event: &Occurrence, y: &[f64; 49]) -> (f64, [f64; 49]) {
        let (t, state) = self.motion.restart(event, orbit(y));
        let mut y = *y;
        y[..7].copy_from_slice(&state);
        (t, y)
    }
}

/// Rate of change of `W` columns of derivatives, given those of the acceleration.
#[inline(always)]
pub(super) fn multiply<const W: usize>(factor: &[[f64; 6]; 3], x: &[f64], out: &mut [f64]) {
    let (x, out) = (&x[..6 * W], &mut out[..6 * W]);
    out[..3 * W].copy_from_slice(&x[3 * W..]);
    for (f, out) in factor.iter().zip(out[3 * W..].chunks_exact_mut(W)) {
        let mut sum = [0.0; W];
        for j in 0..W { sum[j] = f[0] * x[j]; }
        for k in 1..6 { for j in 0..W { sum[j] += f[k] * x[k * W + j]; } }
        out.copy_from_slice(&sum);
    }
}

/// [`super::propagate`] with derivatives. `first` holds those of the Cartesian state at the start with respect to the
/// starting values wanted: the inverse of [`Variables::jacobian`] for those of the variables themselves. `output` also gets the derivatives, as
/// does `last` at the end. At most [`MOST_PARAMETERS`].
#[allow(clippy::too_many_arguments)]
pub fn propagate_with_partials(forces: &Forces, variables: Variables, start: Epoch, state: &State, first: &Matrix6, parameters: &[Parameter],
    end: Epoch, steps: &Steps<7>, wanted: &[Epoch], output: impl FnMut(usize, &State, Tangent), last: impl FnOnce(&State, Tangent)) -> Result<Outcome<7>, Failure> {
    propagate_watching_with_partials(forces, variables, start, state, first, parameters, end, steps, wanted, output, last, None)
}

/// The same while detectors look for events, as in [`super::propagate_watching`]. The parameters must not be dates of burns then.
#[allow(clippy::too_many_arguments)]
pub fn propagate_watching_with_partials<'a>(forces: &'a Forces<'a>, variables: Variables, start: Epoch, state: &State, first: &Matrix6, parameters: &'a [Parameter],
    end: Epoch, steps: &Steps<7>, wanted: &[Epoch], output: impl FnMut(usize, &State, Tangent), last: impl FnOnce(&State, Tangent), mut watching: Option<&mut Watching<'a>>) -> Result<Outcome<7>, Failure> {
    // the motion of the bodies is that in GCRF
    let still = !forces.seen.is_some_and(|seen| seen.in_tree()) || !parameters.contains(&Parameter::Epoch);
    if !forces.differentiable() || !still { return Err(Failure::NoDerivatives); }
    if timed(parameters) {
        if watching.is_some() { return Err(Failure::NoDerivatives); }
        let first = Beginning::of_cartesian(variables.jacobian(state, forces.mu)?, first, parameters.len());
        let mut output = output;
        return propagate_from_partials(forces, variables, start, state, &first, parameters, end, steps, wanted, |i, y, t| output(i, y, Tangent(t)), |y, t| last(y, Tangent(t)));
    }
    let wanted: Vec<f64> = wanted.iter().map(|d| d.since(start)).collect();
    let forward = end >= start;
    if let Some(w) = &mut watching { w.begin(forces.mu, start, forward); }
    let mut motion = Motion::new(forces, variables, start, forward, watching)?;
    motion.begin(state);
    run_sized(motion, state, first, parameters, end.since(start), steps, &wanted, None, output, last)
}

/// Initial Cartesian state transition matrix as Orekit's `QRDecomposition(I).solve(I)` produces it: +1 on the diagonal and -0 off it.
const INITIAL_STM: Matrix6 = {
    let mut m = [[-0.0; 6]; 6];
    let mut i = 0;
    while i < 6 { m[i][i] = 1.0; i += 1; }
    m
};

/// The same in Cartesian coordinates from the identity, for fits to states: what is `wanted` at the date of an event comes from before it, as Orekit shows it on the way, and what is wanted before the start from the first step.
#[allow(clippy::too_many_arguments)]
pub(crate) fn pass_with_partials<'a>(forces: &'a Forces<'a>, start: Epoch, state: &State, parameters: &'a [Parameter], end: Epoch, steps: &Steps<7>, wanted: &[Epoch], mut output: impl FnMut(usize, &State, Tangent), mut watching: Option<&mut Watching<'a>>) -> Result<(), Failure> {
    if timed(parameters) {
        if watching.is_some() { return Err(Failure::NoDerivatives); }
        let first = Beginning::of_cartesian(IDENTITY, &INITIAL_STM, parameters.len());
        return whole::pass(true, forces, Variables::Cartesian, start, state, &first, parameters, end, steps, wanted, |i, y, t| output(i, y, Tangent(t)), |_, _| {}).map(|_| ());
    }
    if !forces.differentiable() { return Err(Failure::NoDerivatives); }
    let seconds: Vec<f64> = wanted.iter().map(|d| d.since(start)).collect();
    let shown = shown(start, wanted, &seconds, true);
    if let Some(w) = &mut watching { w.begin(forces.mu, start, end >= start); }
    let mut motion = Motion::new(forces, Variables::Cartesian, start, end >= start, watching)?;
    motion.begin(state);
    run_sized(motion, state, &INITIAL_STM, parameters, end.since(start), steps, &seconds, Some(shown), output, |_, _| {}).map(|_| ())
}

/// The same for a motion without a central body.
#[allow(clippy::too_many_arguments)]
pub(super) fn run_free<'a>(motion: Motion<'a, '_>, state: &State, parameters: &'a [Parameter], span: f64, steps: &Steps<7>, wanted: &[Epoch],
    output: impl FnMut(usize, &State, Tangent), last: impl FnOnce(&State, Tangent)) -> Result<Outcome<7>, Failure> {
    let wanted: Vec<f64> = wanted.iter().map(|d| d.since(motion.start)).collect();
    run_sized(motion, state, &IDENTITY, parameters, span, steps, &wanted, None, output, last)
}

#[allow(clippy::too_many_arguments)]
fn run_sized<'a>(motion: Motion<'a, '_>, state: &State, first: &Matrix6, parameters: &'a [Parameter], span: f64, steps: &Steps<7>, wanted: &[f64], fits: Option<Vec<bool>>,
    output: impl FnMut(usize, &State, Tangent), last: impl FnOnce(&State, Tangent)) -> Result<Outcome<7>, Failure> {
    let (overdue, shown) = (fits.is_some(), fits.unwrap_or_default());
    if parameters.len() > 16 {
        let variation = Variation::<MOST_PARAMETERS> { shown, overdue, ..Variation::new(motion, parameters) };
        return if parameters.len() <= 32 { run::<{ size(32) }, _>(variation, state, first, span, steps, wanted, output, last) }
            else if parameters.len() <= MOST_PARAMETERS { run::<{ size(MOST_PARAMETERS) }, _>(variation, state, first, span, steps, wanted, output, last) } else { Err(Failure::TooManyParameters) };
    }
    let variation = Variation::<16> { shown, overdue, ..Variation::new(motion, parameters) };
    // the number of parameters is rounded up to one of a few sizes; the columns left over stay zero
    match parameters.len() {
        0 => run::<{ size(0) }, _>(variation, state, first, span, steps, wanted, output, last),
        1 => run::<{ size(1) }, _>(variation, state, first, span, steps, wanted, output, last),
        2 => run::<{ size(2) }, _>(variation, state, first, span, steps, wanted, output, last),
        3 | 4 => run::<{ size(4) }, _>(variation, state, first, span, steps, wanted, output, last),
        5..=8 => run::<{ size(8) }, _>(variation, state, first, span, steps, wanted, output, last),
        _ => run::<{ size(16) }, _>(variation, state, first, span, steps, wanted, output, last),
    }
}

#[allow(clippy::too_many_arguments)]
fn run<const N: usize, const P: usize>(mut variation: Variation<P>, state: &State, first: &Matrix6, end: f64, steps: &Steps<7>, wanted: &[f64],
    mut output: impl FnMut(usize, &State, Tangent), last: impl FnOnce(&State, Tangent)) -> Result<Outcome<7>, Failure> {
    // Cartesian derivatives are integrated whatever the variables
    let (variables, mu, epoch) = (variation.motion.variables, variation.motion.forces.mu, variation.epoch);
    let mut outside = None;
    let outcome = integrate(&mut variation, &with_derivatives(state, first), end, &widened::<N>(steps), wanted, |i, y, _| match in_variables(variables, mu, epoch, y) {
        Ok(y) => output(i, orbit(&y), Tangent(&y[7..])),
        Err(why) => { outside.get_or_insert(why); }
    });
    if let Some(why) = outside { return Err(why.into()); }
    if let Some(failure) = variation.motion.failure(&outcome) { return Err(failure); }
    let Outcome { t, y, slope, calls, events, changes } = outcome?;
    if let Some(w) = &mut variation.motion.watching { w.end(t); }
    let y = in_variables(variables, mu, epoch, &y)?;
    last(orbit(&y), Tangent(&y[7..]));
    Ok(Outcome { t, y: *orbit(&y), slope: *orbit(&slope), calls, events, changes: changes.iter().map(|(e, y)| (*e, *orbit(y))).collect() })
}

/// Values and their rates of change: position, velocity and mass, and the derivatives.
pub(crate) struct Snapshot<'a> { pub state: &'a State, pub slope: &'a State, pub tangent: Tangent<'a>, pub tangent_slope: Tangent<'a> }

/// Which of the dates `wanted`, so many seconds after the start, Orekit shows from before an event at the same number of seconds: it compares dates, which are more accurate than the seconds.
fn shown(start: Epoch, wanted: &[Epoch], seconds: &[f64], onward: bool) -> Vec<bool> {
    wanted.iter().zip(seconds).map(|(&date, &t)| { let there = start.shifted(t); if onward { date <= there } else { date >= there } }).collect()
}

/// An orbit in Cartesian coordinates with its derivatives, which can be followed in several parts.
struct Course<'a, const N: usize> { forces: &'a Forces<'a>, parameters: &'a [Parameter], limits: Steps<N>, date: Epoch, y: [f64; N], slope: [f64; N] }

impl<'a, const N: usize> Course<'a, N> {
    fn new(forces: &'a Forces<'a>, parameters: &'a [Parameter], date: Epoch, state: &State, steps: &Steps<7>) -> Self {
        Self { forces, parameters, limits: widened(steps), date, y: with_derivatives(state, &INITIAL_STM), slope: [0.0; N] }
    }

    /// Goes on to `end`, starting with the first step anew as Orekit does.
    fn follow(&mut self, end: Epoch, wanted: &[Epoch], mut output: impl FnMut(usize, Epoch, Snapshot)) -> Result<(), Failure> {
        let start = self.date;
        if start == end { return Ok(()); }
        if !self.forces.differentiable() || self.forces.seen.is_some_and(|seen| seen.in_tree()) { return Err(Failure::NoDerivatives); }
        let seconds: Vec<f64> = wanted.iter().map(|d| d.since(start)).collect();
        let forward = end >= start;
        let mut motion = Motion::new(self.forces, Variables::Cartesian, start, forward, None)?;
        motion.begin(orbit(&self.y));
        motion.work.turning = true;
        let mut variation = Variation::<16>::new(motion, self.parameters);
        variation.partials.with_mass = true;
        variation.shown = shown(start, wanted, &seconds, forward);
        let span = end.since(start);
        let outcome = integrate(&mut variation, &self.y, span, &self.limits, &seconds, |i, y, slope| {
            let slope = slope();
            output(i, start.shifted(seconds[i]), Snapshot { state: orbit(y), slope: orbit(&slope), tangent: Tangent(&y[7..]), tangent_slope: Tangent(&slope[7..]) });
        });
        if let Some(failure) = variation.motion.failure(&outcome) { return Err(failure); }
        let Outcome { t, y, slope, .. } = outcome?;
        self.date = if t == span { end } else { start.shifted(t) };
        (self.y, self.slope) = (y, slope);
        Ok(())
    }

    fn reach(mut self, end: Epoch, output: impl FnOnce(Epoch, Snapshot)) -> Result<(), Failure> {
        self.follow(end, &[], |_, _, _| {})?;
        output(self.date, Snapshot { state: orbit(&self.y), slope: orbit(&self.slope), tangent: Tangent(&self.y[7..]), tangent_slope: Tangent(&self.slope[7..]) });
        Ok(())
    }
}

/// Whether dates or durations of burns are among the parameters.
fn timed(parameters: &[Parameter]) -> bool { parameters.iter().any(|p| matches!(p, Parameter::Timing(..))) }

/// The parameters and the mass, if there are engines whose flow may change with a parameter or at the edge of a shadow.
fn with_mass(forces: &Forces, parameters: &[Parameter]) -> Option<Vec<Parameter>> {
    let flows = parameters.iter().any(|p| matches!(p, Parameter::Flow(_)));
    (flows || forces.more.is_some_and(|m| m.burns())).then(|| parameters.iter().copied().chain([Parameter::Mass]).collect())
}

/// The manoeuvres without their impulses, if there are any.
fn burns_alone<'a>(forces: &Forces<'a>) -> Option<Maneuvers<'a>> {
    forces.maneuvers.filter(|m| !m.impulses.is_empty()).map(|m| Maneuvers { impulses: Vec::new(), ..m.clone() })
}

/// Follows an orbit from `start` over all dates `wanted`, for which it goes to `from` first and then to `to`. `output` gets the date by
/// which Orekit calls the state at each of them, and derivatives for the Cartesian state at the start and the parameters.
/// Impulses do nothing on the way to `from`, since Orekit goes there without the events a caller has asked for.
#[allow(clippy::too_many_arguments)]
pub(crate) fn follow(forces: &Forces, parameters: &[Parameter], start: Epoch, state: &State, [from, to]: [Epoch; 2], steps: &Steps<7>, wanted: &[Epoch],
    output: impl FnMut(usize, Epoch, Snapshot)) -> Result<(), Failure> {
    if timed(parameters) || parameters.len() > 8 { return whole::follow(forces, parameters, start, state, &[from, to], steps, Some(wanted), output); }
    if let Some(all) = with_mass(forces, parameters) {
        return match parameters.len() {
            0..=2 => follow_with::<{ full_size(2) }>(forces, &all, start, state, [from, to], steps, wanted, output),
            _ => follow_with::<{ full_size(8) }>(forces, &all, start, state, [from, to], steps, wanted, output),
        };
    }
    match parameters.len() {
        0 => follow_with::<{ size(0) }>(forces, parameters, start, state, [from, to], steps, wanted, output),
        1 => follow_with::<{ size(1) }>(forces, parameters, start, state, [from, to], steps, wanted, output),
        2 => follow_with::<{ size(2) }>(forces, parameters, start, state, [from, to], steps, wanted, output),
        3 => follow_with::<{ size(3) }>(forces, parameters, start, state, [from, to], steps, wanted, output),
        4 => follow_with::<{ size(4) }>(forces, parameters, start, state, [from, to], steps, wanted, output),
        _ => follow_with::<{ size(8) }>(forces, parameters, start, state, [from, to], steps, wanted, output),
    }
}

#[allow(clippy::too_many_arguments)]
fn follow_with<const N: usize>(forces: &Forces, parameters: &[Parameter], start: Epoch, state: &State, [from, to]: [Epoch; 2], steps: &Steps<7>, wanted: &[Epoch],
    output: impl FnMut(usize, Epoch, Snapshot)) -> Result<(), Failure> {
    let burns = burns_alone(forces);
    let calm = Forces { maneuvers: burns.as_ref().or(forces.maneuvers), ..*forces };
    let mut course = Course::<N>::new(&calm, parameters, start, state, steps);
    course.follow(from, &[], |_, _, _| {})?;
    course.forces = forces;
    course.follow(to, wanted, output)
}

/// Follows an orbit from `start` to `end` and gives `output` the same as [`follow`], for as many parameters. If the dates are equal, the rates are zero.
#[allow(clippy::too_many_arguments)]
pub(crate) fn reach(forces: &Forces, parameters: &[Parameter], start: Epoch, state: &State, end: Epoch, steps: &Steps<7>, output: impl FnOnce(Epoch, Snapshot)) -> Result<(), Failure> {
    if timed(parameters) || parameters.len() > 8 {
        let mut output = Some(output);
        return whole::follow(forces, parameters, start, state, &[end], steps, None, |_, date, at| if let Some(output) = output.take() { output(date, at) });
    }
    if let Some(all) = with_mass(forces, parameters) {
        return match parameters.len() {
            0..=2 => Course::<{ full_size(2) }>::new(forces, &all, start, state, steps).reach(end, output),
            _ => Course::<{ full_size(8) }>::new(forces, &all, start, state, steps).reach(end, output),
        };
    }
    match parameters.len() {
        0 => Course::<{ size(0) }>::new(forces, parameters, start, state, steps).reach(end, output),
        1 => Course::<{ size(1) }>::new(forces, parameters, start, state, steps).reach(end, output),
        2 => Course::<{ size(2) }>::new(forces, parameters, start, state, steps).reach(end, output),
        3 => Course::<{ size(3) }>::new(forces, parameters, start, state, steps).reach(end, output),
        4 => Course::<{ size(4) }>::new(forces, parameters, start, state, steps).reach(end, output),
        _ => Course::<{ size(8) }>::new(forces, parameters, start, state, steps).reach(end, output),
    }
}

/// The state, the matrix and zeros for the parameters.
fn with_derivatives<const N: usize>(state: &State, matrix: &Matrix6) -> [f64; N] {
    let mut y = [0.0; N];
    y[..7].copy_from_slice(state);
    y[7..43].copy_from_slice(matrix.as_flattened());
    // Orekit solves for these zeros with the same equations as for the matrix
    for (i, _) in matrix.iter().enumerate().filter(|(_, row)| row.iter().any(|x| x.is_nan())) { for c in (43 + i..N).step_by(6) { y[c] = f64::NAN; } }
    y
}

/// The derivatives have no tolerances.
pub(super) fn widened<const N: usize>(steps: &Steps<7>) -> Steps<N> {
    let mut limits = Steps { min: steps.min, max: steps.max, absolute: [0.0; N], relative: [0.0; N] };
    limits.absolute[..7].copy_from_slice(&steps.absolute);
    limits.relative[..7].copy_from_slice(&steps.relative);
    limits
}

/// Turns derivatives of Cartesian coordinates into those of the variables, unless they are wanted as they are.
fn in_variables<const N: usize>(variables: Variables, mu: f64, epoch: bool, y: &[f64; N]) -> Result<[f64; N], Error> {
    if epoch || variables == Variables::Cartesian { return Ok(*y); }
    let jacobian = variables.jacobian(orbit(y), mu)?;
    let mut out = *y;
    for (from, width) in columns(N) {
        for (i, row) in jacobian.iter().enumerate() {
            for j in 0..width { out[from + i * width + j] = (0..6).fold(0.0, |sum, k| sum + row[k] * y[from + k * width + j]); }
        }
    }
    Ok(out)
}

/// Where an attitude cannot be differentiated, though there is one.
#[cold]
fn no_direction() -> Error { Hipparchus::CannotNormalizeAZeroNormVector.into() }

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn initial_cartesian_stm_matches_qr_identity() {
        let forces = Forces { mu: 3.986004418e14, ..Forces::default() };
        let state = [7.0e6, 0.0, 0.0, 0.0, 7500.0, 0.0, 1000.0];
        let steps = Steps { min: 1e-3, max: 100.0, absolute: [1e-5; 7], relative: [1e-10; 7] };
        let mut stm = [[0.0; 6]; 6];
        reach(&forces, &[], Epoch::J2000, &state, Epoch::J2000, &steps, |_, snap| {
            stm = snap.tangent.matrix();
        }).unwrap();
        for i in 0..6 {
            for j in 0..6 {
                assert_eq!(stm[i][j].to_bits(), (if i == j { 1.0_f64 } else { -0.0_f64 }).to_bits());
            }
        }
        let many = [Parameter::CentralAttraction; 9];
        let mut stm_many = [[0.0; 6]; 6];
        reach(&forces, &many, Epoch::J2000, &state, Epoch::J2000, &steps, |_, snap| {
            stm_many = snap.tangent.matrix();
        }).unwrap();
        for i in 0..6 {
            for j in 0..6 {
                assert_eq!(stm_many[i][j].to_bits(), (if i == j { 1.0_f64 } else { -0.0_f64 }).to_bits());
            }
        }
    }
}
