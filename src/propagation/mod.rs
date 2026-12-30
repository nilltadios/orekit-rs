//! Numerical orbit propagation in Cartesian coordinates or orbital elements.
pub(crate) mod dp853;
pub(crate) mod events;
mod free;
mod gravity;
mod icgem;
pub mod normalization;
mod maneuvers;
pub(crate) mod observed;
mod ode;
mod partials;
pub(crate) mod sunlight;
mod variables;
pub use events::{Action, Event, Occurrence};
pub use free::{propagate_free, propagate_free_watching, propagate_free_watching_with_epoch, propagate_free_watching_with_partials, propagate_free_with_epoch, propagate_free_with_partials, Arc, Free, Patch, Plane, Pull, Seen, Shooting};
pub use gravity::{Gravity, GravityWork, HessianWork};
pub use icgem::{GravityFile, GravityFormat};
pub(crate) use maneuvers::G0;
pub use maneuvers::{Burn, Cost, Impulse, Maneuvers, Trigger, Watch};
pub(crate) use ode::{classical, integrate_evenly};
pub use ode::{integrate, Failure, Outcome, Problem, Recording, Step, Steps};
pub use partials::{propagate_watching_with_partials, propagate_with_partials, Parameter, Tangent};
pub(crate) use partials::{air, follow, of_force, pointing, reach, Snapshot};
pub use sunlight::Sunlight;
pub use variables::Variables;

use crate::atmosphere::{msis::Seasons, Drag};
use crate::attitude::{self, Guidance, Guide, World};
use crate::bodies::{Body, Ephemeris, Moment};
use crate::events::{Scene, Watching};
use crate::forces::{Force, Ground, More, Satellite};
use crate::frames::{Earth, EopValues, NutationGrid, Spin};
use crate::math::{Rotation, Vector3};
use crate::orbits::cartesian::shifted;
use crate::orbits::Orbit;
use crate::tides::{TideWork, Tides};
use crate::time::Epoch;
use partials::Along;
use std::ops::Add;
use variables::Rates;

/// Forces on the satellite, besides the central attraction. They are added in the order of the fields,
/// with the central attraction last.
#[derive(Clone, Copy, Default)]
pub struct Forces<'a> {
    pub mu: f64,
    /// Earth gravity field.
    pub gravity: Option<(&'a Gravity, &'a Earth)>,
    /// Speeds up the Earth rotation; `None` for results bit-identical to Orekit's exact frames.
    pub grid: Option<&'a NutationGrid>,
    /// Attraction of other bodies, with the gravitational coefficient to use for each.
    pub bodies: Option<(&'a Ephemeris, &'a [(Body, f64)])>,
    /// Schwarzschild term of general relativity.
    pub relativity: bool,
    /// Pressure of sunlight; needs an ephemeris with the Sun and the Earth's orientation.
    pub sunlight: Option<(Sunlight, &'a Ephemeris, &'a Earth)>,
    pub drag: Option<Drag<'a>>,
    pub tides: Option<Tides<'a>>,
    /// Less common forces.
    pub more: Option<&'a More<'a>>,
    pub maneuvers: Option<&'a Maneuvers<'a>>,
    /// The frames of a motion without a central body, which [`Free`] fills in; states are in GCRF otherwise.
    pub seen: Option<Seen<'a>>,
}

/// Work space for one propagation, remembering the last Earth rotation and tides: the last two stages of a step share a date.
#[derive(Default)]
pub struct Work { gravity: GravityWork, last: Option<(Epoch, EopValues, Spin)>, pub(crate) seasons: Seasons, tides: TideWork,
    /// Of the tides on a body in whose frame there is no orbit.
    tides_there: TideWork,
    /// When each engine was on.
    firing: Vec<maneuvers::Firing>,
    /// The same for those among the less common forces, by the number of the force.
    engines: Vec<Option<maneuvers::Firing>>,
    /// Whether attitudes are taken as they come with their rates.
    with_rate: bool,
    /// Whether a satellite was found inside a body that hides the Sun, where Orekit ends a propagation.
    inside: bool,
    /// Whether a force had no answer at all, where Orekit ends a propagation. It goes on with everything else that is no number.
    failed: bool,
    /// The attitude at the date, if laws guide the satellite.
    turned: Option<Rotation> }

/// Position (m), velocity (m/s) and mass (kg). Mass takes part in the step size control, as in Orekit.
pub type State = [f64; 7];

impl Forces<'_> {
    fn to_earth_fixed(&self, earth: &Earth, date: Epoch, work: &mut Work) -> Spin { self.orientation(earth, date, work).1 }

    /// Earth orientation parameters and the change from GCRF to Earth-fixed.
    fn orientation(&self, earth: &Earth, date: Epoch, work: &mut Work) -> (EopValues, Spin) {
        if let Some((d, e, spin)) = work.last && d == date { return (e, spin); }
        let e = earth.eop.at(date);
        let spin = earth.gcrf_to_itrf_with(date, &e, self.grid);
        work.last = Some((date, e, spin));
        (e, spin)
    }

    /// Adds the accelerations of a GCRF state to `a`, one at a time, leaving out the central attraction.
    fn add_accelerations<A: Add<Vector3, Output = A>>(&self, date: Epoch, y: &State, work: &mut Work, along: &mut impl Along, mut a: A) -> A {
        let (p, v) = (Vector3::new(y[0], y[1], y[2]), Vector3::new(y[3], y[4], y[5]));
        if let Some((gravity, earth)) = self.gravity {
            let q = self.to_earth_fixed(earth, date, work).rotation;
            a = a + along.field(gravity, gravity.coefficients(), q, p, &mut work.gravity);
        }
        if let Some((ephemeris, bodies)) = self.bodies {
            let moment = Moment::new(date);
            for &(body, gm) in bodies {
                let at = ephemeris.position(body, moment);
                a = a + third_body(p, at, gm);
                along.third_body(p, Some(body), at, gm, || ephemeris.position_velocity(body, moment).1);
            }
        }
        if self.relativity {
            a = a + relativity(p, v, self.mu);
            along.relativity(p, v, self.mu);
        }
        if let Some((light, ephemeris, earth)) = &self.sunlight {
            let sun = ephemeris.position(Body::Sun, Moment::new(date));
            let q = self.to_earth_fixed(earth, date, work).rotation;
            let angles = light.angles(q.apply(p), q.apply(sun));
            work.inside |= angles.earth.is_nan();
            a = a + light.acceleration(p, sun, &angles, y[6]);
            along.sunlight(light, p, sun, q, y[6]);
        }
        if let Some(drag) = &self.drag {
            let spin = self.to_earth_fixed(drag.earth, date, work);
            let pushed = along.drag(drag, date, [p, v], y[6], &spin, &mut work.seasons);
            work.failed |= pushed.x.is_nan() && drag.refuses(date, spin.position(p), &spin, &mut work.seasons);
            a = a + pushed;
        }
        if let Some(tides) = &self.tides {
            let (e, spin) = self.orientation(tides.earth, date, work);
            tides.update(date, &e, spin.rotation, &mut work.tides);
            for (field, cs) in tides.fields(&work.tides) { a = a + along.field(field, cs, spin.rotation, p, &mut work.gravity); }
        }
        if let Some(more) = self.more {
            let mut s = Satellite { date, p, v, mass: y[6], attitude: Rotation::IDENTITY, seen: self.seen.as_ref() };
            if let Some(q) = work.turned { s.attitude = q; } else if more.oriented() {
                let (law, with_rate) = (&more.scene.attitude, work.with_rate);
                let mut to_earth = || self.to_earth_fixed(more.scene.earth, date, work).rotation;
                s.attitude = if self.seen.is_some() { self.attitude(law, with_rate, date, [p, v], more.scene.earth, work) } else if with_rate { let q = to_earth(); law.rotation_with_rate(p, v, [&|| q; 2]) } else { law.rotation(p, v, to_earth) };
            }
            for (i, force) in more.forces.iter().enumerate() {
                if matches!(force, Force::Engine(_)) && !work.engines.get(i).and_then(Option::as_ref).is_some_and(|f| f.on(date)) { continue; }
                let ground = Ground { earth: more.scene.earth, spin: self.spin_for(more, more.turns_with(force), date, work) };
                let pushed = force.acceleration(&s, &ground, &mut work.seasons);
                // an attitude that is no number gives none anywhere
                work.inside |= pushed.x.is_nan() && force.ends_inside()
                    && (!s.attitude.q0.is_nan() || force.acceleration(&Satellite { attitude: Rotation::IDENTITY, ..s }, &ground, &mut work.seasons).x.is_nan());
                work.failed |= pushed.x.is_nan() && force.fails(&s, &ground, &mut work.seasons);
                a = a + pushed;
                along.more(i, force, &s, &more.scene.attitude, &ground, &mut work.seasons);
            }
        }
        if let Some(m) = self.maneuvers { a = self.add_thrust(m, date, y, work, along, a); }
        a
    }

    /// The change from GCRF to Earth-fixed axes, for forces that need it.
    fn spin_for(&self, more: &More, needed: bool, date: Epoch, work: &mut Work) -> Spin {
        if needed { self.to_earth_fixed(more.scene.earth, date, work) } else { Spin { rotation: Rotation::IDENTITY, rate: Vector3::ZERO } }
    }

    /// Acceleration of a GCRF state by all but the central attraction.
    pub(crate) fn acceleration(&self, date: Epoch, y: &State, work: &mut Work) -> Vector3 { self.add_accelerations(date, y, work, &mut (), Vector3::ZERO) }

    /// Time derivative of a GCRF state.
    fn derivative_along(&self, date: Epoch, y: &State, work: &mut Work, along: &mut impl Along) -> State {
        let a = self.add_accelerations(date, y, work, along, Vector3::ZERO);
        along.central(Vector3::new(y[0], y[1], y[2]), self.mu);
        let r2 = Vector3::new(y[0], y[1], y[2]).norm_sq();
        let k = -self.mu / (r2 * r2.sqrt());
        let a = a + Vector3::new(k * y[0], k * y[1], k * y[2]);
        [y[3], y[4], y[5], a.x, a.y, a.z, self.mass_rate(date, work)]
    }
}

/// Attraction of a body at `body`, less its attraction on the Earth.
fn third_body(p: Vector3, body: Vector3, gm: f64) -> Vector3 {
    let to_body = body - p;
    let (r2_earth, r2) = (body.norm_sq(), to_body.norm_sq());
    Vector3::combine([gm / (r2 * r2.sqrt()), -gm / (r2_earth * r2_earth.sqrt())], [to_body, body])
}

/// Square of the speed of light.
pub(crate) const C2: f64 = 299792458.0 * 299792458.0;

/// Schwarzschild correction (IERS 2010 conventions, equation 10.12, first term).
fn relativity(p: Vector3, v: Vector3, gm: f64) -> Vector3 {
    let r2 = p.norm_sq();
    let r = r2.sqrt();
    Vector3::combine([4.0 * gm / r - v.norm_sq(), 4.0 * p.dot(v)], [p, v]).scale(gm / (r2 * r * C2))
}

/// Why no more numbers come from a motion.
#[derive(Clone, Copy, PartialEq)]
enum Fault {
    /// A force or a detector failed at a state that there was, or there was no state for the answer to an event.
    Force,
    /// There was no state, or no attitude.
    State,
    /// Neither, and Orekit goes on with what is no number.
    Neither,
}

/// One propagation, with times in seconds from its start.
struct Motion<'a, 'w> { forces: &'a Forces<'a>, /// Takes the place of the forces if there is no central body.
    free: Option<&'a Free<'a>>, variables: Variables, start: Epoch, forward: bool, work: Work,
    watching: Option<&'w mut Watching<'a>>,
    /// The events of the less common forces, each by the number of the force and its own number there.
    more: Vec<(usize, usize)>,
    /// What finds them, by the number of the force, if the force does not do so by itself.
    watchers: Vec<Option<Watching<'a>>>,
    /// Whether there are engines, so that the mass matters.
    burns: bool,
    /// Keeps the steps if they are wanted later.
    recording: Option<Recording<7>>,
    /// Set when the elements stopped describing an orbit, or became singular, or when no mass was left.
    left_range: bool,
    /// When each step ends that no event cuts off, if that is wanted, and whether one cuts off the current step.
    ends: Option<Vec<f64>>,
    cut: bool,
    /// Finds the attitude if laws guide the satellite; its events come last, from this number on.
    guide: Option<Guide<'a>>, scene: Option<&'a Scene<'a>>, guided_from: usize,
    /// The same where forces turn the satellite, as they do with matrices: impulses then still take the attitude from the law.
    aside: Option<Guide<'a>>,
    /// Whether the law that nothing asks fails at a date where the state is no number, and whether there was a state after the start.
    unasked: Option<&'a dyn Fn(Epoch, [f64; 6]) -> bool>, tried: bool,
    /// What came first.
    fault: Option<Fault>,
    /// Whether that will only happen at the state after the last one, for which what is beside the motion is still asked.
    foreseen: bool,
    /// The slope of the state that is shown next, for these laws, and the attitude at the latest event.
    slope: State, met: Rotation }

impl<'a, 'w> Motion<'a, 'w> {
    fn new(forces: &'a Forces<'a>, variables: Variables, start: Epoch, forward: bool, watching: Option<&'w mut Watching<'a>>) -> Result<Self, Failure> {
        Self::guided_by(forces.more.and_then(|m| Some((m.guidance.as_deref()?, &m.scene))), forces, variables, start, forward, watching)
    }

    /// With laws that may be others than those of the forces.
    fn guided_by(laws: Option<(&'a Guidance, &'a Scene<'a>)>, forces: &'a Forces<'a>, variables: Variables, start: Epoch, forward: bool, watching: Option<&'w mut Watching<'a>>) -> Result<Self, Failure> {
        let work = Work { firing: forces.maneuvers.map_or(Vec::new(), |m| m.firing(start, forward)), ..Work::default() };
        let mut motion = Self { forces, free: None, variables, start, forward, work, watching, more: Vec::new(), watchers: Vec::new(), burns: forces.maneuvers.is_some(), recording: None, left_range: false, ends: None, cut: false,
            guide: None, scene: laws.map(|l| l.1), guided_from: usize::MAX, aside: None, unasked: None, tried: false, fault: None, foreseen: false, slope: [0.0; 7], met: Rotation::IDENTITY };
        if let Some(more) = forces.more {
            motion.more = more.events();
            motion.watchers = more.watching().map_err(|_| Failure::Singular)?;
            if let Some(seen) = forces.seen { for w in motion.watchers.iter_mut().flatten() { w.within(seen).map_err(|_| Failure::Singular)?; } }
            motion.burns |= more.burns();
        }
        if let Some((plan, scene)) = laws {
            motion.guided_from = Problem::events(&motion).len();
            motion.guide = Some(Guide::new(plan, scene, forces.mu, start, forward).ok_or(Failure::Singular)?);
        }
        if motion.guide.is_none() && forces.maneuvers.is_some_and(Maneuvers::follow_the_satellite) { return Err(Failure::NoAttitude); }
        Ok(motion)
    }

    /// Lets a law turn the satellite for impulses alone.
    fn turned_by(&mut self, (plan, scene): (&'a Guidance, &'a Scene<'a>)) -> Result<(), Failure> {
        self.scene = Some(scene);
        self.aside = Some(Guide::new(plan, scene, self.forces.mu, self.start, self.forward).ok_or(Failure::Singular)?);
        Ok(())
    }
    /// Gets the less common forces ready to start from a state.
    fn begin(&mut self, state: &State) {
        let Some(more) = self.forces.more else { return };
        let (mu, start, forward) = (self.forces.mu, self.start, self.forward);
        let restart = |all: &mut Vec<Option<Watching>>| for w in all.iter_mut().flatten() { w.begin(mu, start, forward); };
        restart(&mut self.watchers);
        if !more.burns() { return; }
        let Some((y, a)) = self.cartesian(state) else { return };
        let (p, v) = (Vector3::new(y[0], y[1], y[2]), Vector3::new(y[3], y[4], y[5]));
        let guided = self.guide.is_some();
        let attitude = if guided { self.attitude(start, state, None) } else { None };
        self.left_range |= guided && attitude.is_none();
        self.work.engines = more.forces.iter().zip(&mut self.watchers).map(|(force, watcher)| {
            let (Force::Engine(e), Some(w)) = (force, watcher) else { return None };
            let on = e.burning(forward, |k, dt| {
                w.turned = attitude.map(|a| a.shifted(dt).rotation);
                if dt == 0.0 { return w.switch(k, 0.0, &y, a); }
                // without an orbit Orekit goes straight on, since it knows no acceleration yet
                let moved = if self.free.is_some() { Some((Vector3::combine([1.0, dt, 0.5 * dt * dt], [p, v, Vector3::ZERO]), Vector3::combine([1.0, dt], [v, Vector3::ZERO]))) } else { shifted(p, v, mu, dt) };
                let Some((p, v)) = moved else { return f64::NAN };
                w.switch(k, dt, &[p.x, p.y, p.z, v.x, v.y, v.z, y[6]], None)
            });
            Some(maneuvers::Firing::starting(start, forward, on))
        }).collect();
        self.left_range |= self.watchers.iter().flatten().any(Watching::broken);
        // Orekit gets the detectors ready again after that
        restart(&mut self.watchers);
    }

    /// Whether the orbit cannot be followed, or a detector had no value somewhere.
    fn lost(&self) -> bool { self.left_range || self.guide.as_ref().is_some_and(|g| g.watching.broken()) || self.watchers.iter().flatten().any(Watching::broken) || self.watching.as_ref().is_some_and(|w| w.broken()) }
    /// Why: there is no state, or there is one and only a force or one of its detectors has no value there.
    fn failure(&self) -> Failure {
        match self.fault {
            Some(Fault::State) => Failure::Singular,
            None if self.left_range && !self.work.inside => Failure::Singular,
            _ => Failure::NoForce,
        }
    }
    fn ends(&mut self, fault: Fault) { self.left_range = true; if self.fault != Some(Fault::Force) { self.fault = Some(fault); } }
}

/// Speeds from about here on have products that are infinite, and then a law that no force asks can fail at numbers too.
const IMMENSE: f64 = 1e60;

impl Motion<'_, '_> {
    /// The state as an orbit, whose elements change at these rates, or else as if only the central body acted.
    fn orbit(&self, y: &State, slope: Option<&State>) -> Option<Orbit> {
        let (first, mu) = (|y: &State| std::array::from_fn(|i| y[i]), self.forces.mu);
        match slope { Some(slope) => Orbit::with_rates(self.variables, first(y), first(slope), mu), None => Orbit::new(self.variables, first(y), mu) }
    }
    /// Lets the laws that guide the satellite, if there are any, look at a state.
    fn guided<T>(&mut self, y: &State, slope: Option<&State>, look: impl FnOnce(&mut Guide, &Orbit, &mut World) -> Option<T>) -> Option<T> {
        let orbit = self.orbit(y, slope)?;
        self.guided_on(&orbit, look)
    }
    fn guided_on<T>(&mut self, orbit: &Orbit, look: impl FnOnce(&mut Guide, &Orbit, &mut World) -> Option<T>) -> Option<T> {
        let (forces, work, scene) = (self.forces, &mut self.work, self.scene?);
        look(self.guide.as_mut()?, orbit, &mut World { earth: &mut |date| forces.to_earth_fixed(scene.earth, date, work), ephemeris: scene.ephemeris })
    }
    /// Whether the law gives an attitude also to elements that are no numbers.
    fn turns_nowhere(&mut self, date: Epoch, y: &State) -> bool {
        self.guided_on(&Orbit::unseen(self.variables, std::array::from_fn(|i| y[i]), self.forces.mu), |guide, orbit, world| guide.rotation(date, orbit, world)).is_some()
    }
    /// Whether there is no orbit with these elements, which some of them can tell even if others are no numbers.
    fn refused(&self, y: &State) -> bool { self.free.is_none() && Orbit::new(self.variables, std::array::from_fn(|i| y[i]), self.forces.mu).is_none() }
    /// Whether the law fails at a state that is no number, or an immense one. Without one, Kepler's equation has no answer for it.
    fn fails_nowhere(&mut self, date: Epoch, y: &State) -> bool {
        if self.guide.is_some() { !self.turns_nowhere(date, y) } else { self.unasked.map_or(self.variables.solved(), |fails| fails(date, std::array::from_fn(|i| y[i]))) }
    }
    fn attitude(&mut self, date: Epoch, y: &State, slope: Option<&State>) -> Option<attitude::Motion> { self.guided(y, slope, |guide, orbit, world| guide.motion(date, orbit, world)) }
    /// The number that an event of these laws has among them.
    fn turning(&self, event: usize) -> Option<usize> { event.checked_sub(self.guided_from) }
    /// Turns the satellite for the function of an event as Orekit does, even if that does not look at the attitude; false if there is no attitude.
    fn turn_for(&mut self, event: usize, date: Epoch, y: &State) -> bool {
        let slope = self.slope;
        let frozen = match self.watched(event) {
            Ok(k) => self.watching.as_ref().is_none_or(|w| w.frozen(k)),
            Err(event) => match self.source(event) { Source::More(_, i, k) => self.watchers[i].as_ref().is_none_or(|w| w.frozen(k)), _ => true },
        };
        let Some(q) = self.guided(y, Some(&slope), |guide, orbit, world| if frozen { guide.rotation(date, orbit, world) } else { Some(guide.motion(date, orbit, world)?.rotation) }) else { return false };
        for w in self.watching.iter_mut().map(|w| &mut **w).chain(self.watchers.iter_mut().flatten()) { w.turned = Some(q); }
        true
    }
    /// Tells the attitudes at the dates that are wanted and at the end.
    fn tell(&mut self, seen: &[(usize, f64, State, State)], last: (Epoch, &State, &State)) -> Option<()> {
        let start = self.start;
        let known = |slope: &State| !slope[0].is_nan();
        for (k, t, y, slope) in seen {
            let motion = self.attitude(start.shifted(*t), y, Some(slope).filter(|s| known(s)))?;
            self.guide.as_ref()?.tell(Some(*k), motion);
        }
        let motion = self.attitude(last.0, last.1, Some(last.2).filter(|s| known(s)))?;
        self.guide.as_ref()?.tell(None, motion);
        Some(())
    }

    fn cartesian_slope(&mut self, date: Epoch, y: &State, along: &mut impl Along) -> State {
        let mut slope = match self.free { None => self.forces.derivative_along(date, y, &mut self.work, along), Some(free) => {
            let slope = free.derivative_along(date, y, &mut self.work, along);
            // also in the trial of the first step
            self.left_range |= self.work.inside;
            // not a number ends the integration at once, and not only after an arc that may be very long
            if self.left_range { [f64::NAN; 7] } else { slope }
        } };
        // Orekit adds the velocity to zeros, so that no component is -0
        for v in &mut slope[..3] { *v += 0.0; }
        // it multiplies accelerations by a matrix with zeros, so that none of these is a number if one component is infinite or none
        if slope[3..6].iter().any(|a| !a.is_finite()) { slope[..6].fill(f64::NAN); }
        slope
    }

    fn slope_along(&mut self, t: f64, y: &State, along: &mut impl Along) -> State {
        self.foreseen = false;
        // what was wrong first counts
        if self.left_range { return [f64::NAN; 7]; }
        let date = self.start.shifted(t);
        if self.burns && y[6] <= 0.0 { self.ends(Fault::State); return [f64::NAN; 7]; }
        // nearly always all numbers are ordinary ones, which a single look tells
        let odd = !y.iter().fold(true, |ordinary, y| ordinary & (y.abs() < IMMENSE));
        let none = odd && y.iter().any(|y| y.is_nan());
        if self.guide.is_some() {
            self.work.turned = self.guided(y, None, |guide, orbit, world| guide.rotation(date, orbit, world));
            if self.work.turned.is_none() {
                // elements that are no numbers make a state, and what fails there is not the law if that does not look at the satellite
                let found = none && !self.refused(y) && self.turns_nowhere(date, y);
                self.ends(if found { Fault::Force } else { Fault::State });
                return [f64::NAN; 7];
            }
        } else if odd && (self.refused(y) || self.fails_nowhere(date, y)) { self.ends(Fault::State); return [f64::NAN; 7]; }
        // where the law has turned the satellite, Orekit solves Kepler's equation before it asks a force
        if none && self.variables.solved() && y[..6].iter().any(|y| y.is_nan()) { self.ends(Fault::Force); return [f64::NAN; 7]; }
        let trial = t != 0.0 && !std::mem::replace(&mut self.tried, t != 0.0);
        let rates = if self.variables == Variables::Cartesian { self.cartesian_slope(date, y, along) } else { self.element_rates(date, y, along) };
        if !rates.iter().fold(false, |none, r| none | r.is_nan()) { return rates; }
        if self.fault != Some(Fault::Force) { self.fault = Some(self.fault_at(date, trial, none, y)); }
        // from the start handlers still hear, and the first trial finds no state then
        self.left_range |= t != 0.0 && match self.fault { Some(Fault::State) => true, Some(Fault::Force) => self.variables != Variables::Cartesian, _ => false };
        rates
    }

    /// What it means that there are no rates for a state.
    fn fault_at(&mut self, date: Epoch, trial: bool, none: bool, y: &State) -> Fault {
        if self.work.inside || self.work.failed {
            // a law that no force asked comes before the forces
            let turned = self.guide.is_some() || self.unasked.is_none_or(|fails| !fails(date, std::array::from_fn(|i| y[i])));
            return if turned { Fault::Force } else { Fault::State };
        }
        if !none && self.orbit(y, None).is_none() { return Fault::State; }
        // the next state is no number, and after the first trial, where the integrator ends, its date neither
        self.foreseen = trial && self.fails_nowhere(self.start.shifted(f64::NAN), &[f64::NAN; 7]);
        if self.foreseen { Fault::State } else { Fault::Neither }
    }

    fn element_rates(&mut self, date: Epoch, y: &State, along: &mut impl Along) -> State {
        let Some(at) = self.variables.response(y, self.forces.mu) else { self.left_range = true; return [f64::NAN; 7] };
        let (p, v) = (at.position, at.velocity);
        let rates = Rates { partials: &at.partials, sum: [0.0; 6] };
        let [a, b, c, d, e, f] = self.forces.add_accelerations(date, &[p.x, p.y, p.z, v.x, v.y, v.z, y[6]], &mut self.work, along, rates).sum;
        along.central(p, self.forces.mu);
        [a, b, c, d, e, f + at.rate, self.forces.mass_rate(date, &self.work)]
    }
}

impl Problem<7> for Motion<'_, '_> {
    fn slope(&mut self, t: f64, y: &State) -> State { self.slope_along(t, y, &mut ()) }
    /// In Orekit's order, which decides between events at the same time.
    fn events(&self) -> Vec<Event> {
        let m = self.forces.maneuvers;
        let light = self.forces.sunlight.iter().flat_map(|_| Sunlight::EVENTS);
        let watched = self.watching.iter().flat_map(|w| w.events());
        let more = self.forces.more.iter().flat_map(|m| m.forces.iter().flat_map(|f| f.events()));
        let plane = self.free.and_then(|f| f.stop).map(|p| Event { max_check: p.max_check, threshold: p.threshold, max_calls: p.max_calls as u32, action: Action::Stop });
        m.iter().flat_map(|m| m.impulse_events()).chain(watched).chain(plane).chain(light).chain(more).chain(m.iter().flat_map(|m| m.burn_events()))
            .chain(self.guide.iter().flat_map(|g| g.watching.events())).collect()
    }
    fn switch(&mut self, event: usize, t: f64, y: &State) -> f64 {
        if self.guide.is_some() {
            let date = self.start.shifted(t);
            if let Some(k) = self.turning(event) { return self.switch_law(k, date, y).unwrap_or_else(|| { self.left_range = true; f64::NAN }); }
            if !self.turn_for(event, date, y) { self.left_range = true; return f64::NAN; }
        }
        let event = match self.watched(event) {
            Ok(k) => return self.seen(y).map_or(f64::NAN, |(w, y, a)| w.switch(k, t, &y, a)),
            Err(event) => event,
        };
        if let Some(plane) = self.plane(event) { return Vector3::new(y[0], y[1], y[2]).dot(plane.normal.normalize()); }
        let date = self.start.shifted(t);
        let source = self.source(event);
        if let Source::Burn(m, i) = source { return m.burn_switch(i, date); }
        if let Some((w, k, y, a)) = self.watcher(&source, y) { return y.map_or(f64::NAN, |y| w.switch(k, t, &y, a)); }
        let Some(y) = self.variables.to_cartesian(y, self.forces.mu) else { self.left_range = true; return f64::NAN };
        if let Source::Impulse(m, i) = source { return m.impulse_switch(i, date, &y); }
        if let Source::More(more, i, k) = source {
            let force = &more.forces[i];
            let earth = self.forces.spin_for(more, force.turns(), date, &mut self.work).rotation;
            // no event depends on the attitude
            let g = force.switch(k, &Satellite { date, p: Vector3::new(y[0], y[1], y[2]), v: Vector3::new(y[3], y[4], y[5]), mass: y[6], attitude: Rotation::IDENTITY, seen: self.forces.seen.as_ref() }, earth);
            // inside the Earth Orekit finds no shadow and ends the propagation; this force has a finite value there, unlike the others with shadows
            let inside = g.is_nan() && matches!(force, Force::Solar(_));
            self.work.inside |= inside;
            self.left_range |= inside;
            return g;
        }
        let (Source::Sunlight(event), Some((light, ephemeris, earth))) = (source, &self.forces.sunlight) else { return f64::NAN };
        let q = self.forces.to_earth_fixed(earth, date, &mut self.work).rotation;
        let sun = ephemeris.position(Body::Sun, Moment::new(date));
        Sunlight::switch(event, &light.angles(q.apply(Vector3::new(y[0], y[1], y[2])), q.apply(sun)))
    }
    fn sign(&mut self, event: usize, t: f64, y: &State) -> Option<f64> {
        // Orekit needs an attitude at each of these states
        if self.guide.is_some() { return None; }
        let k = self.watched(event).ok()?;
        let (w, y, a) = self.seen(y)?;
        w.sign(k, t, &y, a)
    }
    fn max_check(&mut self, event: usize, t: f64, y: &State) -> Option<f64> {
        let (variables, state) = (self.variables, y);
        if let Some(k) = self.turning(event) {
            let Some((y, a)) = self.cartesian(y) else { return Some(f64::NAN) };
            return self.guide.as_mut().map(|g| g.watching.max_check(k, t, &y, a, variables, state));
        }
        let event = match self.watched(event) {
            Ok(k) => return self.seen(y).map(|(w, y, a)| w.max_check(k, t, &y, a, variables, state)),
            Err(event) => event,
        };
        if self.plane(event).is_some() { return None; }
        let source = self.source(event);
        if let Source::Burn(m, i) = source { return Some(m.burn_check(i, self.start.shifted(t), self.forward)); }
        self.watcher(&source, y).map(|(w, k, y, a)| y.map_or(f64::NAN, |y| w.max_check(k, t, &y, a, variables, state)))
    }
    fn show(&mut self, slope: impl FnOnce() -> State) { if self.guide.is_some() || self.aside.is_some() { self.slope = slope(); } }
    fn respond(&mut self, event: &Occurrence, y: &State, action: Action) -> Action {
        if let Some(r) = &mut self.recording { r.event(event.t); }
        if self.guide.is_some() {
            let (date, slope, turning) = (self.start.shifted(event.t), self.slope, self.turning(event.event));
            let response = self.guided(y, Some(&slope), |guide, orbit, world| {
                let attitude = guide.motion(date, orbit, world)?;
                let action = match turning { Some(k) => Some(guide.respond(k, event.t, date, orbit, y[6], attitude, event.increasing, world)?), None => None };
                Some((attitude.rotation, action))
            });
            // Orekit has the whole attitude there
            let Some((met, response)) = response else { self.ends(Fault::Force); return Action::Stop };
            self.met = met;
            if let Some(action) = response { return action; }
        }
        if self.aside.is_some() && matches!(self.watched(event.event).map_err(|e| self.source(e)), Err(Source::Impulse(..))) {
            let slope = self.slope;
            std::mem::swap(&mut self.guide, &mut self.aside);
            let met = self.attitude(self.start.shifted(event.t), y, Some(&slope));
            std::mem::swap(&mut self.guide, &mut self.aside);
            let Some(met) = met else { self.ends(Fault::Force); return Action::Stop };
            self.met = met.rotation;
        }
        let (Ok(k), Some(w)) = (self.watched(event.event), &mut self.watching) else { return action };
        let action = w.respond(k, event.t, event.increasing);
        if action != Action::Stop || self.forces.maneuvers.is_none_or(|m| m.prompted(k).is_none()) { return action; }
        w.go_on();
        Action::ResetDerivatives
    }
    fn restart(&mut self, event: &Occurrence, y: &State) -> (f64, State) {
        let date = self.start.shifted(event.t);
        observed::Host::resumed(self, event.t, y);
        let source = if self.turning(event.event).is_some() { None } else { match self.watched(event.event) {
            Err(event) => Some(self.source(event)),
            Ok(k) => self.forces.maneuvers.and_then(|m| Some(Source::Impulse(m, m.prompted(k)?))),
        } };
        match source {
            Some(Source::Impulse(_, i)) => {
                let y = self.forces.after_impulse(i, self.forward, date, self.variables, y, (self.met, self.aside.is_some()), &mut self.work);
                if y.is_none() { self.ends(Fault::Force); }
                // Orekit goes on from the date
                return (date.since(self.start), y.unwrap_or([f64::NAN; 7]));
            }
            Some(Source::Burn(_, i)) => self.work.switched(i, date, event.increasing),
            Some(Source::More(more, i, k)) => if let (Force::Engine(e), Some(Some(firing))) = (&more.forces[i], self.work.engines.get_mut(i))
                && let Some(on) = e.burns_after(k, event.increasing, self.forward) { firing.change(date, on); },
            _ => {}
        }
        (event.t, *y)
    }
    // elements that describe no orbit end the propagation, and so do laws without an attitude
    fn every_point(&self) -> bool { self.burns && self.variables != Variables::Cartesian || self.guide.is_some() }
    fn is_lost(&self) -> bool { self.left_range && (self.guide.is_some() || self.work.inside) || self.watchers.iter().flatten().any(Watching::broken) }
    fn accepted(&mut self, step: &mut Step<7>) {
        let cut = std::mem::take(&mut self.cut);
        if let Some(ends) = self.ends.as_mut().filter(|_| !cut) { ends.push(step.t1); }
        let Some(mut recording) = self.recording.take() else { return };
        recording.accept(step, self);
        self.recording = Some(recording);
    }
}

impl observed::Host<7> for Motion<'_, '_> {
    fn noted(&mut self, t: f64) { if let Some(r) = &mut self.recording { r.event(t); } }
    fn adopt(&mut self, new: &crate::propagator::State) -> Option<State> { observed::numbers(new, if self.free.is_some() { None } else { Some(self.variables) }) }
    fn renews(&self, event: usize) -> bool {
        event < self.guided_from && match self.source(event) { Source::Impulse(..) | Source::Burn(..) => true, Source::Sunlight(_) => false, Source::More(more, i, _) => matches!(more.forces[i], Force::Engine(_)) }
    }
    fn goes_on(&self) -> bool { self.foreseen || self.fault == Some(Fault::Neither) && !self.lost() }
    fn looks_at_rates(&self, event: usize) -> bool {
        if let Some(k) = self.turning(event) { return self.guide.as_ref().is_some_and(|g| !g.frozen(k)); }
        match self.watched(event) {
            Ok(k) => self.watching.as_ref().is_some_and(|w| !w.frozen(k)),
            Err(event) => matches!(self.source(event), Source::More(_, i, k) if self.watchers[i].as_ref().is_some_and(|w| !w.frozen(k))),
        }
    }
    fn resumed(&mut self, _: f64, _: &State) {
        self.cut = true;
        if let Some(r) = &mut self.recording { r.cut(); }
        if let Some(w) = &mut self.watching { w.restart(); }
        for w in self.watchers.iter_mut().flatten() { w.restart(); }
        if let Some(g) = &mut self.guide { g.watching.restart(); }
    }
}

/// Where an event comes from.
enum Source<'a> { Impulse(&'a Maneuvers<'a>, usize), Sunlight(usize), More(&'a More<'a>, usize, usize), Burn(&'a Maneuvers<'a>, usize) }

impl<'a> Motion<'a, '_> {
    /// The function of event `k` of the laws that guide the satellite.
    fn switch_law(&mut self, k: usize, date: Epoch, y: &State) -> Option<f64> {
        let (at, a) = self.cartesian(y)?;
        let slope = self.slope;
        self.guided(y, Some(&slope), |guide, orbit, world| {
            let attitude = if guide.frozen(k) { attitude::Motion::still(guide.rotation(date, orbit, world)?) } else { guide.motion(date, orbit, world)? };
            Some(guide.switch(k, date, &at, a, orbit, attitude))
        })
    }
    /// The plane where a motion without a central body ends, if the event is that; it comes after the impulses.
    fn plane(&self, event: usize) -> Option<Plane> {
        self.free.and_then(|f| f.stop).filter(|_| event == self.forces.maneuvers.map_or(0, |m| m.impulses.len()))
    }
    /// The number of a detector that watches the propagation, or else the number that an event of the forces has without them.
    fn watched(&self, event: usize) -> Result<usize, usize> {
        let (first, n) = (self.forces.maneuvers.map_or(0, |m| m.impulses.len()), self.watching.as_ref().map_or(0, |w| w.len()));
        if event < first { Err(event) } else if event < first + n { Ok(event - first) } else { Err(event - n) }
    }
    /// What detectors see of a state: its Cartesian form and the semi-major axis if that is integrated.
    fn cartesian(&mut self, y: &State) -> Option<(State, Option<f64>)> {
        let cartesian = if y[6] <= 0.0 { None } else { self.variables.to_cartesian(y, self.forces.mu) };
        self.left_range |= cartesian.is_none();
        Some((cartesian?, (self.variables != Variables::Cartesian).then_some(y[0])))
    }
    fn seen(&mut self, y: &State) -> Option<(&mut Watching<'a>, State, Option<f64>)> {
        let (y, a) = self.cartesian(y)?;
        Some((self.watching.as_deref_mut()?, y, a))
    }
    /// What finds the events of a less common force, with its number there and what it sees; `None` if the force does so by itself.
    #[allow(clippy::type_complexity)]
    fn watcher(&mut self, source: &Source, y: &State) -> Option<(&mut Watching<'a>, usize, Option<State>, Option<f64>)> {
        let &Source::More(_, i, k) = source else { return None };
        self.watchers[i].as_ref()?;
        let (y, a) = self.cartesian(y).unzip();
        Some((self.watchers[i].as_mut()?, k, y, a.flatten()))
    }
    fn source(&self, event: usize) -> Source<'a> {
        let (light, impulses) = (if self.forces.sunlight.is_some() { Sunlight::EVENTS.len() } else { 0 }, self.forces.maneuvers.map_or(0, |m| m.impulses.len()));
        // a plane comes between
        let event = if event > impulses && self.free.is_some_and(|f| f.stop.is_some()) { event - 1 } else { event };
        if let Some(m) = self.forces.maneuvers {
            if event < impulses { return Source::Impulse(m, event); }
            if event >= impulses + light + self.more.len() { return Source::Burn(m, event - impulses - light - self.more.len()); }
        }
        let event = event - impulses;
        match self.forces.more { Some(more) if event >= light => { let (i, k) = self.more[event - light]; Source::More(more, i, k) } _ => Source::Sunlight(event) }
    }
}

/// Propagates `state` from `start` to `end`. `output` receives the index and state for each date in `wanted`,
/// which must go from `start` towards `end`. All states are in `variables`. In elements, Orekit may fail where this does
/// not: it also evaluates forces at points that this integrator can leave out, and refuses elements out of range there.
#[allow(clippy::too_many_arguments)]
pub fn propagate(forces: &Forces, variables: Variables, start: Epoch, state: &State, end: Epoch, steps: &Steps<7>, wanted: &[Epoch],
    output: impl FnMut(usize, &State)) -> Result<Outcome<7>, Failure> {
    propagate_watching(forces, variables, start, state, end, steps, wanted, output, None)
}

/// The same while detectors look for events, which may stop the propagation; what they find is left in `watching`. The
/// result counts events of impulses first, then those of the detectors, then those of the other forces.
#[allow(clippy::too_many_arguments)]
pub fn propagate_watching<'a>(forces: &'a Forces<'a>, variables: Variables, start: Epoch, state: &State, end: Epoch, steps: &Steps<7>, wanted: &[Epoch],
    mut output: impl FnMut(usize, &State), watching: Option<&mut Watching<'a>>) -> Result<Outcome<7>, Failure> {
    propagate_in_steps(forces, variables, start, state, end, steps, wanted, |i, y, _| output(i, y), watching, None)
}

/// The same with the slope of the states, as interpolated. `ends` gets when each step ends, where one with an event counts as two, the second without length if the event is at its end.
#[allow(clippy::too_many_arguments)]
pub(crate) fn propagate_in_steps<'a>(forces: &'a Forces<'a>, variables: Variables, start: Epoch, state: &State, end: Epoch, steps: &Steps<7>, wanted: &[Epoch],
    output: impl FnMut(usize, &State, &dyn Fn() -> State), watching: Option<&mut Watching<'a>>, ends: Option<&mut Vec<f64>>) -> Result<Outcome<7>, Failure> {
    run(forces, variables, start, state, end, steps, wanted, output, watching, None, ends).map(|(outcome, _)| outcome)
}

/// The same as `propagate`, keeping all steps instead of the states at chosen dates.
pub fn record(forces: &Forces, variables: Variables, start: Epoch, state: &State, end: Epoch, steps: &Steps<7>) -> Result<(Outcome<7>, Recording<7>), Failure> {
    let (outcome, recording) = run(forces, variables, start, state, end, steps, &[], |_, _, _| (), None, Some(Recording::default()), None)?;
    Ok((outcome, recording.unwrap_or_default()))
}

#[allow(clippy::too_many_arguments)]
fn run<'a>(forces: &'a Forces<'a>, variables: Variables, start: Epoch, state: &State, end: Epoch, steps: &Steps<7>, wanted: &[Epoch],
    mut output: impl FnMut(usize, &State, &dyn Fn() -> State), mut watching: Option<&mut Watching<'a>>, recording: Option<Recording<7>>, ends: Option<&mut Vec<f64>>)
    -> Result<(Outcome<7>, Option<Recording<7>>), Failure> {
    let wanted: Vec<f64> = wanted.iter().map(|d| d.since(start)).collect();
    let forward = end >= start;
    if let Some(w) = &mut watching { w.begin(forces.mu, start, forward); }
    let mut motion = Motion::new(forces, variables, start, forward, watching)?;
    (motion.recording, motion.ends) = (recording, ends.is_some().then(Vec::new));
    motion.begin(state);
    let (tells, mut seen) = (motion.guide.as_ref().is_some_and(Guide::tells), Vec::new());
    let outcome = integrate(&mut motion, state, end.since(start), steps, &wanted, |i, y, slope| {
        if tells { seen.push((i, wanted[i], *y, slope())); }
        output(i, y, slope);
    });
    if motion.lost() { return Err(Failure::Singular); }
    if let (true, Ok(o)) = (tells, &outcome) {
        let last = if o.t == end.since(start) { end } else { start.shifted(o.t) };
        motion.tell(&seen, (last, &o.y, &o.slope)).ok_or(Failure::Singular)?;
    }
    let Motion { watching, recording, ends: finished, .. } = motion;
    if let (Ok(o), Some(w)) = (&outcome, watching) { w.end(o.t); }
    if let (Ok(o), Some(ends)) = (&outcome, ends) {
        let mut finished = finished.unwrap_or_default();
        finished.pop();
        *ends = finished.into_iter().chain(o.events.iter().map(|e| e.t)).collect();
        ends.sort_by(|a, b| if forward { a.total_cmp(b) } else { b.total_cmp(a) });
        // the last step can go back by a rounding error
        ends.push(o.t);
    }
    outcome.map(|o| (o, recording))
}
