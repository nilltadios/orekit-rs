//! Numerical orbit propagation in Cartesian coordinates or orbital elements, in GCRF or, with [`Seen`], in any inertial frame of a tree and around any body.
pub(crate) mod dp853;
pub(crate) mod events;
pub mod field;
mod faults;
mod free;
pub(crate) use free::{inertial, inertial_partials};
mod gravity;
mod icgem;
pub mod normalization;
mod maneuvers;
mod named;
pub(crate) mod observed;
mod ode;
mod partials;
pub(crate) mod sunlight;
mod variables;
pub use events::{Action, Event, Occurrence};
pub use free::{propagate_free, propagate_free_watching, propagate_free_watching_with_epoch, propagate_free_watching_with_partials, propagate_free_with_epoch, propagate_free_with_partials, Arc, Free, Patch, Places, Plane, Pull, Seen, Shooting};
pub use gravity::{Gravity, GravityWork, HessianWork};
pub use icgem::{GravityFile, GravityFormat, TideSystem};
pub(crate) use maneuvers::{attitude_in, G0};
pub use maneuvers::{Burn, Cost, Impulse, Maneuvers, Trigger, Watch};
pub use named::Named;
pub(crate) use ode::{classical, first_step, integrate_evenly};
pub use partials::MOST_PARAMETERS;
pub use ode::{integrate, Adaptive, Even, Failure, Outcome, Problem, Recording, Scheme, Step, Steps, MOST_REMEMBERED};
pub use partials::{propagate_from_partials, propagate_watching_with_partials, propagate_with_partials, Beginning, Burner, Parameter, Tangent};
pub(crate) use partials::{air, consistent, follow, of_force, pass_with_partials, pointing, reach, Snapshot};
pub use sunlight::Sunlight;
pub use variables::Variables;

use crate::atmosphere::{msis::Seasons, Drag};
use crate::attitude::{self, Course, Guidance, Guide, World};
use crate::bodies::{Body, Center, Ephemeris, Moment};
use crate::errors::{Error, Orekit};
use crate::events::{Scene, Watching};
use crate::forces::{Force, Ground, More, Near, Satellite};
use crate::frames::{Chain, Earth, EopValues, NutationGrid, Spin, StaticTransform};
use crate::math::{Rotation, Vector3};
use crate::orbits::cartesian::shifted;
use crate::orbits::Orbit;
use crate::tides::{TideWork, Tides};
use crate::time::Epoch;
use partials::Along;
use sunlight::Angles;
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
    /// Where these forces take another central attraction than usual.
    pub central: Central,
    /// Pressure of sunlight; needs an ephemeris with the Sun and the Earth's orientation.
    pub sunlight: Option<(Sunlight, &'a Ephemeris, &'a Earth)>,
    pub drag: Option<Drag<'a>>,
    pub tides: Option<Tides<'a>>,
    /// Less common forces.
    pub more: Option<&'a More<'a>>,
    pub maneuvers: Option<&'a Maneuvers<'a>>,
    /// Attraction of the Earth with this gravitational coefficient, if it is not the central body. It comes after the other bodies.
    pub from_earth: Option<f64>,
    /// The frame of the states and what is known from there, if that is not GCRF around the Earth; [`Free`] fills it in.
    pub seen: Option<Seen<'a>>,
}

/// The central attraction of forces that do not take their usual one, which is that of its own field for gravity and for tides, and `Forces::mu` for relativity. In Orekit each force has a parameter
/// for it, and all these get the same value only when [`Named::join`] says so.
///
/// `newtonian` is only for orbit determination, where `Forces::mu` is that of the first guess of the orbit: a Newtonian attraction with a value of its own.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Central { pub gravity: Option<f64>, pub relativity: Option<f64>, pub solid_tides: Option<f64>, pub ocean_tides: Option<f64>, pub newtonian: Option<f64> }

/// Work space for one propagation, remembering the last Earth rotation and tides: the last two stages of a step share a date.
#[derive(Default)]
pub struct Work { gravity: GravityWork, last: Option<(Epoch, EopValues, Spin)>, pub(crate) seasons: Seasons, tides: TideWork,
    /// Changes to and from the frame of the central body, for a state in another frame than GCRF.
    near: (Option<Epoch>, Near),
    /// Of the tides on a body in whose frame there is no orbit.
    tides_there: TideWork,
    /// When each engine was on.
    firing: Vec<maneuvers::Firing>,
    /// The same for those among the less common forces, by the number of the force.
    engines: Vec<Option<maneuvers::Firing>>,
    /// Whether attitudes are taken as they come with their rates.
    with_rate: bool,
    /// Whether those of the satellite then also see the Earth as Orekit computes it for dates with derivatives, as those of burns do.
    turning: bool,
    /// Whether not even those of burns do, as where matrices go along beside the motion.
    plain: bool,
    /// Whether a satellite was found inside a body that hides the Sun, where Orekit ends a propagation.
    inside: bool,
    /// Whether a force had no answer at all, where Orekit ends a propagation. It goes on with everything else that is no number.
    failed: bool,
    /// The attitude at the date, if laws guide the satellite, and those of the engines that have laws of their own.
    turned: Option<Rotation>, pushed: Vec<(usize, Rotation)> }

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

    /// What is fixed to the central body, with those changes from and to the frame of the states that are asked for: down there, back, and back with its rate.
    fn ground<'e>(&self, earth: &'e Earth, [down, up, moving]: [bool; 3], date: Epoch, work: &mut Work) -> Ground<'e> {
        let Some(seen) = &self.seen else { return Ground::plain(earth, self.to_earth_fixed(earth, date, work)) };
        let spin = if seen.needs_earth() { self.to_earth_fixed(earth, date, work) } else { Spin::IDENTITY };
        if work.near.0 != Some(date) { work.near = (Some(date), Near::default()); }
        let near = &mut work.near.1;
        if down { near.down.get_or_insert_with(|| seen.to_ground(date, spin)); }
        if up { near.up.get_or_insert_with(|| { let up: StaticTransform = seen.from_ground(date, spin); [up, up.inverse()] }); }
        if moving { near.moving.get_or_insert_with(|| seen.from_ground(date, spin)); }
        Ground { earth, spin, near: *near }
    }

    /// The rotation to the frame of a gravity field, and the position from its origin along the axes of the states.
    fn field_from(&self, earth: &Earth, date: Epoch, p: Vector3, work: &mut Work) -> (Rotation, Vector3) {
        if self.seen.is_none() { return (self.to_earth_fixed(earth, date, work).rotation, p); }
        let Ground { spin, near, .. } = self.ground(earth, [false, true, false], date, work);
        near.up.map_or((spin.rotation, p), |[_, down]| (down.rotation, down.translation + p))
    }

    /// Position of a body in the frame of the states.
    fn place_of(&self, ephemeris: &Ephemeris, body: Body, date: Epoch) -> Vector3 {
        match &self.seen { None => ephemeris.position(body, Moment::new(date)), Some(seen) => seen.body(body, date) }
    }

    /// The satellite and the Sun as the central body sees them, for its shadow.
    fn shaded(&self, earth: &Earth, date: Epoch, [p, sun]: [Vector3; 2], work: &mut Work) -> [Vector3; 2] {
        let Some(seen) = &self.seen else { let q = self.to_earth_fixed(earth, date, work).rotation; return [q.apply(p), q.apply(sun)] };
        let ground = self.ground(earth, [true, false, false], date, work);
        [ground.down().position(p), seen.on_ground(Body::Sun, date, ground.spin)]
    }

    /// Adds the accelerations of a state to `a`, one at a time, leaving out the central attraction.
    fn add_accelerations<A: Add<Vector3, Output = A>>(&self, date: Epoch, y: &State, work: &mut Work, along: &mut impl Along, mut a: A) -> A {
        let (p, v) = (Vector3::new(y[0], y[1], y[2]), Vector3::new(y[3], y[4], y[5]));
        if let Some((gravity, earth)) = self.gravity {
            let (q, p) = self.field_from(earth, date, p, work);
            a = a + along.field(gravity, self.central.gravity.unwrap_or(gravity.mu), gravity.coefficients(), q, p, &mut work.gravity);
        }
        if let Some((ephemeris, bodies)) = self.bodies {
            let moment = Moment::new(date);
            for &(body, gm) in bodies {
                let at = self.seen.as_ref().map_or_else(|| ephemeris.position(body, moment), |seen| seen.body(body, date));
                a = a + third_body(p, at, gm);
                along.third_body(p, Some(body), at, gm, || ephemeris.position_velocity(body, moment).1);
            }
        }
        if let (Some(gm), Some(seen)) = (self.from_earth, &self.seen) {
            let at = seen.body(Center::Earth, date);
            a = a + third_body(p, at, gm);
            along.third_body(p, None, at, gm, || Vector3::ZERO);
        }
        if self.relativity {
            let gm = self.central.relativity.unwrap_or(self.mu);
            a = a + relativity(p, v, gm);
            along.relativity(p, v, gm);
        }
        if let Some((light, ephemeris, earth)) = &self.sunlight {
            let sun = self.place_of(ephemeris, Body::Sun, date);
            let angles = if self.seen.is_some() && sun.norm() < 2.0 * sunlight::SUN_RADIUS { Angles::OPEN } else { let [p, sun] = self.shaded(earth, date, [p, sun], work); light.angles(p, sun) };
            work.inside |= angles.earth.is_nan();
            a = a + light.acceleration(p, sun, &angles, y[6]);
            along.sunlight(light, p, sun, work.last.map_or(Rotation::IDENTITY, |l| l.2.rotation), y[6]);
        }
        if let Some(drag) = &self.drag {
            let ground = self.ground(drag.earth, [true, false, true], date, work);
            let pushed = along.drag(drag, &Satellite { date, p, v, mass: y[6], attitude: Rotation::IDENTITY, seen: self.seen.as_ref() }, &ground, &mut work.seasons);
            work.failed |= pushed.x.is_nan() && drag.refuses(date, ground.down().position(p), &ground.spin, &mut work.seasons);
            a = a + pushed;
        }
        if let Some(tides) = &self.tides {
            let (e, spin) = self.orientation(tides.earth, date, work);
            match &self.seen {
                None => tides.update(date, &e, spin.rotation, &mut work.tides),
                Some(seen) => tides.update_with(date, &e, &mut work.tides, |center| seen.on_ground(center, date, spin)),
            }
            let (q, p) = self.field_from(tides.earth, date, p, work);
            let own = [tides.solid.map(|_| self.central.solid_tides), tides.ocean.map(|_| self.central.ocean_tides)].into_iter().flatten();
            for ((field, cs), mu) in tides.fields(&work.tides).zip(own) { a = a + along.field(field, mu.unwrap_or(field.mu), cs, q, p, &mut work.gravity); }
        }
        if let Some(more) = self.more {
            let mut s = Satellite { date, p, v, mass: y[6], attitude: Rotation::IDENTITY, seen: self.seen.as_ref() };
            if let Some(q) = work.turned { s.attitude = q; } else if more.oriented() {
                let (law, with_rate) = (&more.scene.attitude, work.with_rate);
                let whole = with_rate && (work.turning || more.named);
                let mut to_earth = || self.to_earth_fixed(more.scene.earth, date, work).rotation;
                s.attitude = if self.seen.is_some() || whole { self.attitude(law, with_rate, date, [p, v], more.scene.earth, work) } else if with_rate { let q = to_earth(); law.rotation_with_rate(p, v, [&|| q; 2]) } else { law.rotation(p, v, to_earth) };
            }
            for (i, force) in more.forces.iter().enumerate() {
                if matches!(force, Force::Engine(_)) && !work.engines.get(i).and_then(Option::as_ref).is_some_and(|f| f.on(date)) { continue; }
                let earth = more.scene.earth;
                let ground = if more.turns_with(force) { self.ground(earth, force.asks(), date, work) } else { Ground::plain(earth, Spin::IDENTITY) };
                let turned = work.pushed.iter().find(|q| q.0 == i).map(|q| Satellite { attitude: q.1, ..s });
                let turned = turned.as_ref().unwrap_or(&s);
                let pushed = force.acceleration(turned, &ground, &mut work.seasons);
                // an attitude that is no number gives none anywhere
                work.inside |= pushed.x.is_nan() && force.ends_inside()
                    && (!turned.attitude.q0.is_nan() || force.acceleration(&Satellite { attitude: Rotation::IDENTITY, ..s }, &ground, &mut work.seasons).x.is_nan());
                work.failed |= pushed.x.is_nan() && force.fails(turned, &ground, &mut work.seasons);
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
    free: Option<&'a Free<'a>>, variables: Variables, start: Epoch, forward: bool,
    /// When it is to end, if that is known: an event can lead to a state beyond that.
    end: f64, work: Work,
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
    /// Set where Orekit loses the derivatives, which it then goes on without.
    underivable: bool,
    /// Whether it goes on there all the same, with derivatives that are no numbers.
    blind: bool,
    /// The least and the largest margin of the elements in the current step.
    margins: [f64; 2],
    /// The square of the shortest distance from the center among the points of a step.
    lowest: f64,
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
    /// The first error of something that was asked on the way, such as a law.
    reason: Option<Error>,
    /// Whether that will only happen at the state after the last one, for which what is beside the motion is still asked.
    foreseen: bool,
    /// The slope of the state that is shown next, for these laws, or at the latest event for engines, and the attitude at the latest event.
    slope: State, met: Rotation }

/// Laws that guide a satellite, with what they look at.
type Laws<'a> = Option<(&'a Guidance, &'a Scene<'a>)>;
/// Those that come with the forces.
fn laws<'a>(forces: &'a Forces<'a>) -> Laws<'a> { forces.more.and_then(|m| Some((m.guidance.as_deref()?, &m.scene))) }

impl<'a, 'w> Motion<'a, 'w> {
    fn new(forces: &'a Forces<'a>, variables: Variables, start: Epoch, forward: bool, watching: Option<&'w mut Watching<'a>>) -> Result<Self, Failure> {
        Self::guided_by(laws(forces), forces, variables, start, forward, watching)
    }

    /// With laws that may be others than those of the forces.
    fn guided_by(laws: Laws<'a>, forces: &'a Forces<'a>, variables: Variables, start: Epoch, forward: bool, watching: Option<&'w mut Watching<'a>>) -> Result<Self, Failure> {
        Self::in_frame(laws, forces, variables, start, forward, watching, true)
    }

    /// The same, or a motion without a central body, whose frame others have looked at.
    fn in_frame(laws: Laws<'a>, forces: &'a Forces<'a>, variables: Variables, start: Epoch, forward: bool, mut watching: Option<&'w mut Watching<'a>>, orbits: bool) -> Result<Self, Failure> {
        if let (Some(seen), Some(w)) = (forces.seen, &mut watching) { w.within(seen, orbits)?; }
        if let Some(why) = forces.seen.filter(|_| orbits).and_then(|seen| seen.refuses(forces)) { return Err(Error::refused(why).into()); }
        if forces.from_earth.is_some() && forces.seen.is_none() { return Err(Error::refused("the Earth attracts itself").into()); }
        let work = Work { firing: forces.maneuvers.map_or(Vec::new(), |m| m.firing(start, forward)), ..Work::default() };
        let mut motion = Self { forces, free: None, variables, start, forward, end: if forward { f64::INFINITY } else { f64::NEG_INFINITY }, work, watching, more: Vec::new(), watchers: Vec::new(), burns: forces.maneuvers.is_some(), recording: None, left_range: false, underivable: false, blind: false, margins: NO_MARGINS, lowest: f64::INFINITY, ends: None, cut: false,
            guide: None, scene: laws.map(|l| l.1), guided_from: usize::MAX, aside: None, unasked: None, tried: false, fault: None, reason: None, foreseen: false, slope: [0.0; 7], met: Rotation::IDENTITY };
        if let Some(more) = forces.more {
            motion.more = more.events();
            motion.watchers = more.watching()?;
            if let Some(seen) = forces.seen { for w in motion.watchers.iter_mut().flatten() { w.within(seen, orbits)?; } }
            motion.burns |= more.burns();
        }
        if let Some((plan, scene)) = laws {
            motion.guided_from = Problem::events(&motion).len();
            motion.guide = Some(Guide::new(plan, scene, forces.more.and_then(More::sky), forces.seen.filter(|_| !orbits), forces.mu, start, forward)?);
        }
        if motion.guide.is_none() && forces.maneuvers.is_some_and(Maneuvers::follow_the_satellite) { return Err(Failure::NoAttitude); }
        Ok(motion)
    }

    /// Lets a law turn the satellite for impulses alone.
    fn turned_by(&mut self, (plan, scene): (&'a Guidance, &'a Scene<'a>)) -> Result<(), Failure> {
        self.scene = Some(scene);
        self.aside = Some(Guide::new(plan, scene, self.forces.more.and_then(More::sky), self.forces.seen.filter(|_| self.free.is_some()), self.forces.mu, self.start, self.forward)?);
        Ok(())
    }
    /// Tells when it is to end, which only matters where an event leads to a state beyond that.
    fn until(&mut self, end: f64) {
        self.end = end;
        let guides = self.guide.iter_mut().map(|g| &mut g.watching);
        for w in self.watching.iter_mut().map(|w| &mut **w).chain(self.watchers.iter_mut().flatten()).chain(guides) { w.until(end); }
    }
    /// Gets the less common forces ready to start from a state.
    fn begin(&mut self, state: &State) { self.begin_at(0.0, state); }
    fn begin_at(&mut self, t: f64, state: &State) {
        let Some(more) = self.forces.more else { return };
        let (mu, start, forward, end) = (self.forces.mu, self.start, self.forward, self.end);
        let restart = |all: &mut Vec<Option<Watching>>| for w in all.iter_mut().flatten() { w.begin(mu, start, forward); w.until(end); };
        restart(&mut self.watchers);
        let date = start.shifted(t);
        let guided = self.guide.is_some() && (more.burns() || self.remembers());
        let attitude = if guided { self.attitude(date, state, None) } else { None };
        self.left_range |= guided && attitude.is_none();
        if !more.burns() { return; }
        let Some((y, a)) = self.cartesian(state) else { return };
        let (p, v) = (Vector3::new(y[0], y[1], y[2]), Vector3::new(y[3], y[4], y[5]));
        self.work.engines = more.forces.iter().zip(&mut self.watchers).map(|(force, watcher)| {
            let (Force::Engine(e), Some(w)) = (force, watcher) else { return None };
            let on = e.burning(forward, |k, dt| {
                w.turned = attitude.map(|a| a.shifted(dt).rotation);
                if dt == 0.0 { return w.at_start(k, t, &y, a); }
                // without an orbit Orekit goes straight on, since it knows no acceleration yet
                let moved = if self.free.is_some() { Some((Vector3::combine([1.0, dt, 0.5 * dt * dt], [p, v, Vector3::ZERO]), Vector3::combine([1.0, dt], [v, Vector3::ZERO]))) } else { shifted(p, v, mu, dt).ok() };
                let Some((p, v)) = moved else { return f64::NAN };
                w.switch(k, t + dt, &[p.x, p.y, p.z, v.x, v.y, v.z, y[6]], None)
            });
            Some(maneuvers::Firing::starting(date, forward, on))
        }).collect();
        if let Some(why) = self.watchers.iter().flatten().find(|w| w.broken()).map(|w| w.why().cloned()) {
            self.left_range = true;
            if self.reason.is_none() { self.reason = why; }
        }
        // Orekit gets the detectors ready again after that
        restart(&mut self.watchers);
    }

    /// Whether the orbit cannot be followed, or a detector had no value somewhere.
    fn lost(&self) -> bool { self.left_range || self.guide.as_ref().is_some_and(|g| g.watching.broken()) || self.watchers.iter().flatten().any(Watching::broken) || self.watching.as_ref().is_some_and(|w| w.broken()) }
    /// Why, if somebody looks: there is no state, or there is one and only a force or one of its detectors has no value there.
    fn why(&self) -> Failure {
        if let (false, Some(reason)) = (self.underivable, &self.reason) { return Failure::Because(reason.clone()); }
        let looks = self.guide.iter().map(|g| &g.watching).chain(self.watchers.iter().flatten()).chain(self.watching.as_deref());
        if let (false, Some(reason)) = (self.underivable, looks.filter_map(Watching::why).next()) { return Failure::Because(reason.clone()); }
        self.culprit()
    }
    /// The same after an integration. If only numbers are missing and no reason is known, Orekit goes on without them until its integrator looks.
    fn why_after<T>(&self, outcome: &Result<T, Failure>) -> Failure {
        match (self.why(), outcome) { (Failure::Singular | Failure::NoForce, Err(Failure::NotANumber(t))) => Failure::NotANumber(*t), (why, _) => why }
    }
    /// The same without the reason of a force or a detector.
    fn culprit(&self) -> Failure {
        match self.fault {
            _ if self.underivable => Failure::NoDerivatives,
            Some(Fault::State) => Failure::Singular,
            None if self.left_range && !self.work.inside => Failure::Singular,
            _ => Failure::NoForce,
        }
    }
    /// Notes which force has no answer at a state, if one has none.
    #[cold]
    fn blame(&mut self, date: Epoch, y: &State) {
        if self.reason.is_some() { return; }
        self.reason = self.free.and_then(|free| free.missing(date));
        if let Ok(y) = self.variables.to_cartesian(y, self.forces.mu) { self.blame_at(date, &y); }
    }
    /// The same at a position and velocity.
    #[cold]
    fn blame_at(&mut self, date: Epoch, y: &State) { if self.reason.is_none() { self.reason = self.forces.fault(date, y, &mut self.work); } }
    /// Nothing can go on, for a reason that is known.
    #[cold]
    fn leaves(&mut self, why: Error) { self.left_range = true; self.reason.get_or_insert(why); }
    fn ends(&mut self, fault: Fault) { self.left_range = true; if self.fault != Some(Fault::Force) { self.fault = Some(fault); } }
}

/// The error for a mass that is used up.
#[cold]
pub(crate) fn no_mass(mass: f64) -> Error { Error::new(Orekit::NotPositiveSpacecraftMass, [mass.into()]) }

/// Speeds from about here on have products that are infinite, and then a law that no force asks can fail at numbers too.
const IMMENSE: f64 = 1e60;

impl<'a> Motion<'a, '_> {
    /// The same as a reason to give no result.
    fn failure<T>(&self, outcome: &Result<T, Failure>) -> Option<Failure> { if self.underivable { Some(Failure::NoDerivatives) } else if self.gave_up(outcome) { Some(self.why()) } else { None } }
    /// Whether nothing could go on, also from the start: a force without an answer there is not what the integrator says.
    fn gave_up<T>(&self, outcome: &Result<T, Failure>) -> bool { self.lost() || outcome.is_err() && self.reason.is_some() }
    /// Whether engines have detectors that start and stop them.
    fn has_watchers(&self) -> bool { self.watchers.iter().any(Option::is_some) }

    /// The state as an orbit, whose elements change at these rates, or else as if only the central body acted.
    fn orbit(&mut self, y: &State, slope: Option<&State>) -> Option<Orbit> {
        let (first, mu) = (|y: &State| std::array::from_fn(|i| y[i]), self.forces.mu);
        let orbit = match slope { Some(slope) => Orbit::with_rates(self.variables, first(y), first(slope), mu), None => Orbit::new(self.variables, first(y), mu) };
        match orbit {
            Ok(orbit) => Some(orbit),
            // Orekit looks at the mass first
            Err(why) => { self.reason.get_or_insert_with(|| if y[6] <= 0.0 { no_mass(y[6]) } else { why }); None }
        }
    }
    /// Lets the laws that guide the satellite, if there are any, look at a state.
    fn guided<T>(&mut self, y: &State, slope: Option<&State>, look: impl FnOnce(&mut Guide<'a>, &Course, &mut World) -> Result<T, Error>) -> Option<T> {
        let course = if self.free.is_some() {
            Course::Straight(attitude::State { position: Vector3::new(y[0], y[1], y[2]), velocity: Vector3::new(y[3], y[4], y[5]), acceleration: slope.map_or(Vector3::ZERO, |s| Vector3::new(s[3], s[4], s[5])) })
        } else { Course::Orbit(self.orbit(y, slope)?) };
        match self.guided_on(&course, look)? {
            Ok(seen) => Some(seen),
            Err(why) => { self.reason.get_or_insert(why); None }
        }
    }
    fn guided_on<T>(&mut self, course: &Course, look: impl FnOnce(&mut Guide<'a>, &Course, &mut World) -> Result<T, Error>) -> Option<Result<T, Error>> {
        let (forces, work, scene) = (self.forces, &mut self.work, self.scene?);
        Some(look(self.guide.as_mut()?, course, &mut World { earth: &mut |date| forces.to_earth_fixed(scene.earth, date, work), ephemeris: scene.ephemeris }))
    }
    /// Whether the law gives an attitude also to elements that are no numbers.
    fn turns_nowhere(&mut self, date: Epoch, y: &State) -> bool {
        self.guided_on(&Course::Orbit(Orbit::unseen(self.variables, std::array::from_fn(|i| y[i]), self.forces.mu)), |guide, orbit, world| guide.rotation(date, orbit, world)).is_some_and(|q| q.is_ok())
    }
    /// Notes why no place belongs to these elements, if they are the reason.
    #[cold]
    fn unsolved(&mut self, y: &State) { if self.free.is_none() && let Some(Err(why)) = self.orbit(y, None).map(|orbit| orbit.converges()) { self.reason.get_or_insert(why); } }
    /// Whether there is no orbit with these elements, which some of them can tell even if others are no numbers.
    fn refused(&self, y: &State) -> bool { self.free.is_none() && Orbit::new(self.variables, std::array::from_fn(|i| y[i]), self.forces.mu).ok().is_none() }
    /// Whether the law fails at a state that is no number, or an immense one. Without one, Kepler's equation has no answer for it.
    fn fails_nowhere(&mut self, date: Epoch, y: &State) -> bool {
        if self.guide.is_some() { !self.turns_nowhere(date, y) } else { self.unasked.map_or(self.variables.solved(), |fails| fails(date, std::array::from_fn(|i| y[i]))) }
    }
    fn attitude(&mut self, date: Epoch, y: &State, slope: Option<&State>) -> Option<attitude::Motion> { self.guided(y, slope, |guide, orbit, world| guide.motion(date, orbit, world)) }
    /// The number that an event of these laws has among them.
    fn turning(&self, event: usize) -> Option<usize> { event.checked_sub(self.guided_from) }
    /// Turns the satellite for the function of an event as Orekit does, even if that does not look at the attitude; false if there is no attitude.
    fn turn_for(&mut self, event: usize, date: Epoch, y: &State) -> bool {
        if self.forces.maneuvers.is_some_and(|m| m.is_found(event)) { return true; }
        let slope = self.slope;
        let frozen = match self.watched(event) {
            Ok(k) => self.watching.as_ref().is_none_or(|w| w.frozen(k)),
            Err(event) => self.plane(event).is_some() || match self.source(event) { Source::More(_, i, k) => self.watchers[i].as_ref().is_none_or(|w| w.frozen(k)), _ => true },
        };
        let Some(q) = self.guided(y, Some(&slope), |guide, orbit, world| if frozen { guide.rotation(date, orbit, world) } else { Ok(guide.motion(date, orbit, world)?.rotation) }) else { return false };
        for w in self.watching.iter_mut().map(|w| &mut **w).chain(self.watchers.iter_mut().flatten()) { w.turned = Some(q); }
        true
    }
    /// Tells the attitude at a date that is wanted, or at the end.
    fn tell(&mut self, wanted: Option<usize>, date: Epoch, y: &State, slope: &State) -> Option<()> {
        // there is no slope where a propagation ends at once
        let motion = self.attitude(date, y, Some(slope).filter(|s| !s[0].is_nan()))?;
        self.guide.as_ref()?.tell(wanted, motion);
        Some(())
    }
    /// The same after a propagation towards `end`, if somebody listens.
    fn tell_end(&mut self, end: Epoch, o: &Outcome<7>) -> Option<()> {
        if !self.guide.as_ref().is_some_and(Guide::tells) { return Some(()); }
        // Orekit also asks for its step handler
        if self.remembers() && !o.slope[0].is_nan() { self.attitude(self.start.shifted(o.t), &o.y, Some(&o.slope))?; }
        let last = if o.t == end.since(self.start) { end } else { self.start.shifted(o.t) };
        self.tell(None, last, &o.y, &o.slope)
    }

    fn cartesian_slope(&mut self, date: Epoch, y: &State, along: &mut impl Along) -> State {
        let mut slope = match self.free { None => { let slope = self.forces.derivative_along(date, y, &mut self.work, along); if self.work.inside { self.left_range = true; } slope }, Some(free) => {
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
        if self.burns && y[6] <= 0.0 { self.reason.get_or_insert_with(|| no_mass(y[6])); self.ends(Fault::State); return [f64::NAN; 7]; }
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
            if self.turn_engines(date, y).is_none() { self.ends(Fault::State); return [f64::NAN; 7]; }
        } else if odd && (self.refused(y) || self.fails_nowhere(date, y)) { self.unsolved(y); self.ends(Fault::State); return [f64::NAN; 7]; }
        // where the law has turned the satellite, Orekit solves Kepler's equation before it asks a force
        if none && self.variables.solved() && y[..6].iter().any(|y| y.is_nan()) { self.ends(Fault::Force); return [f64::NAN; 7]; }
        let trial = t != 0.0 && !std::mem::replace(&mut self.tried, t != 0.0);
        if self.variables == Variables::Cartesian { self.passes(y[0], y[1], y[2]); }
        let rates = if self.variables == Variables::Cartesian { self.cartesian_slope(date, y, along) } else { self.element_rates(date, y, along) };
        if !rates.iter().fold(false, |none, r| none | r.is_nan()) { return rates; }
        self.blame(date, y);
        // a force without an answer ends everything at once, also where its number went on to others as if it were one
        self.left_range |= t != 0.0 && self.reason.is_some();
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
        self.margins = self.margins_with(y);
        let at = match self.variables.response(y, self.forces.mu) { Ok(at) => at, Err(why) => { self.leaves(why); return [f64::NAN; 7] } };
        let (p, v) = (at.position, at.velocity);
        self.passes(p.x, p.y, p.z);
        let rates = Rates { partials: &at.partials, sum: [0.0; 6] };
        let [a, b, c, d, e, f] = self.forces.add_accelerations(date, &[p.x, p.y, p.z, v.x, v.y, v.z, y[6]], &mut self.work, along, rates).sum;
        along.central(p, self.forces.mu);
        [a, b, c, d, e, f + at.rate, self.forces.mass_rate(date, &self.work)]
    }
}

/// Below this distance from the center of the Earth (m) an interpolated point may lie where the air has no density or inside the Earth, although all other points of a step are higher.
const LOW: f64 = 6.6e6;
const NO_MARGINS: [f64; 2] = [f64::INFINITY, f64::NEG_INFINITY];

impl Motion<'_, '_> {
    fn margins_with(&self, y: &State) -> [f64; 2] { let m = self.variables.margin(y); [self.margins[0].min(m), self.margins[1].max(m)] }
    fn passes(&mut self, x: f64, y: f64, z: f64) { self.lowest = self.lowest.min(x * x + y * y + z * z); }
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
        // the propagation fails, as it does at once in Orekit: a search among zeros could take very long
        if self.left_range { return f64::NAN; }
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
        let y = match self.variables.to_cartesian(y, self.forces.mu) { Ok(y) => y, Err(why) => { self.leaves(why); return f64::NAN } };
        if let Source::Impulse(m, i) = source { return m.impulse_switch(i, date, &y); }
        if let Source::More(more, i, k) = source {
            let force = &more.forces[i];
            let earth = self.forces.spin_for(more, force.turns(), date, &mut self.work).rotation;
            // no event depends on the attitude
            let satellite = Satellite { date, p: Vector3::new(y[0], y[1], y[2]), v: Vector3::new(y[3], y[4], y[5]), mass: y[6], attitude: Rotation::IDENTITY, seen: self.forces.seen.as_ref() };
            let g = force.switch(k, &satellite, earth);
            // inside the Earth, or around the Sun, Orekit finds no shadow and ends the propagation, though the force may have a finite value there
            let inside = g.is_nan() && (matches!(force, Force::Solar(_)) || force.ends_inside());
            self.work.inside |= inside;
            self.left_range |= inside;
            if inside && self.reason.is_none() { self.reason = force.dark(&satellite, earth); }
            if inside { self.blame_at(date, &y); }
            return g;
        }
        let (Source::Sunlight(event), Some((light, ephemeris, earth))) = (source, &self.forces.sunlight) else { return f64::NAN };
        let sun = if self.forces.seen.is_some() { Vector3::ZERO } else { ephemeris.position(Body::Sun, Moment::new(date)) };
        let [p, sun] = self.forces.shaded(earth, date, [Vector3::new(y[0], y[1], y[2]), sun], &mut self.work);
        let g = Sunlight::switch(event, &light.angles(p, sun));
        if g.is_nan() { self.left_range = true; self.blame_at(date, &y); }
        g
    }
    fn sign(&mut self, event: usize, t: f64, y: &State) -> Option<f64> {
        // Orekit needs an attitude at each of these states
        if self.guide.is_some() || self.left_range { return None; }
        let k = self.watched(event).ok()?;
        let (w, y, a) = self.seen(y)?;
        w.sign(k, t, &y, a)
    }
    fn exact(&mut self, event: usize, t: f64) -> Option<f64> {
        let k = self.watched(event).ok()?;
        self.watching.as_mut()?.exact(k, t)
    }
    fn max_check(&mut self, event: usize, t: f64, y: &State) -> Option<f64> {
        let (variables, state) = (self.variables, y);
        // Orekit asks for the attitude here too, which only shows if something remembers that
        if self.remembers() && !self.turn_any(event, self.start.shifted(t), y) { self.left_range = true; return Some(f64::NAN); }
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
                Ok((attitude.rotation, action))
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
        match self.cause(event.event) {
            Some(Source::Impulse(_, i)) => {
                if self.guide.is_some() {
                    // Orekit asks once more here, and this answer turns the impulse
                    if self.remembers() {
                        let slope = self.slope;
                        match self.attitude(date, y, Some(&slope)) { Some(a) => self.met = a.rotation, None => self.left_range = true }
                    }
                    // only an impulse that is given needs the attitude of a law of its own
                    let slope = self.slope;
                    match self.guided(y, Some(&slope), |guide, course, world| Ok(guide.for_impulse(i, date, course, world))) {
                        Some(None) => {}
                        Some(Some(Ok(q))) => self.met = q,
                        lost => {
                            if let Some(Some(Err(why))) = lost { self.reason.get_or_insert(why); }
                            self.left_range = true;
                            return (event.t, [f64::NAN; 7]);
                        }
                    }
                }
                let y = self.forces.after_impulse(i, (self.forward, self.free.is_none()), date, self.variables, y, (self.met, self.aside.is_some()), &mut self.work);
                // Orekit goes on from the date
                return (date.since(self.start), y.unwrap_or_else(|why| { self.reason.get_or_insert(why); self.ends(Fault::Force); [f64::NAN; 7] }));
            }
            Some(Source::Burn(_, i)) => self.work.switched(i, date, event.increasing),
            Some(Source::More(more, i, k)) => if let (Force::Engine(e), Some(Some(firing))) = (&more.forces[i], self.work.engines.get_mut(i))
                && let Some(on) = e.burns_after(k, event.increasing, self.forward) { firing.change(date, on); },
            _ => {}
        }
        (event.t, *y)
    }
    // Orekit asks for an attitude for each detector here, and at the start for its step handler, which only shows if something remembers that
    fn begins(&mut self, t: f64, y: &State, slope: &State, again: bool) {
        let Some(guide) = self.guide.as_ref().filter(|g| g.remembers) else { return };
        let (events, listens, date) = (self.guided_from + guide.watching.events().count(), guide.tells(), self.start.shifted(t));
        let found = self.forces.maneuvers.map_or(0, |m| (0..events).filter(|&i| m.is_found(i)).count());
        self.slope = *slope;
        let asked = if again { (0..events).all(|event| self.turn_any(event, date, y)) } else { (found..events + usize::from(listens)).all(|_| self.attitude(date, y, Some(slope)).is_some()) };
        self.left_range |= !asked;
    }
    /// Whether engines burn is decided anew, whatever an event has just said about that (F457 in docs/UPSTREAM-FINDINGS.md).
    fn start_again(&mut self, t: f64, y: &State) {
        if t == 0.0 { return; }
        if let Some(m) = self.forces.maneuvers { self.work.firing = m.firing(self.start.shifted(t), self.forward); }
        self.begin_at(t, y);
    }
    // elements that describe no orbit end the propagation, and so do laws without an attitude
    fn every_point(&self) -> bool { self.burns && self.variables != Variables::Cartesian || self.guide.is_some() }
    /// The points for the interpolation lie among the others; they may only describe no orbit where the eccentricity gets close to a limit.
    /// Forces may only refuse one low above the Earth, or somewhere near other bodies.
    fn doubts(&mut self, y: &State) -> bool {
        let lowest = std::mem::replace(&mut self.lowest, f64::INFINITY);
        if self.may_refuse() && (lowest < LOW * LOW || self.forces.seen.is_some()) { self.margins = NO_MARGINS; return true; }
        if self.variables == Variables::Cartesian { return false; }
        let [low, high] = self.margins_with(y);
        self.margins = NO_MARGINS;
        low <= 2.0 * (high - low)
    }
    // gravity has a value everywhere, other forces do not, and those with changing parameters may send a satellite anywhere
    fn may_refuse(&self) -> bool { self.burns || self.forces.drag.is_some() || self.forces.sunlight.is_some() || self.forces.more.is_some() }
    fn is_lost(&self) -> bool { self.left_range && (self.guide.is_some() || self.work.inside) || self.watchers.iter().flatten().any(Watching::broken) }
    // at once, since some laws remember what they were asked
    fn tells(&self) -> bool { self.guide.as_ref().is_some_and(Guide::tells) }
    fn wanted(&mut self, index: usize, t: f64, y: &State, slope: impl FnOnce() -> State) { self.left_range |= self.tell(Some(index), self.start.shifted(t), y, &slope()).is_none(); }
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
    fn adopt(&mut self, new: &crate::propagator::State) -> Result<State, Error> { observed::numbers(new, if self.free.is_some() { None } else { Some(self.variables) }) }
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
    fn resumed(&mut self, t: f64, _: &State) {
        self.cut = true;
        if let Some(r) = &mut self.recording { r.cut(); }
        if let Some(w) = &mut self.watching { w.restart(t); }
        for w in self.watchers.iter_mut().flatten() { w.restart(t); }
        if let Some(g) = &mut self.guide { g.watching.restart(t); }
    }
    fn is_over(&self) -> bool { self.lost() }
    fn gives_state(&self, event: usize) -> bool { matches!(self.cause(event), Some(Source::Impulse(..))) }
}

/// Where an event comes from.
enum Source<'a> { Impulse(&'a Maneuvers<'a>, usize), Sunlight(usize), More(&'a More<'a>, usize, usize), Burn(&'a Maneuvers<'a>, usize) }

impl<'a> Motion<'a, '_> {
    /// The function of event `k` of the laws that guide the satellite.
    fn switch_law(&mut self, k: usize, date: Epoch, y: &State) -> Option<f64> {
        let (at, a) = self.cartesian(y)?;
        let (slope, attitude) = (self.slope, self.turn_law(k, date, y)?);
        self.guided(y, Some(&slope), |guide, orbit, _| guide.switch(k, date, &at, a, orbit, attitude))
    }
    /// The attitude that such an event is shown.
    fn turn_law(&mut self, k: usize, date: Epoch, y: &State) -> Option<attitude::Motion> {
        let slope = self.slope;
        self.guided(y, Some(&slope), |guide, orbit, world| if guide.frozen(k) { Ok(attitude::Motion::still(guide.rotation(date, orbit, world)?)) } else { guide.motion(date, orbit, world) })
    }
    /// Turns the satellite for any event; false if there is no attitude.
    fn turn_any(&mut self, event: usize, date: Epoch, y: &State) -> bool {
        match self.turning(event) { Some(k) => self.turn_law(k, date, y).is_some(), None => self.turn_for(event, date, y) }
    }
    /// Whether it matters how often and in which order attitudes are asked for.
    fn remembers(&self) -> bool { self.guide.as_ref().is_some_and(|g| g.remembers) }
    /// Turns the engines that burn and have laws of their own; `None` if one has no attitude.
    fn turn_engines(&mut self, date: Epoch, y: &State) -> Option<()> {
        self.work.pushed.clear();
        for (k, force) in self.guide.as_ref()?.engines().enumerate() {
            if !self.work.engines.get(force).and_then(Option::as_ref).is_some_and(|f| f.on(date)) { continue; }
            let known = self.reason.is_some();
            let Some(q) = self.guided(y, None, |guide, orbit, world| guide.for_engine(k, date, orbit, world)) else {
                // Orekit has asked the forces before this one
                if !known && let Ok(y) = self.variables.to_cartesian(y, self.forces.mu) && let Some(why) = self.forces.fault_before(force, date, &y, &mut self.work) { self.reason = Some(why); }
                return None;
            };
            self.work.pushed.push((force, q));
        }
        Some(())
    }
    /// What changes at an event of a force, a manoeuvre or a detector that gives an impulse.
    fn cause(&self, event: usize) -> Option<Source<'a>> {
        if self.turning(event).is_some() { return None; }
        match self.watched(event) {
            Err(event) => self.plane(event).is_none().then(|| self.source(event)),
            Ok(k) => self.forces.maneuvers.and_then(|m| Some(Source::Impulse(m, m.prompted(k)?))),
        }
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
        let cartesian = if y[6] <= 0.0 { Err(no_mass(y[6])) } else { self.variables.to_cartesian(y, self.forces.mu) };
        let cartesian = match cartesian { Ok(y) => y, Err(why) => { self.leaves(why); return None } };
        Some((cartesian, (self.variables != Variables::Cartesian).then_some(y[0])))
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
    output: impl FnMut(usize, &State, &dyn Fn() -> State), mut watching: Option<&mut Watching<'a>>, recording: Option<Recording<7>>, ends: Option<&mut Vec<f64>>)
    -> Result<(Outcome<7>, Option<Recording<7>>), Failure> {
    let wanted: Vec<f64> = wanted.iter().map(|d| d.since(start)).collect();
    let forward = end >= start;
    if let Some(w) = &mut watching { w.begin(forces.mu, start, forward); }
    let mut motion = Motion::new(forces, variables, start, forward, watching)?;
    (motion.recording, motion.ends) = (recording, ends.is_some().then(Vec::new));
    motion.begin(state);
    let outcome = integrate(&mut motion, state, end.since(start), steps, &wanted, output);
    if motion.gave_up(&outcome) { return Err(motion.why_after(&outcome)); }
    if let Ok(o) = &outcome && motion.tell_end(end, o).is_none() { return Err(motion.why()); }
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
