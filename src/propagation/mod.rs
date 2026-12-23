//! Numerical orbit propagation in Cartesian coordinates or orbital elements.
mod dp853;
pub(crate) mod events;
mod gravity;
mod icgem;
mod maneuvers;
mod ode;
mod partials;
pub(crate) mod sunlight;
mod variables;
pub use events::{Action, Event, Occurrence};
pub use gravity::{Gravity, GravityWork, HessianWork};
pub use icgem::GravityFile;
pub use maneuvers::{Burn, Cost, Impulse, Maneuvers, Trigger, Watch};
pub use ode::{integrate, Failure, Outcome, Problem, Recording, Step, Steps};
pub use partials::{propagate_with_partials, Parameter, Tangent};
pub(crate) use partials::{follow, reach, Snapshot};
pub use sunlight::Sunlight;
pub use variables::Variables;

use crate::atmosphere::{msis::Seasons, Drag};
use crate::bodies::{Body, Ephemeris, Moment};
use crate::events::Watching;
use crate::frames::{Earth, EopValues, NutationGrid, Spin};
use crate::math::Vector3;
use crate::tides::{TideWork, Tides};
use crate::time::Epoch;
use partials::Along;
use std::ops::Add;
use variables::Rates;

/// Forces on the satellite, besides the central attraction. They are added in the order of the fields,
/// with the central attraction last.
#[derive(Default)]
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
    pub maneuvers: Option<&'a Maneuvers<'a>>,
}

/// Work space for one propagation, remembering the last Earth rotation and tides: the last two stages of a step share a date.
#[derive(Default)]
pub struct Work { gravity: GravityWork, last: Option<(Epoch, EopValues, Spin)>, seasons: Seasons, tides: TideWork,
    /// When each engine was on.
    firing: Vec<maneuvers::Firing> }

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
                let body = ephemeris.position(body, moment);
                a = a + third_body(p, body, gm);
                along.third_body(p, body, gm);
            }
        }
        if self.relativity {
            a = a + relativity(p, v, self.mu);
            along.relativity(p, v, self.mu);
        }
        if let Some((light, ephemeris, earth)) = &self.sunlight {
            let sun = ephemeris.position(Body::Sun, Moment::new(date));
            let q = self.to_earth_fixed(earth, date, work).rotation;
            a = a + light.acceleration(p, sun, &light.angles(q.apply(p), q.apply(sun)), y[6]);
            along.sunlight(light, p, sun, q, y[6]);
        }
        if let Some(drag) = &self.drag {
            let spin = self.to_earth_fixed(drag.earth, date, work);
            a = a + along.drag(drag, date, [p, v], y[6], &spin, &mut work.seasons);
        }
        if let Some(tides) = &self.tides {
            let (e, spin) = self.orientation(tides.earth, date, work);
            tides.update(date, &e, spin.rotation, &mut work.tides);
            for (field, cs) in tides.fields(&work.tides) { a = a + along.field(field, cs, spin.rotation, p, &mut work.gravity); }
        }
        if let Some(m) = self.maneuvers { a = self.add_thrust(m, date, y, work, along, a); }
        a
    }

    /// Acceleration of a GCRF state by all but the central attraction.
    pub(crate) fn acceleration(&self, date: Epoch, y: &State, work: &mut Work) -> Vector3 { self.add_accelerations(date, y, work, &mut (), Vector3::ZERO) }

    /// Time derivative of a GCRF state.
    pub fn derivative(&self, date: Epoch, y: &State, work: &mut Work) -> State { self.derivative_along(date, y, work, &mut ()) }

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
const C2: f64 = 299792458.0 * 299792458.0;

/// Schwarzschild correction (IERS 2010 conventions, equation 10.12, first term).
fn relativity(p: Vector3, v: Vector3, gm: f64) -> Vector3 {
    let r2 = p.norm_sq();
    let r = r2.sqrt();
    Vector3::combine([4.0 * gm / r - v.norm_sq(), 4.0 * p.dot(v)], [p, v]).scale(gm / (r2 * r * C2))
}

/// One propagation, with times in seconds from its start.
struct Motion<'a, 'w> { forces: &'a Forces<'a>, variables: Variables, start: Epoch, forward: bool, work: Work,
    watching: Option<&'w mut Watching<'a>>,
    recording: Option<Recording<7>>,
    /// Set when the elements stopped describing an orbit, or became singular, or when no mass was left.
    left_range: bool }

impl Motion<'_, '_> {
    fn slope_along(&mut self, t: f64, y: &State, along: &mut impl Along) -> State {
        let date = self.start.shifted(t);
        if self.forces.maneuvers.is_some() && y[6] <= 0.0 { self.left_range = true; return [f64::NAN; 7]; }
        if self.variables == Variables::Cartesian { return self.forces.derivative_along(date, y, &mut self.work, along); }
        let Some(at) = self.variables.response(y, self.forces.mu) else { self.left_range = true; return [f64::NAN; 7] };
        let (p, v) = (at.position, at.velocity);
        let rates = Rates { partials: &at.partials, sum: [0.0; 6] };
        let [a, b, c, d, e, f] = self.forces.add_accelerations(date, &[p.x, p.y, p.z, v.x, v.y, v.z, y[6]], &mut self.work, along, rates).sum;
        along.central(p, self.forces.mu);
        let rates = [a, b, c, d, e, f + at.rate, self.forces.mass_rate(date, &self.work)];
        self.left_range |= rates.iter().any(|r| r.is_nan());
        rates
    }
}

impl Problem<7> for Motion<'_, '_> {
    fn slope(&mut self, t: f64, y: &State) -> State { self.slope_along(t, y, &mut ()) }
    /// In Orekit's order, which decides between events at the same time.
    fn events(&self) -> Vec<Event> {
        let m = self.forces.maneuvers;
        let light = self.forces.sunlight.iter().flat_map(|_| Sunlight::EVENTS);
        let watched = self.watching.iter().flat_map(|w| w.events());
        m.iter().flat_map(|m| m.impulse_events()).chain(watched).chain(light).chain(m.iter().flat_map(|m| m.burn_events())).collect()
    }
    fn switch(&mut self, event: usize, t: f64, y: &State) -> f64 {
        let event = match self.watched(event) {
            Ok(k) => return self.seen(y).map_or(f64::NAN, |(w, y, a)| w.switch(k, t, &y, a)),
            Err(event) => event,
        };
        let date = self.start.shifted(t);
        let source = self.source(event);
        if let Some((m, Source::Burn(i))) = source { return m.burn_switch(i, date); }
        let Some(y) = self.variables.to_cartesian(y, self.forces.mu) else { self.left_range = true; return f64::NAN };
        if let Some((m, Source::Impulse(i))) = source { return m.impulse_switch(i, date, &y); }
        let Some((light, ephemeris, earth)) = &self.forces.sunlight else { return f64::NAN };
        let event = event - self.forces.maneuvers.map_or(0, |m| m.impulses.len());
        let q = self.forces.to_earth_fixed(earth, date, &mut self.work).rotation;
        let sun = ephemeris.position(Body::Sun, Moment::new(date));
        Sunlight::switch(event, &light.angles(q.apply(Vector3::new(y[0], y[1], y[2])), q.apply(sun)))
    }
    fn sign(&mut self, event: usize, t: f64, y: &State) -> Option<f64> {
        let k = self.watched(event).ok()?;
        let (w, y, a) = self.seen(y)?;
        w.sign(k, t, &y, a)
    }
    fn max_check(&mut self, event: usize, t: f64, y: &State) -> Option<f64> {
        let event = match self.watched(event) {
            Ok(k) => return self.seen(y).map(|(w, y, a)| w.max_check(k, t, &y, a)),
            Err(event) => event,
        };
        let Some((m, Source::Burn(i))) = self.source(event) else { return None };
        Some(m.burn_check(i, self.start.shifted(t), self.forward))
    }
    fn respond(&mut self, event: &Occurrence, _y: &State, action: Action) -> Action {
        if let Some(r) = &mut self.recording { r.event(event.t); }
        match (self.watched(event.event), &mut self.watching) { (Ok(k), Some(w)) => w.respond(k, event.t, event.increasing), _ => action }
    }
    fn restart(&mut self, event: &Occurrence, y: &State) -> (f64, State) {
        let date = self.start.shifted(event.t);
        if let Some(r) = &mut self.recording { r.cut(); }
        if let Some(w) = &mut self.watching { w.restart(); }
        let source = self.watched(event.event).err().and_then(|event| self.source(event));
        match source {
            Some((_, Source::Impulse(i))) => {
                let y = self.forces.after_impulse(i, self.forward, date, self.variables, y, &mut self.work);
                self.left_range |= y.is_none();
                // Orekit goes on from the date
                return (date.since(self.start), y.unwrap_or([f64::NAN; 7]));
            }
            Some((_, Source::Burn(i))) => self.work.switched(i, date, event.increasing),
            _ => {}
        }
        (event.t, *y)
    }
    // elements that describe no orbit end the propagation
    fn every_point(&self) -> bool { self.forces.maneuvers.is_some() && self.variables != Variables::Cartesian }
    fn accepted(&mut self, step: &mut Step<7>) {
        let Some(mut recording) = self.recording.take() else { return };
        recording.accept(step, self);
        self.recording = Some(recording);
    }
}

/// Where an event comes from.
enum Source { Impulse(usize), Sunlight, Burn(usize) }

impl<'a> Motion<'a, '_> {
    /// The number of a detector that watches the propagation, or else the number that an event of the forces has without them.
    fn watched(&self, event: usize) -> Result<usize, usize> {
        let (first, n) = (self.forces.maneuvers.map_or(0, |m| m.impulses.len()), self.watching.as_ref().map_or(0, |w| w.len()));
        if event < first { Err(event) } else if event < first + n { Ok(event - first) } else { Err(event - n) }
    }
    /// What detectors see of a state: its Cartesian form and the semi-major axis if that is integrated.
    fn seen(&mut self, y: &State) -> Option<(&mut Watching<'a>, State, Option<f64>)> {
        let cartesian = if y[6] <= 0.0 { None } else { self.variables.to_cartesian(y, self.forces.mu) };
        self.left_range |= cartesian.is_none();
        Some((self.watching.as_deref_mut()?, cartesian?, (self.variables != Variables::Cartesian).then_some(y[0])))
    }
    /// `None` without manoeuvres.
    fn source(&self, event: usize) -> Option<(&'a Maneuvers<'a>, Source)> {
        let m = self.forces.maneuvers?;
        let light = if self.forces.sunlight.is_some() { Sunlight::EVENTS.len() } else { 0 };
        let impulses = m.impulses.len();
        Some((m, if event < impulses { Source::Impulse(event) } else if event < impulses + light { Source::Sunlight } else { Source::Burn(event - impulses - light) }))
    }
}

/// Propagates `state` from `start` to `end`. `output` receives the index and state for each date in `wanted`,
/// which must go from `start` towards `end`. All states are in `variables`. In elements, Orekit may fail where this does
/// not: it also evaluates forces at points that this integrator can leave out, and refuses elements out of range there.
pub fn propagate(forces: &Forces, variables: Variables, start: Epoch, state: &State, end: Epoch, steps: &Steps<7>, wanted: &[Epoch],
    output: impl FnMut(usize, &State)) -> Result<Outcome<7>, Failure> {
    propagate_watching(forces, variables, start, state, end, steps, wanted, output, None)
}

/// The same while detectors look for events, which may stop the propagation; what they find is left in `watching`. The
/// result counts events of impulses first, then those of the detectors, then those of the other forces.
#[allow(clippy::too_many_arguments)]
pub fn propagate_watching<'a>(forces: &'a Forces<'a>, variables: Variables, start: Epoch, state: &State, end: Epoch, steps: &Steps<7>, wanted: &[Epoch],
    output: impl FnMut(usize, &State), watching: Option<&mut Watching<'a>>) -> Result<Outcome<7>, Failure> {
    run(forces, variables, start, state, end, steps, wanted, output, watching, None).map(|(outcome, _)| outcome)
}

/// The same as `propagate`, keeping all steps instead of the states at chosen dates.
pub fn record(forces: &Forces, variables: Variables, start: Epoch, state: &State, end: Epoch, steps: &Steps<7>) -> Result<(Outcome<7>, Recording<7>), Failure> {
    let (outcome, recording) = run(forces, variables, start, state, end, steps, &[], |_, _| (), None, Some(Recording::default()))?;
    Ok((outcome, recording.unwrap_or_default()))
}

#[allow(clippy::too_many_arguments)]
fn run<'a>(forces: &'a Forces<'a>, variables: Variables, start: Epoch, state: &State, end: Epoch, steps: &Steps<7>, wanted: &[Epoch],
    mut output: impl FnMut(usize, &State), mut watching: Option<&mut Watching<'a>>, recording: Option<Recording<7>>) -> Result<(Outcome<7>, Option<Recording<7>>), Failure> {
    let wanted: Vec<f64> = wanted.iter().map(|d| d.since(start)).collect();
    let forward = end >= start;
    let work = Work { firing: forces.maneuvers.map_or(Vec::new(), |m| m.firing(start, forward)), ..Work::default() };
    if let Some(w) = &mut watching { w.begin(forces.mu, start, forward); }
    let mut motion = Motion { forces, variables, start, forward, work, watching, recording, left_range: false };
    let outcome = integrate(&mut motion, state, end.since(start), steps, &wanted, |i, y, _| output(i, y));
    let Motion { left_range, watching, recording, .. } = motion;
    if left_range { return Err(Failure::Singular); }
    if let (Ok(o), Some(w)) = (&outcome, watching) {
        if w.broken() { return Err(Failure::Singular); }
        w.end(o.t);
    }
    outcome.map(|o| (o, recording))
}
