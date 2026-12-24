//! Satellites on analytical models whose state can be changed on the way, as Orekit's propagators with `resetInitialState` and
//! `resetIntermediateState`: a change holds from its date up to the next one, forwards or backwards.
mod matrices;

use super::partials::Start;
use super::{BrouwerLyddane, Circular, EcksteinHechler, Model, Rejected, Zonal};
use crate::frames::{Earth, Spin};
use crate::gnss::partials::Inertial;
use crate::gnss::refit::Orbiting;
use crate::math::fast::normalize_angle;
use crate::math::lanes::Lanes;
use crate::math::Vector3;
use crate::orbits::{convert_anomaly, Anomaly, Elements, Keplerian, Orbit};
use crate::propagation::Variables;
use crate::time::Epoch;
use crate::tle::{propagate_grid, ResonanceCursor, Sgp4, MU};

/// What holds between changes, as Orekit's `TimeSpanMap`. At the date of a change the later value counts.
#[derive(Clone, Debug)]
pub(crate) struct Spans<T> { first: T, later: Vec<(Epoch, T)> }

impl<T: Clone> Spans<T> {
    pub fn new(first: T) -> Self { Self { first, later: Vec::new() } }

    pub fn at(&self, date: Epoch) -> &T {
        let k = self.later.partition_point(|l| l.0 <= date);
        if k == 0 { &self.first } else { &self.later[k - 1].1 }
    }

    /// Another value from a date up to the next change, or back to the previous one.
    pub fn change(&mut self, date: Epoch, value: T, forward: bool) {
        let k = self.later.partition_point(|l| l.0 < date);
        if self.later.get(k).is_none_or(|l| l.0 != date) { self.later.insert(k, (date, self.at(date).clone())); }
        if forward { self.later[k].1 = value; } else if k == 0 { self.first = value; } else { self.later[k - 1].1 = value; }
    }

    pub fn all(&self) -> impl Iterator<Item = &T> { std::iter::once(&self.first).chain(self.later.iter().map(|l| &l.1)) }
}

/// An orbit and the mass (kg) at a date.
#[derive(Clone, Copy, Debug)]
pub struct State { pub date: Epoch, pub orbit: Orbit, pub mass: f64 }

/// How satellites move, with what does not depend on their orbit.
#[derive(Clone, Debug)]
pub enum Theory {
    /// Two-body motion with this central attraction (m^3/s^2) from the initial state; later states bring their own.
    Kepler(f64),
    /// Also with the drag coefficient M2 (rad/s^2).
    BrouwerLyddane(Zonal, f64),
    EcksteinHechler(Zonal),
    /// In TEME. A change of the state changes only the mass, as in Orekit (finding NEW-8).
    Tle(Box<Sgp4>),
    /// A navigation satellite, whose elements are found again from every new state and then hold at all dates (finding NEW-9: Orekit
    /// takes the new state for the one at the reference date of the message).
    Navigation(Box<Orbiting>, Inertial),
}

/// The motion between two changes. The motion of two-line elements and navigation satellites is always the one of the theory.
#[derive(Clone, Debug)]
enum Path { Kepler(Epoch, Orbit), BrouwerLyddane(Box<BrouwerLyddane>), EcksteinHechler(Box<EcksteinHechler>), Whole }

#[derive(Clone, Debug)]
struct Leg { path: Path, mass: f64 }

/// A satellite on its way.
#[derive(Clone, Debug)]
pub struct Flight {
    theory: Theory,
    legs: Spans<Leg>,
    /// The initial state; `None` if it is the one of two-line elements or of a message.
    given: Option<Start>,
    /// Where the next propagation starts.
    pub start: Epoch,
}

impl Flight {
    /// From an osculating orbit; not for two-line elements and navigation satellites.
    pub fn new(theory: Theory, state: &State) -> Result<Self, Rejected> {
        let mut flight = Self { theory, legs: Spans::new(Leg { path: Path::Whole, mass: state.mass }), given: None, start: state.date };
        flight.reset_initial(state, None)?;
        Ok(flight)
    }

    /// With a mass, from its own date.
    pub fn of_tle(model: Sgp4, mass: f64) -> Self {
        let start = model.tle().epoch;
        Self { theory: Theory::Tle(Box::new(model)), legs: Spans::new(Leg { path: Path::Whole, mass }), given: None, start }
    }

    pub fn navigation(satellite: Orbiting, frame: Inertial, mass: f64) -> Self {
        let start = satellite.message.toe.date;
        Self { theory: Theory::Navigation(Box::new(satellite), frame), legs: Spans::new(Leg { path: Path::Whole, mass }), given: None, start }
    }

    pub fn theory(&self) -> &Theory { &self.theory }

    /// Whether every orbit on the way moves on in two-body motion, in variables that the measures of [`crate::events`] can shift.
    pub(crate) fn shifts(&self) -> bool {
        matches!(self.theory, Theory::Kepler(_) | Theory::Tle(_)) && self.legs.all().all(|l| match &l.path {
            Path::Kepler(_, orbit) => !orbit.forced && matches!(orbit.variables, Variables::Cartesian | Variables::Keplerian(_)),
            _ => true,
        })
    }

    /// Starts anew from an osculating state and forgets all changes, unless the orbit is refused. `earth` is needed by navigation satellites only.
    pub fn reset_initial(&mut self, state: &State, earth: Option<&Earth>) -> Result<(), Rejected> {
        let State { date, ref orbit, mass } = *state;
        let given = |orbit: &Orbit| Some(Start { date, position: orbit.position, velocity: orbit.velocity, mu: orbit.mu });
        // Orekit moves the start of the next propagation even if these theories then refuse the orbit
        if let Theory::BrouwerLyddane(..) | Theory::EcksteinHechler(_) = self.theory { (self.start, self.given) = (date, given(orbit)); }
        let path = match &mut self.theory {
            Theory::Kepler(mu) => {
                let orbit = mean_angle(orbit, *mu).ok_or(Rejected::NotElliptic)?;
                self.given = given(&orbit);
                Path::Kepler(date, orbit)
            }
            Theory::BrouwerLyddane(field, m2) => {
                let k = keplerian(orbit)?;
                Path::BrouwerLyddane(Box::new(BrouwerLyddane::from_osculating(date, k, orbit.mu, field, *m2, BrouwerLyddane::SEARCH)?))
            }
            Theory::EcksteinHechler(field) => Path::EcksteinHechler(Box::new(EcksteinHechler::from_osculating(date, circular(orbit)?, field, EcksteinHechler::SEARCH)?)),
            Theory::Tle(_) => { self.given = given(orbit); Path::Whole }
            Theory::Navigation(satellite, frame) => { satellite.refit(date, orbit, *frame, earth.ok_or(Rejected::Singular)?)?; Path::Whole }
        };
        self.legs = Spans::new(Leg { path, mass });
        self.start = if let Theory::Navigation(satellite, _) = &self.theory { satellite.message.toe.date } else { date };
        Ok(())
    }

    /// Changes the state from its date on, or before it, up to the next change. After a failure nothing has changed.
    pub fn reset_from(&mut self, state: &State, forward: bool, earth: Option<&Earth>) -> Result<(), Rejected> {
        let State { date, ref orbit, mass } = *state;
        let path = match &self.theory {
            Theory::Kepler(_) => Path::Kepler(date, *orbit),
            Theory::BrouwerLyddane(field, m2) => {
                let equinoctial = orbit.equinoctial().ok_or(Rejected::NotElliptic)?;
                let (mut mean, found) = BrouwerLyddane::mean_of(date, keplerian(orbit)?, equinoctial, orbit.mu, field, *m2, BrouwerLyddane::SEARCH)?;
                if let Some(x) = found {
                    // Orekit goes back by way of the variables of the state
                    let own = Orbit::new(Variables::Equinoctial(Anomaly::True), x, orbit.mu).and_then(|o| o.convert(orbit.variables));
                    mean = keplerian(&own.ok_or(Rejected::NotElliptic)?)?;
                }
                Path::BrouwerLyddane(Box::new(BrouwerLyddane::from_mean(date, mean, field, *m2)?))
            }
            Theory::EcksteinHechler(field) => {
                let equinoctial = orbit.equinoctial().ok_or(Rejected::NotElliptic)?;
                let mean = EcksteinHechler::mean_of(date, circular(orbit)?, equinoctial, field, EcksteinHechler::SEARCH)?;
                Path::EcksteinHechler(Box::new(EcksteinHechler::from_mean(date, mean, field)?))
            }
            Theory::Tle(_) => Path::Whole,
            Theory::Navigation(..) => return self.reset_initial(state, earth),
        };
        self.legs.change(date, Leg { path, mass }, forward);
        Ok(())
    }

    /// Position, velocity and mass at several dates; NaN where the model stops working.
    pub fn states(&self, dates: &[Epoch], earth: &Earth, out: &mut [[f64; 7]]) {
        if let Theory::Tle(model) = &self.theory {
            // several at a time
            let mut motion = vec![0.0; 6 * dates.len()];
            propagate_grid(std::slice::from_ref(model), dates, &mut motion, 1);
            for ((&date, motion), out) in dates.iter().zip(motion.chunks_exact(6)).zip(out) {
                out[..6].copy_from_slice(motion);
                out[6] = if motion[0].is_nan() { f64::NAN } else { self.legs.at(date).mass };
            }
            return;
        }
        let mut cursor = ResonanceCursor::default();
        for (&date, out) in dates.iter().zip(out) { *out = self.at(date, &mut cursor, |f| f.from_earth(earth, date)).map_or([f64::NAN; 7], |s| s.row()); }
    }

    /// The state at a date; `None` where Orekit's model stops working. `to_inertial` gives the way from the Earth-fixed frame, which
    /// only navigation satellites need: see [`Inertial::from_earth`].
    pub fn at(&self, date: Epoch, cursor: &mut ResonanceCursor, to_inertial: impl FnOnce(Inertial) -> Spin) -> Option<State> {
        let leg = self.legs.at(date);
        let cartesian = |p, v, mu| Orbit::from_motion(Variables::Cartesian, p, v, Vector3::ZERO, mu);
        let orbit = match (&leg.path, &self.theory) {
            (Path::Kepler(start, orbit), _) => orbit.shifted(date.since(*start)),
            (Path::BrouwerLyddane(model), Theory::BrouwerLyddane(field, _)) => {
                let k = model.osculating(date.since(model.start()));
                Orbit::new(Variables::Keplerian(k.kind), k.elements(), field.mu).filter(|_| !k.a.is_nan())
            }
            (Path::EcksteinHechler(model), Theory::EcksteinHechler(field)) => {
                let [[x, y, z, vx, vy, vz]] = model.states(Lanes([date.since(model.start())]));
                if x.is_nan() { None } else { cartesian(Vector3::new(x, y, z), Vector3::new(vx, vy, vz), field.mu) }
            }
            (_, Theory::Tle(model)) => {
                let (p, v) = model.at_minutes(date.since(model.tle().epoch) / 60.0, cursor).ok()?;
                cartesian(p, v, MU)
            }
            (_, Theory::Navigation(satellite, frame)) => {
                let (p, v) = satellite.at(date);
                let (p, v) = to_inertial(*frame).position_velocity(p, v);
                // Orekit computes the rate of the anomaly from the mean one, which has no solution for some extreme hyperbolas
                Orbit::from_motion(Variables::Keplerian(Anomaly::Eccentric), p, v, Vector3::ZERO, satellite.mu).filter(|o| {
                    let [a, e, ..] = o.values;
                    a > 0.0 || o.angle(Anomaly::Mean).is_some_and(|(m, _)| !convert_anomaly(Anomaly::Mean, m, e, Anomaly::Eccentric).is_nan())
                })
            }
            _ => None,
        }?;
        Some(State { date, orbit, mass: leg.mass })
    }
}

impl State {
    /// Position, velocity and mass.
    pub fn row(&self) -> [f64; 7] { let (p, v) = (self.orbit.position, self.orbit.velocity); [p.x, p.y, p.z, v.x, v.y, v.z, self.mass] }
}

/// The orbit with its mean angle and another central attraction.
fn mean_angle(orbit: &Orbit, mu: f64) -> Option<Orbit> {
    let mut values = orbit.values;
    if orbit.variables != Variables::Cartesian { values[5] = orbit.angle(Anomaly::Mean)?.0; }
    Orbit::new(orbit.variables.with_angle(Anomaly::Mean), values, mu)
}

fn keplerian(orbit: &Orbit) -> Result<Keplerian, Rejected> {
    let o = orbit.convert(Variables::Keplerian(Anomaly::Mean)).ok_or(Rejected::NotElliptic)?;
    Ok(Keplerian::new(o.values, o.variables.angle().unwrap_or(Anomaly::Mean)))
}

fn circular(orbit: &Orbit) -> Result<Circular, Rejected> {
    let o = orbit.convert(Variables::Circular(Anomaly::Mean)).ok_or(Rejected::NotElliptic)?;
    Ok(Circular::new(o.values, o.variables.angle().unwrap_or(Anomaly::Mean)))
}

impl Orbit {
    /// The orbit after an impulse, in its variables and with its angles within half a turn of the old ones. Orekit does the latter to the
    /// anomaly of a hyperbola too, though it is not periodic.
    pub(crate) fn after_impulse(&self, delta_v: Vector3) -> Option<Self> {
        let new = Self::from_motion(Variables::Cartesian, self.position, self.velocity + delta_v, Vector3::ZERO, self.mu)?.convert(self.variables)?;
        let Some(kind) = new.variables.angle() else { return Some(new) };
        let mut values = new.values;
        let turning = match new.variables { Variables::Keplerian(_) => 3..5, Variables::Circular(_) => 4..5, _ => 5..5 };
        for i in turning { values[i] = normalize_angle(values[i], self.values[i]); }
        values[5] = normalize_angle(values[5], self.angle(kind)?.0);
        Self::with_rates(new.variables, values, new.rates, new.mu)
    }
}
