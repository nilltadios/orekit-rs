//! Satellites on analytical models whose state can be changed on the way, as Orekit's propagators with `resetInitialState` and
//! `resetIntermediateState`: a change holds from its date up to the next one, forwards or backwards.
pub mod effects;
mod matrices;

use self::effects::SmallEffect;
use super::partials::Start;
use super::{BrouwerLyddane, Circular, EcksteinHechler, Model, Rejected, Zonal};
use crate::frames::{Earth, FullTransform, Spin};
use crate::gnss::partials::Inertial;
use crate::gnss::refit::Orbiting;
use crate::math::fast::normalize_angle;
use crate::math::lanes::Lanes;
use crate::math::Vector3;
use crate::orbits::{Anomaly, Elements, Keplerian, Orbit};
use crate::propagation::Variables;
use crate::time::Epoch;
use crate::tle::{propagate_grid, ResonanceCursor, Sgp4, MU};

/// What holds between changes, as Orekit's `TimeSpanMap`. At the date of a change the later value counts.
#[derive(Clone, Debug)]
pub struct Spans<T> { first: T, later: Vec<(Epoch, T)> }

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
    /// In TEME. A change of the state changes only the mass, as in Orekit (finding F265).
    Tle(Box<Sgp4>),
    /// A navigation satellite, whose elements are found again from every new state and then hold at all dates (finding F266: Orekit
    /// takes the new state for the one at the reference date of the message).
    Navigation(Box<Orbiting>, Inertial),
    /// Several flights in one frame, one after the other, as in Orekit's `AggregateBoundedPropagator`. The state cannot be changed.
    Joined(Box<Spans<Flight>>),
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
    /// Small changes that are added to the motion, one after the other, if this is one of Orekit's `AdapterPropagator`s.
    effects: Option<Vec<SmallEffect>>,
    /// Whether there is no state at the start of the flight without them. Orekit begins there for each state, so it gives none at all.
    stuck: bool,
    /// Where the next propagation starts.
    pub start: Epoch,
    /// The same for the flight without the small effects, which in Orekit is where the last state was asked for.
    pub(crate) below: Epoch,
}

/// The way from the Earth-fixed frame, which only navigation satellites need: for position and velocity, or with the acceleration as well, which Orekit's orbits have.
#[derive(Clone, Copy)]
pub(crate) enum ToInertial<'x> { Moving(&'x dyn Fn(Inertial) -> Spin), Whole(&'x dyn Fn() -> FullTransform) }

/// A state, and the orbit that the attitude follows if it is another.
pub(crate) struct Placed { pub state: State, pub facing: Option<Orbit> }

impl Flight {
    /// From an osculating orbit; not for two-line elements and navigation satellites.
    pub fn new(theory: Theory, state: &State) -> Result<Self, Rejected> {
        let mut flight = Self { theory, legs: Spans::new(Leg { path: Path::Whole, mass: state.mass }), given: None, effects: None, stuck: false, start: state.date, below: state.date };
        flight.reset_initial(state, None)?;
        Ok(flight)
    }

    /// With a mass, from its own date.
    pub fn of_tle(model: Sgp4, mass: f64) -> Self {
        let start = model.tle().epoch;
        Self::whole(Theory::Tle(Box::new(model)), mass, start)
    }

    pub fn navigation(satellite: Orbiting, frame: Inertial, mass: f64) -> Self {
        let start = satellite.message.toe.date;
        Self::whole(Theory::Navigation(Box::new(satellite), frame), mass, start)
    }

    fn whole(theory: Theory, mass: f64, start: Epoch) -> Self { Self { theory, legs: Spans::new(Leg { path: Path::Whole, mass }), given: None, effects: None, stuck: false, start, below: start } }

    /// Copies of flights one after the other, each with the first and the last date of its use, as in Orekit's `AggregateBoundedPropagator`: a flight is used
    /// from its first date up to that of the next one, also after its last date, and the earliest one also before. Of two with the same first date the later in
    /// the list counts. Also gives the first and last date of all. `None` without flights or for flights in different frames.
    pub fn joined(parts: &[(&Flight, [Epoch; 2])]) -> Option<(Self, [Epoch; 2])> {
        let &(first, dates) = parts.iter().rev().min_by_key(|p| p.1[0])?;
        if parts.iter().any(|p| p.0.in_teme() != first.in_teme() || p.0.in_eme2000() != first.in_eme2000()) { return None; }
        let (mut spans, mut last) = (Spans::new(first.clone()), dates);
        for &(flight, dates) in parts {
            spans.change(dates[0], flight.clone(), true);
            if dates[0] >= last[0] { last = dates; }
        }
        Some((Self::whole(Theory::Joined(Box::new(spans)), f64::NAN, first.initial_date()), [dates[0], last[1]]))
    }

    /// The same flight with small effects, as Orekit's `AdapterPropagator`. New states go to the flight without them, so the effects come on top
    /// of a state that already has them, as in Orekit (finding F270).
    pub fn with_effects(self, effects: Vec<SmallEffect>) -> Self { Self { start: self.initial_date(), below: self.start, effects: Some(effects), stuck: self.starts_nowhere(), ..self } }

    /// The date of the initial state.
    fn initial_date(&self) -> Epoch {
        match (&self.given, &self.theory) {
            (Some(start), _) => start.date,
            (_, Theory::Tle(model)) => model.tle().epoch,
            (_, Theory::Navigation(satellite, _)) => satellite.message.toe.date,
            (_, Theory::Joined(parts)) => parts.first.initial_date(),
            _ => self.start,
        }
    }

    /// Only the models that can refuse an orbit can lack the state at the start.
    fn starts_nowhere(&self) -> bool {
        let refuses = matches!(self.theory, Theory::BrouwerLyddane(..) | Theory::EcksteinHechler(_));
        refuses && self.undisturbed(self.initial_date(), &mut ResonanceCursor::default(), ToInertial::Moving(&|_| unreachable!())).is_none()
    }

    /// Whether the states are in TEME.
    pub(crate) fn in_teme(&self) -> bool { match &self.theory { Theory::Tle(_) => true, Theory::Joined(parts) => parts.first.in_teme(), _ => false } }
    pub(crate) fn in_eme2000(&self) -> bool { match &self.theory { Theory::Navigation(_, frame) => *frame == Inertial::Eme2000, Theory::Joined(parts) => parts.first.in_eme2000(), _ => false } }
    pub fn has_effects(&self) -> bool { self.effects.is_some() }

    pub fn theory(&self) -> &Theory { &self.theory }

    /// Whether every orbit on the way moves on in two-body motion, in variables that the measures of [`crate::events`] can shift.
    pub(crate) fn shifts(&self) -> bool {
        if let Theory::Joined(parts) = &self.theory { return parts.all().all(Flight::shifts); }
        matches!(self.theory, Theory::Kepler(_) | Theory::Tle(_)) && self.legs.all().all(|l| match &l.path {
            Path::Kepler(_, orbit) => matches!(orbit.variables, Variables::Cartesian | Variables::Keplerian(_)),
            _ => true,
        })
    }

    /// Starts anew from an osculating state and forgets all changes, unless the orbit is refused. `earth` is needed by navigation satellites only.
    pub fn reset_initial(&mut self, state: &State, earth: Option<&Earth>) -> Result<(), Rejected> {
        let done = self.begin_at(state, earth);
        if self.effects.is_some() { self.stuck = self.starts_nowhere(); }
        done
    }

    fn begin_at(&mut self, state: &State, earth: Option<&Earth>) -> Result<(), Rejected> {
        let State { date, ref orbit, mass } = *state;
        let start = self.start;
        let given = |orbit: &Orbit| Some(Start { date, position: orbit.position, velocity: orbit.velocity, mu: orbit.mu });
        // Orekit moves the start of the next propagation even if these theories then refuse the orbit
        if let Theory::BrouwerLyddane(..) | Theory::EcksteinHechler(_) = self.theory { (self.start, self.given) = (if self.effects.is_some() { start } else { date }, given(orbit)); }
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
            Theory::Joined(_) => return Err(Rejected::Fixed),
        };
        self.legs = Spans::new(Leg { path, mass });
        // with effects, Orekit moves only the start of the flight without them
        self.below = if let Theory::Navigation(satellite, _) = &self.theory { satellite.message.toe.date } else { date };
        self.start = if self.effects.is_some() { start } else { self.below };
        Ok(())
    }

    /// Another mass at all dates, for a motion that is always that of the theory.
    pub(crate) fn weigh(&mut self, mass: f64) { self.legs = Spans::new(Leg { path: Path::Whole, mass }); }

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
            Theory::Joined(_) => return Err(Rejected::Fixed),
        };
        self.legs.change(date, Leg { path, mass }, forward);
        if self.stuck { self.stuck = self.starts_nowhere(); }
        Ok(())
    }

    /// Position, velocity and mass at several dates; NaN where the model stops working.
    pub fn states(&self, dates: &[Epoch], earth: &Earth, out: &mut [[f64; 7]]) {
        if let (Theory::Tle(model), None) = (&self.theory, &self.effects) {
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
        for (&date, out) in dates.iter().zip(out) { *out = self.at(date, &mut cursor, &|f| f.from_earth(earth, date)).map_or([f64::NAN; 7], |s| s.row()); }
    }

    /// The state at a date; `None` where Orekit's model stops working. `to_inertial` gives the way from the Earth-fixed frame, which
    /// only navigation satellites need: see [`Inertial::from_earth`].
    pub fn at(&self, date: Epoch, cursor: &mut ResonanceCursor, to_inertial: &dyn Fn(Inertial) -> Spin) -> Option<State> { self.place(date, cursor, ToInertial::Moving(to_inertial)).map(|p| p.state) }

    pub(crate) fn place(&self, date: Epoch, cursor: &mut ResonanceCursor, to_inertial: ToInertial) -> Option<Placed> {
        // the cursor holds for one satellite only
        let plain = if let Theory::Joined(parts) = &self.theory { parts.at(date).place(date, &mut ResonanceCursor::default(), to_inertial).map(|p| p.state) } else { self.undisturbed(date, cursor, to_inertial) }?;
        let Some(effects) = &self.effects else { return Some(Placed { state: plain, facing: None }) };
        if self.stuck { return None; }
        let state = effects.iter().try_fold(plain, |s, e| e.apply(&s))?;
        Some(Placed { state, facing: Some(plain.orbit) })
    }

    /// The orbit that the attitude follows, which knows nothing of the small effects.
    pub(crate) fn faced(&self, date: Epoch, cursor: &mut ResonanceCursor, to_inertial: ToInertial) -> Option<Orbit> {
        if self.stuck { return None; }
        if let Theory::Joined(parts) = &self.theory { return Some(parts.at(date).place(date, &mut ResonanceCursor::default(), to_inertial)?.state.orbit); }
        Some(self.undisturbed(date, cursor, to_inertial)?.orbit)
    }

    /// Whether the orbits have the acceleration of Orekit's. For the theories with zonal terms and navigation satellites it follows from their formulas, which here give the velocity only.
    pub(crate) fn accelerates(&self) -> bool {
        match &self.theory { Theory::Kepler(_) | Theory::Tle(_) => true, Theory::Joined(parts) => parts.all().all(Flight::accelerates), _ => false }
    }

    fn undisturbed(&self, date: Epoch, cursor: &mut ResonanceCursor, to_inertial: ToInertial) -> Option<State> {
        let leg = self.legs.at(date);
        let cartesian = |p, v, mu| Orbit::from_motion(Variables::Cartesian, p, v, Vector3::ZERO, mu);
        let orbit = match (&leg.path, &self.theory) {
            (Path::Kepler(start, orbit), _) => orbit.shifted(date.since(*start)),
            (Path::BrouwerLyddane(model), Theory::BrouwerLyddane(field, _)) => {
                let dt = date.since(model.start());
                if let ToInertial::Whole(_) = to_inertial {
                    let [elements, rates] = model.drifting(dt);
                    Orbit::with_rates(Variables::Keplerian(Anomaly::Mean), elements, rates, field.mu).filter(|_| !elements[0].is_nan())
                } else {
                    let k = model.osculating(dt);
                    Orbit::new(Variables::Keplerian(k.kind), k.elements(), field.mu).filter(|_| !k.a.is_nan())
                }
            }
            (Path::EcksteinHechler(model), Theory::EcksteinHechler(field)) => if let ToInertial::Whole(_) = to_inertial {
                let s = model.motion(date.since(model.start()));
                Orbit::from_motion(Variables::Cartesian, s.position, s.velocity, s.acceleration, field.mu).filter(|_| !s.position.x.is_nan())
            } else {
                let [[x, y, z, vx, vy, vz]] = model.states(Lanes([date.since(model.start())]));
                if x.is_nan() { None } else { cartesian(Vector3::new(x, y, z), Vector3::new(vx, vy, vz), field.mu) }
            }
            (_, Theory::Tle(model)) => {
                let (p, v) = model.at_minutes(date.since(model.tle().epoch) / 60.0, cursor).ok()?;
                cartesian(p, v, MU)
            }
            (_, Theory::Navigation(satellite, frame)) => match to_inertial {
                ToInertial::Moving(f) => satellite.orbit_at(date, &f(*frame)),
                ToInertial::Whole(f) => satellite.whole_orbit_at(date, &f()),
            },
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
        values[5] = normalize_angle(values[5], self.angle_alone(kind)?);
        Self::with_rates(new.variables, values, new.rates, new.mu)
    }
}

#[cfg(test)]
mod tests {
    use super::effects::{Impulse, SmallEffect};
    use super::*;

    const MU: f64 = 3.986004415e14;
    const START: Epoch = Epoch::J2000;

    fn state(a: f64, seconds: f64, mass: f64) -> State {
        State { date: START.shifted(seconds), orbit: Orbit::new(Variables::Keplerian(Anomaly::Mean), [a, 0.01, 1.0, 0.5, 6.2, 0.1], MU).unwrap(), mass }
    }
    fn flight(a: f64) -> Flight { Flight::new(Theory::Kepler(MU), &state(a, 0.0, 1000.0)).unwrap() }
    fn at(flight: &Flight, seconds: f64) -> State { flight.at(START.shifted(seconds), &mut ResonanceCursor::default(), &|_| unreachable!()).unwrap() }

    #[test]
    fn a_new_state_holds_up_to_the_next_change() {
        let mut f = flight(7e6);
        f.reset_from(&state(8e6, 1000.0, 900.0), true, None).unwrap();
        f.reset_from(&state(9e6, 3000.0, 800.0), true, None).unwrap();
        f.reset_from(&state(6.9e6, 2000.0, 700.0), false, None).unwrap();
        let masses = [-1.0, 0.0, 999.0, 1000.0, 1999.0, 2000.0, 2999.0, 3000.0, 1e6].map(|t| at(&f, t).mass);
        assert_eq!(masses, [1000.0, 1000.0, 1000.0, 700.0, 700.0, 900.0, 900.0, 800.0, 800.0]);
        f.reset_initial(&state(7e6, 50.0, 600.0), None).unwrap();
        assert_eq!([at(&f, -1e4).mass, at(&f, 1e4).mass, f.start.since(START)], [600.0, 600.0, 50.0]);
    }

    #[test]
    fn a_small_impulse_moves_the_satellite_like_a_real_one() {
        let (f, dt) = (flight(7e6), 1000.0);
        let before = at(&f, dt);
        let kick = before.orbit.velocity.normalize().scale(0.01);
        let mut real = f.clone();
        real.reset_from(&State { orbit: before.orbit.after_impulse(kick).unwrap(), ..before }, true, None).unwrap();
        let effect = SmallEffect::Impulse(Impulse::new(before.date, &before.orbit, None, kick, 300.0).unwrap());
        let small = f.clone().with_effects(vec![effect.clone()]);
        let apart = |a: &Flight, b: &Flight, t: f64| (at(a, t).orbit.position - at(b, t).orbit.position).norm();
        assert_eq!(apart(&small, &f, dt), 0.0);
        assert!(apart(&real, &f, 7000.0) > 100.0 && apart(&small, &real, 7000.0) < 0.1);
        assert!(at(&small, 7000.0).mass < 1000.0);
        // the drift by J2 comes on top, and grows
        let drift = SmallEffect::Drift(effect.drift(&before, false, [6378136.46, MU, 1.0826e-3]).unwrap());
        let both = f.clone().with_effects(vec![effect, drift]);
        assert!(apart(&both, &small, 9e5) > 5.0 * apart(&both, &small, 1e5) && apart(&both, &small, 1e5) > 0.0);
    }

    #[test]
    fn joined_flights_change_over_at_the_first_date_of_the_next_one() {
        let (low, high) = (flight(7e6), flight(8e6));
        let span = |a: f64, b: f64| [START.shifted(a), START.shifted(b)];
        let (mut all, dates) = Flight::joined(&[(&high, span(500.0, 900.0)), (&low, span(-100.0, 700.0))]).unwrap();
        assert_eq!(dates, span(-100.0, 900.0));
        for (t, part) in [(-1000.0, &low), (499.0, &low), (500.0, &high), (5000.0, &high)] { assert_eq!(at(&all, t).orbit.position, at(part, t).orbit.position); }
        assert_eq!(all.reset_from(&state(7e6, 0.0, 1.0), true, None), Err(Rejected::Fixed));
        assert!(Flight::joined(&[]).is_none());
    }

    const LINES: [&str; 2] = ["1 25544U 98067A   08264.51782528 -.00002182  00000-0 -11606-4 0  2927", "2 25544  51.6416 247.4627 0006703 130.5360 325.0288 15.72125391563537"];

    fn earth() -> Earth {
        let utc = crate::time::Utc::parse_tai_utc_dat(" 1972 JAN  1 =JD 2441317.5  TAI-UTC=  10.0       S + (MJD - 41317.) X 0.0      S").unwrap();
        Earth { utc, eop: crate::frames::Eop::EMPTY }
    }

    /// Several dates at a time give all numbers of the states.
    #[test]
    fn states_of_a_tle() {
        let earth = earth();
        let f = Flight::of_tle(Sgp4::new(crate::tle::Tle::parse(LINES[0], LINES[1], &earth.utc).unwrap()), 250.0);
        let dates = [100.0, 2000.0, 3500.0].map(|t| f.start.shifted(t));
        let mut out = [[0.0; 7]; 3];
        f.states(&dates, &earth, &mut out);
        for (date, out) in dates.into_iter().zip(out) { assert_eq!(out, f.at(date, &mut ResonanceCursor::default(), &|frame| frame.from_earth(&earth, date)).unwrap().row()); }
        assert!(out.iter().all(|s| s[5] != 0.0));
    }

    /// What holds for the theory is not enough: also the variables count.
    #[test]
    fn which_flights_are_shifted_or_have_derivatives_by_drag() {
        let in_variables = |variables| {
            let s = state(7e6, 0.0, 1000.0);
            Flight::new(Theory::Kepler(MU), &State { orbit: s.orbit.convert(variables).unwrap(), ..s }).unwrap()
        };
        assert!(in_variables(Variables::Cartesian).shifts() && !in_variables(Variables::Equinoctial(Anomaly::Mean)).shifts());
        assert!(flight(7e6).matrices_with_drag(&earth(), &[START], &mut [Default::default()]).is_none());
    }
}
