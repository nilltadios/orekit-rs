//! Orbits known over a span of time without integrating again: a table of states, the steps of a propagation, several of
//! these one after the other, and any of them corrected for a manoeuvre with the drift by J2 that it causes.
//! The counterparts of Orekit's `Ephemeris`, `IntegratedEphemeris`, `AggregateBoundedPropagator`, `AdapterPropagator` and
//! `J2DifferentialEffect`.
use crate::attitude::Motion;
use crate::covariance::{self, Representation};
use crate::errors::{Error, Hipparchus, Orekit};
use crate::interpolation::{Found, Interpolator, Path, States};
use crate::math::fast::{sin_cos, tan};
use crate::math::matrix::Matrix6;
use crate::math::Rotation;
use crate::orbits::{Anomaly, Orbit};
use crate::propagation::{record, Failure, Forces, Recording, Steps, Variables};
use crate::propagator::{never_there, out_of_range};
use crate::time::{beyond, too_few, Epoch};
use std::sync::Arc;

/// How far (s) the steps of a propagation are extrapolated.
const BEYOND: f64 = 1.0;

#[derive(Clone, Copy, Debug)]
pub struct State {
    pub orbit: Orbit,
    pub mass: f64,
    /// Known for the steps of a propagation, otherwise 0.
    pub mass_rate: f64,
    /// Known for tables with attitudes, otherwise at rest in the frame of the orbit.
    pub attitude: Motion,
}

/// What gives the state of a satellite at any date in a span of time.
pub trait Stored {
    /// The earliest and the latest date.
    fn span(&self) -> (Epoch, Epoch);
    /// An error for dates outside.
    fn at(&self, date: Epoch) -> Result<State, Error>;
    /// The covariance at a date, if there are covariances.
    fn covariance(&self, _date: Epoch) -> Result<Option<Matrix6>, Error> { Ok(None) }
    /// Whether a propagator can go to a date outside of the span, if there is a state at all.
    fn reaches(&self, _date: Epoch) -> bool { true }
    /// The date of the state that a question for a date gives, which is another one after a last step without length: there event functions stay as they are.
    fn dated(&self, date: Epoch) -> Epoch { date }
    /// Whether the initial state of a propagator with this lacks the numbers that it computes, as with Orekit's `Ephemeris` (F403).
    fn starts_plain(&self) -> bool { true }
}

/// States at some dates and how to interpolate between them.
#[derive(Clone, Debug)]
pub struct Table {
    span: (Epoch, Epoch),
    dates: Vec<Epoch>,
    orbits: Vec<Orbit>,
    masses: Vec<f64>,
    attitudes: Vec<Motion>,
    interpolator: Interpolator,
    covariances: Option<Covariances>,
}

/// Covariances for the dates of a table, about `from`, and what to give them about in between.
#[derive(Clone, Debug)]
pub struct Covariances { pub matrices: Vec<Matrix6>, pub interpolator: covariance::Interpolator, pub from: Representation, pub to: Representation }

impl Table {
    /// `masses` and `attitudes` may be empty if the interpolator does not use them. The dates may be in any order,
    /// but the span goes from the first to the last one given, as in Orekit. An error if there are too few states or the first one
    /// cannot be interpolated.
    pub fn new(dates: &[Epoch], orbits: &[Orbit], masses: &[f64], attitudes: &[Motion], interpolator: Interpolator, covariances: Option<Covariances>) -> Result<Self, Error> {
        let n = dates.len();
        let fits = |used: bool, len: usize| if used { len == n } else { len == 0 || len == n };
        let too_little = |n: usize| Err(Error::new(Orekit::NotEnoughData, [n.into()]));
        let parts = [Some(interpolator.path), interpolator.mass, interpolator.attitude, interpolator.extra];
        if n == 0 || parts.into_iter().flatten().any(|nodes| nodes.points > n) { return too_little(n); }
        if let Some(c) = &covariances {
            let (many, points) = (c.matrices.len(), c.interpolator.nodes.points.max(c.interpolator.orbit.points));
            if many == 0 { return Err(too_few(0, points)); }
            if points > many { return too_little(many); }
            if many != n { return Err(Error::new(Hipparchus::DimensionsMismatch, [n.into(), many.into()])); }
        }
        if orbits.len() != n || !fits(interpolator.mass.is_some(), masses.len()) || !fits(interpolator.attitude.is_some(), attitudes.len()) {
            return Err(Error::refused("a table needs an orbit, and a mass and an attitude if these are used, for each date"));
        }
        let mut order: Vec<usize> = (0..n).collect();
        order.sort_by_key(|&i| dates[i]);
        fn sorted<T: Copy>(order: &[usize], all: &[T]) -> Vec<T> { if all.is_empty() { Vec::new() } else { order.iter().map(|&i| all[i]).collect() } }
        let covariances = covariances.map(|c| Covariances { matrices: sorted(&order, &c.matrices), ..c });
        let table = Self { span: (dates[0], dates[n - 1]), dates: sorted(&order, dates), orbits: sorted(&order, orbits), masses: sorted(&order, masses), attitudes: sorted(&order, attitudes), interpolator, covariances };
        table.at(table.span.0)?;
        Ok(table)
    }
}

impl Stored for Table {
    fn span(&self) -> (Epoch, Epoch) { self.span }

    fn at(&self, date: Epoch) -> Result<State, Error> {
        let (first, last) = (self.dates[0], self.dates[self.dates.len() - 1]);
        if first.since(date) > self.interpolator.threshold || date.since(last) > self.interpolator.threshold { return Err(beyond(date, first, last)); }
        let states = States { dates: &self.dates, path: Path::Orbits(&self.orbits), masses: &self.masses, attitudes: &self.attitudes, extra: &[] };
        let (Found::Orbit(orbit), mass, attitude) = self.interpolator.state(&states, date, &mut [])? else { unreachable!("orbits give an orbit") };
        Ok(State { orbit, mass, mass_rate: 0.0, attitude })
    }

    fn covariance(&self, date: Epoch) -> Result<Option<Matrix6>, Error> {
        let Some(c) = &self.covariances else { return Ok(None) };
        Ok(Some(c.interpolator.at(&self.dates, &self.orbits, &c.matrices, date, c.from, c.to).ok_or_else(|| Error::told("no covariance"))?.1))
    }
}

/// A numerical propagation that can be asked for the state at any date it went through.
#[derive(Clone)]
pub struct Flight { start: Epoch, span: (Epoch, Epoch), variables: Variables, mu: f64, recording: Recording<7> }

impl Flight {
    /// Propagates a state in `variables`, as [`crate::propagation::propagate`] does.
    pub fn new(forces: &Forces, variables: Variables, start: Epoch, state: &[f64; 7], end: Epoch, steps: &Steps<7>) -> Result<Self, Failure> {
        let (outcome, mut recording) = record(forces, variables, start, state, end, steps)?;
        let last = if end.since(start) == outcome.t { end } else { start.shifted(outcome.t) };
        let span = if outcome.t < 0.0 { (last, start) } else { (start, last) };
        recording.ready(span.0.since(start), outcome.t);
        Ok(Self { start, span, variables, mu: forces.mu, recording })
    }
}

impl Stored for Flight {
    fn span(&self) -> (Epoch, Epoch) { self.span }

    fn reaches(&self, date: Epoch) -> bool { self.recording.reaches(date.since(self.start)) }
    fn dated(&self, date: Epoch) -> Epoch { self.recording.held(date.since(self.start)).map_or(date, |t| self.start.shifted(t)) }
    fn starts_plain(&self) -> bool { false }

    /// Dates up to a second outside are extrapolated. At the date of an impulse, the state is the one before or after it,
    /// as in Orekit.
    fn at(&self, date: Epoch) -> Result<State, Error> {
        if date < self.span.0.shifted(-BEYOND) || date > self.span.1.shifted(BEYOND) { return Err(out_of_range(date, self.span.into())); }
        let (y, d) = self.recording.at(date.since(self.start)).ok_or_else(|| never_there(date))?;
        if y[6] <= 0.0 { return Err(Error::new(Orekit::NotPositiveSpacecraftMass, [y[6].into()])); }
        let orbit = Orbit::with_rates(self.variables, std::array::from_fn(|i| y[i]), std::array::from_fn(|i| d[i]), self.mu)?;
        Ok(State { orbit, mass: y[6], mass_rate: d[6], attitude: Motion::still(Rotation::IDENTITY) })
    }
}

/// Stored orbits one after the other. Each is used from its earliest date until that of the next one. For flights on analytical models, which can be
/// asked before their first date and have other dates than those of their use, there is [`crate::analytical::flight::Flight::joined`].
#[derive(Clone)]
pub struct Chain { parts: Vec<Arc<dyn Stored + Send + Sync>> }

impl Chain {
    /// Of two parts with the same earliest date, the later one in the list counts. An error without parts.
    pub fn new(all: impl IntoIterator<Item = Arc<dyn Stored + Send + Sync>>) -> Result<Self, Error> {
        let mut parts: Vec<Arc<dyn Stored + Send + Sync>> = Vec::new();
        for part in all {
            let start = part.span().0;
            let i = parts.partition_point(|p| p.span().0 < start);
            if parts.get(i).is_some_and(|p| p.span().0 == start) { parts[i] = part; } else { parts.insert(i, part); }
        }
        if parts.is_empty() { Err(Orekit::NotEnoughPropagators.into()) } else { Ok(Self { parts }) }
    }

    /// Dates before the first part go to that one.
    fn part(&self, date: Epoch) -> &dyn Stored { &*self.parts[self.parts.partition_point(|p| p.span().0 <= date).saturating_sub(1)] }
}

impl Stored for Chain {
    fn span(&self) -> (Epoch, Epoch) { (self.parts[0].span().0, self.parts[self.parts.len() - 1].span().1) }
    fn at(&self, date: Epoch) -> Result<State, Error> { self.part(date).at(date) }
    fn reaches(&self, date: Epoch) -> bool { self.part(date).reaches(date) }
    fn dated(&self, date: Epoch) -> Epoch { self.part(date).dated(date) }
}

/// What J2 adds over time to a small change of an orbit: the perigee and the node drift at other rates.
#[derive(Clone, Copy, Debug)]
pub struct J2Effect { date: Epoch, before: bool, perigee_rate: f64, node_rate: f64 }

impl J2Effect {
    /// From the orbits without and with the change, at one date. `before`: whether the effect applies to earlier dates too.
    /// `radius` (m), `mu`
    /// and `j2` belong to the gravity field. An error for an orbit without a plane.
    pub fn new(date: Epoch, without: &Orbit, with: &Orbit, before: bool, [radius, mu, j2]: [f64; 3]) -> Result<Self, Error> {
        let ([a0, e0, i0], [a1, e1, i1]) = (without.shape()?, with.shape()?);
        let open = 1.0 - e0 * e0;
        let ratio = radius / (a0 * open);
        let (sin, cos) = sin_cos(i0);
        let c = ratio * ratio * ((mu / a0).sqrt() / a0) * j2;
        let perigee = 0.75 * c * (4.0 - 5.0 * sin * sin);
        let node = -1.5 * c * cos;
        let change = |by_a: f64, by_e: f64, by_i: f64| by_a * (a1 - a0) + by_e * (e1 - e0) + by_i * (i1 - i0);
        Ok(Self { date, before,
            perigee_rate: change(-3.5 * perigee / a0, 4.0 * perigee * e0 / open, -7.5 * c * sin * cos),
            node_rate: change(-3.5 * node / a0, 4.0 * node * e0 / open, -node * tan(i0)) })
    }

    /// From an orbit and a direct effect, such as an impulse, which is seen a millisecond later.
    pub fn of(date: Epoch, orbit: &Orbit, effect: impl FnOnce(Epoch, Orbit) -> Result<Orbit, Error>, before: bool, field: [f64; 3]) -> Result<Self, Error> {
        let with = effect(date.shifted(0.001), orbit.shifted(0.001)?)?.shifted(-0.001)?;
        Self::new(date, orbit, &with, before, field)
    }

    pub(crate) fn date(&self) -> Epoch { self.date }
    pub(crate) fn before(&self) -> bool { self.before }

    /// The orbit with the effect, on which only the central body then acts.
    pub fn apply(&self, date: Epoch, orbit: &Orbit) -> Result<Orbit, Error> {
        if date <= self.date && !self.before { return Ok(*orbit); }
        let o = orbit.convert(Variables::Equinoctial(Anomaly::True))?;
        let [a, ex, ey, hx, hy, _] = o.values;
        let dt = date.since(self.date);
        let along = (self.perigee_rate + self.node_rate) * dt;
        let ((s, c), (sn, cn)) = (sin_cos(along), sin_cos(self.node_rate * dt));
        let longitude = o.angle(Anomaly::True)?.0 + along;
        Orbit::new(Variables::Equinoctial(Anomaly::True), [a, ex * c - ey * s, ex * s + ey * c, hx * cn - hy * sn, hx * sn + hy * cn, longitude], o.mu)?.convert(orbit.variables)
    }
}

/// A stored orbit with effects, applied one after the other. The effects of [`crate::analytical::flight::Flight::with_effects`] also change the mass, and the
/// flight can get new states and meet events, so they go without rates of the mass and turn the satellite as without them.
#[derive(Clone)]
pub struct Adapted { pub reference: Arc<dyn Stored + Send + Sync>, pub effects: Vec<J2Effect> }

impl Stored for Adapted {
    fn span(&self) -> (Epoch, Epoch) { self.reference.span() }
    fn at(&self, date: Epoch) -> Result<State, Error> {
        self.effects.iter().try_fold(self.reference.at(date)?, |s, effect| {
            let mass_rate = if date <= effect.date && !effect.before { s.mass_rate } else { 0.0 };
            Ok(State { orbit: effect.apply(date, &s.orbit)?, mass_rate, ..s })
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::time::TimeOffset;

    const MU: f64 = 3.986004415e14;
    const START: Epoch = Epoch(TimeOffset::ZERO);

    fn flight(end: f64) -> (Orbit, Flight) {
        let orbit = Orbit::new(Variables::Keplerian(Anomaly::Mean), [7.2e6, 0.01, 1.0, 0.5, 6.2, 6.2], MU).unwrap();
        let (p, v) = (orbit.position, orbit.velocity);
        let steps = Steps { min: 1e-3, max: 300.0, absolute: [1e-4, 1e-4, 1e-4, 1e-7, 1e-7, 1e-7, 1.0], relative: [1e-12; 7] };
        (orbit, Flight::new(&Forces { mu: MU, ..Forces::default() }, Variables::Cartesian, START, &[p.x, p.y, p.z, v.x, v.y, v.z, 500.0], START.shifted(end), &steps).unwrap())
    }

    #[test]
    fn a_propagation_can_be_asked_for_any_date() {
        for end in [6000.0, -6000.0] {
            let (orbit, flight) = flight(end);
            for part in 0..=50 {
                let t = end * part as f64 / 50.0;
                let found = flight.at(START.shifted(t)).unwrap();
                assert!((found.orbit.position - orbit.shifted(t).unwrap().position).norm() < 1e-2, "{t}");
                assert_eq!(found.mass, 500.0);
            }
            assert!(flight.at(START.shifted(end * 1.01)).unwrap_err().is(if end > 0.0 { Orekit::OutOfRangeEphemeridesDateAfter } else { Orekit::OutOfRangeEphemeridesDateBefore }));
        }
    }

    #[test]
    fn a_chain_changes_over_at_the_start_of_the_next_part() {
        let ((_, long), (_, back)) = (flight(6000.0), flight(-1000.0));
        let (first, last) = (Arc::new(back.clone()), Arc::new(long.clone()));
        let chain = Chain::new([last as Arc<dyn Stored + Send + Sync>, first]).unwrap();
        assert_eq!(chain.span(), (START.shifted(-1000.0), START.shifted(6000.0)));
        let place = |s: &dyn Stored, t: f64| s.at(START.shifted(t)).unwrap().orbit.position;
        assert_eq!(place(&chain, -0.5), place(&back, -0.5));
        assert_eq!(place(&chain, 0.0), place(&long, 0.0));
    }

    #[test]
    fn drift_after_a_change_grows_from_its_date() {
        let (orbit, flight) = flight(6000.0);
        let faster = Orbit::new(orbit.variables, [7.21e6, 0.01, 1.0, 0.5, 6.2, 6.2], MU).unwrap();
        let effect = J2Effect::new(START.shifted(100.0), &orbit, &faster, false, [6378137.0, MU, 1.0826e-3]).unwrap();
        let changed = Adapted { reference: Arc::new(flight.clone()), effects: vec![effect] };
        let moved = |t: f64| (changed.at(START.shifted(t)).unwrap().orbit.position - flight.at(START.shifted(t)).unwrap().orbit.position).norm();
        assert_eq!(moved(50.0), 0.0);
        assert!(moved(3000.0) > 1.0 && moved(6000.0) > 1.5 * moved(3000.0));
    }
}
