//! Motion that is stored: what an integrated propagation leaves behind, tables, and several of them joined or corrected.
use crate::errors::{Error, Orekit};
use super::common::{Common, Site};
use super::formula::{Analytical, Formula, Point};
use super::{Bounded, Numbers, Path, State, World, never_there, no_numbers, nowhere, out_of_range};
use crate::attitude::{self, Law};
use crate::frames::Frame;
use crate::math::{Rotation, Vector3};
use crate::orbits::Orbit;
use crate::dsst::Slots;
use crate::propagation::{observed::{Landed, Stowed}, Recording, Variables};
use crate::stored::Stored;
use crate::time::Epoch;
use std::sync::Arc;

/// A formula that holds only between two dates.
pub trait Limited: Formula {
    fn span(&self) -> [Epoch; 2];
}

impl<'a, F: Limited + Clone + 'a> Bounded<'a> for Analytical<'a, F> {
    fn span(&self) -> [Epoch; 2] { self.formula().span() }
    fn copy(&self) -> Box<dyn Bounded<'a> + 'a> { Box::new(self.clone()) }
}

/// How far (s) the steps are extrapolated.
const BEYOND: f64 = 1.0;

/// All steps of an integration of position, velocity or elements, and mass (`IntegratedEphemeris`).
#[derive(Clone)]
pub struct Kept<'a> {
    start: Epoch, span: [Epoch; 2],
    /// The elements that were integrated, with their central attraction, unless there is no central body.
    about: Option<(Variables, f64)>,
    recording: Arc<Recording<7>>,
    /// What makes osculating elements of mean ones.
    short: Option<Arc<Slots<'a>>>,
    /// Numbers that nothing computed, which are in all its states until something computes others.
    data: Numbers,
    /// Whether states have no rate of the mass, whatever the integrator says about that.
    steady: bool,
    /// How many numbers were integrated beside the motion, and the steps with them.
    beside: Option<(usize, Arc<dyn Stowed>)>,
    /// The names under which these are shown, and how many numbers each has.
    names: Vec<(Arc<str>, usize)> }

impl<'a> Kept<'a> {
    /// From the start to the time `t` after it, which is the date `end` unless something ended it before.
    pub(super) fn new(start: Epoch, t: f64, end: Epoch, about: Option<(Variables, f64)>, mut recording: Recording<7>, short: Option<Slots<'a>>) -> Self {
        let last = if end.since(start) == t { end } else { start.shifted(t) };
        let span = if t < 0.0 { [last, start] } else { [start, last] };
        recording.ready(span[0].since(start), t);
        Self { start, span, about, recording: Arc::new(recording), short: short.map(Arc::new), data: Numbers::default(), steady: false, beside: None, names: Vec::new() }
    }
    pub(super) fn steady(self) -> Self { Self { steady: true, ..self } }
    /// With what was integrated beside the motion.
    pub(super) fn with(self, landed: Landed) -> Self { Self { beside: landed.steps.map(|steps| (landed.x[0].len(), steps)), ..self } }
}

/// Position, velocity and mass, or elements, as they are integrated, with what they are about. Without rates a satellite moves as if the central body alone acted.
pub(super) fn path(about: Option<(Variables, f64)>, y: &[f64; 7], slope: Option<&[f64; 7]>) -> Option<Path> {
    let first = |x: &[f64; 7]| std::array::from_fn(|i| x[i]);
    Some(match about {
        Some((variables, mu)) => Path::Orbit(match slope { Some(slope) => Orbit::with_rates(variables, first(y), first(slope), mu), None => Orbit::new(variables, first(y), mu) }.ok()?),
        None => Path::Free(attitude::State { position: Vector3::new(y[0], y[1], y[2]), velocity: Vector3::new(y[3], y[4], y[5]), acceleration: slope.map_or(Vector3::ZERO, |s| Vector3::new(s[3], s[4], s[5])) }),
    })
}

impl Formula for Kept<'_> {
    /// The part of the way where the latest date was.
    type Memory = Option<usize>;
    const SEARCHES: bool = true;
    const ANEW: bool = true;
    const TURNS: bool = true;
    fn start(&self) -> Epoch { self.span[0] }
    fn asked(&self, date: Epoch, near: &mut Option<usize>) -> Option<usize> { self.recording.asked(date.since(self.start), near) }
    fn after(place: usize) -> Option<usize> { Some(place) }
    fn dated(&self, date: Epoch, place: &Option<usize>) -> Epoch { place.and_then(|place| self.recording.only(place)).filter(|&t| t != date.since(self.start)).map_or(date, |t| self.start.shifted(t)) }
    /// As in Orekit, equations that came after the propagation have zeros as far as they begin inside or right at the end of the row, and there is no state if one begins beyond it.
    fn also(&self, state: &mut State, near: &mut Option<usize>) -> Result<(), Error> {
        if self.names.is_empty() { return Ok(()); }
        let (count, both) = self.beside(state.date, near).ok_or_else(|| never_there(state.date))?;
        let mut from = 0;
        for (name, dimension) in &self.names {
            if from > count { return Err(no_numbers(name)); }
            let [x, rates] = both.each_ref().map(|all| (from..from + dimension).map(|i| all.get(i).copied().unwrap_or(0.0)).collect::<Vec<_>>());
            state.data.put(name.clone(), x);
            state.rates.put(name.clone(), rates);
            from += dimension;
        }
        Ok(())
    }
    fn reaches(&self, date: Epoch) -> bool { self.span[0] <= date && date <= self.span[1] || self.recording.reaches(date.since(self.start)) }
    fn at(&self, date: Epoch, _: Site, near: &mut Option<usize>) -> Result<Point, Error> {
        if self.is_beyond(date) { return Err(out_of_range(date, self.span)); }
        let (y, slope) = self.recording.at_from(date.since(self.start), near).ok_or_else(|| never_there(date))?;
        let y = match &self.short {
            // there must be a mean orbit too
            Some(short) => path(self.about, &y, Some(&slope)).map(|_| short.add_to(self.dated(date, near), &y)).ok_or_else(|| nowhere(date))?,
            None => y,
        };
        if y[6] <= 0.0 { return Err(Error::new(Orekit::NotPositiveSpacecraftMass, [y[6].into()])); }
        let path = path(self.about, &y, Some(&slope)).ok_or_else(|| nowhere(date))?;
        Ok(Point { mass_rate: if self.steady { 0.0 } else { slope[6] }, facing: Some(path.alone().ok_or_else(|| nowhere(date))?), data: self.data.clone(), ..Point::new(path, y[6]) })
    }
}

impl Kept<'_> {
    /// Whether a date is too far outside for a state.
    fn is_beyond(&self, date: Epoch) -> bool { date < self.span[0].shifted(-BEYOND) || date > self.span[1].shifted(BEYOND) }
    /// The numbers beside the motion and their rates.
    fn beside(&self, date: Epoch, near: &mut Option<usize>) -> Option<(usize, [Vec<f64>; 2])> {
        let (count, steps) = self.beside.as_ref()?;
        let t = date.since(self.start);
        Some((*count, steps.at(self.recording.step_of(self.recording.asked(t, near)?), t)))
    }
}

impl Limited for Kept<'_> { fn span(&self) -> [Epoch; 2] { self.span } }

impl<'a> Analytical<'a, Kept<'a>> {
    pub(super) fn kept(common: &Common<'a>, mut kept: Kept<'a>, data: &Numbers) -> Result<Self, Error> {
        for (name, values) in common.others(data) { kept.data.put(name.clone(), values); }
        kept.names = common.integrated.iter().map(|e| (e.name().into(), e.dimension())).collect();
        let data = kept.data.clone();
        Self::with(common.anew(None), kept, &data)
    }
}

/// States from a table or anything else that is [`Stored`], as `Ephemeris` gives them: with its own attitudes until the propagator gets a law.
#[derive(Clone)]
pub struct Listed { table: Arc<dyn Stored + Send + Sync>, turns: bool }

impl Formula for Listed {
    type Memory = ();
    const ANEW: bool = true;
    const TURNS: bool = true;
    fn start(&self) -> Epoch { self.table.span().0 }
    fn at(&self, date: Epoch, _: Site, _: &mut ()) -> Result<Point, Error> {
        let there = self.table.at(date).ok_or_else(|| never_there(date))?;
        Ok(Point { mass_rate: there.mass_rate, attitude: self.turns.then_some(there.attitude), ..Point::new(Path::Orbit(there.orbit), there.mass) })
    }
    fn reaches(&self, date: Epoch) -> bool { let (first, last) = self.table.span(); first <= date && date <= last || self.table.reaches(date) }
    fn dated(&self, date: Epoch, _: &()) -> Epoch {
        let (first, last) = self.table.span();
        if date < first.shifted(-BEYOND) || date > last.shifted(BEYOND) { date } else { self.table.dated(date) }
    }
    fn turned(&mut self) { self.turns = false; }
    fn starts_plain(&self) -> bool { self.table.starts_plain() }
}

impl Limited for Listed { fn span(&self) -> [Epoch; 2] { self.table.span().into() } }

impl<'a> Analytical<'a, Listed> {
    /// The orbits must be in this frame. Without a law the attitudes are those of the table.
    pub fn stored(world: World<'a>, frame: Frame, table: Arc<dyn Stored + Send + Sync>, law: Option<Law>) -> Result<Self, Error> {
        let turns = law.is_none();
        Self::with_numbers(world, frame, Listed { table, turns }, law.unwrap_or(Law::Fixed(Rotation::IDENTITY)), &Numbers::default())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::propagator::Propagator;
    use crate::frames::{Conventions, Earth, EarthFrame, Eop, Tree};
    use crate::math::Vector3;
    use crate::orbits::Anomaly;
    use crate::propagation::{Cost, Forces, Impulse, Maneuvers, Steps, Trigger};
    use crate::stored::Flight;
    use crate::time::Utc;

    /// As in Orekit (F183), whose `IntegratedEphemeris` then gives the state at its end for all dates up to 1 s after it.
    #[test]
    fn after_a_last_step_without_length_comes_only_its_end() {
        let utc = Utc::parse_tai_utc_dat(" 1972 JAN  1 =JD 2441317.5  TAI-UTC=  10.0       S + (MJD - 41317.) X 0.0      S\n").unwrap();
        let earth = Earth { utc: utc.clone(), eop: Eop::uncorrected(Conventions::Iers2010) };
        let mut tree = Tree::new(&utc);
        let ground = tree.earth(&earth, EarthFrame::Itrf);
        let world = World { tree: &tree, ground, earth: &earth, ephemeris: None };
        let orbit = Orbit::new(Variables::Keplerian(Anomaly::Mean), [7.2e6, 0.01, 1.0, 0.5, 6.2, 6.2], 3.986004415e14).unwrap();
        let (p, v) = (orbit.position, orbit.velocity);
        let steps = Steps { min: 1e-3, max: 300.0, absolute: [1e-4, 1e-4, 1e-4, 1e-7, 1e-7, 1e-7, 1.0], relative: [1e-12; 7] };
        let (start, end) = (Epoch::J2000, Epoch::J2000.shifted(1000.0));
        for (before, held) in [(1e-13, true), (1.0, false)] {
            let impulses = vec![Impulse { trigger: Trigger::Date(end.shifted(-before)), aim: Vector3::new(0.0, 1.0, 0.0).into(), isp: 300.0, cost: Cost::Norm, attitude: Some(crate::attitude::Attitude::Fixed(Rotation::IDENTITY)), own: false }];
            let maneuvers = Maneuvers { names: Vec::new(), burns: Vec::new(), impulses, earth: &earth };
            let forces = Forces { mu: orbit.mu, maneuvers: Some(&maneuvers), ..Forces::default() };
            let flight = Flight::new(&forces, Variables::Cartesian, start, &[p.x, p.y, p.z, v.x, v.y, v.z, 500.0], end, &steps).unwrap();
            let stored = Analytical::stored(world, Tree::GCRF, Arc::new(flight), Some(Law::Fixed(Rotation::IDENTITY))).unwrap();
            let asked = [start, end.shifted(1e-6), end.shifted(0.5)];
            let given = if held { [start, end, end] } else { asked };
            stored.states(&asked, |i, state| assert_eq!(state.unwrap().date, given[i], "an impulse {before} s before the end, question {i}"));
            // Orekit never comes to a date inside that step either, though the ephemeris holds there
            let mut stored = stored;
            assert!(stored.propagate(end).is_ok());
            assert_eq!(stored.propagate(end.shifted(-1e-13)).is_err(), held, "an impulse {before} s before the end");
        }
    }
}
