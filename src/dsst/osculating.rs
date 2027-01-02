//! From mean to osculating elements by the short-period terms, and back.
use super::tesseral::{turn, Tesseral};
use super::term::Term;
use super::push::{parameter, Pushed};
use super::surface::{Place, Surface};
use super::{variables, Auxiliary, Averaged, Elements, Forces, Partials, Source, State, Turning};
use crate::analytical::{above, not_found, Search};
use crate::bodies::Moment;
use crate::errors::Error;
use crate::math::fast::{hypot, normalize_angle};
use crate::math::gradient::Gradient;
use crate::math::hermite::Hermite;
use crate::math::Vector3;
use crate::orbits::smooth::{self, Origin};
use crate::orbits::{Anomaly, Elements as _, Equinoctial};
use crate::propagation::{Parameter, Variables};
use crate::time::Epoch;
use std::f64::consts::PI;

/// Mean elements whose longitude is mean or true, which decides how the other longitudes are rounded.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Orbit(Equinoctial);

impl Orbit {
    pub fn mean(&[a, ex, ey, hx, hy, longitude, _]: &State) -> Self { Self(Equinoctial { a, ex, ey, hx, hy, longitude, kind: Anomaly::Mean }) }

    /// Equinoctial elements of an orbit with their own longitude; `None` for other variables.
    pub fn given(orbit: &crate::orbits::Orbit) -> Option<Self> {
        if let Variables::Equinoctial(kind) = orbit.variables { Some(Self(Equinoctial::new(orbit.values, kind))) } else { None }
    }

    /// The elements of an orbit; `None` if it has none.
    pub fn of(orbit: &crate::orbits::Orbit) -> Result<Self, Error> {
        let orbit = orbit.convert(Variables::Equinoctial(Anomaly::Mean))?;
        Ok(Self(Equinoctial::new(orbit.values, orbit.variables.angle().unwrap_or(Anomaly::Mean))))
    }

    fn longitude(&self, kind: Anomaly) -> f64 { Equinoctial::convert(self.0.kind, self.0.longitude, self.0.ex, self.0.ey, kind) }

    /// As a mean orbit comes back from Orekit's search for it: in the variables of the osculating one, which rounds it if these are position and velocity.
    pub fn through(self, variables: Variables, mu: f64) -> Result<crate::orbits::Orbit, Error> {
        let Equinoctial { a, ex, ey, hx, hy, longitude, kind } = self.0;
        crate::orbits::Orbit::new(Variables::Equinoctial(kind), [a, ex, ey, hx, hy, longitude], mu)?.convert(variables)
    }

    /// With the mean longitude.
    pub fn state(&self, mass: f64) -> State {
        let Equinoctial { a, ex, ey, hx, hy, .. } = self.0;
        [a, ex, ey, hx, hy, self.longitude(Anomaly::Mean), mass]
    }
}

/// The angles that the terms of a force depend on.
#[derive(Clone, Debug)]
pub(crate) enum Angle {
    /// The true longitude. Before the harmonics there are terms with so many powers of its difference from the mean longitude, 0 included.
    True(usize),
    Eccentric,
    /// j times the mean longitude less m times the Earth's angle, for pairs (m, j).
    Earth(Vec<(i32, i32)>),
}

impl Angle {
    /// What Orekit calls the factors of `count` terms, after the name of the force.
    pub(crate) fn names(&self, count: usize) -> Vec<String> {
        let waves = (1..).flat_map(|j| [format!("c[{j}]"), format!("s[{j}]")]);
        match self {
            Self::True(powers) => (0..*powers).map(|k| format!("d[{k}]")).chain(waves).take(count).collect(),
            Self::Eccentric => std::iter::once("c[0]".into()).chain(waves).take(count).collect(),
            Self::Earth(angles) => angles.iter().flat_map(|&(m, j)| ["c", "s"].map(|w| if j == 0 { format!("{w}M[{m}]") } else { format!("{w}[{j}][{m}]") })).collect(),
        }
    }

    /// Sum of the `count` terms with this angle, for the mean, eccentric and true longitude and the angle between the Earth and the equinoctial frame.
    pub(crate) fn total<T: Term>(&self, [mean, eccentric, true_]: [T; 3], theta: impl FnOnce() -> T, count: usize, term: impl Fn(usize) -> [T; 6]) -> [T; 6] {
        let pairs = |from: usize| (from..count).step_by(2).map(|i| (term(i), term(i + 1)));
        let mut sum = [T::ZERO; 6];
        match self {
            Self::True(powers) => {
                sum = term(0);
                let centre = true_ - mean;
                let first = term(1);
                let second = if *powers > 2 { term(2) } else { [T::ZERO; 6] };
                for i in 0..6 { sum[i] = sum[i] + (centre * first[i] + centre * centre * second[i]); }
                for (j, (c, s)) in pairs(*powers).enumerate() {
                    let (sin, cos) = (true_ * (j + 1) as f64).sin_cos();
                    for i in 0..6 { sum[i] = sum[i] + c[i] * cos + s[i] * sin; }
                }
            }
            Self::Eccentric => {
                sum = term(0);
                for (j, (c, s)) in pairs(1).enumerate() {
                    let (sin, cos) = (eccentric * (j + 1) as f64).sin_cos();
                    for i in 0..6 { sum[i] = sum[i] + (c[i] * cos + s[i] * sin); }
                }
            }
            Self::Earth(angles) => {
                let theta = theta();
                for (&(m, j), (c, s)) in angles.iter().zip(pairs(0)) {
                    let (sin, cos) = (mean * j as f64 - theta * m as f64).sin_cos();
                    for i in 0..6 { sum[i] = sum[i] + (c[i] * cos + s[i] * sin); }
                }
            }
        }
        sum
    }
}

/// Differences between osculating and mean elements, interpolated between a few dates.
#[derive(Clone)]
pub struct ShortPeriods<'a> { turning: Turning<'a>, dates: Vec<Epoch>,
    /// For each force the factors of its terms, for each date.
    terms: Vec<(Angle, Vec<Vec<Elements>>)> }

impl<'a> Averaged<'a> {
    /// The terms near some dates in order of time or against it, given with orbits and masses. Of two at the same date, as in a very short step, the later one counts.
    pub(super) fn short_periods(&mut self, points: &[(Epoch, Orbit, f64)]) -> ShortPeriods<'a> { self.short_periods_of(points, Auxiliary::of) }

    /// The same with other quantities for the elements.
    pub(super) fn short_periods_of(&mut self, points: &[(Epoch, Orbit, f64)], quantities: impl Fn(&State) -> Auxiliary) -> ShortPeriods<'a> {
        let mut points = points.to_vec();
        points.sort_by_key(|p| p.0);
        let mut terms: Vec<(Angle, Vec<Vec<Elements>>)> = Vec::new();
        let mut dates: Vec<Epoch> = Vec::with_capacity(points.len());
        for (date, orbit, mass) in &points {
            let state = orbit.state(*mass);
            let x = quantities(&state);
            let here = self.terms(&Place { x: &x, longitude: state[5], date: *date, mass: *mass, parameters: &[] }, orbit.longitude(Anomaly::True));
            if dates.last() == Some(date) { for (_, all) in &mut terms { all.pop(); } } else { dates.push(*date); }
            if terms.is_empty() { terms = here.into_iter().map(|(angle, t)| (angle, vec![t])).collect(); }
                else { for ((_, all), (_, t)) in terms.iter_mut().zip(here) { all.push(t); } }
        }
        ShortPeriods { turning: self.forces.turning(), dates, terms }
    }

    /// Osculating elements at the date of these mean ones. An error if a force has no terms there, or if the orbit is not an ellipse.
    fn osculating_now(&mut self, date: Epoch, mean: &Orbit, mass: f64) -> Result<State, Error> {
        let all = self.short_periods(&[(date, *mean, mass)]).add_to(date, mean, mass);
        if all.iter().any(|x| x.is_nan()) && let Some(why) = self.faults(&[(date, mean.state(mass))], Some(mean.longitude(Anomaly::True)), true) { return Err(why); }
        // Orekit only notices elements that are no numbers when it asks for the longitude
        if all[1].is_nan() || all[2].is_nan() { return Err(smooth::no_argument(Origin::Longitude)); }
        Auxiliary::of(&all).closed().map(|()| all)
    }

    /// The terms for one force after the other, given also the true longitude argument.
    fn terms<T: Pushed>(&mut self, at: &Place<T>, longitude: T) -> Vec<(Angle, Vec<[T; 6]>)> {
        let (forces @ Forces { bodies, .. }, &Place { x, date, parameters, .. }) = (self.forces, at);
        let ([by_zonal, by_tesseral], central) = (self.central, |own| parameter(Parameter::CentralAttraction, own, parameters));
        let pole = forces.turning().axes(date)[2];
        let mut terms = Vec::new();
        if let Some(z) = &mut self.zonal { terms.push((Angle::True(2), z.short_period(date, x, central(by_zonal), pole))); }
        if let Some(t) = &mut self.tesseral { terms.push((Angle::Earth(t.angles()), t.short_period(date, x, central(by_tesseral), pole))); }
        if let Some((e, _)) = bodies {
            let moment = Moment::new(date);
            for (b, [gm, mu], t) in &mut self.bodies {
                terms.push((Angle::Eccentric, t.short_period(x, parameter(Parameter::Attraction(*b), *gm, parameters), central(*mu), forces.position(e, *b, moment, date).into())));
            }
        }
        terms.extend(self.surface.iter_mut().map(|s| (Angle::True(3), s.short_period(at, longitude))));
        terms
    }

    /// Where each of [`Self::terms`] comes from.
    fn sources(&self) -> Vec<Source> {
        let earth = [self.zonal.is_some(), self.tesseral.is_some()].into_iter().filter(|&there| there).map(|_| Source::Earth);
        earth.chain(self.bodies.iter().map(|b| Source::Body(b.0))).chain(self.surface.iter().map(Surface::source)).collect()
    }

    /// Whether there are such terms at all.
    pub(crate) fn is_periodic(&self) -> bool { self.forces.zonal.is_some() || self.forces.tesseral.is_some() || !self.bodies.is_empty() || !self.surface.is_empty() }

    /// The angles of the terms by the Earth's gravity in use, if there are some.
    pub(crate) fn angles(&self) -> Option<Vec<(i32, i32)>> { self.tesseral.as_ref().map(Tesseral::angles) }

    /// The terms near a mean orbit, with derivatives. The equations must be made for short-period terms.
    pub(crate) fn changing_terms(&mut self, date: Epoch, state: &State, parameters: &[Parameter]) -> ChangingTerms<'a> {
        let mut groups = parameters.chunks(8);
        let first = groups.next().unwrap_or(&[]);
        ChangingTerms(std::iter::once(first).chain(groups).map(|some| match some.len() {
            0 => self.changing::<6>(date, state, some),
            1..=3 => self.changing::<9>(date, state, some),
            _ => self.changing::<14>(date, state, some),
        }).collect())
    }

    fn changing<const N: usize>(&mut self, date: Epoch, state: &State, parameters: &[Parameter]) -> Changing<'a> {
        let v = variables::<N>(state);
        let terms = self.terms(&Place { x: &Auxiliary::new(v), longitude: v[5], date, mass: state[6], parameters }, Pushed::true_longitude(v[5], v[1], v[2]));
        let (turning, count, sources, parameters) = (self.forces.turning(), parameters.len(), self.sources(), parameters.to_vec());
        Box::new(move |date, state, now| {
            let v = variables::<N>(state);
            let to = |kind| smooth::argument(Origin::Longitude, Anomaly::Mean, v[5], v[1], v[2], kind);
            let (true, Ok(eccentric), Ok(true_)) = (Auxiliary::of(state).is_elliptic(), to(Anomaly::Eccentric), to(Anomaly::True)) else { return (Partials::nothing(count, f64::NAN), true) };
            let theta = turn(&Auxiliary::new(v), turning.axes(date));
            let mut sum = Partials::nothing(count, 0.0);
            for ((angle, terms), &of) in terms.iter().zip(&sources) {
                let longitudes = [v[5], eccentric, true_];
                if let (Angle::Earth(old), Some(now)) = (angle, now) && old != now {
                    let Some(places) = places(old, now) else { return (sum, false) };
                    sum.add(&Angle::Earth(now.to_vec()).total(longitudes, || theta, 2 * places.len(), |i| terms[2 * places[i / 2] + i % 2]), of, &parameters);
                } else { sum.add(&angle.total(longitudes, || theta, terms.len(), |i| terms[i]), of, &parameters); }
            }
            (sum, true)
        })
    }

    /// Osculating equinoctial elements with derivatives for a mean orbit, for which the eccentricity and the mean, eccentric and true longitude argument are given too,
    /// as Orekit takes them from the Keplerian elements. An error if it is not an ellipse.
    pub(crate) fn osculating<const N: usize>(&mut self, date: Epoch, mean: [Gradient<N>; 5], e: Gradient<N>, longitudes: [Gradient<N>; 3], mass: f64) -> Result<[Gradient<N>; 6], Error> {
        let ([a, ex, ey, hx, hy], [l, _, true_]) = (mean, longitudes);
        let mut all = [a, ex, ey, hx, hy, smooth::argument(Origin::Longitude, Anomaly::True, true_, ex, ey, Anomaly::Mean)?];
        self.restart(date, &[a.v, ex.v, ey.v, hx.v, hy.v, l.v, mass], true)?;
        let x = Auxiliary { e, ..Auxiliary::new([a, ex, ey, hx, hy, l]) };
        let theta = turn(&x, self.forces.turning().axes(date));
        for (angle, terms) in self.terms(&Place { x: &x, longitude: all[5], date, mass, parameters: &[] }, true_) {
            let sum = angle.total(longitudes, || theta, terms.len(), |i| terms[i]);
            for (x, d) in all.iter_mut().zip(sum) { *x = *x + d; }
        }
        Ok(all)
    }

    /// Osculating equinoctial elements with the mean longitude argument for mean ones with the true longitude argument, by the zonal terms alone. An error if one of the two is not an ellipse.
    pub(crate) fn osculating_by_zonal<T: Term + smooth::Settling>(&mut self, date: Epoch, [a, ex, ey, hx, hy, true_]: [T; 6]) -> Result<[T; 6], Error> {
        let to = |kind| smooth::argument(Origin::Longitude, Anomaly::True, true_, ex, ey, kind);
        let longitudes = [to(Anomaly::Mean)?, to(Anomaly::Eccentric)?, true_];
        let mut all = [a, ex, ey, hx, hy, longitudes[0]];
        let [a, k, h, q, p, l] = all.map(T::value);
        self.restart(date, &[a, k, h, q, p, l, 0.0], true)?;
        let x = Auxiliary { e: (ex.square() + ey.square()).sqrt(), ..Auxiliary::new(all) };
        let zonal = self.zonal.as_mut().ok_or_else(|| Error::refused("the sizes of impulses by mean elements need a gravity field"))?;
        let terms = zonal.short_period(date, &x, <T as crate::math::gradient::Real>::constant(self.central[0]), Vector3::PLUS_K.into());
        let sum = Angle::True(2).total(longitudes, || T::ZERO, terms.len(), |i| terms[i]);
        for (x, d) in all.iter_mut().zip(sum) { *x = *x + d; }
        let e2 = all[1].value() * all[1].value() + all[2].value() * all[2].value();
        if e2 < 1.0 { Ok(all) } else { Err(super::not_closed(e2, "FieldEquinoctialOrbit")) }
    }
}

type Changing<'a> = Box<dyn Fn(Epoch, &State, Option<&[(i32, i32)]>) -> (Partials, bool) + Send + 'a>;

/// The terms of each force with derivatives, for some parameters after the others.
pub(crate) struct ChangingTerms<'a>(Vec<Changing<'a>>);

impl ChangingTerms<'_> {
    /// Derivatives of the differences between osculating and mean elements at a date with respect to the mean ones and to the parameters. Not numbers if the orbit is not an ellipse.
    pub fn partials(&self, date: Epoch, state: &State) -> Partials { self.partials_for(date, state, None).0 }

    /// The same where the Earth's gravity has terms for these pairs alone, and whether all of them are known. If not, only what the forces before it give.
    pub fn partials_for(&self, date: Epoch, state: &State, angles: Option<&[(i32, i32)]>) -> (Partials, bool) {
        let mut groups = self.0.iter().map(|of| of(date, state, angles));
        let (mut all, whole) = groups.next().expect("there is always one");
        for (some, _) in groups { all.parameters.extend(some.parameters); }
        (all, whole)
    }
}

/// Where these pairs are among others; `None` if one is missing.
fn places(old: &[(i32, i32)], now: &[(i32, i32)]) -> Option<Vec<usize>> { now.iter().map(|a| old.iter().position(|o| o == a)).collect() }

impl ShortPeriods<'_> {
    /// Those by the Earth's gravity for these pairs alone, and all others; `None` if one is missing.
    fn only(&self, angles: &[(i32, i32)]) -> Option<Self> {
        let mut some = self.clone();
        for (angle, dates) in &mut some.terms {
            let Angle::Earth(old) = angle else { continue };
            let places = places(old, angles)?;
            for terms in dates { *terms = places.iter().flat_map(|&k| [terms[2 * k], terms[2 * k + 1]]).collect(); }
            *old = angles.to_vec();
        }
        Some(some)
    }
}

/// The terms of all steps of a propagation.
pub(crate) struct Slots<'a> { forward: bool, first: ShortPeriods<'a>, steps: Vec<(Epoch, ShortPeriods<'a>)> }

impl<'a> Slots<'a> {
    pub(super) fn new(first: ShortPeriods<'a>, forward: bool) -> Self { Self { forward, first, steps: Vec::new() } }

    /// Those by the Earth's gravity for these pairs alone, and all others; `None` if one is missing.
    fn only(&self, angles: &[(i32, i32)]) -> Option<Self> {
        Some(Self { forward: self.forward, first: self.first.only(angles)?, steps: self.steps.iter().map(|(date, terms)| Some((*date, terms.only(angles)?))).collect::<Option<_>>()? })
    }

    /// Osculating elements for mean ones.
    pub fn add_to(&self, date: Epoch, mean: &State) -> State {
        let begun = self.steps.partition_point(|s| if self.forward { s.0 <= date } else { s.0 > date });
        begun.checked_sub(1).map_or(&self.first, |i| &self.steps[i].1).add_to(date, &Orbit::mean(mean), mean[6])
    }
}

/// The terms in use on the way. Orekit chooses them by the date, so that a state where a step backwards begins belongs to the step before.
pub(super) struct Terms<'a> { now: ShortPeriods<'a>, before: ShortPeriods<'a>, from: Epoch, forward: bool,
    /// Whether there was a step.
    begun: bool,
    /// Whether the latest step went against the direction, as the last one can that has only a rounding error to make up for.
    turned: bool,
    /// Where the terms of that step end, since the step before it began there, and those that were in use before that one. Methods that run away from the end get there.
    older: Option<(Epoch, ShortPeriods<'a>)>,
    /// Whether all of them stay as they are from now on. Then those in use are chosen from all, because a new state can lie at any date.
    kept: bool,
    /// All of them without the pairs of the Earth's gravity that are resonant since the latest change of the orbit, and the other pairs.
    some: Option<(Slots<'a>, Vec<(i32, i32)>)>,
    /// Those of all steps, with the dates where these begin, if they are wanted later or the orbit can change on the way.
    pub all: Option<Slots<'a>> }

impl<'a> Terms<'a> {
    pub fn new(first: ShortPeriods<'a>, from: Epoch, forward: bool) -> Self { Self { now: first.clone(), before: first, from, forward, begun: false, turned: false, older: None, kept: false, some: None, all: None } }

    /// Those of a step from a date to another one.
    pub fn put(&mut self, [from, to]: [Epoch; 2], terms: ShortPeriods<'a>) {
        if self.kept { return; }
        if from == to { return self.put_for_good(terms); }
        let begun = std::mem::replace(&mut self.begun, true);
        let turned = std::mem::replace(&mut self.turned, (from < to) != self.forward);
        if self.turned {
            // Orekit gives those of such a step to all dates of the step before, and those of that step to the dates after both
            if let Some(all) = &mut self.all {
                let last = std::mem::replace(all.steps.last_mut().map_or(&mut all.first, |s| &mut s.1), terms.clone());
                all.steps.push((from, last));
            }
            let last = std::mem::replace(&mut self.before, terms);
            if begun && !turned { self.older = Some((self.from, last)); }
            self.older = self.older.take().filter(|o| if self.forward { o.0 < from } else { o.0 > from });
            self.from = from;
            return;
        }
        self.older = None;
        if let Some(all) = &mut self.all { all.steps.push((from, terms.clone())); }
        let last = std::mem::replace(&mut self.now, terms);
        // after an event right where a step begins, those of that step are gone
        if from != self.from { (self.from, self.before) = (from, last); }
    }

    /// Those of a step without length in dates. Orekit takes them for terms that hold always, and puts them where its first ones were: before all dates where a step began.
    fn put_for_good(&mut self, terms: ShortPeriods<'a>) {
        if let Some(all) = &mut self.all {
            *all.steps.last_mut().filter(|_| !self.forward).map_or(&mut all.first, |s| &mut s.1) = terms.clone();
        }
        if !self.forward { self.now = terms; } else if !self.begun { (self.now, self.before) = (terms.clone(), terms); }
    }

    /// Keeps them for all steps to come. In Orekit the terms by the Earth's gravity still follow the resonances of the new orbit: pairs that are resonant now are left out, and
    /// false says that there are no coefficients for one that no longer is.
    pub fn keep(&mut self, tesseral: Option<&Tesseral>) -> bool {
        self.kept = true;
        let all = self.all.get_or_insert_with(|| Slots { forward: self.forward, first: self.before.clone(), steps: vec![(self.from, self.now.clone())] });
        let Some(t) = tesseral else { return true };
        let angles = t.angles();
        if self.some.as_ref().is_none_or(|s| s.1 != angles) {
            let Some(some) = all.only(&angles) else { return false };
            self.some = Some((some, angles));
        }
        true
    }

    /// Those of all steps after the propagation. In Orekit a change of the orbit takes the pairs that are resonant from then on out of the steps before it too.
    pub fn collected(&mut self) -> Option<Slots<'a>> {
        let all = self.all.take();
        self.some.take().map(|s| s.0).or(all)
    }

    /// Osculating elements for mean ones.
    pub fn add_to(&self, date: Epoch, mean: &State) -> State {
        if let (true, Some(all)) = (self.kept, self.some.as_ref().map(|s| &s.0).or(self.all.as_ref())) { return all.add_to(date, mean); }
        let terms = match &self.older {
            Some((end, older)) if if self.forward { date < *end } else { date >= *end } => older,
            _ if self.forward == (date >= self.from) => &self.now,
            _ => &self.before,
        };
        terms.add_to(date, &Orbit::mean(mean), mean[6])
    }
}

impl<'a> ShortPeriods<'a> {
    /// Whether some of them are no numbers.
    pub(super) fn is_lost(&self) -> bool { self.terms.iter().any(|(_, dates)| dates.iter().any(|terms| terms.iter().any(|t| t[0].is_nan()))) }

    /// Osculating elements for mean ones.
    pub(super) fn add_to(&self, date: Epoch, orbit: &Orbit, mass: f64) -> State { self.sum(date, orbit, orbit.state(mass)) }

    /// How much larger the osculating elements are than the mean ones.
    pub(crate) fn differences(&self, date: Epoch, orbit: &Orbit) -> Elements { let [a, k, h, q, p, l, _] = self.sum(date, orbit, [0.0; 7]); [a, k, h, q, p, l] }

    /// Adds the terms of one force after the other to `sum`.
    fn sum(&self, date: Epoch, orbit: &Orbit, mut all: State) -> State {
        let state = orbit.state(0.0);
        let longitudes = [state[5], orbit.longitude(Anomaly::Eccentric), orbit.longitude(Anomaly::True)];
        let x = Auxiliary::of(&state);
        let since: Vec<f64> = self.dates.iter().map(|d| d.since(date)).collect();
        let near = nearest(&since);
        for (angle, terms) in &self.terms {
            let sum = angle.total(longitudes, || turn(&x, self.turning.axes(date)), terms[0].len(), |i| interpolated(&since[near.clone()], &terms[near.clone()], i));
            for (s, x) in all.iter_mut().zip(sum) { *s += x; }
        }
        all
    }
}

/// Osculating elements for mean ones. An error if one of the orbits is not an ellipse.
pub fn osculating_elements(forces: Forces, date: Epoch, mean: &State) -> Result<State, Error> {
    let orbit = Orbit::mean(mean);
    Averaged::new(forces, date, mean, true)?.osculating_now(date, &orbit, mean[6])
}

/// The factors of all short-period terms at a date by the names that Orekit gives them (`ShortPeriodTerms.getCoefficients`), for the elements a, ex, ey, hx, hy and the longitude: made for some dates with their mean
/// elements, and interpolated between the three nearest. An error if the first orbit is not an ellipse.
pub fn short_period_coefficients(forces: Forces, points: &[(Epoch, State)], date: Epoch) -> Result<Vec<(String, Elements)>, Error> {
    let (first, state) = points.first().ok_or_else(|| Error::refused("short-period terms without mean elements"))?;
    let mut averaged = Averaged::new(forces, *first, state, true)?;
    let points: Vec<_> = points.iter().map(|(date, mean)| (*date, Orbit::mean(mean), mean[6])).collect();
    let found = averaged.short_periods(&points);
    let since: Vec<f64> = found.dates.iter().map(|d| d.since(date)).collect();
    let (near, mut all) = (nearest(&since), Vec::new());
    for ((angle, terms), source) in found.terms.iter().zip(averaged.sources()) {
        let force = match (source, angle) {
            (Source::Earth, Angle::Earth(_)) => TESSERAL.into(),
            (Source::Body(body), _) => by_body(crate::bodies::Center::from(body).name()),
            (Source::Light, _) => "DSST-SRP-".into(),
            (Source::Air, _) => "DSST-drag-".into(),
            _ => ZONAL.into(),
        };
        for (i, name) in angle.names(terms[0].len()).into_iter().enumerate() { all.push((format!("{force}{name}"), interpolated(&since[near.clone()], &terms[near.clone()], i))); }
    }
    Ok(all)
}

/// What the names of the factors begin with.
pub(crate) const ZONAL: &str = "DSST-central-body-zonal-";
pub(crate) const TESSERAL: &str = "DSST-central-body-tesseral-";
pub(crate) fn by_body(name: &str) -> String { format!("DSST-3rd-body-{name}-") }

/// How many dates the terms are interpolated between.
pub(crate) const POINTS: usize = 3;

/// Which of the dates that are so many seconds away, in the order of time, are the nearest that count.
pub(crate) fn nearest(since: &[f64]) -> std::ops::Range<usize> {
    let (count, away) = (since.len(), |i: usize| since[i].abs());
    if count <= POINTS { return 0..count; }
    let next = since.partition_point(|&t| t < 0.0);
    let closest = if next == 0 || next < count && (away(next) == 0.0 || away(next - 1) >= away(next)) { next } else { next - 1 };
    let (mut from, mut to) = (closest, closest + 1);
    while to - from < POINTS { if from > 0 && (to == count || away(from - 1) <= away(to)) { from -= 1; } else { to += 1; } }
    from..to
}

/// The factor with the number `i` after so many seconds from the dates.
fn interpolated(since: &[f64], terms: &[Vec<Elements>], i: usize) -> Elements {
    let mut h = Hermite::<3, 6>::new();
    for (&t, at) in since.iter().zip(terms) { h.add(t, &[at[i]]); }
    let [value] = h.at_zero();
    value
}

/// Orekit looks for no mean elements below this (m).
pub(crate) const RADIUS: f64 = 6378136.6;

/// When Orekit stops looking for mean elements, unless told otherwise.
pub(crate) const SEARCH: Search = Search { tolerance: 1.0e-13, limit: 200 };

/// Mean elements for osculating ones, by iteration. An error below the Earth's surface, or if it does not converge.
pub fn mean_elements(forces: Forces, date: Epoch, osculating: &State) -> Result<State, Error> {
    Ok(converted(&mut Averaged::with(forces, date, osculating), date, Orbit::mean(osculating), osculating[6], SEARCH)?.state(osculating[6]))
}

/// The same for elements with any longitude and another limit.
pub(crate) fn mean_orbit(forces: Forces, date: Epoch, osculating: Equinoctial, mass: f64, search: Search) -> Result<Equinoctial, Error> {
    let given = Orbit(osculating);
    Ok(converted(&mut Averaged::with(forces, date, &given.state(mass)), date, given, mass, search)?.0)
}

/// What the search looks at before it asks for equinoctial elements, which an orbit that is not closed does not have.
pub(crate) fn high_enough(osculating: &crate::orbits::Orbit) -> Result<(), Error> { above(osculating.semi_major_axis(), RADIUS) }

/// The same as an orbit; the averaged equations are then those for it.
pub(super) fn converted(averaged: &mut Averaged, date: Epoch, given: Orbit, mass: f64, Search { tolerance, limit }: Search) -> Result<Orbit, Error> {
    above(given.0.a, RADIUS)?;
    let longitude = given.longitude(Anomaly::True);
    if longitude.is_nan() { return Err(smooth::no_argument(Origin::Longitude)); }
    let Equinoctial { a, ex, ey, hx, hy, .. } = given.0;
    // an orbit made of a position and a velocity may be open by a rounding error, which Orekit does not notice: its first terms are not numbers
    if ex * ex + ey * ey >= 1.0 && averaged.has_terms() { return Err(smooth::no_argument(Origin::Longitude)); }
    let (for_e, for_h) = (tolerance * (1.0 + hypot(ex, ey)), tolerance * (1.0 + hypot(hx, hy)));
    let limits = [tolerance * a.abs(), for_e, for_e, for_h, for_h, tolerance * PI];
    let mut elements = [a, ex, ey, hx, hy, longitude];
    let mut mean = given;
    for _ in 0..limit {
        averaged.restart(date, &mean.state(mass), true)?;
        let updated = averaged.osculating_now(date, &mean, mass)?;
        let updated_longitude = Orbit::mean(&updated).longitude(Anomaly::True);
        if updated_longitude.is_nan() { return Err(smooth::no_argument(Origin::Longitude)); }
        let differences = [a - updated[0], ex - updated[1], ey - updated[2], hx - updated[3], hy - updated[4], normalize_angle(longitude - updated_longitude, 0.0)];
        if differences.iter().zip(limits).all(|(d, limit)| d.abs() < limit) { return Ok(mean); }
        for (e, d) in elements.iter_mut().zip(differences) { *e += d; }
        let [a, ex, ey, hx, hy, longitude] = elements;
        mean = Orbit(Equinoctial { a, ex, ey, hx, hy, longitude, kind: Anomaly::True });
    }
    Err(not_found("DSST", limit))
}
