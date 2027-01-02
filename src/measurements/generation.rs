//! Simulated measurements: what satellites on numerical orbits would be measured at, as by `Generator` with its schedulers and builders.
use super::links::trace;
use super::passage::passage;
use super::{measure_link_corrected, Clock, Correction, Corrections, Kind, Link, Satellite};
use crate::estimation::Quantity;
use crate::events::{Change, Detector, Scene, Watching};
use crate::frames::Earth;
use crate::math::Vector3;
use crate::propagation::{propagate_in_steps, Failure, Forces, State, Steps, Variables};
use crate::random::Correlated;
use crate::time::{Epoch, Scale, TimeOffset};

/// When to measure.
#[derive(Clone, Copy, Debug)]
pub enum Rhythm {
    /// Every so many seconds.
    Steady(f64),
    /// So many times with a short step (s), and again after a period (s).
    Bursts { size: i32, step: f64, period: f64 },
}

impl Rhythm {
    fn possible(&self) -> bool {
        let lasts = |x: f64| x > 0.0 && x.is_finite();
        match *self { Self::Steady(step) => lasts(step), Self::Bursts { size, step, period } => size > 0 && lasts(step) && lasts(period) }
    }
}

/// Orekit would choose the same dates again and again (F210 in docs/UPSTREAM-FINDINGS.md).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Endless;

/// Chooses dates in one step of a propagation after the other, which may go backwards. With `align`, they are multiples of the step or the period after midnight in that time scale.
pub struct Selector<'a> { rhythm: Rhythm, align: Option<Scale<'a>>, first: Option<Epoch>, last: Option<Epoch>, index: i32 }

impl<'a> Selector<'a> {
    pub fn new(rhythm: Rhythm, align: Option<Scale<'a>>) -> Self { Self { rhythm, align, first: None, last: None, index: 0 } }

    /// The dates from `start` to `end`, given the steps before.
    pub fn select(&mut self, start: Epoch, end: Epoch) -> Result<Vec<Epoch>, Endless> {
        if !self.rhythm.possible() { return Err(Endless); }
        match self.rhythm { Rhythm::Steady(step) => self.steady(step, start, end), Rhythm::Bursts { size, step, period } => self.bursts(size, step, period, start, end) }
    }

    /// The date closest to `date` that is a multiple of `period` after midnight, plus `offset`.
    fn aligned(&self, date: Epoch, period: f64, offset: f64) -> Option<Epoch> {
        let time = self.align?.to_date_time(date);
        let t = (time.second + TimeOffset::new(60 * time.minute as i64 + 3600 * time.hour as i64, 0)).to_f64() - offset;
        let (n, down) = (t / period, (t / period).floor());
        Some(date.shifted(period * if n - down < 0.5 { down } else { down + 1.0 } - t))
    }

    fn steady(&mut self, step: f64, start: Epoch, end: Epoch) -> Result<Vec<Epoch>, Endless> {
        let sign = if end.since(start).is_sign_negative() { -1.0 } else { 1.0 };
        let mut chosen = Vec::new();
        let mut next = match self.last { Some(last) if sign * start.since(last) <= step => last.shifted(sign * step), _ => start };
        while sign * next.since(end) <= 0.0 {
            next = self.aligned(next, step, 0.0).unwrap_or(next);
            if sign * next.since(start) >= 0.0 {
                if sign * next.since(end) > 0.0 { break; }
                chosen.push(next);
            }
            let before = self.last.replace(next);
            next = next.shifted(sign * step);
            if before == self.last { return Err(Endless); }
        }
        Ok(chosen)
    }

    /// As in Orekit, what comes after the last burst of a step starts with the next step (F209 in docs/UPSTREAM-FINDINGS.md), and a step without length goes backwards.
    fn bursts(&mut self, size: i32, step: f64, period: f64, start: Epoch, end: Epoch) -> Result<Vec<Epoch>, Endless> {
        let way = if end.since(start) > 0.0 { 1 } else { -1 };
        let (from, sign) = (if way > 0 { 0 } else { size - 1 }, way as f64);
        let (to, step, period, length) = (size - 1 - from, step * sign, period * sign, step);
        let after = |a: Epoch, b: Epoch| sign * a.since(b);
        let mut chosen = Vec::new();
        self.first = self.first.filter(|&f| after(start, f) <= period.abs());
        let (mut next, mut burst) = (start, None);
        if let (Some(_), Some(last)) = (self.first, self.last) { next = last.shifted(step); } else { self.index = from; }
        while after(next, end) <= 0.0 {
            if let Some(first) = self.first.filter(|_| self.index == to + way) {
                next = first.shifted(period);
                (self.first, self.index) = (None, from);
                if after(next, end) > 0.0 { break; }
            }
            if let (None, Some(aligned)) = (self.first, self.aligned(next, period.abs(), from as f64 * length)) {
                next = aligned;
                while self.index != to && after(next, start) < 0.0 {
                    next = next.shifted(step);
                    self.index += way;
                }
                if after(next, start) < 0.0 {
                    next = next.shifted(period - (size - 1) as f64 * step);
                    self.index = from;
                }
            }
            if after(next, start) >= 0.0 {
                if after(next, end) > 0.0 { break; }
                if self.first.is_none() {
                    // a burst that does not start after the one before it is followed by the same again
                    if burst.replace(next).is_some_and(|b| after(next, b) <= 0.0) { return Err(Endless); }
                    self.first = Some(next.shifted(-step * self.index as f64));
                }
                chosen.push(next);
            }
            self.last = Some(next);
            self.index += way;
            next = next.shifted(step);
        }
        Ok(chosen)
    }
}

/// A satellite and what is needed to propagate it.
pub struct Mover<'a> { pub forces: Forces<'a>, pub start: Epoch, pub state: State, pub steps: Steps<7>, pub clock: Clock<'a> }

/// What a measurement is made of.
#[derive(Clone, Copy, Debug)]
pub enum Sight<'a> {
    /// One satellite, by its number.
    One(usize, Quantity<'a>),
    /// What the first satellite measures of a signal of the second one, or one that that returns.
    Two([usize; 2], Link),
}

impl Sight<'_> {
    fn satellites(&self) -> &[usize] { match self { Self::One(i, _) => std::slice::from_ref(i), Self::Two(both, _) => both } }

    /// How many values it has.
    pub fn width(&self) -> usize { match self { Self::One(_, quantity) => quantity.width(), Self::Two(..) => 1 } }
}

/// Errors of a measurement, which has as many values, made of normalized random numbers from the `source` with this number.
#[derive(Clone, Copy, Debug)]
pub struct Noise<'a> { pub errors: &'a Correlated, pub source: usize }

/// A measurement with its corrections, and then noise if there is any.
#[derive(Clone, Copy, Debug)]
pub struct Part<'a> { pub sight: Sight<'a>, pub corrections: &'a [Correction<'a>], pub noise: Option<Noise<'a>> }

/// Measurements only while the function of a detector, which looks at one of the satellites, is not negative, or not positive.
#[derive(Clone, Debug)]
pub struct Condition { pub satellite: usize, pub detector: Detector, pub positive: bool }

/// A series of measurements, each of which consists of one or more that are made at the same date.
pub struct Series<'a> { pub selector: Selector<'a>, pub parts: Vec<Part<'a>>, pub condition: Option<Condition> }

/// The values of a measurement, perfect but for noise, those of its parts one after the other.
#[derive(Clone, Debug)]
pub struct Generated { pub series: usize, pub date: Epoch, pub values: Vec<f64> }

#[derive(Clone, Debug)]
pub enum Unmade {
    /// A satellite cannot be propagated.
    Propagation(usize, Failure),
    /// A detector cannot be used in numerical propagation, or stops it.
    Detector,
    /// The selector of this series would never end.
    Endless(usize),
    /// A signal cannot be followed, or Orekit confuses the satellites (F208 in docs/UPSTREAM-FINDINGS.md), in this series.
    Measurement(usize),
}

/// The satellites of a series, its dates with the numbers of the steps in which they were chosen, and from which step on each satellite is at its end whatever the date.
struct Chosen { involved: Vec<usize>, dates: Vec<(Epoch, usize)>, over: Vec<usize> }

/// How one satellite moves: the dates at which steps end, and when each of its conditions holds.
struct Course { ends: Vec<Epoch>, feasible: Vec<(usize, Feasible)> }

/// Whether measurements are possible at the start, and from which dates on that changes, in the order in which they are met.
struct Feasible { at_start: bool, changes: Vec<(Epoch, bool)>, forward: bool }

impl Feasible {
    fn at(&self, date: Epoch) -> bool {
        let passed = |d: Epoch| if self.forward { date >= d } else { date < d };
        self.changes.iter().rev().find(|c| passed(c.0)).map_or(self.at_start, |c| c.1)
    }
}

/// All measurements of some satellites from `start` to `end`, which may be earlier, in the order of time. Those at the same date are ordered by the number of their values and then by these.
/// All satellites have to start at `start`.
///
/// `random` gives the next number from a normal distribution with mean 0 and standard deviation 1 of a source of noise, such as [`crate::random::Well::next_normal`]. As in Orekit, those of measurements with several parts are drawn twice, and the
/// series that see the same single satellite, or all that see several, take turns in each step of the propagation. In Orekit it depends on threads who comes first of two satellites, so these should not share a source, nor a [`super::WindUp`].
pub fn generate(earth: &Earth, scene: &Scene, movers: &[Mover], mut all: Vec<Series>, start: Epoch, end: Epoch, random: &mut dyn FnMut(usize) -> f64) -> Result<Vec<Generated>, Unmade> {
    let forward = end >= start;
    let courses = (0..movers.len()).map(|i| course(scene, &movers[i], i, &all, end)).collect::<Result<Vec<_>, _>>()?;
    // Hipparchus gives the end of a step for each date in it if it is no longer than a rounding error, as the last one can be
    let short: Vec<_> = courses.iter().map(|c| c.ends.last().is_some_and(|&b| is_short(start, c.ends.iter().rev().nth(1).copied().unwrap_or(start), b))).collect();
    let (common, mut over) = common_steps(&courses.iter().map(|c| c.ends.as_slice()).collect::<Vec<_>>(), start, forward);
    for (over, short) in over.iter_mut().zip(&short) { if !short { *over = usize::MAX; } }

    // when to measure, each with the number of the step, then where the satellites are at these dates
    let mut dates = Vec::new();
    for (k, s) in all.iter_mut().enumerate() {
        let involved = involved(&s.parts);
        let own: Vec<_>;
        let (steps, over) = if let [one] = involved[..] {
            let ends = &courses[one].ends;
            own = std::iter::once(start).chain(ends.iter().copied()).zip(ends.iter().copied()).collect();
            let mut over = vec![usize::MAX; movers.len()];
            if short[one] { over[one] = ends.len() - 1; }
            (&own, over)
        } else { (&common, over.clone()) };
        let condition = s.condition.as_ref().and_then(|c| courses[c.satellite].feasible.iter().find(|f| f.0 == k));
        let mut chosen = Vec::new();
        for (j, &(a, b)) in steps.iter().enumerate() {
            let all = s.selector.select(a, b).map_err(|_| Unmade::Endless(k))?;
            chosen.extend(all.into_iter().filter(|&d| condition.is_none_or(|c| c.1.at(d))).map(|d| (d, j)));
        }
        dates.push(Chosen { involved, dates: chosen, over });
    }
    let states = (0..movers.len()).map(|i| states(&movers[i], i, &dates, end)).collect::<Result<Vec<_>, _>>()?;

    // the turns in which Orekit makes them
    let mut turns: Vec<_> = dates.iter().enumerate().flat_map(|(series, c)| {
        let single = if let [one] = c.involved[..] { one } else { movers.len() };
        c.dates.iter().map(move |&(date, step)| ((single, step, series), date))
    }).collect();
    turns.sort_by_key(|t| t.0);
    let mut made = Vec::with_capacity(turns.len());
    for ((_, step, series), date) in turns {
        let Chosen { involved, over, .. } = &dates[series];
        let at = |i: usize| {
            let (all, last) = &states[i];
            if step >= over[i] { *last } else { all[all.partition_point(|s| if forward { s.0 < date } else { s.0 > date })].1 }
        };
        let (first, values) = values(earth, &all[series].parts, involved, at, date, random).ok_or(Unmade::Measurement(series))?;
        made.push((first, Generated { series, date, values }));
    }
    made.sort_by(|(first, a), (second, b)| {
        let order = a.date.cmp(&b.date).then(first.len().cmp(&second.len())).then_with(|| first.iter().zip(second).fold(std::cmp::Ordering::Equal, |o, (a, b)| o.then(a.total_cmp(b))));
        if forward { order } else { order.reverse() }.then(a.series.cmp(&b.series))
    });
    Ok(made.into_iter().map(|m| m.1).collect())
}

/// The satellites that take part, each once, in the order in which they are met.
fn involved(parts: &[Part]) -> Vec<usize> {
    let mut all = Vec::new();
    for &i in parts.iter().flat_map(|p| p.sight.satellites()) { if !all.contains(&i) { all.push(i); } }
    all
}

/// Follows a satellite with the detectors of the series that look at it.
fn course(scene: &Scene, mover: &Mover, number: usize, all: &[Series], end: Epoch) -> Result<Course, Unmade> {
    let (own, detectors): (Vec<_>, Vec<_>) = all.iter().enumerate().filter_map(|(k, s)| Some((k, s.condition.as_ref().filter(|c| c.satellite == number)?)))
        .map(|(k, c)| ((k, c.positive), c.detector.clone())).unzip();
    let Mover { forces, start, state, steps, .. } = mover;
    let watch = || Watching::new(scene, None, &detectors).map_err(|_| Unmade::Detector);
    let forward = end >= *start;
    let mut first = watch()?;
    first.begin(forces.mu, *start, forward);
    let mut feasible: Vec<_> = own.iter().enumerate().map(|(i, &(k, positive))| {
        let g = first.switch(i, 0.0, state, None);
        (k, Feasible { at_start: if positive { g >= 0.0 } else { -g >= 0.0 }, changes: Vec::new(), forward })
    }).collect();
    let (mut watching, mut ends) = (watch()?, Vec::new());
    propagate_in_steps(forces, Variables::Cartesian, *start, state, end, steps, &[], |_, _, _| (), Some(&mut watching), Some(&mut ends)).map_err(|e| Unmade::Propagation(number, e))?;
    if watching.found.iter().any(|f| f.2 == Change::Stopped) { return Err(Unmade::Detector); }
    for (&(i, date, _), &increasing) in watching.found.iter().zip(&watching.increased) {
        // what holds on the far side of the event
        feasible[i].1.changes.push((date, increasing == (own[i].1 == forward)));
    }
    Ok(Course { ends: ends.into_iter().map(|t| start.shifted(t)).collect(), feasible })
}

/// The steps in which `PropagatorsParallelizer` goes through several propagations: each ends where the first of them ends its step, and there is one without length for each of the others that end there too.
/// The dates are those of the first satellite: where its own step [is short](is_short), both are the end of that. Also gives the number of the first of these steps for the last one of each.
fn common_steps(ends: &[&[Epoch]], start: Epoch, forward: bool) -> (Vec<(Epoch, Epoch)>, Vec<usize>) {
    let (mut at, mut done) = (vec![0; ends.len()], vec![false; ends.len()]);
    let (mut steps, mut previous) = (Vec::new(), start);
    let mut last: Vec<_> = ends.iter().map(|e| if e.len() == 1 { 0 } else { usize::MAX }).collect();
    if ends.is_empty() { return (steps, last); }
    loop {
        let mut next = 0;
        for i in 1..ends.len() { let (a, b) = (ends[next][at[next]], ends[i][at[i]]); if if forward { b < a } else { b > a } { next = i; } }
        let end = ends[next][at[next]];
        let (from, to) = (if at[0] == 0 { start } else { ends[0][at[0] - 1] }, ends[0][at[0]]);
        steps.push(if is_short(start, from, to) { (to, to) } else { (previous, end) });
        if done[next] { return (steps, last); }
        if at[next] + 1 < ends[next].len() { at[next] += 1; } else { done[next] = true; }
        if !done[next] && at[next] + 1 == ends[next].len() { last[next] = steps.len(); }
        previous = end;
    }
}

/// Whether a step, counted in seconds from the start of the propagation, is no longer than a rounding error.
fn is_short(start: Epoch, from: Epoch, to: Epoch) -> bool {
    let (from, to) = (from.since(start), to.since(start));
    (to - from).abs() <= to.abs().next_up() - to.abs()
}

/// The states of a satellite at all dates at which a series needs it, in the order of the propagation, and that at its end.
fn states<'a>(mover: &Mover<'a>, number: usize, dates: &[Chosen], end: Epoch) -> Result<(Vec<(Epoch, Satellite<'a>)>, Satellite<'a>), Unmade> {
    let Mover { forces, start, state, steps, clock } = mover;
    let mut wanted: Vec<Epoch> = dates.iter().filter(|c| c.involved.contains(&number)).flat_map(|c| c.dates.iter().filter(|d| d.1 < c.over[number]).map(|d| d.0)).collect();
    wanted.sort();
    wanted.dedup();
    if end < *start { wanted.reverse(); }
    let mut all = Vec::with_capacity(wanted.len());
    // as in Orekit, the state has the date that it gets from the rounded number of seconds
    let satellite = |t: f64, y: &State, s: &State| {
        let v = |k: usize| Vector3::new(y[k], y[k + 1], y[k + 2]);
        Satellite { date: start.shifted(t), position: v(0), velocity: v(3), acceleration: Vector3::new(s[3], s[4], s[5]), mu: forces.mu, clock: *clock, elements: None }
    };
    let last = propagate_in_steps(forces, Variables::Cartesian, *start, state, end, steps, &wanted, |i, y, slope| all.push((wanted[i], satellite(wanted[i].since(*start), y, &slope()))), None, None)
        .map_err(|e| Unmade::Propagation(number, e))?;
    Ok((all, satellite(last.t, &last.y, &last.slope)))
}

/// The satellites of a measurement as Orekit leaves them: where they were when the signal was there, or as they were.
fn left<'a>(earth: &Earth, sight: &Sight, at: impl Fn(usize) -> Satellite<'a>, date: Epoch) -> Option<Vec<Satellite<'a>>> {
    Some(match sight {
        Sight::One(i, Quantity::FromStation(kind, observer)) => vec![passage(*kind, earth, observer, &at(*i), date)?.satellite(&at(*i))?],
        Sight::Two(both, link @ Link::Range { .. }) => {
            let [a, b] = both.map(at);
            let turn = trace(*link, [&a, &b], date)?.1.turn;
            vec![a.after(turn.since(a.date))?, b.after(turn.since(b.date))?]
        }
        _ => sight.satellites().iter().map(|&i| at(i)).collect(),
    })
}

fn value<'a>(earth: &Earth, Part { sight, corrections, noise }: &Part, at: impl Fn(usize) -> Option<Satellite<'a>>, date: Epoch, random: &mut dyn FnMut(usize) -> f64) -> Option<Vec<f64>> {
    let mut values = match sight {
        Sight::One(i, quantity) => quantity.value(earth, &at(*i)?, date, Corrections { all: corrections, others: &[] })?[..quantity.width()].to_vec(),
        // satellites that Orekit confuses can be at one place, and there is no direction to itself
        Sight::Two([a, b], link) => vec![measure_link_corrected(*link, [&at(*a)?, &at(*b)?], date, corrections).filter(|v| !v.is_nan())?],
    };
    if let Some(Noise { errors, source }) = noise { for (v, error) in values.iter_mut().zip(errors.draw(|| random(*source))) { *v += error; } }
    Some(values)
}

/// The values by which Orekit orders measurements of the same date, and those that it gives.
fn values<'a>(earth: &Earth, parts: &[Part], involved: &[usize], at: impl Fn(usize) -> Satellite<'a>, date: Epoch, random: &mut dyn FnMut(usize) -> f64) -> Option<(Vec<f64>, Vec<f64>)> {
    if let [part] = parts { return value(earth, part, |i| Some(at(i)), date, random).map(|v| (v.clone(), v)); }
    // Orekit measures each part, and then all of them again with the states that this leaves; but it assigns these wrongly: that of satellite j of a part goes
    // to the place in the part of satellite j of the whole
    let (mut assigned, mut again, mut before) = (vec![None; involved.len()], parts.to_vec(), Vec::new());
    for (p, second) in parts.iter().zip(&mut again) {
        let first = value(earth, p, |i| Some(at(i)), date, random)?;
        if let Sight::One(_, Quantity::FromStation(Kind::AzimuthElevation { near } | Kind::RaDec { near, .. }, _)) = &mut second.sight { *near = first[0]; }
        let own = p.sight.satellites();
        for (s, all) in left(earth, &p.sight, &at, date)?.into_iter().zip(involved) { assigned[own.iter().position(|i| i == all).unwrap_or(0)] = Some(s); }
        before.extend(first);
    }
    // the clocks stay with their satellites
    let given = |i| Some(Satellite { clock: at(i).clock, ..assigned[involved.iter().position(|&k| k == i)?]? });
    Some((before, again.iter().map(|p| value(earth, p, given, date, random)).collect::<Option<Vec<_>>>()?.concat()))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Halfway between two multiples Orekit takes the later one, also if its number is odd.
    #[test]
    fn halfway_between_two_dates() {
        let selector = Selector::new(Rhythm::Steady(10.0), Some(Scale::Tt));
        let to = |t: f64| { let date = Epoch::J2000.shifted(t); selector.aligned(date, 10.0, 0.0).unwrap().since(Epoch::J2000) };
        assert_eq!([4.0, 5.0, 15.0, 16.0].map(to), [0.0, 10.0, 20.0, 20.0]);
    }

    fn dates(rhythm: Rhythm, align: Option<Scale>, end: f64) -> Result<Vec<f64>, Endless> {
        let start = Epoch::J2000;
        Ok(Selector::new(rhythm, align).select(start, start.shifted(end))?.iter().map(|d| d.since(start)).collect())
    }

    #[test]
    fn dates_go_on_or_are_refused() {
        // J2000 is at noon in Terrestrial Time
        assert_eq!(dates(Rhythm::Steady(50.0), Some(Scale::Tt), -120.0), Ok(vec![0.0, -50.0, -100.0]));
        assert_eq!(dates(Rhythm::Bursts { size: 2, step: 10.0, period: 60.0 }, Some(Scale::Tt), 80.0), Ok(vec![0.0, 10.0, 60.0, 70.0]));
        let long = Rhythm::Bursts { size: 5, step: 10.0, period: 60.0 };
        assert_eq!(dates(long, None, 80.0).map(|d| d.len()), Ok(8));
        assert_eq!(dates(long, Some(Scale::Tt), -600.0), Err(Endless));
        assert_eq!(dates(Rhythm::Bursts { size: 5, step: 10.0, period: 40.0 }, None, -600.0), Err(Endless));
        for step in [0.0, -1.0, f64::NAN, f64::INFINITY] { assert_eq!(dates(Rhythm::Steady(step), None, 100.0), Err(Endless)); }
    }

    #[test]
    fn rhythms_that_never_end() {
        let bursts = |size, step, period| Rhythm::Bursts { size, step, period }.possible();
        assert_eq!([60.0, 0.0, -1.0, f64::INFINITY].map(|step| Rhythm::Steady(step).possible()), [true, false, false, false]);
        assert_eq!([bursts(1, 1.0, 9.0), bursts(0, 1.0, 9.0), bursts(1, 0.0, 9.0), bursts(1, 1.0, 0.0)], [true, false, false, false]);
    }
}
