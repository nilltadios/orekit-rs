//! Interpolation between orbits, attitudes, masses and other values given at a few dates, as Orekit's
//! `SpacecraftStateInterpolator` and the Hermite interpolators it uses. Everything is about one frame.
use crate::ccsds::{Motion, Sample, MOST_CONDITIONS};
use crate::math::fast::normalize_angle;
use crate::math::hermite::Hermite;
use crate::math::Vector3;
use crate::orbits::{Anomaly, Orbit};
use crate::propagation::Variables;
use crate::time::Epoch;
use std::ops::Range;

/// Mass (kg) that Orekit gives to a satellite without one.
const DEFAULT_MASS: f64 = 1000.0;

/// Position, velocity and acceleration.
pub type Place = [Vector3; 3];

/// How many samples an interpolation uses, and with which derivatives.
#[derive(Clone, Copy, Debug)]
pub struct Nodes {
    pub points: usize,
    /// Time (s) that a date may be before the first sample or after the last one if there are more samples than points.
    /// With exactly as many samples as points, any date is allowed.
    pub threshold: f64,
    /// 0 for values alone, 1 with their rates, 2 with their accelerations as well.
    pub derivatives: usize,
}

impl Nodes {
    /// The samples around a date; `None` if there are too few or the date is too far out. `dates` must be in order.
    pub fn around(&self, dates: &[Epoch], date: Epoch) -> Option<Range<usize>> {
        let n = dates.len();
        if n < self.points || self.points == 0 { return None; }
        if n == self.points { return Some(0..n); }
        let (first, last) = (dates[0], dates[n - 1]);
        let near = |end: Epoch| date.since(end).abs() <= self.threshold;
        let central = if date < first && near(first) { first } else if date > last && near(last) { last } else { date };
        if !(first <= central && central <= last) { return None; }
        let before = dates.partition_point(|&d| d <= central) - 1;
        let end = (before.saturating_sub((self.points - 1) / 2) + self.points).min(n);
        Some(end - self.points..end)
    }
}

/// The value and the first `D - 1` derivatives, at a date, of the curves through samples: `rows` gives, for a number of a
/// sample, its values, their rates and half their accelerations. `None` if two samples have the same date.
pub(crate) fn hermite<const K: usize, const D: usize>(dates: &[Epoch], date: Epoch, derivatives: usize, rows: impl FnMut(usize) -> Option<[[f64; K]; 3]>) -> Option<[[f64; K]; D]> {
    fn run<const N: usize, const K: usize, const D: usize>(dates: &[Epoch], date: Epoch, derivatives: usize, mut rows: impl FnMut(usize) -> Option<[[f64; K]; 3]>) -> Option<[[f64; K]; D]> {
        let mut h = Hermite::<N, K>::new();
        let mut last = f64::NAN;
        for (i, d) in dates.iter().enumerate() {
            let x = d.since(date);
            if x == last { return None; }
            last = x;
            h.add(x, &rows(i)?[..=derivatives]);
        }
        Some(h.at_zero())
    }
    match dates.len() * (derivatives + 1) {
        ..=8 => run::<8, K, D>(dates, date, derivatives, rows),
        ..=32 => run::<32, K, D>(dates, date, derivatives, rows),
        ..=MOST_CONDITIONS => run::<MOST_CONDITIONS, K, D>(dates, date, derivatives, rows),
        _ => None,
    }
}

/// Interpolates positions, all samples being used.
pub fn place(dates: &[Epoch], places: impl Fn(usize) -> Option<Place>, date: Epoch, derivatives: usize) -> Option<Place> {
    let found: [_; 3] = hermite(dates, date, derivatives, |i| {
        let [p, v, a] = places(i)?.map(|v| [v.x, v.y, v.z]);
        Some([p, v, a.map(|a| a * 0.5)])
    })?;
    Some(found.map(|[x, y, z]| Vector3::new(x, y, z)))
}

/// Interpolates orbits, all samples being used, in the variables of the first one. `derivatives` is about Cartesian orbits;
/// the rates of elements are used if forces other than the attraction of the central body act on all orbits.
pub fn orbit(dates: &[Epoch], orbits: &[Orbit], date: Epoch, derivatives: usize) -> Option<Orbit> {
    let &Orbit { variables, mu, .. } = orbits.first()?;
    if variables == Variables::Cartesian {
        let [p, v, a] = place(dates, |i| Some([orbits[i].position, orbits[i].velocity, orbits[i].acceleration().ok()?]), date, derivatives)?;
        return Orbit::from_motion(variables, p, v, a, mu).ok();
    }
    let with_rates = orbits.iter().all(|o| o.forced);
    let mut previous = [0.0; 6];
    let [values, rates] = hermite(dates, date, usize::from(with_rates), |i| {
        let o = orbits[i].convert(variables).ok()?;
        let (mut y, mut d) = (o.values, o.rates);
        (y[5], d[5]) = o.angle(Anomaly::Mean).ok()?;
        if i > 0 {
            // angles go on from the sample before
            let ahead = previous[5] + o.mean_motion() * dates[i].since(dates[i - 1]);
            y[5] = normalize_angle(y[5], ahead);
            let others = match variables { Variables::Keplerian(_) => 3..5, Variables::Circular(_) => 4..5, _ => 0..0 };
            for k in others { y[k] = normalize_angle(y[k], previous[k]); }
        }
        previous = y;
        Some([y, d, [0.0; 6]])
    })?;
    Orbit::with_rates(variables.with_angle(Anomaly::Mean), values, rates, mu).ok()
}

/// Interpolates attitudes, all samples being used.
pub fn attitude(dates: &[Epoch], attitudes: &[Motion], date: Epoch, derivatives: usize) -> Option<Motion> {
    let mut samples = [Sample { dt: 0.0, gap: 0.0, motion: Motion::from_slice(&[]) }; MOST_CONDITIONS];
    let samples = samples.get_mut(..dates.len())?;
    for (i, s) in samples.iter_mut().enumerate() {
        *s = Sample { dt: dates[i].since(date), gap: dates[i].since(dates[i.saturating_sub(1)]), motion: attitudes[i] };
    }
    Motion::interpolate(samples, derivatives + 1)
}

/// Orbits, or positions with velocities and accelerations.
#[derive(Clone, Copy, Debug)]
pub enum Path<'a> { Orbits(&'a [Orbit]), Places(&'a [Place]) }

/// States of a satellite, one for each date. What it lacks may be left empty.
#[derive(Clone, Copy, Debug)]
pub struct States<'a> {
    pub dates: &'a [Epoch],
    pub path: Path<'a>,
    pub masses: &'a [f64],
    /// Attitudes in the frame of the path.
    pub attitudes: &'a [Motion],
    /// Other values and rates, those of one date together.
    pub extra: &'a [f64],
}

/// How states are interpolated. Values without nodes are not.
#[derive(Clone, Copy, Debug)]
pub struct Interpolator {
    /// As [`Nodes::threshold`], for the states as a whole.
    pub threshold: f64,
    pub path: Nodes,
    pub mass: Option<Nodes>,
    pub attitude: Option<Nodes>,
    pub extra: Option<Nodes>,
}

#[derive(Clone, Copy, Debug)]
pub enum Found { Orbit(Orbit), Place(Place) }

impl Interpolator {
    /// Path, mass and attitude at a date; `extra` receives the other values. `None` where Orekit throws.
    pub fn state(&self, states: &States, date: Epoch, extra: &mut [f64]) -> Option<(Found, f64, Motion)> {
        let others = [self.mass, self.attitude, self.extra].into_iter().flatten().map(|n| n.points);
        let points = others.fold(self.path.points, usize::max);
        let all = Nodes { points, threshold: self.threshold, derivatives: 0 }.around(states.dates, date)?;
        // each kind of value then chooses from these samples
        let part = |nodes: Nodes| nodes.around(&states.dates[all.clone()], date).map(|r| r.start + all.start..r.end + all.start);
        let near = part(self.path)?;
        let dates = &states.dates[near.clone()];
        let path = match states.path {
            Path::Orbits(o) => Found::Orbit(orbit(dates, o.get(near)?, date, self.path.derivatives)?),
            Path::Places(p) => { let p = p.get(near)?; Found::Place(place(dates, |i| Some(p[i]), date, self.path.derivatives)?) }
        };
        let mass = match self.mass { None => DEFAULT_MASS, Some(nodes) => values(states, part(nodes)?, date, |i| states.masses.get(i).copied())? };
        let attitude = match self.attitude {
            None => Motion::still(crate::math::Rotation::IDENTITY),
            Some(nodes) => { let near = part(nodes)?; attitude(&states.dates[near.clone()], states.attitudes.get(near)?, date, nodes.derivatives)? }
        };
        if let Some(nodes) = self.extra {
            let (near, width) = (part(nodes)?, extra.len());
            for (k, x) in extra.iter_mut().enumerate() { *x = values(states, near.clone(), date, |i| states.extra.get(i * width + k).copied())?; }
        }
        Some((path, mass, attitude))
    }
}

fn values(states: &States, near: Range<usize>, date: Epoch, at: impl Fn(usize) -> Option<f64>) -> Option<f64> {
    let [[value]] = hermite(&states.dates[near.clone()], date, 0, |i| Some([[at(near.start + i)?], [0.0], [0.0]]))?;
    Some(value)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::time::TimeOffset;

    const MU: f64 = 3.986004415e14;

    #[test]
    fn orbits_between_two_are_on_the_way() {
        let first = Orbit::new(Variables::Keplerian(Anomaly::Mean), [7.2e6, 0.01, 1.0, 0.5, 6.2, 6.2], MU).unwrap();
        let start = Epoch(TimeOffset::new(0, 0));
        let dates = [0.0, 30.0, 60.0, 90.0].map(|dt| start.shifted(dt));
        for variables in [Variables::Cartesian, Variables::Circular(Anomaly::True), Variables::Equinoctial(Anomaly::True)] {
            let orbits = [0.0, 30.0, 60.0, 90.0].map(|dt| first.shifted(dt).unwrap().convert(variables).unwrap());
            let found = orbit(&dates, &orbits, start.shifted(40.0), 2).unwrap();
            assert!((found.position - first.shifted(40.0).unwrap().position).norm() < 1e-3);
        }
        assert!(orbit(&[start, start], &[first, first], start, 2).is_none());
    }

    #[test]
    fn neighbours_stay_inside() {
        let dates = [0.0, 10.0, 20.0, 30.0, 40.0].map(|t| Epoch(TimeOffset::new(0, 0)).shifted(t));
        let nodes = Nodes { points: 2, threshold: 0.5, derivatives: 0 };
        let around = |t: f64| nodes.around(&dates, dates[0].shifted(t));
        assert_eq!(around(-0.4), Some(0..2));
        assert_eq!(around(-0.6), None);
        assert_eq!(around(20.0), Some(2..4));
        assert_eq!(around(40.4), Some(3..5));
    }
}
