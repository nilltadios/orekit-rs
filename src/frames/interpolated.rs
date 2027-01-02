//! Changes of frame that cost much, computed at some dates only: the counterparts of Orekit's `InterpolatingTransformProvider` and
//! `ShiftingTransformProvider`. The dates start at the first one that is asked for, so the results depend a little on it, and
//! on the order of the later ones, exactly as in Orekit.
mod field;
pub(super) use field::{FieldInterpolating, FieldShifting, Make};
use super::tree::Level;
use super::FullTransform;
use crate::ccsds::{Motion, Sample, MOST_CONDITIONS};
use crate::math::hermite::Hermite;
use crate::math::Vector3;
use crate::time::{Epoch, TimeOffset};
use std::cmp::Ordering;
use std::collections::VecDeque;

/// Which dates are computed.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Grid {
    /// Seconds between two dates.
    pub step: f64,
    /// How many series of dates are kept. Another one replaces the oldest.
    pub series: usize,
    /// Longest time (s) that a series covers before its other end is dropped.
    pub span: f64,
    /// A date farther than this (s) from the nearest series starts a new one.
    pub gap: f64,
}

/// The changes of frame computed so far.
struct Kept<F> { neighbors: usize, grid: Grid, gap: TimeOffset, series: Vec<Series<F>>, made: u64 }

struct Series<F> { born: u64, rows: VecDeque<(Epoch, F)> }

impl<F> Series<F> {
    fn first(&self) -> Epoch { self.rows[0].0 }
    fn last(&self) -> Epoch { self.rows[self.rows.len() - 1].0 }

    /// Place of the last date that is not later, -1 if all are later, and the number of dates if all are earlier.
    fn place(&self, date: Epoch) -> isize {
        if date > self.last() { self.rows.len() as isize } else { self.rows.partition_point(|r| r.0 <= date) as isize - 1 }
    }

    /// Place of the first of `n` neighbors of a date, after computing those that are missing. A new one may have another date than it was wanted for, from which the next ones go on.
    fn around(&mut self, date: Epoch, n: usize, grid: &Grid, make: &mut dyn FnMut(Epoch) -> (Epoch, F)) -> usize {
        loop {
            let first = self.place(date) - (n as isize - 1) / 2;
            let missing = first + n as isize - self.rows.len() as isize;
            if first >= 0 && missing <= 0 { return first as usize; }
            let mean = self.last().since(self.first()) / (self.rows.len() - 1) as f64;
            if first < 0 {
                let mut t = self.first();
                let goal = t.shifted(mean * first as f64);
                loop {
                    t = t.shifted(-grid.step);
                    self.rows.push_front(make(t));
                    if t < goal { break; }
                }
                while self.rows.len() > n && self.last().since(self.first()) > grid.span { self.rows.pop_back(); }
            } else {
                let mut t = self.last();
                let goal = t.shifted(mean * missing as f64);
                loop {
                    t = t.shifted(grid.step);
                    self.rows.push_back(make(t));
                    if t > goal { break; }
                }
                while self.rows.len() > n && self.last().since(self.first()) > grid.span { self.rows.pop_front(); }
            }
        }
    }
}

impl<F> Kept<F> {
    fn new(neighbors: usize, grid: Grid) -> Self {
        Self { neighbors, grid, gap: TimeOffset::from_f64(grid.gap), series: Vec::new(), made: 0 }
    }

    /// Where the search of the reference among the series ends, which between two of them can be at either one.
    fn search(&self, date: Epoch) -> usize {
        let (mut low, mut high) = (0, self.series.len() as isize - 1);
        if high <= 0 { return 0; }
        let (start, end) = (self.series[0].first(), self.series[high as usize].last());
        let (to_end, from_start, all) = (end.since(date), date.since(start), end.since(start));
        while high > low {
            let guess = ((low as f64 * to_end + high as f64 * from_start) / all) as i32 as isize;
            let middle = low.max(guess.min(high));
            let s = &self.series[middle as usize];
            if date < s.first() { high = middle - 1; } else if date > s.last() { low = high.min(middle + 1); } else { return middle as usize; }
        }
        low as usize
    }

    /// The changes of frame at the dates around another one.
    fn neighbors(&mut self, date: Epoch, make: &mut dyn FnMut(Epoch) -> (Epoch, F)) -> impl Iterator<Item = &(Epoch, F)> {
        let mut i = self.search(date);
        let near = self.series.get(i).map(|s| if s.first() > date.shifted_exact(self.gap) { Ordering::Greater }
            else if s.last().shifted_exact(self.gap) < date { Ordering::Less } else { Ordering::Equal });
        if near != Some(Ordering::Equal) {
            if near == Some(Ordering::Less) { i += 1; }
            if self.series.len() >= self.grid.series {
                let oldest = (0..self.series.len()).min_by_key(|&k| self.series[k].born).unwrap_or(0);
                self.series.remove(oldest);
                if oldest < i { i -= 1; }
            }
            let rows = (0..self.neighbors).map(|k| make(date.shifted(k as f64 * self.grid.step))).collect();
            self.made += 1;
            self.series.insert(i, Series { born: self.made, rows });
        }
        let first = self.series[i].around(date, self.neighbors, &self.grid, make);
        self.series[i].rows.range(first..first + self.neighbors)
    }
}

/// How much of the samples an interpolation uses: 1 for values, 2 with rates, 3 with accelerations.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Conditions { pub translation: usize, pub rotation: usize }

impl Conditions {
    pub const VALUES: Self = Self { translation: 1, rotation: 1 };
}

/// Hermite interpolation of a change of frame between samples at a few dates.
pub struct Interpolating { conditions: Conditions, kept: Kept<FullTransform> }

impl Interpolating {
    /// Uses `points` samples at a time. `None` if there are fewer than 2, or too many, or if a series may not hold one more: there Orekit
    /// never finds an end.
    pub fn new(points: usize, conditions: Conditions, grid: Grid) -> Option<Self> {
        let most = conditions.translation.max(conditions.rotation);
        let ok = (1..=3).contains(&conditions.translation) && (1..=3).contains(&conditions.rotation) && points >= 2 && points <= MOST_CONDITIONS / most
            && grid.series >= 1 && grid.step > 0.0 && TimeOffset::from_f64(grid.step).mul(points as i64).to_f64() <= grid.span;
        ok.then(|| Self { conditions, kept: Kept::new(points, grid) })
    }

    /// The change of frame at a date, with rates and accelerations; `make` computes the exact one. Not a number if the turn between the
    /// samples cannot be interpolated.
    pub fn at(&mut self, date: Epoch, make: &mut dyn FnMut(Epoch) -> FullTransform) -> FullTransform { self.between(date, &mut |t| (t, make(t))) }

    /// The same where `make` also gives the date of the change, which can differ from the one asked for: see [`Shifting::dated`].
    pub(super) fn between(&mut self, date: Epoch, make: &mut dyn FnMut(Epoch) -> (Epoch, FullTransform)) -> FullTransform {
        // there are no samples up to such a date
        if !date.is_finite() { return FullTransform::UNDEFINED; }
        let Conditions { translation, rotation } = self.conditions;
        let points = self.kept.neighbors;
        let near = self.kept.neighbors(date, make);
        match points * translation {
            ..=8 => between::<8>(date, near, translation, rotation),
            9..=32 => between::<32>(date, near, translation, rotation),
            _ => between::<MOST_CONDITIONS>(date, near, translation, rotation),
        }
    }
}

fn between<'a, const N: usize>(date: Epoch, near: impl Iterator<Item = &'a (Epoch, FullTransform)>, translation: usize, rotation: usize) -> FullTransform {
    let mut table = Hermite::<N, 3>::new();
    let (mut samples, mut n) = ([Sample { dt: 0.0, gap: 0.0, motion: FullTransform::IDENTITY.turn }; MOST_CONDITIONS / 2], 0);
    let mut previous = None;
    for &(t, f) in near {
        let dt = t.since(date);
        let rows = [f.translation, f.velocity, f.acceleration.scale(0.5)].map(|u| [u.x, u.y, u.z]);
        table.add(dt, &rows[..translation]);
        samples[n] = Sample { dt, gap: previous.map_or(0.0, |p| t.since(p)), motion: f.turn };
        (previous, n) = (Some(t), n + 1);
    }
    let [p, v, a] = table.at_zero::<3>().map(|[x, y, z]| Vector3::new(x, y, z));
    let turn = Motion::interpolate(&samples[..n], rotation).unwrap_or(Motion::from_slice(&[f64::NAN; 10]));
    FullTransform { translation: p, velocity: v, acceleration: a, turn }
}

/// An interpolated change of frame at even fewer dates, continued from the nearest one with constant accelerations.
pub struct Shifting { interpolating: Interpolating, kept: Kept<FullTransform> }

impl Shifting {
    pub fn new(interpolating: Interpolating) -> Self { let kept = Kept::new(2, interpolating.kept.grid); Self { interpolating, kept } }

    /// The change of frame at a date; `make` computes the exact one.
    pub fn at(&mut self, date: Epoch, make: &mut dyn FnMut(Epoch) -> FullTransform) -> FullTransform { self.dated(date, &mut |t| (t, make(t))).1 }

    /// The same with the date that Orekit gives it: that of the nearest sample, moved on by a number of seconds, which rounds. It matters where this is interpolated again.
    pub(super) fn dated(&mut self, date: Epoch, make: &mut dyn FnMut(Epoch) -> (Epoch, FullTransform)) -> (Epoch, FullTransform) {
        if !date.is_finite() { return (date, FullTransform::UNDEFINED); }
        let Self { interpolating, kept } = self;
        let nearest = kept.neighbors(date, &mut |t| (t, interpolating.between(t, make))).reduce(|a, b| if date.since(a.0).abs() < date.since(b.0).abs() { a } else { b });
        let &(t, f) = nearest.expect("there are two neighbors");
        let dt = date.since(t);
        (t.shifted(dt), f.shifted(dt))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn how_many_samples_are_possible() {
        let new = |points, order| Interpolating::new(points, Conditions { translation: order, rotation: order }, Grid { step: 1.0, series: 1, span: 1e9, gap: 1e9 }).is_some();
        for order in 1..=3 { assert_eq!([1, 2, MOST_CONDITIONS / order, MOST_CONDITIONS / order + 1].map(|points| new(points, order)), [false, true, true, false], "{order}"); }
        assert!(!new(2, 0) && !new(2, 4));
    }

    #[test]
    fn places_in_a_series() {
        let at = |t: f64| Epoch::J2000.shifted(t);
        let s = Series { born: 0, rows: [0.0, 10.0, 20.0].map(|t| (at(t), ())).into() };
        assert_eq!((s.first(), s.last()), (at(0.0), at(20.0)));
        assert_eq!([-1.0, 0.0, 9.0, 10.0, 20.0, 21.0].map(|t| s.place(at(t))), [-1, 0, 0, 1, 2, 3]);
    }
}
