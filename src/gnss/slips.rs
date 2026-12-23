//! Jumps in the count of the cycles of a carrier phase, found where a curve through the last values of a combination does not lead to the next
//! one: Orekit's `GeometryFreeCycleSlipDetector` and `PhaseMinusCodeCycleSlipDetector`.
//!
//! As in Orekit, all combinations whose first signal is the same go into one series, whatever their second signal or tracking code (F107).
//! Types without a signal in the system of the satellite are left out; Orekit fails on them.
use super::combination::{Combination, Combiner};
use super::observation::Observations;
use super::SatId;
use crate::math::levenberg_marquardt::{minimize, Rule, Sample, Stopped};
use crate::math::polynomial::Polynomial;
use crate::time::Epoch;

/// What is followed over time.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Series {
    /// Difference of the phases on two signals, with a parabola.
    GeometryFree,
    /// Difference of phase and range on one signal, with a polynomial of this degree.
    PhaseMinusCode { degree: usize },
}

/// A signal of a satellite.
#[derive(Clone, Debug, PartialEq)]
pub struct Track {
    pub satellite: SatId,
    /// Such as `G01`.
    pub signal: [u8; 3],
    pub begin: Epoch,
    pub end: Epoch,
    pub slips: Vec<Epoch>,
    /// The last values since a slip, written in turns.
    recent: Vec<(f64, Epoch)>,
    last: usize,
}

/// Finds slips where the time between two values is longer than `gap` (s), or where the next value is more than `threshold` (m) away from
/// the curve through the last `count` ones.
#[derive(Clone, Debug)]
pub struct Detector { series: Series, gap: f64, threshold: f64, count: usize, pub tracks: Vec<Track> }

impl Detector {
    /// `count` is at least 1.
    pub fn new(series: Series, gap: f64, threshold: f64, count: usize) -> Self { Self { series, gap, threshold, count: count.max(1), tracks: Vec::new() } }

    /// Goes through a file, going on from what was seen before. Stops where Orekit cannot fit a curve.
    pub fn read(&mut self, file: &Observations) -> Result<(), Stopped> {
        let mut combiners: [Option<Combiner>; 26] = [const { None }; 26];
        let mut found = Vec::new();
        for (epoch, at) in file.epochs.iter().enumerate() {
            for row in file.rows(epoch) {
                let satellite = file.satellites[row];
                let combiner = combiners[(satellite.system - b'A') as usize]
                    .get_or_insert_with(|| Combiner::new(Combination::GeometryFree, satellite.system, file.types(satellite.system)));
                let values = &file.values[file.starts[row] as usize..file.starts[row + 1] as usize];
                found.clear();
                match self.series {
                    Series::GeometryFree => combiner.pairs(Combination::GeometryFree, values, true, |value, _, [a, _]| found.push((a.signal, value))),
                    Series::PhaseMinusCode { .. } => combiner.on_one_signal(values, |phase, range, [a, _]| found.push((a.signal, a.wavelength() * phase - range))),
                }
                for &(signal, value) in &found { self.add(satellite, signal, value, at.date)?; }
            }
        }
        Ok(())
    }

    fn add(&mut self, satellite: SatId, signal: [u8; 3], value: f64, date: Epoch) -> Result<(), Stopped> {
        let Some(track) = self.tracks.iter_mut().find(|t| t.satellite == satellite && t.signal == signal) else {
            self.tracks.push(Track { satellite, signal, begin: date, end: date, slips: Vec::new(), recent: vec![(value, date)], last: 0 });
            return Ok(());
        };
        let degree = match self.series { Series::GeometryFree => 2, Series::PhaseMinusCode { degree } => degree };
        let slip = date.since(track.recent[track.last].1).abs() > self.gap
            || track.recent.len() >= self.count && (expected(&track.recent, date, degree)? - value).abs() > self.threshold;
        track.end = date;
        if slip {
            track.slips.push(date);
            track.recent.clear();
        }
        if track.recent.len() < self.count {
            track.last = track.recent.len();
            track.recent.push((value, date));
        } else {
            track.last = (track.last + 1) % self.count;
            track.recent[track.last] = (value, date);
        }
        Ok(())
    }
}

/// Value at a date of the polynomial closest to some values.
fn expected(values: &[(f64, Epoch)], date: Epoch, degree: usize) -> Result<f64, Stopped> {
    let times: Vec<f64> = values.iter().map(|v| v.1.since(date)).collect();
    let powers: Vec<Vec<f64>> = std::iter::successors(Some(vec![1.0; times.len()]), |last| Some(last.iter().zip(&times).map(|(p, t)| p * t).collect())).take(degree + 1).collect();
    let sample = |_, p: &[f64]| {
        let curve = Polynomial::new(p.to_vec());
        let residuals = values.iter().zip(&times).map(|(v, &t)| v.0 - curve.value(t)).collect();
        Ok(Sample { point: p.to_vec(), residuals, columns: powers.clone(), more: () })
    };
    minimize(&vec![0.0; degree + 1], Rule { iterations: usize::MAX, evaluations: usize::MAX, one_matrix: false }, sample, |_, _| false).map(|o| o.sample.point[0])
}
