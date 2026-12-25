//! Pseudo-ranges smoothed with the phase or the Doppler shift by Hatch's filter: Orekit's `SingleFrequencySmoother` and `DualFrequencySmoother`.
//!
//! As in Orekit, a filter smooths nothing any more once the phase was missing at an epoch with a range (F108), and Doppler shifts are taken
//! to be positive for a range that grows, contrary to RINEX files (F109). Types without a signal in the system of the satellite cannot be used.
use super::custom::Measured;
use super::observation::Observations;
use super::{ObsType, SatId, SPEED_OF_LIGHT};

/// What smooths the ranges.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Aid {
    Phase(ObsType),
    /// With the time between observations (s).
    Doppler(ObsType, f64),
    /// Two phases, combined so that the ionosphere acts on them as on the range on the first signal.
    TwoPhases(ObsType, ObsType),
}

/// A smoothed range: its row in the file, the place of its type in the row, and the value (m).
#[derive(Clone, Copy, Debug, PartialEq)]
#[repr(C)]
pub struct Smoothed { pub row: u32, pub place: u32, pub value: f64 }

/// One filter for each type of range.
#[derive(Clone, Debug)]
pub struct Smoother { aid: Aid, threshold: f64, window: i32, filters: Vec<(ObsType, Filter)> }

/// Of the last epoch, `range` is the smoothed range and `aid` what smooths it, in metres.
#[derive(Clone, Copy, Debug)]
struct Filter { wavelengths: [f64; 2], weight: i32, broken: bool, range: f64, aid: f64 }

impl Smoother {
    /// A filter starts over where the smoothed range is more than `threshold` (m) from the measured one; `window` is about the largest number
    /// of observations that count.
    pub fn new(aid: Aid, threshold: f64, window: i32) -> Self { Self { aid, threshold, window, filters: Vec::new() } }

    /// Smooths the ranges of a satellite in order of time, going on from what was seen before. Ranges whose signal is known to be weak are left
    /// out, and so are those without phase or Doppler shift.
    pub fn smooth(&mut self, file: &Observations, satellite: SatId, out: &mut Vec<Smoothed>) {
        let mut rows: Vec<_> = file.epochs.iter().enumerate().flat_map(|(i, e)| file.rows(i).map(move |row| (e.date, row))).filter(|r| file.satellites[r.1] == satellite).collect();
        rows.sort_by_key(|r| r.0);
        let types = match self.aid { Aid::Phase(t) | Aid::Doppler(t, _) => [t; 2], Aid::TwoPhases(a, b) => [a, b] };
        let [Some(first), Some(second)] = types.map(|t| file.wavelength(t, satellite.system)) else { return };
        for (_, row) in rows {
            let mut aids = [None; 2];
            for o in file.row(row).filter(|o| !o.value.is_nan()) { for (aid, t) in aids.iter_mut().zip(types) { if o.kind == t { *aid = Some(o); } } }
            let aids = if let [Some(a), Some(b)] = aids { Some([a, b]) } else { None };
            for (place, o) in file.row(row).enumerate() {
                if o.value.is_nan() || !matches!(o.strength, 0 | 4..) || file.measured(o.kind) != Some(Measured::Range) { continue; }
                let filter = self.filters.iter_mut().find(|f| f.0 == o.kind).map(|f| &mut f.1);
                let value = match (filter, aids) {
                    (Some(filter), Some(aids)) => {
                        let slip = aids.iter().any(|a| a.loss_of_lock % 2 != 0);
                        filter.next(self.aid, o.value, aids.map(|a| a.value), slip, self.threshold, self.window)
                    }
                    (Some(filter), None) => { *filter = Filter { weight: 1, broken: true, range: o.value, aid: f64::NAN, ..*filter }; continue }
                    (None, Some(aids)) => {
                        let wavelengths = [first, second];
                        self.filters.push((o.kind, Filter { wavelengths, weight: 1, broken: false, range: o.value, aid: self.aid.metres(aids.map(|a| a.value), wavelengths) }));
                        o.value
                    }
                    (None, None) => continue,
                };
                out.push(Smoothed { row: row as u32, place: place as u32, value });
            }
        }
    }
}

impl Aid {
    fn metres(&self, [first, second]: [f64; 2], [l1, l2]: [f64; 2]) -> f64 {
        match self {
            Self::Phase(_) => l1 * first,
            Self::Doppler(_, interval) => 0.5 * interval * l1 * first,
            Self::TwoPhases(..) => {
                let (p1, p2) = (l1 * first, l2 * second);
                let (f1, f2) = (SPEED_OF_LIGHT / l1, SPEED_OF_LIGHT / l2);
                let alpha = 1.0 / ((f1 * f1) / (f2 * f2) - 1.0);
                p1 + 2.0 * alpha * (p1 - p2)
            }
        }
    }
}

impl Filter {
    fn next(&mut self, aid: Aid, range: f64, values: [f64; 2], slip: bool, threshold: f64, window: i32) -> f64 {
        let metres = aid.metres(values, self.wavelengths);
        let mut smoothed = (range + (self.weight - 1) as f64 * (self.range + (metres - self.aid))) / self.weight as f64;
        // half the change comes from each of two Doppler shifts
        self.aid = if let Aid::Doppler(..) = aid { -metres } else { metres };
        if self.broken || slip || (smoothed - range).abs() > threshold {
            self.weight = 1;
            smoothed = range;
        } else {
            self.weight = if self.weight > window { window } else { self.weight + 1 };
        }
        self.range = smoothed;
        smoothed
    }
}
