//! Combinations of observations of the same kind on two signals, of all four for Melbourne-Wübbena, and of phase and range on one signal.
//!
//! As in Orekit, those on one signal take phases in cycles together with ranges in metres (F106), both signals need the same tracking code, every combination of two is given again with its signals exchanged if there are at
//! least four observations of its kind, except for the first and last ones, and Melbourne-Wübbena also takes pairs of signals that do not
//! belong together (finding F71). Types without a signal in the system of the satellite count
//! among the first and last ones, but are combined only by the geometry-free combination of ranges; Orekit fails on the others.
use super::custom::Measured;
use super::observation::Observations;
use super::ObsType;
use crate::math::vector::linear_combination;

const F0: f64 = 10230000.0;
const SPEED_OF_LIGHT: f64 = 299792458.0;

/// In the order of the numbers used by the bridge.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[repr(i32)]
pub enum Combination {
    GeometryFree, IonosphereFree, NarrowLane, WideLane, MelbourneWubbena,
    /// Phase minus range on one signal.
    PhaseMinusCode,
    /// Mean of phase and range on one signal.
    Graphic,
}

impl Combination {
    pub fn from_id(id: i32) -> Option<Self> {
        [Self::GeometryFree, Self::IonosphereFree, Self::NarrowLane, Self::WideLane, Self::MelbourneWubbena, Self::PhaseMinusCode, Self::Graphic].get(usize::try_from(id).ok()?).copied()
    }
}

/// Result for one row: metres for ranges, geometry-free phases and Melbourne-Wübbena, cycles for other phases on two signals.
#[derive(Clone, Copy, Debug, PartialEq)]
#[repr(C)]
pub struct Combined {
    pub value: f64,
    /// Combined frequency (Hz), NaN for geometry-free ones.
    pub frequency: f64,
    pub row: u32,
    /// Places in the row of the observations used: two, or two phases and two ranges. 255 stands for none.
    pub used: [u8; 4],
}

#[derive(Clone, Copy)]
pub(super) struct Channel { place: u8, phase: bool, code: u8, /** Multiple of 10.23 MHz. */ ratio: f64, pub signal: [u8; 3] }

/// Name of the signal of a type that has none in a system.
const NO_SIGNAL: [u8; 3] = [0; 3];

/// Observations of one kind in a row, in the order of their types.
struct Values { channels: [(usize, f64); 64], n: usize }

/// Combines the observations of satellites of one system.
pub(super) struct Combiner { kind: Combination, channels: Vec<Channel> }

impl Combiner {
    pub fn new(kind: Combination, file: &Observations, system: u8) -> Self {
        let channel = |(place, &t): (usize, &ObsType)| {
            let phase = match file.measured(t)? { Measured::Phase => true, Measured::Range => false, _ => return None };
            let (signal, ratio) = file.carrier(t, system).unwrap_or((NO_SIGNAL, f64::NAN));
            Some(Channel { place: u8::try_from(place).ok()?, phase, code: file.code(t), ratio, signal })
        };
        Self { kind, channels: file.types(system).iter().enumerate().filter_map(channel).collect() }
    }

    fn values(&self, row: &[f64], phase: bool) -> Values {
        let mut v = Values { channels: [(0, 0.0); 64], n: 0 };
        for (i, c) in self.channels.iter().enumerate().filter(|(_, c)| c.phase == phase) {
            let value = row[c.place as usize];
            if !value.is_nan() && let Some(slot) = v.channels.get_mut(v.n) { *slot = (i, value); v.n += 1; }
        }
        v
    }

    /// Calls `f` with every combination of two and the channels it is made of.
    pub fn pairs(&self, kind: Combination, row: &[f64], phase: bool, mut f: impl FnMut(f64, f64, [&Channel; 2])) {
        let v = self.values(row, phase);
        let v = &v.channels[..v.n];
        for &(i, first) in &v[..v.len().saturating_sub(1)] {
            for &(j, second) in v.iter().skip(1) {
                let (a, b) = (&self.channels[i], &self.channels[j]);
                if a.signal == b.signal || a.code != b.code { continue; }
                if (a.signal == NO_SIGNAL || b.signal == NO_SIGNAL) && (phase || kind != Combination::GeometryFree) { continue; }
                let frequency = frequency(kind, a.ratio, b.ratio);
                let metres = |c: &Channel, x: f64| if phase { x * wavelength(c.ratio) } else { x };
                let value = value(kind, a.ratio, metres(a, first), b.ratio, metres(b, second));
                f(if phase && !frequency.is_nan() { value * frequency / SPEED_OF_LIGHT } else { value }, frequency, [a, b]);
            }
        }
    }

    /// Calls `f` with every phase (cycles) and range (m) on the same signal.
    pub fn on_one_signal(&self, row: &[f64], mut f: impl FnMut(f64, f64, [&Channel; 2])) {
        let [phases, ranges] = [true, false].map(|phase| self.values(row, phase));
        for &(i, phase) in &phases.channels[..phases.n] {
            for &(j, range) in &ranges.channels[..ranges.n] {
                let (a, b) = (&self.channels[i], &self.channels[j]);
                if a.signal == b.signal && a.signal != NO_SIGNAL { f(phase, range, [a, b]); }
            }
        }
    }

    fn combine(&self, row: &[f64], number: u32, out: &mut Vec<Combined>) {
        if let Combination::PhaseMinusCode | Combination::Graphic = self.kind {
            return self.on_one_signal(row, |phase, range, [a, b]| if a.code == b.code {
                let value = if self.kind == Combination::Graphic { 0.5 * (phase + range) } else { phase - range };
                out.push(Combined { value, frequency: a.ratio * F0, row: number, used: [a.place, b.place, 255, 255] });
            });
        }
        if self.kind != Combination::MelbourneWubbena {
            for phase in [false, true] {
                self.pairs(self.kind, row, phase, |value, frequency, [a, b]| out.push(Combined { value, frequency, row: number, used: [a.place, b.place, 255, 255] }));
            }
            return;
        }
        let apart = |[a, b]: [&Channel; 2]| (a.ratio * F0 - b.ratio * F0).abs();
        self.pairs(Combination::WideLane, row, true, |wide, frequency, phases| {
            self.pairs(Combination::NarrowLane, row, false, |narrow, _, ranges| {
                if apart(phases) - apart(ranges) >= 1.0e-4 { return; }
                let value = wide * (SPEED_OF_LIGHT / frequency) - narrow;
                out.push(Combined { value, frequency, row: number, used: [phases[0].place, phases[1].place, ranges[0].place, ranges[1].place] });
            });
        });
    }
}

fn frequency(kind: Combination, r1: f64, r2: f64) -> f64 {
    match kind {
        Combination::IonosphereFree => {
            let k = if r1.fract() > 0.0 || r2.fract() > 0.0 { 1 } else { gcd(r1 as i32, r2 as i32) };
            linear_combination([r1, -r2], [r1, r2]) * (F0 / k as f64)
        }
        Combination::NarrowLane => r1 * F0 + r2 * F0,
        Combination::WideLane | Combination::MelbourneWubbena => r1 * F0 - r2 * F0,
        _ => f64::NAN,
    }
}

fn value(kind: Combination, r1: f64, x1: f64, r2: f64, x2: f64) -> f64 {
    match kind {
        Combination::IonosphereFree => { let (s1, s2) = (r1 * r1, r2 * r2); linear_combination([s1, -s2], [x1, x2]) / (s1 - s2) }
        Combination::NarrowLane => linear_combination([r1, r2], [x1, x2]) / (r1 + r2),
        Combination::WideLane | Combination::MelbourneWubbena => linear_combination([r1, -r2], [x1, x2]) / (r1 - r2),
        _ => (x2 - x1).abs(),
    }
}

fn gcd(a: i32, b: i32) -> i32 { if b == 0 { a } else { gcd(b, a % b) } }

/// In metres.
fn wavelength(ratio: f64) -> f64 { SPEED_OF_LIGHT / (ratio * F0) }

impl Channel {
    pub fn wavelength(&self) -> f64 { wavelength(self.ratio) }
}

impl ObsType {
    /// Name of the signal it is measured on, and its frequency as a multiple of 10.23 MHz.
    pub(super) fn carrier(&self, system: u8) -> Option<([u8; 3], f64)> { let signal = self.signal(system)?; Some((signal.as_bytes().try_into().ok()?, ratio(signal)?)) }
}

/// Carrier frequency as a multiple of 10.23 MHz.
fn ratio(signal: &str) -> Option<f64> {
    Some(match signal {
        "G01" | "E01" | "B1C" | "B1A" | "J01" | "I01" | "S01" => 154.0,
        "G02" | "J02" => 120.0,
        "G05" | "E05" | "C05" | "B2A" | "J05" | "I05" | "S05" => 115.0,
        "R01" => 1602.0 / 10.23,
        "R02" => 1246.0 / 10.23,
        "R03" => 117.5,
        "R04" => 156.5,
        "R06" => 122.0,
        "E07" | "C06" | "B02" | "B2B" => 118.0,
        "E08" | "C08" | "B08" => 116.5,
        "E06" | "J06" => 125.0,
        "C01" | "C02" | "B01" => 152.6,
        "C07" | "B03" | "B3A" => 124.0,
        "I09" => 243.6,
        _ => return None,
    })
}

impl Observations {
    /// Of the signal that a type is measured on (m).
    pub(super) fn wavelength(&self, kind: ObsType, system: u8) -> Option<f64> { self.carrier(kind, system).map(|c| wavelength(c.1)) }

    /// Combinations in some rows. At most 64 ranges and 64 phases of a row are used.
    pub fn combine(&self, kind: Combination, rows: std::ops::Range<usize>, out: &mut Vec<Combined>) {
        let mut combiners: [Option<Combiner>; 26] = [const { None }; 26];
        for row in rows.start..rows.end.min(self.satellites.len()) {
            let system = self.satellites[row].system;
            let combiner = combiners[(system - b'A') as usize].get_or_insert_with(|| Combiner::new(kind, self, system));
            combiner.combine(&self.values[self.starts[row] as usize..self.starts[row + 1] as usize], row as u32, out);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Values of Orekit's formula for frequencies that are no multiples of the basic one: `tools/unit-values.sh`. The third has a factor that only whole parts share.
    #[test]
    fn frequencies_without_a_common_factor() {
        let of = |r1, r2| frequency(Combination::IonosphereFree, r1, r2);
        assert_eq!([115.3, 118.7, 120.1, 121.9].map(|r| of(154.7, r).to_bits()), [0x42395694451ffffe, 0x423771752b3ffffd, 0x4236a59aae9fffff, 0x42359bfea63ffffd]);
        assert!((of(154.0, 118.3) / ((154.0 * 154.0 - 118.3 * 118.3) * F0) - 1.0).abs() < 1e-14);
        assert!((of(154.5, 118.0) / ((154.5 * 154.5 - 118.0 * 118.0) * F0) - 1.0).abs() < 1e-14);
        assert!((of(154.0, 120.0) / ((154.0 * 154.0 - 120.0 * 120.0) * F0 / 2.0) - 1.0).abs() < 1e-14);
    }
}
