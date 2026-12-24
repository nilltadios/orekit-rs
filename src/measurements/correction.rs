//! Effects on measurements that Orekit has as modifiers.
mod angles;
mod atmosphere;
mod ends;
mod links;
pub use ends::Antenna;
pub use links::{measure_from_corrected, measure_from_corrected_with_derivatives, measure_link_corrected, measure_link_corrected_with_parameters};

use super::partials::{estimate, G, PARAMETERS};
use super::passage::{passage, Case};
use super::{Kind, Observer, Satellite};
use crate::frames::Earth;
use crate::ionosphere::Source;
use crate::math::gradient::Gradient;
use crate::math::Vector3;
use crate::refraction::Refraction;
use crate::time::Epoch;
use crate::troposphere::{Model, Weather, ZenithSpan};
use atmosphere::{Medium, Path};
use ends::Sort;

/// An effect on measurements. Others than those named are not changed.
#[derive(Clone, Copy, Debug)]
pub enum Correction<'a> {
    /// Delay of the signals from and to stations, but not of angles and FDOA. The weather is that of the station, or at any altitude for the modified Saastamoinen model.
    Troposphere(Model, Weather),
    /// The same from delays at zenith, one after the other.
    Zenith(&'a [ZenithSpan]),
    /// The same for the ionosphere, at some frequency (Hz), and also of ranges that the satellite measures. An azimuth and elevation change by the motion of the satellite during the delay.
    Ionosphere(Source<'a>, f64),
    /// Of the elevation. Its derivatives stay the same.
    Refraction(Refraction),
    /// Of the right ascension and declination of a satellite, which is not as far away as the stars that it is measured against. `height` is that of the troposphere (m), `index` its index of refraction.
    ParallacticRefraction { height: f64, index: f64 },
    /// The same for the motion of the station, given the velocity of the barycenter of the solar system in the frame of the measurement.
    Aberration { barycenter: Vector3 },
    /// Of the clocks on satellites by their speed and height, for the attraction `mu`. For ranges and phases, that of the last way of the signal; for rates, less what is constant.
    ClockRelativity { mu: f64 },
    /// What the flattening of the Earth, given by its coefficient `c20`, adds to that.
    ClockFlattening { mu: f64, c20: f64, radius: f64 },
    /// Delay of ranges and phases by gravity.
    Shapiro { mu: f64 },
    /// The antennas are not where the satellites or stations are: of the satellite that is looked for, and of the other end. For ranges, turn-around ranges (with the first only) and phases, but not for signals from a station to a satellite.
    Antennas(Antenna, Antenna),
}

impl Correction<'_> {
    /// Changes the values of a measurement.
    pub(crate) fn apply(&self, case: &Case, values: &mut [f64; 2]) -> Option<()> {
        match self {
            Self::Refraction(refraction) => if let Kind::AzimuthElevation { .. } = case.kind { values[1] += refraction.at(values[1]) },
            Self::ParallacticRefraction { height, index } => angles::parallactic_refraction(case, *height, *index, values)?,
            Self::Aberration { barycenter } => angles::aberration(case, *barycenter, values),
            Self::Ionosphere(source, frequency) if matches!(case.kind, Kind::AzimuthElevation { .. }) => angles::ionosphere(case, source, *frequency, values)?,
            Self::Troposphere(..) | Self::Zenith(_) | Self::Ionosphere(..) => if let Some(medium) = self.medium() {
                let satellite = case.passage.satellite(case.satellite)?;
                for (station, sign, _) in atmosphere::stations(case.kind, case.observer, &medium).into_iter().flatten() {
                    values[0] += sign * Path { medium, earth: case.earth, observer: station }.change(case.kind, &satellite)?;
                }
            },
            _ => {
                let sort = Sort::of(case.kind);
                if !self.matters(sort) || matches!((self, case.kind), (Self::Antennas(..), Kind::OneWay(_))) { return Some(()); }
                values[0] += if let Self::Antennas(own, other) = self { ends::antennas(case, sort, own, other)? } else {
                    let (ends, count) = case.ends()?;
                    self.by_ends(sort, &ends[..count], &[case.passage.satellite(case.satellite)?])?
                };
            }
        }
        Some(())
    }

    /// The same, and their derivatives for the state of the satellite and those of the [`PARAMETERS`] that are `chosen`, as far as Orekit has them.
    pub(crate) fn apply_with_derivatives<const N: usize>(&self, case: &Case, chosen: u32, rows: &mut [Gradient<N>; 2]) -> Option<()> {
        let mut values = rows.map(|r| r.v);
        if let (Self::Aberration { barycenter }, Kind::RaDec { near, axes }) = (self, case.kind) {
            angles::aberration_with_derivatives(case, *barycenter, *near, *axes, chosen, rows);
            return Some(());
        }
        if let Some(medium) = self.medium() {
            let whole = atmosphere::derivatives(case, medium, chosen, rows)?;
            // for two stations that receive, or a signal that comes back over both, Orekit takes the values that come with the derivatives
            if let (Kind::ArrivalTime { .. } | Kind::TurnAroundRange { .. }, Some(value)) = (case.kind, whole) { rows[0].v = value; return Some(()); }
        }
        self.apply(case, &mut values)?;
        for (row, v) in rows.iter_mut().zip(values) { row.v = v; }
        Some(())
    }

    fn medium(&self) -> Option<Medium<'_>> {
        Some(match self {
            Self::Troposphere(model, weather) => Medium::Troposphere(model, weather),
            Self::Zenith(spans) => Medium::Zenith(spans),
            Self::Ionosphere(source, frequency) => Medium::Ionosphere(source, *frequency),
            _ => return None,
        })
    }
}

/// The same as [`super::measure`], with corrections, one after the other.
pub fn measure_corrected(kind: Kind, earth: &Earth, observer: &Observer, satellite: &Satellite, date: Epoch, corrections: &[Correction]) -> Option<[f64; 2]> {
    let mut values = super::measure(kind, earth, observer, satellite, date)?;
    if corrections.is_empty() { return Some(values); }
    let passage = passage(kind, earth, observer, satellite, date)?;
    let case = Case { kind: &kind, earth, observer, satellite, date, passage: &passage };
    for c in corrections { c.apply(&case, &mut values)?; }
    Some(values)
}

/// The same as [`super::measure_with_parameters`], with corrections.
pub fn measure_corrected_with_parameters(kind: Kind, earth: &Earth, observer: &Observer, satellite: &Satellite, date: Epoch, corrections: &[Correction], chosen: u32) -> Option<[[f64; 7 + PARAMETERS]; 2]> {
    Some(estimate_corrected::<{ 6 + PARAMETERS }>(kind, earth, observer, satellite, date, corrections, chosen)?.0.map(Gradient::row))
}

/// The same, with the seconds from the date of the satellite's state to when it sent or returned the signal, in two steps.
pub(crate) fn estimate_corrected<const N: usize>(kind: Kind, earth: &Earth, observer: &Observer, satellite: &Satellite, date: Epoch, corrections: &[Correction], chosen: u32) -> Option<([Gradient<N>; 2], [f64; 2])> {
    let (mut rows, passage) = estimate(kind, earth, observer, satellite, date, chosen)?;
    let case = Case { kind: &kind, earth, observer, satellite, date, passage: &passage };
    for c in corrections { c.apply_with_derivatives(&case, chosen, &mut rows)?; }
    Some((rows, passage.steps))
}

/// Adds derivatives for a state to those for more numbers.
fn add<const N: usize>(row: &mut Gradient<N>, sign: f64, change: G) { for (d, c) in row.d.iter_mut().zip(change.d) { *d += sign * c; } }

#[cfg(test)]
mod tests {
    use super::super::Clock;
    use super::*;
    use crate::ellipsoid::Ellipsoid;
    use crate::frames::Eop;
    use crate::time::Utc;

    #[test]
    fn derivatives_match_differences() {
        let utc = Utc::parse_tai_utc_dat(" 1972 JAN  1 =JD 2441317.5  TAI-UTC=  10.0       S + (MJD - 41317.) X 0.0      S").unwrap();
        let earth = Earth { utc, eop: Eop::EMPTY };
        let state = [7e6, 0.0, 3e5, 100.0, 5e3, 5.5e3];
        let at = |s: [f64; 6]| Satellite { date: Epoch::J2000, position: Vector3::new(s[0], s[1], s[2]), velocity: Vector3::new(s[3], s[4], s[5]), acceleration: Vector3::ZERO, mu: 3.986004415e14, clock: Clock::PERFECT, elements: None };
        let below = Ellipsoid::WGS84.geodetic(earth.gcrf_to_itrf(Epoch::J2000, None).rotation.apply(at(state).position));
        for (away, model) in [(0.05, Model::ModifiedSaastamoinen), (0.15, Model::ModifiedSaastamoinen), (0.1, Model::marini_murray(0.532)), (-0.2, Model::mendes_pavlis(1.064))] {
            let observer = Observer::new(Ellipsoid::WGS84, below.latitude + away, below.longitude, 300.0);
            let correction = [Correction::Troposphere(model, Weather::standard())];
            for kind in [Kind::Range { two_way: true }, Kind::RangeRate { two_way: false }] {
                let change = |s| {
                    let [with, without] = [&correction[..], &[]].map(|c| estimate_corrected::<6>(kind, &earth, &observer, &at(s), Epoch::J2000, c, 0).unwrap().0[0]);
                    (with.v - without.v, std::array::from_fn::<_, 6, _>(|i| with.d[i] - without.d[i]))
                };
                let (value, slopes) = change(state);
                assert!(value != 0.0);
                for i in 0..6 {
                    let h = if i < 3 { 100.0 } else { 1.0 };
                    let [low, high] = [-h, h].map(|h| { let mut s = state; s[i] += h; change(s).0 });
                    let size = |from: usize| slopes[from..][..3].iter().fold(0.0, |m: f64, d| m.max(d.abs()));
                    // as in Orekit, without what the velocity changes during the few milliseconds of the signal
                    let allowed = 1e-3 * size(i / 3 * 3) + if i < 3 { 0.0 } else { 0.01 * size(0) };
                    assert!(((high - low) / (2.0 * h) - slopes[i]).abs() <= allowed, "{model:?} {kind:?} {i}: {} {}", (high - low) / (2.0 * h), slopes[i]);
                }
            }
        }
    }
}
