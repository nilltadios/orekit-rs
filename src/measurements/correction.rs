//! Effects on measurements that Orekit has as modifiers.
mod angles;
mod atmosphere;
mod ends;
mod links;
mod wind_up;
pub(super) use angles::at_rest;
pub use atmosphere::{ByNumber, ZenithSpan};
pub use ends::Antenna;
pub use wind_up::{Dipoles, WindUp};
pub(crate) use links::{estimate_from_found, estimate_link_found};
pub use links::{measure_from_corrected, measure_from_corrected_with_derivatives, measure_link_corrected, measure_link_corrected_with_parameters};

use super::partials::{chosen, estimate, estimate_modelled, AMBIGUITY, G, PARAMETERS, WITHOUT_SHIFT};
use super::passage::{passage, Case, Passage};
use super::{Clock, Found, Kind, Observer, Satellite};
use crate::bodies::{BodyFrame, Center, Ephemeris, Moment};
use crate::frames::Earth;
use crate::ionosphere;
use crate::math::gradient::Gradient;
use crate::math::{Rotation, Vector3};
use crate::refraction::Refraction;
use crate::time::Epoch;
use crate::troposphere;
use atmosphere::{current, Medium, Path};
use ends::Sort;

/// An effect on measurements. Others than those named are not changed.
#[derive(Clone, Copy, Debug)]
pub enum Correction<'a> {
    /// Delay of the signals from and to stations, but not of angles and FDOA. The weather is that of the station, or at any altitude for the modified Saastamoinen model.
    Troposphere(troposphere::Source<'a>),
    /// The same from delays at zenith, one after the other.
    Zenith(&'a [ZenithSpan<'a>]),
    /// The same for the ionosphere, at some frequency (Hz), and also of ranges that the satellite measures. An azimuth and elevation change by the motion of the satellite during the delay.
    /// The last number tells which of [`Corrections::others`] the content of a layer is, if it is to be found.
    Ionosphere(ionosphere::Source<'a>, f64, Option<usize>),
    /// Of the elevation. Its derivatives stay the same.
    Refraction(Refraction),
    /// Of the right ascension and declination of a satellite, which is not as far away as the stars that it is measured against. `height` is that of the troposphere (m), `index` its index of refraction.
    ParallacticRefraction { height: f64, index: f64 },
    /// The same for the motion of the station, given the velocity of the barycenter of the solar system in the frame of the measurement.
    Aberration { barycenter: Vector3 },
    /// The same with that velocity from an ephemeris at the date of each measurement, for those at many dates.
    AberrationBy(&'a Ephemeris),
    /// Of the clocks on satellites by their speed and height, for the attraction `mu`. For ranges and phases, that of the last way of the signal; for rates, less what is constant.
    ClockRelativity { mu: f64 },
    /// What the flattening of the Earth, given by its coefficient `c20`, adds to that.
    ClockFlattening { mu: f64, c20: f64, radius: f64 },
    /// Delay of ranges and phases by gravity.
    Shapiro { mu: f64 },
    /// The antennas are not where the satellites or stations are: of the satellite that is looked for, and of the other end. For ranges, turn-around ranges (with the first only) and phases, but not for signals from a station to a satellite.
    Antennas(Antenna<'a>, Antenna<'a>),
    /// The antennas turn the phase. It has no derivatives, as in Orekit, and does not matter for signals from a station to a satellite.
    WindUp(&'a WindUp),
}

/// Corrections, made in this order, and the current values of the numbers that are to be found; what is not among them is known.
#[derive(Clone, Copy, Debug, Default)]
pub struct Corrections<'a> { pub all: &'a [Correction<'a>], pub others: &'a [f64] }

impl Correction<'_> {
    /// Whether all numbers to be found in it are among the first `count`.
    pub fn fits(&self, count: usize) -> bool {
        match self { Self::Zenith(spans) => spans.iter().all(|s| s.found.is_none_or(|i| i < count)), Self::Ionosphere(_, _, found) => found.is_none_or(|i| i < count), _ => true }
    }

    /// Changes the values of a measurement.
    pub(crate) fn apply(&self, case: &Case, values: &mut [f64; 2]) -> Option<()> {
        match self {
            Self::Refraction(refraction) => if let Kind::AzimuthElevation { .. } = case.kind { values[1] += refraction.at(values[1]) },
            Self::ParallacticRefraction { height, index } => angles::parallactic_refraction(case, *height, *index, values)?,
            Self::Aberration { .. } | Self::AberrationBy(_) => if let Kind::RaDec { near, axes } = *case.kind { angles::aberration(case, self.barycenter(case, axes), near, axes, values) },
            Self::Troposphere(..) | Self::Zenith(_) | Self::Ionosphere(..) => if let Some(medium) = self.medium(case.others) {
                if let (Medium::Ionosphere(source, frequency, _), Kind::AzimuthElevation { .. }) = (medium, case.kind) { return angles::ionosphere(case, source, frequency, values); }
                let satellite = case.passage.satellite(case.satellite)?;
                for (station, sign, _) in atmosphere::stations(case.kind, case.observer, &medium).into_iter().flatten() {
                    values[0] += sign * Path { medium, earth: case.earth, observer: station }.change(case.kind, &satellite)?;
                }
            },
            _ => {
                let sort = Sort::of(case.kind);
                if !self.matters(sort) || matches!((self, case.kind), (Self::Antennas(..) | Self::WindUp(_), Kind::OneWay(_))) { return Some(()); }
                values[0] += match self {
                    Self::Antennas(own, other) => ends::antennas(case, sort, own, other)?,
                    Self::WindUp(turning) => turning.at_station(case)?,
                    _ => {
                        let (ends, count) = case.ends()?;
                        self.by_ends(sort, &ends[..count], &[case.passage.satellite(case.satellite)?])?
                    }
                };
            }
        }
        Some(())
    }

    /// The same, and their derivatives for the state of the satellite, those of the [`PARAMETERS`] that are `chosen` and the `numbers` of this correction, as far as Orekit has them.
    pub(crate) fn apply_with_derivatives<const N: usize>(&self, case: &Case, chosen: u32, rows: &mut [Gradient<N>; 2], numbers: &mut ByNumber) -> Option<()> {
        let mut values = rows.map(|r| r.v);
        if let (Self::Aberration { .. } | Self::AberrationBy(_), Kind::RaDec { near, axes }) = (self, case.kind) {
            angles::aberration_with_derivatives(case, self.barycenter(case, *axes), *near, *axes, chosen, rows);
            return Some(());
        }
        if let Some(medium) = self.medium(case.others) {
            let whole = atmosphere::derivatives(case, medium, chosen, rows, numbers)?;
            // for two stations that receive, or a signal that comes back over both, Orekit takes the values that come with the derivatives
            if let (Kind::ArrivalTime { .. } | Kind::TurnAroundRange { .. }, Some(value)) = (case.kind, whole) { rows[0].v = value; return Some(()); }
        }
        self.apply(case, &mut values)?;
        for (row, v) in rows.iter_mut().zip(values) { row.v = v; }
        Some(())
    }

    /// Velocity of the barycenter of the solar system for the aberration, in axes to which `axes` leads from GCRF.
    fn barycenter(&self, case: &Case, axes: Rotation) -> Vector3 {
        match self {
            Self::Aberration { barycenter } => *barycenter,
            Self::AberrationBy(ephemeris) => axes.apply(ephemeris.velocity_in(Center::SolarSystem, BodyFrame::GCRF, Moment::new(case.date))),
            _ => Vector3::ZERO,
        }
    }

    fn medium<'a>(&'a self, others: &'a [f64]) -> Option<Medium<'a>> {
        Some(match self {
            Self::Troposphere(source) => Medium::Troposphere(source),
            Self::Zenith(spans) => Medium::Zenith(spans, others),
            Self::Ionosphere(source, frequency, found) => Medium::Ionosphere(match *source { ionosphere::Source::Layer { height, content } => ionosphere::Source::Layer { height, content: current(content, *found, others) }, other => other }, *frequency, *found),
            _ => return None,
        })
    }
}

/// The same as [`super::measure`], with corrections, one after the other.
pub fn measure_corrected(kind: Kind, earth: &Earth, observer: &Observer, satellite: &Satellite, date: Epoch, corrections: Corrections) -> Option<[f64; 2]> {
    let mut values = super::measure(kind, earth, observer, satellite, date)?;
    if corrections.all.is_empty() { return Some(values); }
    let passage = passage(kind, earth, observer, satellite, date)?;
    let case = Case { kind: &kind, earth, observer, satellite, date, passage: &passage, others: corrections.others };
    for c in corrections.all { c.apply(&case, &mut values)?; }
    Some(values)
}

/// The same as [`super::measure_with_parameters`], with corrections, and the derivatives of the first value for the numbers in these that are to be found.
pub fn measure_corrected_with_parameters(kind: Kind, earth: &Earth, observer: &Observer, satellite: &Satellite, date: Epoch, corrections: Corrections, chosen: u32) -> Option<([[f64; 7 + PARAMETERS]; 2], ByNumber)> {
    let (rows, _, numbers) = estimate_chosen(kind, earth, observer, satellite, date, corrections, chosen)?;
    Some((rows.map(Gradient::row), numbers))
}

/// [`estimate_corrected`] with no more variables than these need.
fn estimate_chosen(kind: Kind, earth: &Earth, observer: &Observer, satellite: &Satellite, date: Epoch, corrections: Corrections, chosen: u32) -> Option<Estimated<{ 6 + PARAMETERS }>> {
    fn wider<const N: usize>((rows, steps, numbers): Estimated<N>) -> Estimated<{ 6 + PARAMETERS }> { (rows.map(Gradient::wider), steps, numbers) }
    let idle = idle(&kind, &corrections);
    let all = if idle.is_empty() { chosen } else { chosen | 1 << AMBIGUITY };
    let found = if all >> WITHOUT_SHIFT != 0 { estimate_corrected(kind, earth, observer, satellite, date, corrections, all) }
        else if all == 0 { estimate_corrected::<6>(kind, earth, observer, satellite, date, corrections, 0).map(wider) }
        else { estimate_corrected::<{ 6 + WITHOUT_SHIFT }>(kind, earth, observer, satellite, date, corrections, all).map(wider) };
    found.map(|e| with_idle(e, &idle, chosen >> AMBIGUITY & 1 != 0))
}

/// The same for the [`PARAMETERS`] that are to be `found`, and also for the numbers of clock models.
pub(crate) fn estimate_found(kind: Kind, earth: &Earth, observer: &Observer, satellite: &Satellite, date: Epoch, corrections: Corrections, found: &Found) -> Option<Estimated<{ 6 + PARAMETERS }>> {
    let is_known = |clock: &Clock| clock.variables().is_empty();
    if is_known(&satellite.clock) && is_known(&observer.clock) && kind.second().is_none_or(|o| is_known(&o.clock)) { return estimate_chosen(kind, earth, observer, satellite, date, corrections, chosen(found)); }
    let idle = idle(&kind, &corrections);
    let mut all = *found;
    all[AMBIGUITY] = found[AMBIGUITY].or(idle.first().copied());
    let (rows, numbers, passage) = estimate_modelled(kind, earth, observer, satellite, date, &all)?;
    let estimated = correct((kind, earth, observer, satellite, date), corrections, chosen(&all), (rows, passage), numbers)?;
    Some(with_idle(estimated, &idle, found[AMBIGUITY].is_some()))
}

/// The numbers of an ionosphere that are to be found though Orekit has no derivatives for them, as angles do not get any. What it gives is what becomes of a variable that nothing depends on:
/// zeros whose signs follow from the other factors. The ambiguity is such a variable for angles.
fn idle(kind: &Kind, corrections: &Corrections) -> Vec<usize> {
    let Kind::AzimuthElevation { .. } = kind else { return Vec::new() };
    corrections.all.iter().filter_map(|c| if let Correction::Ionosphere(_, _, found) = c { *found } else { None }).collect()
}

fn with_idle((mut rows, steps, mut numbers): Estimated<{ 6 + PARAMETERS }>, idle: &[usize], ambiguity: bool) -> Estimated<{ 6 + PARAMETERS }> {
    if idle.is_empty() { return (rows, steps, numbers); }
    let zeros = rows.map(|r| r.d[6 + AMBIGUITY]);
    for &n in idle { if numbers.iter().all(|one| one.0 != n) { numbers.push((n, zeros)); } }
    if !ambiguity { for row in &mut rows { row.d[6 + AMBIGUITY] = 0.0; } }
    (rows, steps, numbers)
}

/// The values with the derivatives by the state and the [`PARAMETERS`], the seconds from the date of the satellite's state to when it sent or returned the signal, in two steps, and the derivatives by other numbers.
type Estimated<const N: usize> = ([Gradient<N>; 2], [f64; 2], ByNumber);

fn estimate_corrected<const N: usize>(kind: Kind, earth: &Earth, observer: &Observer, satellite: &Satellite, date: Epoch, corrections: Corrections, chosen: u32) -> Option<Estimated<N>> {
    correct((kind, earth, observer, satellite, date), corrections, chosen, estimate(kind, earth, observer, satellite, date, chosen)?, ByNumber::new())
}

fn correct<const N: usize>((kind, earth, observer, satellite, date): (Kind, &Earth, &Observer, &Satellite, Epoch), corrections: Corrections, chosen: u32, (mut rows, passage): ([Gradient<N>; 2], Passage), mut numbers: ByNumber)
    -> Option<Estimated<N>> {
    let case = Case { kind: &kind, earth, observer, satellite, date, passage: &passage, others: corrections.others };
    for c in corrections.all { c.apply_with_derivatives(&case, chosen, &mut rows, &mut numbers)?; }
    Some((rows, passage.steps, numbers))
}

/// Adds derivatives for a state to those for more numbers.
fn add<const N: usize>(row: &mut Gradient<N>, sign: f64, change: G) { for (d, c) in row.d.iter_mut().zip(change.d) { *d += sign * c; } }

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ellipsoid::Ellipsoid;
    use crate::frames::Eop;
    use crate::time::Utc;
    use crate::troposphere::{Air, Model, Source, Weather, Whole};

    #[test]
    fn derivatives_match_differences() {
        let utc = Utc::parse_tai_utc_dat(" 1972 JAN  1 =JD 2441317.5  TAI-UTC=  10.0       S + (MJD - 41317.) X 0.0      S").unwrap();
        let earth = Earth { utc, eop: Eop::EMPTY };
        let state = [7e6, 0.0, 3e5, 100.0, 5e3, 5.5e3];
        let at = |s: [f64; 6]| Satellite { date: Epoch::J2000, position: Vector3::new(s[0], s[1], s[2]), velocity: Vector3::new(s[3], s[4], s[5]), acceleration: Vector3::ZERO, mu: 3.986004415e14, clock: Clock::PERFECT, elements: None };
        let below = Ellipsoid::WGS84.geodetic(earth.gcrf_to_itrf(Epoch::J2000, None).rotation.apply(at(state).position));
        for (away, model) in [(0.05, Model::ModifiedSaastamoinen), (0.15, Model::ModifiedSaastamoinen), (0.1, Model::marini_murray(0.532)), (-0.2, Model::mendes_pavlis(1.064))] {
            let observer = Observer::new(Ellipsoid::WGS84, below.latitude + away, below.longitude, 300.0);
            let correction = [Correction::Troposphere(Source::Whole(Whole::Model(model, Air::Constant(Weather::standard()))))];
            for kind in [Kind::Range { two_way: true }, Kind::RangeRate { two_way: false }] {
                let change = |s| {
                    let [with, without] = [&correction[..], &[]].map(|c| estimate_corrected::<6>(kind, &earth, &observer, &at(s), Epoch::J2000, Corrections { all: c, others: &[] }, 0).unwrap().0[0]);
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

    #[test]
    fn numbers_that_are_there() {
        use crate::troposphere::{Factors, Zenith, ZenithDelay};
        let weather = Air::Constant(Weather::standard());
        let span = |found| ZenithSpan { since: Epoch::J2000, model: ZenithDelay { delay: 2.0, hydrostatic: Zenith::AskneNordius(weather), factors: Factors::One }, found };
        let fits = |found: [Option<usize>; 2]| Correction::Zenith(&found.map(span)).fits(3);
        assert_eq!([[None, Some(2)], [Some(0), Some(3)], [Some(4), None]].map(fits), [true, false, false]);
    }
}
