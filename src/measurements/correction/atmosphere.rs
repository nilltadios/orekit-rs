//! Delays of signals between stations and the satellite.
use super::super::partials::{number, quaternion, Orbit, G, V};
use super::super::passage::Case;
use super::super::{Kind, Observer, OneWay, Satellite, C};
use super::add;
use crate::ellipsoid::{Ellipsoid, Geodetic};
use crate::frames::Earth;
use crate::geodetic;
use crate::ionosphere::Source;
use crate::math::gradient::{Gradient, Real, Triple};
use crate::math::quaternion::apply;
use crate::math::{Rotation, Vector3};
use crate::time::Epoch;
use crate::troposphere::{day_of_year, Model, Weather, ZenithSpan};

#[derive(Clone, Copy)]
pub(super) enum Medium<'a> { Troposphere(&'a Model, &'a Weather), Zenith(&'a [ZenithSpan]), Ionosphere(&'a Source<'a>, f64) }

/// Seconds over which the rate of the delay is taken.
const LATER: f64 = 10.0;

/// How a signal from the satellite gets to a station, or the other way.
pub(super) struct Path<'a> { pub medium: Medium<'a>, pub earth: &'a Earth, pub observer: &'a Observer }

/// Stations between which and the satellite signals are delayed, the sign of what that adds, and the number of the first offset of the station among the parameters.
type Stations<'a> = [Option<(&'a Observer, f64, usize)>; 2];

pub(super) fn stations<'a>(kind: &'a Kind, observer: &'a Observer, medium: &Medium) -> Stations<'a> {
    let ionosphere = matches!(medium, Medium::Ionosphere(..));
    let (own, second) = (|sign| Some((observer, sign, 6)), |o, sign| Some((o, sign, 12)));
    match kind {
        Kind::Range { .. } | Kind::RangeRate { .. } => [own(1.0), None],
        Kind::Phase { .. } => [own(if ionosphere { -1.0 } else { 1.0 }), None],
        Kind::TurnAroundRange { second: o } => [own(1.0), second(o, 1.0)],
        Kind::BistaticRange { emitter } | Kind::BistaticRangeRate { emitter } => [second(emitter, 1.0), own(1.0)],
        Kind::ArrivalTime { second: o } => [own(1.0), second(o, -1.0)],
        Kind::OneWay(OneWay::Range) if ionosphere => [own(1.0), None],
        _ => [None, None],
    }
}

/// Orekit adds the rate of the delay twice for a two-way range rate, though the measurement is that of half the way (F97 in docs/UPSTREAM-FINDINGS.md).
fn times(kind: &Kind) -> Option<f64> {
    match kind { Kind::RangeRate { two_way: true } => Some(2.0), Kind::RangeRate { .. } | Kind::BistaticRangeRate { .. } => Some(1.0), _ => None }
}

impl Medium<'_> {
    /// Metres that change the measurement by one.
    fn unit(&self, kind: &Kind) -> f64 {
        match (kind, self) { (Kind::ArrivalTime { .. }, _) => C, (Kind::Phase { .. }, Self::Ionosphere(_, f)) => C / f, (Kind::Phase { wavelength, .. }, _) => *wavelength, _ => 1.0 }
    }
}

impl Path<'_> {
    /// Change of the measurement by a satellite there.
    pub fn change(&self, kind: &Kind, satellite: &Satellite) -> Option<f64> {
        let Some(now) = self.delay(satellite, 0.0)? else { return Some(0.0) };
        Some(match times(kind) { Some(times) => times * ((self.delay(satellite, LATER)?? - now) / LATER), None => now / self.medium.unit(kind) })
    }

    /// The same with its derivatives for position and velocity.
    fn slope(&self, kind: &Kind, orbit: Orbit<6>) -> Option<G> {
        let Some(now) = self.delay_with_derivatives(orbit, 0.0)? else { return Some(number(0.0)) };
        Some(match times(kind) { Some(times) => (self.delay_with_derivatives(orbit, LATER)?? - now) / LATER * times, None => now / self.medium.unit(kind) })
    }

    /// Delay (m) `dt` seconds after the date of the satellite, or none if it is below the horizon at first.
    fn delay(&self, satellite: &Satellite, dt: f64) -> Option<Option<f64>> {
        let there = satellite.after(dt)?;
        let (station, itrf) = (self.observer.station, self.earth.gcrf_to_itrf(there.date, None).rotation);
        if let Medium::Ionosphere(source, frequency) = self.medium {
            return ionosphere(source, frequency, &self.observer.ellipsoid, itrf, &there, station.inverse().local(Vector3::ZERO)).map(Some);
        }
        let elevation = station.after(itrf).elevation(there.position);
        if elevation <= 0.0 && dt == 0.0 { return Some(None); }
        let point = self.observer.ellipsoid.geodetic(self.observer.origin);
        let [dry, wet] = match self.medium {
            Medium::Troposphere(model, weather) => model.delay(elevation, &point, weather),
            Medium::Zenith(spans) => ZenithSpan::at(spans, there.date)?.model.delay(elevation, &point, self.day(there.date)),
            Medium::Ionosphere(..) => return None,
        }.slant;
        Some(Some(dry + wet))
    }

    fn delay_with_derivatives(&self, orbit: Orbit<6>, dt: f64) -> Option<Option<G>> {
        let there = orbit.shifted(number(dt))?;
        let (date, Observer { station, ellipsoid, origin, .. }) = (there.date.date, self.observer);
        let itrf = self.earth.gcrf_to_itrf(date, None).rotation;
        if let Medium::Ionosphere(source, frequency) = self.medium {
            return ionosphere_with_derivatives(source, frequency, ellipsoid, itrf, &there, station.inverse().local(Vector3::ZERO)).map(Some);
        }
        let station = station.after(itrf);
        let local = Triple(apply(quaternion(station.rotation), (V::from(station.offset) + there.p).0));
        let elevation = Real::asin(local.0[2] / local.norm());
        if elevation.v <= 0.0 && dt == 0.0 { return Some(None); }
        let [latitude, longitude, altitude] = geodetic::coordinates(ellipsoid, V::from(*origin).0).map(|x: G| x.v);
        let point = Geodetic { latitude, longitude, altitude };
        Some(match self.medium {
            Medium::Troposphere(model, weather) => Some(model.slant_with_derivatives(elevation, &point, weather)?),
            Medium::Zenith(spans) => Some(ZenithSpan::at(spans, date)?.model.slant_with_derivatives(elevation, &point, self.day(date)).0),
            Medium::Ionosphere(..) => None,
        })
    }

    fn day(&self, date: Epoch) -> f64 { day_of_year(&self.earth.utc, date) }
}

/// Delay (m) between a satellite and a point in the frame of the Earth to which `itrf` leads then.
pub(super) fn ionosphere(source: &Source, frequency: f64, earth: &Ellipsoid, itrf: Rotation, satellite: &Satellite, other: Vector3) -> Option<f64> {
    source.delay(earth, satellite.date, [itrf.apply(satellite.position), other], frequency)
}

pub(super) fn ionosphere_with_derivatives(source: &Source, frequency: f64, earth: &Ellipsoid, itrf: Rotation, orbit: &Orbit<6>, other: Vector3) -> Option<G> {
    Some(source.delay_with_derivatives(earth, orbit.date.date, Triple(apply(quaternion(itrf), orbit.p.0)), other, frequency)?.0)
}

/// Adds the derivatives of the change of a measurement, which Orekit takes for a state when the signal was at the satellite as if it were that at the date of the measurement, and gives the
/// value as rounded with them. The derivatives for the offsets of stations are differences.
pub(super) fn derivatives<const N: usize>(case: &Case, medium: Medium, chosen: u32, rows: &mut [Gradient<N>; 2]) -> Option<Option<f64>> {
    let Case { kind, earth, observer, .. } = *case;
    let stations = stations(kind, observer, &medium);
    if stations[0].is_none() { return Some(None); }
    let satellite = case.passage.satellite(case.satellite)?;
    let orbit = Orbit::of(&satellite, 0).by_position();
    let mut value = rows[0].v;
    let mut whole = number(0.0);
    for (station, sign, first) in stations.into_iter().flatten() {
        let slope = Path { medium, earth, observer: station }.slope(kind, orbit)?;
        value += sign * slope.v;
        // both at once for this kind
        if let Kind::TurnAroundRange { .. } = kind { whole = if first == 6 { slope } else { whole + slope }; } else { add(&mut rows[0], sign, slope); }
        // Orekit does not look for the place of the sender here
        if let Kind::OneWay(_) = kind { continue; }
        let Vector3 { x, y, z } = station.offset;
        constant(&mut rows[0], 3 + first, chosen >> (first - 3), slope.v);
        for k in 0..3 {
            if chosen >> (first + k) & 1 == 0 { continue; }
            let moved = |at: f64| { let mut o = [x, y, z]; o[k] = at; station.with_offset(Vector3::new(o[0], o[1], o[2])) };
            rows[0].d[6 + first + k] += sign * difference([x, y, z][k], |at| Path { medium, earth, observer: &moved(at) }.change(kind, &satellite))?;
        }
    }
    add(&mut rows[0], 1.0, whole);
    Some(Some(value))
}

/// Orekit also takes differences for the three numbers of a clock, from derivative `first` on, which a delay does not depend on: zero, or not a number if the delay is none.
pub(super) fn constant<const N: usize>(row: &mut Gradient<N>, first: usize, chosen: u32, delay: f64) {
    for k in 0..3 { if chosen >> k & 1 != 0 { row.d[first + k] += 0.0 * delay; } }
}

/// Slope of a function at `x` from its values there and 10 before and after, as by Hipparchus.
fn difference(x: f64, f: impl Fn(f64) -> Option<f64>) -> Option<f64> {
    const STEP: f64 = 10.0;
    let start = x - STEP;
    let [a, b, c] = [f(start + 0.0 * STEP)?, f(start + STEP)?, f(start + 2.0 * STEP)?];
    let (first, second) = ((b - a) / STEP, (c - b) / STEP);
    Some(first + ((x - (start + STEP)) + (x - start)) * ((second - first) / (2.0 * STEP)))
}
