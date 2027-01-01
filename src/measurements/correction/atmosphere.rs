//! Delays of signals between stations and the satellite.
use super::super::partials::{number, quaternion, Orbit, G, V, WITHOUT_SHIFT};
use super::super::passage::Case;
use super::super::{Clock, Kind, Observer, OneWay, Satellite, C};
use super::add;
#[allow(unused_imports)] // for the documentation
use super::Corrections;
use crate::errors::Error;
use crate::ellipsoid::{Ellipsoid, Geodetic};
use crate::frames::{Earth, EarthShift};
use crate::geodetic;
use crate::ionosphere::{azimuth, Source};
use crate::troposphere::{self, Arrival, ZenithDelay};
use crate::math::fast::{max, min};
use crate::math::gradient::{Gradient, Real, Triple};
use crate::math::quaternion::apply;
use crate::math::{Convention, Rotation, Vector3};
use crate::parameters::{Driver, Models, Shared};
use crate::time::Epoch;
use crate::ground::{Station, Tracking};

/// A delay at zenith that counts from a date until that of the next one; the first one also before. The counterpart of the models in a `TimeSpanEstimatedModel`.
#[derive(Clone, Copy, Debug)]
pub struct ZenithSpan<'a> {
    pub since: Epoch, pub model: ZenithDelay<'a>,
    /// Which of [`Corrections::others`] the delay is, if it is to be found.
    pub found: Option<usize>,
}

const ZENITH_DELAY: &str = "total zenith delay";

impl<'a> ZenithSpan<'a> {
    /// The one that counts at a date.
    pub fn at(spans: &[Self], date: Epoch) -> Option<&Self> { spans.iter().rfind(|s| s.since <= date).or(spans.first()) }

    /// A model for all dates with its parameter, whose value is that delay (`EstimatedModel`).
    pub fn always(model: ZenithDelay<'a>) -> (ZenithDelay<'a>, Vec<Driver>) { (model, vec![Driver::of(ZENITH_DELAY, model.delay, 1.0, Driver::POSITIVE)]) }

    /// Models that follow each other, first with one for all dates. The usual names of the parameters of later ones get the date.
    pub fn followed(model: (ZenithDelay<'a>, Vec<Driver>)) -> Models<ZenithDelay<'a>> { Models::always(model, &[ZENITH_DELAY]) }

    /// All parameters of the models, and the spans of time with their values. `number` tells which of [`Corrections::others`] a parameter is, or nothing if its value is known: for orbit determination its place among all that are
    /// selected in measurements, which Orekit sorts by their names.
    pub fn following(models: Models<ZenithDelay<'a>>, number: impl Fn(&Driver) -> Option<usize>) -> (Vec<Driver>, Vec<Self>) {
        let Shared { drivers, models } = models.share();
        let spans = models.into_iter().map(|(since, model, takes)| {
            let d = &drivers[takes[0]];
            Self { since, model: ZenithDelay { delay: d.value(), ..model }, found: number(d) }
        }).collect();
        (drivers, spans)
    }
}

/// With the current values, and which number the content of a layer is.
#[derive(Clone, Copy)]
pub(super) enum Medium<'a> { Troposphere(&'a troposphere::Source<'a>), Zenith(&'a [ZenithSpan<'a>], &'a [f64]), Ionosphere(Source<'a>, f64, Option<usize>) }

/// The value of what may be to be found.
pub(super) fn current(known: f64, found: Option<usize>, others: &[f64]) -> f64 { found.and_then(|i| others.get(i)).copied().unwrap_or(known) }

/// The delay at zenith at a date, and its number.
fn zenith<'a>(spans: &[ZenithSpan<'a>], others: &[f64], date: Epoch) -> Result<(ZenithDelay<'a>, Option<usize>), Error> {
    let s = ZenithSpan::at(spans, date).ok_or_else(|| Error::unchecked("no delay at zenith"))?;
    Ok((ZenithDelay { delay: current(s.model.delay, s.found, others), ..s.model }, s.found))
}

/// Derivatives of both values of a measurement with respect to numbers that are to be found.
pub type ByNumber = Vec<(usize, [f64; 2])>;

pub(super) fn collect(all: &mut ByNumber, number: Option<usize>, change: f64) {
    let Some(number) = number else { return };
    if let Some(one) = all.iter_mut().find(|one| one.0 == number) { one.1[0] += change; } else { all.push((number, [0.0 + change, 0.0])); }
}

/// How a measurement changes with the state, and with at most two numbers.
struct Slope { by_state: G, by_number: [(Option<usize>, f64); 2] }

/// Seconds over which the rate of the delay is taken.
const LATER: f64 = 10.0;

/// How a signal from the satellite gets to a station, or the other way.
pub(super) struct Path<'a> { pub medium: Medium<'a>, pub earth: &'a Earth, pub observer: &'a Observer<'a> }

/// Stations between which and the satellite signals are delayed, the sign of what that adds, and the number of the first offset of the station among the parameters.
type Stations<'a> = [Option<(&'a Observer<'a>, f64, usize)>; 2];

pub(super) fn stations<'a>(kind: &'a Kind<'a>, observer: &'a Observer<'a>, medium: &Medium) -> Stations<'a> {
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
    /// Whether any of its numbers is to be found, also one that does not matter now.
    fn has_unknowns(&self) -> bool {
        match self { Self::Troposphere(_) => false, Self::Zenith(spans, _) => spans.iter().any(|s| s.found.is_some()), Self::Ionosphere(.., found) => found.is_some() }
    }

    /// Metres that change the measurement by one.
    fn unit(&self, kind: &Kind) -> f64 {
        match (kind, self) { (Kind::ArrivalTime { .. }, _) => C, (Kind::Phase { .. }, Self::Ionosphere(_, f, _)) => C / f, (Kind::Phase { wavelength, .. }, _) => *wavelength, _ => 1.0 }
    }
}

/// The troposphere is asked for where there is only the ionosphere, or the later delay where the first one is none.
#[cold]
fn no_medium() -> Error { Error::refused("no delay of this kind") }

impl Path<'_> {
    /// Change of the measurement by a satellite there.
    pub fn change(&self, kind: &Kind, satellite: &Satellite) -> Result<f64, Error> {
        let Some(now) = self.delay(satellite, 0.0)? else { return Ok(0.0) };
        Ok(match times(kind) { Some(times) => times * ((self.delay(satellite, LATER)?.unwrap_or(f64::NAN) - now) / LATER), None => now / self.medium.unit(kind) })
    }

    /// The same with its derivatives for position and velocity.
    fn slope(&self, kind: &Kind, orbit: Orbit<6>) -> Result<Slope, Error> {
        let Some((now, (first, a))) = self.delay_with_derivatives(orbit, 0.0)? else { return Ok(Slope { by_state: number(0.0), by_number: [(None, 0.0); 2] }) };
        let one = |v: f64, d: f64| Gradient { v, d: [d] };
        let Some(times) = times(kind) else {
            let unit = self.medium.unit(kind);
            return Ok(Slope { by_state: now / unit, by_number: [(first, (one(now.v, a) / unit).d[0]), (None, 0.0)] });
        };
        let (later, (second, b)) = self.delay_with_derivatives(orbit, LATER)?.ok_or_else(no_medium)?;
        let rate = |from: f64, to: f64| ((one(later.v, to) - one(now.v, from)) / LATER * times).d[0];
        Ok(Slope { by_state: (later - now) / LATER * times, by_number: if first == second { [(first, rate(a, b)), (None, 0.0)] } else { [(first, rate(a, 0.0)), (second, rate(0.0, b))] } })
    }

    /// Delay (m) `dt` seconds after the date of the satellite, or none if it is below the horizon at first.
    fn delay(&self, satellite: &Satellite, dt: f64) -> Result<Option<f64>, Error> {
        let there = if dt == 0.0 { *satellite } else { satellite.after(dt)? };
        let (observer, itrf) = (self.observer.known_at(self.earth, there.date)?, self.earth.gcrf_to_itrf(there.date, None).rotation);
        let Observer { station, ellipsoid, origin, .. } = observer;
        if let Medium::Ionosphere(source, frequency, _) = self.medium {
            return ionosphere(&source, frequency, &ellipsoid, itrf, &there, on_ground(&observer, there.date)).map(Some);
        }
        let local = station.after(itrf).local(there.by_elements().0);
        let elevation = local.delta();
        if elevation <= 0.0 && dt == 0.0 { return Ok(None); }
        let arrival = self.arrival(there.date, ellipsoid.geodetic(if dt == 0.0 { origin } else { self.origin(satellite.date) }));
        let [dry, wet] = match self.medium {
            Medium::Troposphere(source) => source.delay(&arrival, if source.needs_azimuth() { Tracking::new(local).azimuth } else { 0.0 }, elevation),
            Medium::Zenith(spans, others) => zenith(spans, others, there.date)?.0.delay(&arrival, elevation),
            Medium::Ionosphere(..) => return Err(no_medium()),
        }.slant;
        if (dry + wet).is_nan() { self.exists(&arrival, elevation)?; }
        Ok(Some(dry + wet))
    }

    /// Why a delay is none, if its model has no answer for this station.
    #[cold]
    fn exists(&self, arrival: &Arrival, elevation: f64) -> Result<(), Error> {
        match self.medium {
            Medium::Troposphere(source) => source.exists(arrival, elevation),
            Medium::Zenith(spans, others) => zenith(spans, others, arrival.date)?.0.exists(arrival, elevation),
            Medium::Ionosphere(..) => Ok(()),
        }
    }

    /// The same with its derivatives, and that for a number with it.
    fn delay_with_derivatives(&self, orbit: Orbit<6>, dt: f64) -> Result<Option<(G, (Option<usize>, f64))>, Error> {
        let there = orbit.shifted(number(dt))?;
        let date = there.date.date;
        let observer = &self.observer.known_at(self.earth, date)?;
        let Observer { station, ellipsoid, origin, .. } = observer;
        let itrf = self.earth.gcrf_to_itrf(date, None).rotation;
        if let Medium::Ionosphere(source, frequency, found) = self.medium {
            let (delay, by_content) = ionosphere_with_derivatives(&source, frequency, ellipsoid, itrf, &there, on_ground(observer, date))?;
            return Ok(Some((delay, (found, by_content))));
        }
        let station = station.after(itrf);
        let local = Triple(apply(quaternion(station.rotation), (V::from(station.offset) + there.p).0));
        let elevation = Real::asin(local.0[2] / local.norm());
        if elevation.v <= 0.0 && dt == 0.0 { return Ok(None); }
        let [latitude, longitude, altitude] = geodetic::coordinates(ellipsoid, V::from(if dt == 0.0 { *origin } else { self.origin(orbit.date.date) }).0).map(|x: G| x.v);
        let arrival = self.arrival(date, Geodetic { latitude, longitude, altitude });
        let (delay, by) = match self.medium {
            Medium::Troposphere(source) => (source.slant_with_derivatives(&arrival, if source.needs_azimuth() { azimuth(local) } else { number(0.0) }, elevation), (None, 0.0)),
            Medium::Zenith(spans, others) => {
                let (model, found) = zenith(spans, others, date)?;
                let (delay, by_zenith) = model.slant_with_derivatives(&arrival, elevation);
                (delay, (found, by_zenith))
            }
            Medium::Ionosphere(..) => return Err(no_medium()),
        };
        if delay.v.is_nan() { self.exists(&arrival, elevation.v)?; }
        Ok(Some((delay, by)))
    }

    /// Where the station is on the Earth. Orekit takes the weather and the height for the later delay from where it was first.
    fn origin(&self, date: Epoch) -> Vector3 { self.observer.at_date(self.earth, date).origin }

    fn arrival(&self, date: Epoch, point: Geodetic) -> Arrival<'_> { Arrival { utc: &self.earth.utc, date, point } }
}

/// Where a station is in the frame of the Earth, by way of its own axes.
fn on_ground(there: &Observer, date: Epoch) -> Vector3 {
    let back = there.station.inverse();
    if there.moves.is_none() { return back.local(Vector3::ZERO); }
    let rotation = there.shift().map_or(back.rotation, |s| back.rotation.compose(s.spin(date).inverse().rotation, Convention::FrameTransform));
    Station { offset: there.station.rotation.apply(there.origin), rotation }.local(Vector3::ZERO)
}

/// Delay (m) between a satellite and a point in the frame of the Earth to which `itrf` leads then.
pub(super) fn ionosphere(source: &Source, frequency: f64, earth: &Ellipsoid, itrf: Rotation, satellite: &Satellite, other: Vector3) -> Result<f64, Error> {
    source.delay(earth, satellite.date, [itrf.apply(satellite.position), other], frequency)
}

pub(super) fn ionosphere_with_derivatives(source: &Source, frequency: f64, earth: &Ellipsoid, itrf: Rotation, orbit: &Orbit<6>, other: Vector3) -> Result<(G, f64), Error> {
    source.delay_with_derivatives(earth, orbit.date.date, Triple(apply(quaternion(itrf), orbit.p.0)), other, frequency)
}

/// Adds the derivatives of the change of a measurement, which Orekit takes for a state when the signal was at the satellite as if it were that at the date of the measurement, and gives the
/// value as rounded with them. The derivatives for the offsets of stations are differences.
pub(super) fn derivatives<const N: usize>(case: &Case, medium: Medium, chosen: u32, rows: &mut [Gradient<N>; 2], numbers: &mut ByNumber) -> Result<Option<f64>, Error> {
    let Case { kind, earth, observer, .. } = *case;
    let stations = stations(kind, observer, &medium);
    if stations[0].is_none() { return Ok(None); }
    let satellite = case.passage.satellite(case.satellite)?;
    let orbit = Orbit::of(&satellite, 0).by_position();
    // Orekit loses the other forces when it adds derivatives for a number that is to be found (F264 in docs/UPSTREAM-FINDINGS.md)
    let orbit = if medium.has_unknowns() { orbit.by_attraction() } else { orbit };
    let mut value = rows[0].v;
    let mut whole = number(0.0);
    for (station, sign, first) in stations.into_iter().flatten() {
        let Slope { by_state: slope, by_number } = Path { medium, earth, observer: station }.slope(kind, orbit)?;
        for (number, change) in by_number { collect(numbers, number, sign * change); }
        value += sign * slope.v;
        // both at once for this kind
        if let Kind::TurnAroundRange { .. } = kind { whole = if first == 6 { slope } else { whole + slope }; } else { add(&mut rows[0], sign, slope); }
        // Orekit does not look for the place of the sender here, and of its clock only at the bias, for which there must be just one parameter with such a name
        if let Kind::OneWay(_) = kind {
            if let Clock::Model(model, _) = station.clock { collect(numbers, model.bias.as_ref().map_err(Error::clone)?.found, sign * none(slope.v)); }
            continue;
        }
        let Vector3 { x, y, z } = station.offset;
        constant(&mut rows[0], 3 + first, chosen >> (first - 3), sign * none(slope.v));
        for number in station.clock.variables() { collect(numbers, Some(number), sign * none(slope.v)); }
        for k in 0..3 {
            if chosen >> (first + k) & 1 == 0 { continue; }
            let moved = |at: f64| { let mut o = [x, y, z]; o[k] = within(at, station.limits.offset[k]); station.with_offset(Vector3::new(o[0], o[1], o[2])) };
            rows[0].d[6 + first + k] += sign * difference([x, y, z][k], 10.0, |at| Path { medium, earth, observer: &moved(at) }.change(kind, &satellite))?;
        }
        if station.moves.is_none() { continue; }
        // those of the shift of the Earth, each of which Orekit takes for this station only
        let (shift, first) = (station.shift.values(), WITHOUT_SHIFT + first - 6);
        for k in 0..EarthShift::COUNT {
            if chosen >> (first + k) & 1 == 0 { continue; }
            let moved = |at: f64| { let mut s = shift; s[k] = within(at, station.limits.shift[k]); station.on_shifted_earth(station.shift.with_values(s)) };
            rows[0].d[6 + first + k] += sign * difference(shift[k], 10.0 * EarthShift::SCALE, |at| Path { medium, earth, observer: &moved(at) }.change(kind, &satellite))?;
        }
    }
    if let Kind::TurnAroundRange { .. } = kind { add(&mut rows[0], 1.0, whole); }
    Ok(Some(value))
}

/// Orekit also takes differences for the three numbers of a clock, from derivative `first` on, which a delay does not depend on: see [`none`].
fn constant<const N: usize>(row: &mut Gradient<N>, first: usize, chosen: u32, none: f64) {
    for k in 0..3 { if chosen >> k & 1 != 0 { row.d[first + k] += none; } }
}

/// The difference between equal delays: positive zero for negative ones too, or not a number if the delay is none.
pub(super) fn none(delay: f64) -> f64 { 0.0 * delay.abs() }

/// The nearest value that a parameter can have.
fn within(x: f64, [least, most]: [f64; 2]) -> f64 { max(min(x, most), least) }

/// Slope of a function at `x` from its values there and a `step` before and after, as by Hipparchus.
fn difference(x: f64, step: f64, f: impl Fn(f64) -> Result<f64, Error>) -> Result<f64, Error> {
    let start = x - step;
    let [a, b, c] = [f(start + 0.0 * step)?, f(start + step)?, f(start + 2.0 * step)?];
    let (first, second) = ((b - a) / step, (c - b) / step);
    Ok(first + ((x - (start + step)) + (x - start)) * ((second - first) / (2.0 * step)))
}
