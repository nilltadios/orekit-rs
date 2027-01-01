//! Events: the dates at which something a satellite does changes sign, such as its height above a horizon.
//!
//! A [`Detector`] says what to measure, how often to check it and how exactly to date a change. [`Search`] looks for the
//! events of satellites that move by formula, on two-line elements, Keplerian orbits or analytical models; numerical
//! propagation takes the same detectors ([`Watching`]). A new kind of event is one more [`Measure`]
//! with its function in `measures.rs`.
//!
//! Dates are those of Orekit's detectors, which are named with each measure, on its exact frames.
mod driven;
mod ellipse;
mod field_of_view;
mod flying;
mod handlers;
pub mod intervals;
pub(crate) mod live;
mod lookout;
mod measures;
pub(crate) mod moon;
mod polygon;
mod scene;
mod search;
#[cfg(test)]
mod tests;
mod varied;
mod watching;
mod zone;
pub use driven::{Driven, Limit};
pub use ellipse::{Beyond, Ellipse};
pub use field_of_view::FieldOfView;
pub use flying::{fly, fly_all, fly_facing, Effect, Facing, Flown, Watch};
pub use handlers::EventsLogger;
pub(crate) use lookout::Lookout;
pub use measures::{Field, Mask, Refraction};
pub use polygon::Polygon;
pub use scene::{Angle, Fleet, Frame, Object, Provider, Scene};
pub use search::{Failed, Halt, Found, Search};
pub use watching::Watching;
pub use zone::{Cap, Footprint, Zone};
pub(crate) use varied::Path;

use crate::ellipsoid::{Ellipsoid, Geodetic};
use crate::errors::{Error, Orekit};
use crate::ground::Station;
use crate::math::Vector3;
use crate::orbits::Anomaly;
use crate::time::Epoch;

/// What to watch, and how.
#[derive(Clone, Debug)]
pub struct Detector {
    pub measure: Measure,
    /// Longest interval between checks: a shorter excursion may be missed.
    pub interval: Interval,
    /// Accuracy of the date (s).
    pub threshold: f64,
    /// Most evaluations for one event.
    pub max_calls: u32,
    pub response: Response,
}

impl Detector {
    /// Why it cannot be used, for satellites whose events can be shifted or not.
    pub(crate) fn check(&self, shifts: bool) -> Result<(), Error> {
        if self.threshold <= 0.0 { return Err(Error::new(Orekit::NotStrictlyPositive, [self.threshold.into()])); }
        self.measure.check(shifts)
    }
}

/// Longest interval between checks (s).
#[derive(Clone, Debug)]
pub enum Interval {
    Constant(f64),
    /// A share of the period, but at most `limit` (`PeriodBasedAdaptableInterval`).
    Period { limit: f64, share: f64 },
    /// Just past the next of these dates, which are in order; `gap` is the shortest time between two of them.
    Dates { dates: Vec<Epoch>, gap: f64 },
    /// Time to the next apside in the direction of propagation.
    Apside(Apside),
    /// Fine checks between two elevations, coarser ones away from the horizon.
    Elevation { station: Station, lower: f64, upper: f64, fine: f64 },
    /// The shortest of several.
    Shortest(Vec<Interval>),
}

/// Which changes of the distance from the attracting body to check.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Apside { Either, Periapsis, Apoapsis }

/// Whether to go on after an event. A restart goes on from the orbit at the event, which changes only by rounding.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Response { Continue, Stop, StopIncreasing, StopDecreasing, Restart, StopIncreasingElseRestart, StopDecreasingElseRestart }

/// What happened: the measure became positive or negative, or the propagation was stopped by the event before.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[repr(i32)]
pub enum Change { Decreasing, Increasing, Stopped }

/// A station with its geodetic coordinates, from which Orekit finds it anew at dates with derivatives, with other last digits.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Site { pub station: Station, pub point: Geodetic }

impl Site {
    pub fn new(earth: &Ellipsoid, latitude: f64, longitude: f64, altitude: f64) -> Self {
        let point = Geodetic::normalized(latitude, longitude, altitude);
        Self { station: Station::at(earth, &point), point }
    }
}

impl Measure {
    /// Whether it depends on the date alone, for Orekit.
    pub(crate) fn of_dates(&self) -> bool {
        match self {
            Self::Date(_) | Self::Dates(_) | Self::Between(..) | Self::Night { .. } => true,
            Self::Not(of) | Self::Slope { of, .. } => of.of_dates(),
            Self::All(all) | Self::Any(all) => all.iter().all(Self::of_dates),
            _ => false,
        }
    }
}

impl std::ops::Deref for Site { type Target = Station; fn deref(&self) -> &Station { &self.station } }

/// A function of the date and state whose sign changes are events.
///
/// Angles are in rad and distances in m. Latitudes, longitudes, altitudes and direct views refer to [`Scene::ellipsoid`].
#[derive(Clone, Debug)]
pub enum Measure {
    /// Grows through 0 at perigee (`ApsideDetector`).
    Apside,
    /// Height above the xy plane of a frame (`NodeDetector`).
    Node(Frame),
    /// Height above a plane through the origin, given its normal (`PlaneCrossingDetector`).
    Plane(Frame, Vector3),
    /// Less a limit (`AltitudeDetector`, `LatitudeCrossingDetector`).
    Altitude(f64), Latitude(f64),
    /// Less a limit; also changes sign on the opposite meridian, which [`Measure::LongitudeCrossing`] avoids.
    Longitude(f64),
    LongitudeCrossing(f64),
    /// Positive between two limits, for longitudes eastward from the first one.
    LatitudeRange(f64, f64), LongitudeRange(f64, f64),
    /// Rate of the latitude or longitude (`LatitudeExtremumDetector`, `LongitudeExtremumDetector`).
    LatitudeRate, LongitudeRate,
    /// Time since a date (`SingleDateDetector`).
    Date(Epoch),
    /// Time from the closest of several dates, alternately before and after it (`DateDetector`).
    Dates(Dates),
    /// Positive between two dates (`TimeIntervalDetector`).
    Between(Epoch, Epoch),
    /// Elevation above a minimum (`ElevationDetector`).
    Elevation { station: Site, minimum: f64, air: Option<Refraction> },
    /// Elevation above obstacles.
    Masked { station: Site, mask: Mask, air: Option<Refraction> },
    /// Rate of the elevation (`ElevationExtremumDetector`).
    Culmination(Site),
    /// Positive while the Sun is lower than `dusk` (`GroundAtNightDetector`).
    Night { station: Site, sun: Object, dusk: f64, air: Option<Refraction> },
    /// Negative while a body of some radius is hidden, wholly (`umbra`) or at least partly, behind an ellipsoid that is
    /// fixed in the frame `by` (`EclipseDetector`).
    Eclipse { light: Object, radius: f64, by: Frame, body: Ellipsoid, umbra: bool, margin: f64 },
    /// Negative in the shadow of a sphere lit by parallel rays (`CylindricalShadowEclipseDetector`).
    Cylinder { sun: Object, radius: f64 },
    /// A limit less the angle between the Sun and the orbital plane (`BetaAngleDetector`).
    Beta { sun: Object, frame: Frame, limit: f64 },
    /// Angle in the orbital plane from another object (`AlignmentDetector`).
    Alignment { with: Object, angle: f64 },
    /// Angle between the satellite and a beacon seen by an observer, less a limit (`AngularSeparationDetector`).
    Separation { beacon: Object, observer: Object, angle: f64 },
    /// Rate of separation as seen by an observer (ExtremumAngularSeparationDetector).
    /// Use celestial bodies or stations in GCRF or TEME.
    SeparationRate { beacon: Provider, observer: Provider },
    /// Angle between two objects seen from the satellite, less a limit (`AngularSeparationFromSatelliteDetector`).
    SeparationSeen { objects: [Object; 2], angle: f64 },
    /// Less a limit (`RelativeDistanceDetector`).
    Distance(Object, f64),
    /// Grows through 0 when an object is closest (`ExtremumApproachDetector`).
    Approach(Object),
    /// Lowest altitude of the straight line to an object, less a limit (`InterSatDirectViewDetector`).
    DirectView(Object, f64),
    /// Negative while an object of some radius is in a field of view of the satellite, `wholly` or at least partly
    /// (`FieldOfViewDetector`).
    InView { object: Object, radius: f64, wholly: bool, field: Field },
    /// Negative while the satellite is in the field of view of a station, or of the Earth's centre
    /// (`GroundFieldOfViewDetector`).
    Seen { from: Option<Station>, field: Field },
    /// Strength of the Earth's magnetic field in the present year (T), by a model of [`Scene::magnetic`], at the satellite or `below` it at sea level,
    /// less a limit (`MagneticFieldDetector`).
    Magnetic { model: usize, below: bool, limit: f64 },
    /// Angle from a region on the ground, less a margin (`GeographicZoneDetector`).
    Zone(Box<Zone>),
    /// Angle from a field of view to the closest point of a region on the ground, or pi if none sees the satellite (`FootprintOverlapDetector`).
    Footprint(Box<Footprint>),
    /// Angle along the orbit, less a value (`PositionAngleDetector`).
    Angle(Turn),
    /// The opposite (`NegateDetector`).
    Not(Box<Measure>),
    /// Positive while all of these are, or any (`BooleanDetector`).
    All(Vec<Measure>), Any(Vec<Measure>),
    /// The same events later by these times, or earlier if negative, taking the motion around each date as Keplerian
    /// (`EventShifter`). Reports the original dates unless `keep_date`.
    Shifted { of: Box<Measure>, increasing: f64, decreasing: f64, keep_date: bool },
    /// Only the events that increase, or decrease (`EventSlopeFilter`).
    Slope { of: Box<Measure>, increasing: bool },
    /// Only the events that happen while another measure is positive (`EventEnablingPredicateFilter`).
    Enabled { of: Box<Measure>, when: Box<Measure> },
}

/// An angle along the orbit to wait for. The accuracy and the number of calls are for following it over full turns.
#[derive(Clone, Copy, Debug)]
pub struct Turn { pub angle: Angle, pub kind: Anomaly, pub value: f64, pub threshold: f64, pub max_calls: u32 }

/// A date that is neither before nor after the others by more than `gap` seconds, with how much it is.
#[cold]
pub(crate) fn too_close(date: Epoch, [low, high]: [Epoch; 2], gap: f64, [before, after]: [f64; 2]) -> Error {
    Error::new(Orekit::EventDateTooClose, [date.into(), low.into(), high.into(), gap.into(), before.into(), after.into()])
}

/// Dates in order.
#[derive(Clone, Debug)]
pub struct Dates { dates: Vec<Epoch>, /// The one given first, from which the search for the closest one starts and which is crossed increasing.
    first: usize }

impl Dates {
    /// As from adding them one after the other to a detector, before or after the earlier ones: an error if they are closer
    /// than `gap` seconds or neither before nor after the others.
    pub fn new(given: &[Epoch], gap: f64) -> Result<Self, Error> {
        let mut dates: Vec<Epoch> = Vec::new();
        let mut first = 0;
        for &d in given {
            if dates.contains(&d) { continue; }
            let (Some(&low), Some(&high)) = (dates.first(), dates.last()) else { dates.push(d); continue };
            if low.since(d) > gap { dates.insert(0, d); first += 1; } else if d.since(high) > gap { dates.push(d); } else { return Err(too_close(d, [low, high], gap, [low.since(d), d.since(high)])); }
        }
        Ok(Self { dates, first })
    }

    /// `k` is the closest date found by the previous call.
    fn value(&self, date: Epoch, k: &mut usize) -> f64 {
        let Some(&closest) = self.dates.get(*k) else { return -1.0 };
        let from = date.since(closest);
        if from < 0.0 {
            while *k > 0 && date.since(self.dates[*k - 1]) < self.dates[*k].since(date) { *k -= 1; }
        } else if from > 0.0 {
            while *k + 1 < self.dates.len() && date.since(self.dates[*k + 1]) > self.dates[*k].since(date) { *k += 1; }
        }
        let closest = self.dates[*k];
        if (*k + self.first).is_multiple_of(2) { date.since(closest) } else { closest.since(date) }
    }
}

impl Detector {
    /// Orekit's usual settings: checks every 600 s, accuracy 1e-6 s.
    pub fn new(measure: Measure) -> Self {
        Self { measure, interval: Interval::Constant(600.0), threshold: 1.0e-6, max_calls: 100, response: Response::Continue }
    }

    /// Several detectors as one, whose measure is made from theirs, with the strictest of their settings.
    pub fn combine(parts: Vec<Self>, measure: impl FnOnce(Vec<Measure>) -> Measure) -> Self {
        let (threshold, max_calls) = parts.iter().fold((f64::INFINITY, u32::MAX), |(t, n), d| (t.min(d.threshold), n.min(d.max_calls)));
        let (measures, intervals) = parts.into_iter().map(|d| (d.measure, d.interval)).unzip();
        Self { measure: measure(measures), interval: Interval::Shortest(intervals), threshold, max_calls, response: Response::Continue }
    }
}
