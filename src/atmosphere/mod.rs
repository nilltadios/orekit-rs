//! Air density and drag.
pub mod dtm2000;
mod dtm_tables;
mod forecast;
pub mod gradient;
mod harris_priester;
pub mod jacchia_bowman;
pub mod msis;
mod solar;
pub(crate) mod tables;
mod weather;

pub use forecast::{Forecast, Strength};
pub use solar::SolarIndices;
pub use weather::{Activity, SpaceWeather};
pub(crate) use {solar::Indexed, weather::Days};

use crate::bodies::{Body, Ephemeris, Moment};
use crate::ellipsoid::Ellipsoid;
use crate::errors::{Error, Hipparchus, Orekit};
use crate::frames::{Chain, Earth, Spin, StaticTransform, Transform};
use crate::math::{fast, Vector3};
use crate::time::{Date, DateTime, Epoch, Scale, TimeOffset, Utc, JULIAN_DAY};
use std::f64::consts::PI;

#[derive(Clone, Copy)]
pub enum Atmosphere<'a> {
    /// Harris-Priester with the cosine exponent of its day-night bulge: 2 for low inclinations to 6 for polar orbits.
    HarrisPriester { ephemeris: &'a Ephemeris, exponent: f64 },
    /// NRLMSISE-00 with mean solar time and daily magnetic index.
    Nrlmsise00(Activities<'a>),
    /// The same with some variations switched off, the magnetic activity of the last days, or the hour angle of the Sun.
    Nrlmsise00By(Activities<'a>, &'a msis::Settings<'a>),
    JacchiaBowman { version: jacchia_bowman::Version, ephemeris: &'a Ephemeris, activity: Known<&'a SolarIndices, jacchia_bowman::Indices> },
    Dtm2000 { ephemeris: &'a Ephemeris, activity: Known<Activities<'a>, dtm2000::Indices> },
    /// Falls from `density` (kg/m^3) at `altitude` by a factor e every `scale` (m).
    Exponential { density: f64, altitude: f64, scale: f64 },
}

/// Solar and magnetic activity: from a table by date, or always the same.
#[derive(Clone, Copy)]
pub enum Known<Table, Indices> { Table(Table), Always(Indices) }

/// Solar and magnetic activity by date: measured and then predicted for some weeks, or predicted for years.
#[derive(Clone, Copy)]
pub enum Activities<'a> { Measured(&'a SpaceWeather), Predicted(&'a Forecast) }

/// The error for a date that is not between the first and the last one of a file.
#[cold]
fn outside(date: Epoch, [first, last]: [Epoch; 2]) -> Error {
    let (message, by) = if date < first { (Orekit::OutOfRangeEphemeridesDateBefore, first.since(date)) } else { (Orekit::OutOfRangeEphemeridesDateAfter, date.since(last)) };
    Error::new(message, [date.into(), first.into(), last.into(), by.into()])
}

/// The error for a place below the lowest one of a model (m).
#[cold]
fn too_low(altitude: f64, lowest: f64) -> Error { Error::new(Orekit::AltitudeBelowAllowedThreshold, [altitude.into(), lowest.into()]) }

/// The error of a model whose activity has none for a date: outside of all its dates it does not ask for it.
#[cold]
fn unknown(error: Error, [first, last]: [Epoch; 2], date: Epoch) -> Error {
    if date < first || date > last { Error::new(Orekit::NoSolarActivityAtDate, [date.into(), first.into(), last.into()]) } else { error }
}

impl Activities<'_> {
    /// The first and the last date.
    fn dates(self) -> [Epoch; 2] { match self { Self::Measured(w) => w.dates(), Self::Predicted(f) => f.dates().unwrap_or([Epoch::FUTURE_INFINITY, Epoch::PAST_INFINITY]) } }
    fn at(self, utc: &Utc, date: Epoch) -> Result<Activity, Error> { match self { Self::Measured(w) => w.at(date), Self::Predicted(f) => f.at(utc, date) } }
    /// The magnetic indices of the last days. Predictions have only that of the day.
    fn history(self, utc: &Utc, date: Epoch) -> Result<[f64; 7], Error> { match self { Self::Measured(w) => w.history(date, utc), Self::Predicted(f) => f.at(utc, date).map(|a| [a.ap; 7]) } }
    fn for_dtm2000(self, utc: &Utc, date: Epoch) -> Result<dtm2000::Indices, Error> { match self { Self::Measured(w) => w.for_dtm2000(date, utc), Self::Predicted(f) => f.for_dtm2000(date) } }
}

/// Drag on a sphere, or any satellite described by one coefficient.
#[derive(Clone, Copy)]
pub struct Drag<'a> {
    pub atmosphere: Atmosphere<'a>, pub earth: &'a Earth, pub ellipsoid: Ellipsoid,
    /// Cross section (m^2) and drag coefficient.
    pub area: f64, pub coefficient: f64,
    /// By which all drag is multiplied; usually 1.
    pub factor: f64,
}

impl Atmosphere<'_> {
    /// Whether Orekit has no answer at all where there is no density. At a position that is no number only one model does not, unless the activity of the Sun is unknown.
    pub(crate) fn refuses(&self, earth: &Earth, ellipsoid: &Ellipsoid, date: Epoch, p: Vector3, spin: &Spin, seasons: &mut msis::Seasons) -> bool {
        let anywhere = Vector3::new(7.0e6, 0.0, 0.0);
        p.x.is_nan() && matches!(self, Self::Nrlmsise00(_) | Self::Nrlmsise00By(..)) || self.density_or_nan(earth, ellipsoid, date, if p.x.is_nan() { anywhere } else { p }, spin, seasons).is_nan()
    }

    /// Density (kg/m^3) at an Earth-fixed position; an error below 100 km for Harris-Priester, 90 km for Jacchia-Bowman and 120 km for
    /// DTM2000, and outside the dates of a table of activity or of the ephemeris. `spin` is the change from GCRF to Earth-fixed.
    pub fn density(&self, earth: &Earth, ellipsoid: &Ellipsoid, date: Epoch, p: Vector3, spin: &Spin, seasons: &mut msis::Seasons) -> Result<f64, Error> {
        let density = self.density_or_nan(earth, ellipsoid, date, p, spin, seasons);
        if density.is_nan() { self.fault(earth, ellipsoid, date, p).map_or(Ok(density), Err) } else { Ok(density) }
    }

    /// Why there is no density, or none for a position that is no number, with which most models go on.
    #[cold]
    fn fault(&self, earth: &Earth, ellipsoid: &Ellipsoid, date: Epoch, p: Vector3) -> Option<Error> {
        let sun = |ephemeris: &Ephemeris| ephemeris.fault(Body::Sun, Moment::new(date));
        let low = |altitude: f64, lowest: f64| (altitude < lowest).then(|| too_low(altitude, lowest));
        let altitude = || ellipsoid.geodetic(p).altitude;
        match self {
            Self::HarrisPriester { ephemeris, .. } => {
                // it goes on with an altitude that is no number
                let altitude = harris_priester::altitude(ellipsoid, p);
                sun(ephemeris).or_else(|| low(altitude, tables::ALT_RHO[0][0])).or_else(|| (!altitude.is_nan()).then(|| Hipparchus::CannotNormalizeAZeroNormVector.into()))
            }
            Self::JacchiaBowman { ephemeris, activity, .. } => {
                // that there is no activity at a date comes first, that there is none some days before it last
                let missing = match activity { Known::Table(t) => t.at(date).err().map(|e| unknown(e, t.dates(), date)), Known::Always(_) => None };
                let (first, last) = if missing.as_ref().is_some_and(|e| e.is(Orekit::NoSolarActivityAtDate)) { (missing, None) } else { (None, missing) };
                first.or_else(|| sun(ephemeris)).or_else(|| low(altitude(), 90000.0)).or(last)
            }
            Self::Dtm2000 { ephemeris, activity } => match activity { Known::Table(t) => t.for_dtm2000(&earth.utc, date).err().map(|e| unknown(e, t.dates(), date)), Known::Always(_) => None }
                .or_else(|| sun(ephemeris)).or_else(|| low(altitude(), 120000.0)),
            Self::Exponential { .. } => None,
            Self::Nrlmsise00(activities) | Self::Nrlmsise00By(activities, _) => {
                let settings = if let Self::Nrlmsise00By(_, settings) = self { Some(settings) } else { None };
                activities.at(&earth.utc, date).err().map(|e| unknown(e, activities.dates(), date))
                    .or_else(|| sun(settings?.sun?))
                    .or_else(|| activities.history(&earth.utc, date).err().filter(|_| settings.is_some_and(|s| s.by_history())))
                    .or_else(|| Some(Orekit::InfiniteNrlmsise00Density.into()))
            }
        }
    }

    /// The same with a number that is none in place of an error, for the forces.
    pub(crate) fn density_or_nan(&self, earth: &Earth, ellipsoid: &Ellipsoid, date: Epoch, p: Vector3, spin: &Spin, seasons: &mut msis::Seasons) -> f64 {
        self.density_with(earth, ellipsoid, date, p, |ephemeris| spin.rotation.apply(ephemeris.position(Body::Sun, Moment::new(date))), seasons)
    }

    /// The same with the Earth-fixed position of the Sun, for models that need it.
    #[inline]
    pub(crate) fn density_with(&self, earth: &Earth, ellipsoid: &Ellipsoid, date: Epoch, p: Vector3, sun: impl Fn(&Ephemeris) -> Vector3, seasons: &mut msis::Seasons) -> f64 {
        match self {
            Self::HarrisPriester { ephemeris, exponent } => {
                let sun = sun(ephemeris);
                // far above there is no air, but a date without a Sun remains one
                if sun.x.is_nan() { f64::NAN } else { harris_priester::density(ellipsoid, *exponent, sun, p) }
            }
            Self::JacchiaBowman { version, ephemeris, activity } => {
                let Some(indices) = (match activity { Known::Table(t) => t.at(date).ok(), Known::Always(i) => Some(*i) }) else { return f64::NAN };
                jacchia_bowman(*version, &earth.utc, ellipsoid, date, p, sun(ephemeris), &indices)
            }
            Self::Dtm2000 { ephemeris, activity } => {
                let Some(indices) = (match activity { Known::Table(t) => t.for_dtm2000(&earth.utc, date).ok(), Known::Always(i) => Some(*i) }) else { return f64::NAN };
                dtm2000(&earth.utc, ellipsoid, date, p, sun(ephemeris), &indices, &mut seasons.dtm2000)
            }
            Self::Exponential { density, altitude, scale } => exponential(ellipsoid, *density, *altitude, *scale, p),
            Self::Nrlmsise00(activities) | Self::Nrlmsise00By(activities, _) => {
                let Ok(activity) = activities.at(&earth.utc, date) else { return f64::NAN };
                let day = seasons.day_of(earth, date);
                let g = ellipsoid.geodetic(p);
                let longitude = fast::to_degrees(g.longitude);
                let solar_time = date.since(day.midnight) / 3600.0 + longitude / 15.0;
                let mut place = msis::Place {
                    day_of_year: day.of_year, sec: day.sec,
                    latitude: fast::to_degrees(g.latitude), longitude,
                    solar_time: solar_time - 24.0 * (solar_time / 24.0).floor(), altitude: g.altitude / 1000.0,
                };
                let Self::Nrlmsise00By(_, settings) = self else { return msis::density(&place, &activity, seasons) };
                if let Some(ephemeris) = settings.sun {
                    let sun = sun(ephemeris);
                    place.solar_time = (PI + fast::atan2(sun.x * p.y - sun.y * p.x, sun.x * p.x + sun.y * p.y)) * 12.0 / PI;
                }
                let Ok(history) = (if settings.by_history() { activities.history(&earth.utc, date) } else { Ok([0.0; 7]) }) else { return f64::NAN };
                msis::density_by(&place, &activity, settings, &history, seasons)
            }
        }
    }
}

/// A day of UT1: its number in the year, its start, and the time in it that a clock shows (s).
struct Day { of_year: i32, midnight: Epoch, sec: f64 }

impl msis::Seasons {
    fn day_of(&mut self, earth: &Earth, date: Epoch) -> Day {
        let dut1 = |d| earth.eop.at(d).ut1_utc;
        let ut1 = Scale::Ut1(&earth.utc, &dut1);
        let now = ut1.to_date_time(date);
        let midnight = match self.midnight {
            Some((day, midnight)) if day == now.date => midnight,
            _ => ut1.to_epoch(&DateTime { date: now.date, hour: 0, minute: 0, second: TimeOffset::ZERO }),
        };
        self.midnight = Some((now.date, midnight));
        let in_day = TimeOffset::new((now.hour * 3600 + now.minute * 60) as i64, 0) + now.second;
        Day { of_year: now.date.day_of_year(), midnight, sec: in_day.to_f64() }
    }
}

/// Density by JB2006 or JB2008 at an Earth-fixed position, with that of the Sun; NaN below 90 km.
pub fn jacchia_bowman(version: jacchia_bowman::Version, utc: &Utc, ellipsoid: &Ellipsoid, date: Epoch, p: Vector3, sun: Vector3, indices: &jacchia_bowman::Indices) -> f64 {
    let now = Scale::Utc(utc).to_date_time(date);
    let in_day = TimeOffset::new((now.hour * 3600 + now.minute * 60) as i64, 0) + now.second;
    let sun = ellipsoid.geodetic(sun);
    jacchia_bowman::density(version, now.date.mjd() as f64 + in_day.to_f64() / JULIAN_DAY, (sun.longitude, sun.latitude), &ellipsoid.geodetic(p), indices)
}

/// Density at an Earth-fixed position that falls exponentially from `density` at `altitude`.
pub fn exponential(ellipsoid: &Ellipsoid, density: f64, altitude: f64, scale: f64, p: Vector3) -> f64 {
    density * fast::exp((altitude - ellipsoid.geodetic(p).altitude) / scale)
}

/// What DTM2000 needs for the day of a date.
fn season<'a>(season: &'a mut Option<dtm2000::Season>, utc: &Utc, date: Epoch) -> &'a dtm2000::Season {
    let today = Scale::Utc(utc).to_date_time(date).date;
    let day = today.j2000_day() - Date { year: today.year - 1, month: 12, day: 31 }.j2000_day();
    if season.as_ref().is_none_or(|s| s.day() != day) { *season = None; }
    season.get_or_insert_with(|| dtm2000::Season::new(day))
}

/// Density by DTM2000 at an Earth-fixed position, with that of the Sun; NaN below 120 km. `season` is kept between calls.
pub fn dtm2000(utc: &Utc, ellipsoid: &Ellipsoid, date: Epoch, p: Vector3, sun: Vector3, indices: &dtm2000::Indices, season: &mut Option<dtm2000::Season>) -> f64 {
    let season = self::season(season, utc, date);
    let hour_angle = std::f64::consts::PI + fast::atan2(sun.x * p.y - sun.y * p.x, sun.x * p.x + sun.y * p.y);
    dtm2000::density(season, &ellipsoid.geodetic(p), hour_angle, indices)
}

/// Velocity in GCRF of the air at an Earth-fixed position, with which it turns, past a satellite with the velocity `v`.
pub fn wind(fixed: Vector3, v: Vector3, spin: &Spin) -> Vector3 { spin.inverse().position_velocity(fixed, Vector3::ZERO).1 - v }

/// The same for a satellite in another frame, given the change from the Earth-fixed one with its rate. Orekit goes back along it to find where the satellite is.
pub(crate) fn wind_through(back: &Transform, p: Vector3, v: Vector3) -> Vector3 {
    let there = StaticTransform { translation: back.translation, rotation: back.spin.rotation }.inverse().position(p);
    back.position_velocity(there, Vector3::ZERO).1 - v
}

impl Drag<'_> {
    /// Acceleration for a GCRF state.
    pub fn acceleration(&self, date: Epoch, p: Vector3, v: Vector3, mass: f64, spin: &Spin, seasons: &mut msis::Seasons) -> Vector3 {
        let fixed = spin.position(p);
        self.push(self.density(date, fixed, spin, seasons), fixed, v, mass, spin)
    }

    /// Density at an Earth-fixed position, NaN where there is none.
    pub fn density(&self, date: Epoch, fixed: Vector3, spin: &Spin, seasons: &mut msis::Seasons) -> f64 {
        self.atmosphere.density_or_nan(self.earth, &self.ellipsoid, date, fixed, spin, seasons)
    }

    pub(crate) fn refuses(&self, date: Epoch, fixed: Vector3, spin: &Spin, seasons: &mut msis::Seasons) -> bool {
        self.atmosphere.refuses(self.earth, &self.ellipsoid, date, fixed, spin, seasons)
    }

    /// Acceleration for a known density, at an Earth-fixed position but with the velocity `v` in GCRF.
    pub fn push(&self, density: f64, fixed: Vector3, v: Vector3, mass: f64, spin: &Spin) -> Vector3 {
        self.pushed(density, wind(fixed, v, spin), mass)
    }

    /// The same for air that flows past like this.
    pub(crate) fn pushed(&self, density: f64, relative: Vector3, mass: f64) -> Vector3 {
        relative.scale(relative.norm() * density * (self.factor * self.coefficient) * self.area / (2.0 * mass))
    }
}
