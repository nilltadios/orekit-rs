//! The time systems of messages.
use super::block::Block;
use super::token::{read_number, Outcome, Token};
use crate::frames::Earth;
use std::cell::Cell;
use crate::time::{Date, DateTime, Epoch, Scale, TimeOffset, Utc};

/// What the dates of messages need. For the usual time systems the leap seconds are enough: a `&Utc` can stand for this.
#[derive(Clone, Copy)]
pub struct Times<'u> {
    pub utc: &'u Utc,
    /// For dates in UT1 and GMST. As in Orekit, it is to have tides.
    pub earth: Option<&'u Earth>,
    /// The date of the mission from which MET, MRT and SCLK count, and every date that is given as a number of seconds. OCM and ACM have their own one, and TDM and CDM none.
    pub mission: Option<Epoch>,
    pub units: Units,
    /// Looks at the parts of a message before they are read, for instance to repair a message with known mistakes.
    pub filter: Option<Filter<'u>>,
    /// Gravitational parameters (m³/s²) of bodies, NaN for one that is not known. If neither an OPM, OMM or OCM nor the caller gives one, that of its center counts. Orekit takes it from its
    /// planetary ephemerides, which is `&|body| constants.gm(body)` here.
    pub gm: Option<&'u dyn Fn(crate::bodies::Center) -> f64>,
}

/// Which units count where a message gives them.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub enum Units {
    /// Those of the standard, whatever the message says.
    Standard,
    /// Those of the message, if they measure the same.
    #[default]
    Given,
    /// Others than those of the standard are errors.
    Strict,
}

/// Is given a part of a message, and gives what is to be read instead of it to the function: nothing, itself, or others.
pub type Filter<'u> = &'u dyn Fn(&Token, &mut dyn FnMut(&Token) -> Outcome) -> Outcome;

impl Times<'_> {
    /// The gravitational parameter of the center of an orbit, NaN if it is not known.
    pub(super) fn center_gm(&self, metadata: &Block) -> f64 { self.gm.zip(metadata.center("CENTER_NAME").and_then(|c| c.body())).map_or(f64::NAN, |(gm, body)| gm(body)) }
}

impl<'u> From<&'u Utc> for Times<'u> {
    fn from(utc: &'u Utc) -> Self { Self { utc, earth: None, mission: None, units: Units::default(), filter: None, gm: None } }
}

impl<'u> From<&'u Earth> for Times<'u> {
    fn from(earth: &'u Earth) -> Self { Self { earth: Some(earth), ..(&earth.utc).into() } }
}

/// Where something in the token being read is noted that is wrong, but that Orekit reads; `None` if it is an error, as when reading strictly.
pub type Odd<'u> = Option<&'u Cell<&'static str>>;

/// The dates of a message that is read.
#[derive(Clone, Copy)]
pub struct Reads<'u> { pub times: Times<'u>, pub odd: Odd<'u> }

impl<'u> Reads<'u> {
    pub fn clock(&self, system: &str, origin: Option<Epoch>, counter: Counter) -> Outcome<Clock<'u>> { Ok(Clock { odd: self.odd, ..self.times.clock(system, origin, counter)? }) }

    /// Notes what is wrong with the token but read by Orekit, or stops there.
    pub fn odd(&self, what: &'static str) -> Outcome {
        self.odd.ok_or(what)?.set(what);
        Ok(())
    }

    /// The date of something that has none, which is `null` in Orekit.
    pub fn dateless(&self, what: &'static str) -> Outcome<Epoch> { self.odd(what).map(|_| Epoch(TimeOffset::NAN)) }

    /// The date at a number of seconds from another one.
    pub fn after(&self, origin: Epoch, seconds: &str) -> Outcome<Epoch> { after(origin, read_number(seconds)?, self.odd) }
}

/// Orekit takes a date that is not a number from seconds that are none.
fn after(origin: Epoch, seconds: f64, odd: Odd) -> Outcome<Epoch> {
    if !seconds.is_nan() { return Ok(origin.shifted(seconds)); }
    odd.ok_or("a time that is NaN is not supported")?.set("a time that is not a number");
    Ok(Epoch(TimeOffset::NAN))
}

const NAMES: [&str; 12] = ["UTC", "TAI", "GPS", "TT", "TDB", "TCB", "TCG", "UT1", "GMST", "MET", "MRT", "SCLK"];

pub fn read_time_system(name: &str) -> Outcome<&'static str> { NAMES.into_iter().find(|s| *s == name).ok_or_else(|| format!("unknown time system {name}")) }

/// The clock of a satellite: what it shows at a date, and how fast it runs besides one second per second.
#[derive(Clone, Copy)]
pub struct Counter { pub start: f64, pub drift: f64 }

impl Counter {
    /// One that shows the seconds since its origin.
    pub const PLAIN: Self = Self { start: 0.0, drift: 0.0 };
}

/// Reads and writes dates in one time system.
#[derive(Clone, Copy)]
pub struct Clock<'u> { scale: TimeScale<'u>, origin: Option<Epoch>, odd: Odd<'u> }

#[derive(Clone, Copy)]
enum TimeScale<'u> {
    Known(Scale<'u>),
    Ut1(&'u Earth),
    Gmst(&'u Earth),
    /// It shows UTC at its origin, together with its count.
    Satellite { utc: &'u Utc, origin: Epoch, counter: Counter },
}

impl<'u> Times<'u> {
    /// The clock of a time system by its name. `origin` is the date from which it counts, and `counter` what SCLK shows there.
    pub fn clock(&self, system: &str, origin: Option<Epoch>, counter: Counter) -> Outcome<Clock<'u>> {
        let earth = || self.earth.ok_or_else(|| format!("dates in {system} need Earth orientation data"));
        let satellite = |counter| match origin {
            Some(origin) => Ok(TimeScale::Satellite { utc: self.utc, origin, counter }),
            None => Err(format!("dates in {system} need the date from which it counts")),
        };
        let scale = match system {
            "UT1" => TimeScale::Ut1(earth()?),
            "GMST" => TimeScale::Gmst(earth()?),
            "SCLK" => satellite(counter)?,
            "MET" | "MRT" => satellite(Counter::PLAIN)?,
            "GPS" => TimeScale::Known(Scale::Gps),
            "TAI" => TimeScale::Known(Scale::Tai),
            "TCB" => TimeScale::Known(Scale::Tcb),
            "TDB" => TimeScale::Known(Scale::Tdb),
            "TCG" => TimeScale::Known(Scale::Tcg),
            "TT" => TimeScale::Known(Scale::Tt),
            _ => TimeScale::Known(Scale::Utc(self.utc)),
        };
        Ok(Clock { scale, origin, odd: None })
    }
}

impl<'u> Clock<'u> {
    /// The usual clock of a message until it names another one.
    pub fn utc(utc: &'u Utc) -> Self { Self { scale: TimeScale::Known(Scale::Utc(utc)), origin: None, odd: None } }

    /// A date as a message has it: calendar and time of the day, or, if the time system has an origin, a number of seconds.
    pub fn read(&self, text: &str) -> Outcome<Epoch> {
        if let Some(origin) = self.origin && !text.contains('T') { return self.count(origin, text); }
        let (date, from_utc) = DateTime::parse(text).ok_or_else(|| format!("wrong date {text}"))?;
        Ok(self.with(|scale| scale.to_epoch_from(&date, from_utc)).unwrap_or_else(|(utc, origin, counter)| {
            let naive = Scale::Tai.to_epoch_from(&date, from_utc);
            let first = Scale::Utc(utc).to_date_time(origin);
            let seconds = |t: &DateTime, from_utc: i32| TimeOffset::new(60 * (t.minute - from_utc) as i64 + 3600 * t.hour as i64, 0) + t.second;
            let days = (date.date.j2000_day() as i64 - first.date.j2000_day() as i64) * 86400;
            let shown = days as f64 + (seconds(&date, from_utc) - seconds(&first, 0)).to_f64();
            let since = (shown - counter.start) / (1.0 + counter.drift);
            naive.shifted_exact(-(utc.offset_from_tai(origin) + TimeOffset::from_f64(counter.start) + TimeOffset::from_f64(counter.drift * since)))
        }))
    }

    fn count(&self, origin: Epoch, text: &str) -> Outcome<Epoch> {
        let seconds = read_number(text)?;
        after(origin, if let TimeScale::Satellite { counter, .. } = self.scale { (seconds - counter.start) / (1.0 + counter.drift) } else { seconds }, self.odd)
    }

    /// Calendar and time of the day of a date; for one that is not a number, that of a day without seconds, as Orekit has it.
    pub fn components(&self, date: Epoch) -> DateTime {
        if date.0.is_nan() { return DateTime { date: Date::from_j2000_day(0), hour: 0, minute: 0, second: TimeOffset::NAN }; }
        self.with(|scale| scale.to_date_time(date)).unwrap_or_else(|(utc, origin, counter)| {
            let offset = utc.offset_from_tai(origin) + TimeOffset::from_f64(counter.start) + TimeOffset::from_f64(counter.drift * date.since(origin));
            Scale::Tai.to_date_time(date.shifted_exact(offset))
        })
    }

    /// Seconds from the origin, as numbers stand for dates in what Orekit writes, whatever a satellite's clock shows.
    pub fn since_origin(&self, date: Epoch) -> Option<f64> { self.origin.map(|o| date.since(o)) }

    /// What the clock of a satellite shows, and seconds from the origin in all other time systems.
    pub fn shown(&self, date: Epoch) -> Option<f64> {
        if let TimeScale::Satellite { origin, counter, .. } = self.scale { Some(counter.start + (1.0 + counter.drift) * date.since(origin)) } else { self.since_origin(date) }
    }

    /// Uses the scale, or gives what the clock of a satellite needs.
    fn with<T>(&self, ask: impl FnOnce(Scale) -> T) -> Result<T, (&'u Utc, Epoch, Counter)> {
        Ok(match self.scale {
            TimeScale::Known(scale) => ask(scale),
            TimeScale::Ut1(earth) => ask(Scale::Ut1(&earth.utc, &|d| earth.eop.at(d).ut1_utc)),
            TimeScale::Gmst(earth) => ask(Scale::Gmst(&earth.utc, &|d| earth.eop.at(d).ut1_utc)),
            TimeScale::Satellite { utc, origin, counter } => return Err((utc, origin, counter)),
        })
    }
}
