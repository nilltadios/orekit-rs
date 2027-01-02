//! Laser ranging data in the consolidated laser ranging data format (CRD), versions 1 and 2: times of flight and what belongs to them.
use crate::ccsds::token::is_blank;
use crate::ephemeris::Fields;
use crate::errors::{Error, Orekit};
use crate::gnss::Lines;
use crate::math::fast::to_radians;
use crate::reading::Reading;
use crate::time::{Date, DateTime, Epoch, Scale, TimeOffset, Utc};

mod write;

/// A file of data.
#[derive(Clone, Debug, Default)]
pub struct Crd { pub comments: Vec<String>, pub passes: Vec<Pass> }

/// What a station measured of a satellite, from an H4 to an H8 record.
#[derive(Clone, Debug, Default)]
pub struct Pass {
    pub station: Station, pub target: Target, pub session: Session,
    pub prediction: Option<Prediction>,
    pub configuration: Vec<Configuration>,
    pub ranges: Vec<Range>,
    pub supplements: Vec<Supplement>,
    /// Sorted by date.
    pub weather: Vec<Weather>,
    pub angles: Vec<Angles>,
    pub calibrations: Vec<Calibration>,
    /// Those of 41 records.
    pub calibration_details: Vec<Calibration>,
    pub statistics: Vec<Statistics>,
}

/// H1 and H2 records.
#[derive(Clone, Debug, Default)]
pub struct Station {
    /// CRD, in the letters of the file.
    pub format: String,
    pub version: i32,
    /// Year, month, day and hour of production.
    pub production: [i32; 4],
    pub name: String,
    /// System identifier, number and occupancy, and time scale of the station.
    pub codes: [i32; 4],
    /// "na" in version 1.
    pub network: String,
}

/// H3 record.
#[derive(Clone, Debug, Default)]
pub struct Target { pub name: String, pub ilrs_id: String, pub sic: String, pub norad_id: String, pub time_scale: i32, pub class: i32, pub location: i32 }

/// H4 record.
#[derive(Clone, Debug, Default)]
pub struct Session {
    /// 0: full rate, 1: normal points, 2: sampled engineering data.
    pub data: i32,
    pub start: Option<Epoch>,
    /// The date of the last range if the file does not say.
    pub end: Option<Epoch>,
    pub release: i32,
    /// Whether the ranges are corrected for refraction, the centre of mass, the received amplitude, the delay of the station and of the transponder.
    pub corrected: [bool; 5],
    /// 0: none, 1: one way, 2: two ways, 3: received only, 4: mixed.
    pub range: i32,
    pub quality: i32,
}

/// H5 record.
#[derive(Clone, Debug)]
pub struct Prediction { pub kind: i32, pub year: i32, pub date: String, pub provider: String, pub sequence: i32 }

/// A C0 to C7 record with its values in the order of the file, in SI units except where the format has units of its own.
#[derive(Clone, Debug)]
pub struct Configuration { pub kind: u8, pub id: String, pub values: Vec<Value> }

#[derive(Clone, Debug, PartialEq)]
pub enum Value { Text(String), List(Vec<String>), Number(f64), Whole(i32) }

/// A 10 or an 11 record. The system is the identifier of a C0 record.
#[derive(Clone, Debug)]
pub struct Range { pub date: Epoch, pub time_of_flight: f64, pub event: i32, pub system: String, pub detail: Detail }

#[derive(Clone, Copy, Debug)]
pub enum Detail {
    /// Filter flag, detector channel, stop number, amplitudes received and sent (-1 if not known).
    Full { filter: i32, channel: i32, stop: i32, amplitudes: [i32; 2] },
    /// Normal point: length (s), number of ranges, root mean square (s), skew, kurtosis, peak less mean (s), return rate, channel and signal to noise ratio.
    Normal { window: f64, count: i32, rms: f64, skew: f64, kurtosis: f64, peak: f64, rate: f64, channel: i32, signal_to_noise: f64 },
}

/// 12 record: corrections for refraction (s) and the centre of mass (m), filter, time bias (s) and range rate.
#[derive(Clone, Debug)]
pub struct Supplement { pub date: Epoch, pub system: String, pub values: [f64; 5] }

/// 20 record: pressure (bar), temperature (K), humidity (%) and where they come from.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Weather { pub date: Epoch, pub pressure: f64, pub temperature: f64, pub humidity: f64, pub origin: i32 }

/// 30 record: azimuth, elevation (rad) and their rates.
#[derive(Clone, Copy, Debug)]
pub struct Angles { pub date: Epoch, pub azimuth: f64, pub elevation: f64, pub direction: i32, pub origin: i32, pub refraction_corrected: bool, pub rates: [f64; 2] }

/// 40 or 41 record: points recorded and used, distance (m), system delay, its shift and root mean square (s), skew, kurtosis, peak less mean (s), kinds of
/// calibration and shift, detector channel, span and return rate.
#[derive(Clone, Debug)]
pub struct Calibration { pub date: Epoch, pub data: i32, pub system: String, pub points: [i32; 2], pub values: [f64; 7], pub kinds: [i32; 3], pub span: i32, pub rate: f64 }

/// 50 record: root mean square (s), skew, kurtosis, peak less mean (s) and quality.
#[derive(Clone, Debug)]
pub struct Statistics { pub system: String, pub values: [f64; 4], pub quality: i32 }

const PICO: f64 = 1.0e-12;
/// Kinds of the values of C0 to C7 records after the identifier: text, comma-separated list, the rest of the line, number with a factor, the same with -1 for "not known", whole
/// number with its default, whole number, whether it is 1, or something only in version 2.
#[derive(Clone, Copy)]
enum Kind { T, L, R, N(f64), M(f64), I(i32), W, B, T2, N2(f64) }
use Kind::*;
#[rustfmt::skip]
const CONFIGURATIONS: [&[Kind]; 8] = [
    // system: wavelength (m) is before the identifier, then the identifiers of its components
    &[R],
    // laser: type, wavelength (m), fire rate (Hz), pulse energy (mJ) and width (ps), divergence (arc seconds), pulses in the train
    &[T, N(1.0e-9), N(1.0), N(1.0), N(1.0), N(1.0), I(1)],
    // detector: type, wavelength (m), efficiency (%), voltage (V), dark count (Hz), type and width (ps) of the pulse, spectral filter (m), its transmission (%), spatial filter (arc seconds),
    // signal processing, gain, bandwidth (Hz) and use of the amplifier
    &[T, N(1.0e-9), M(1.0), M(1.0), M(1.0e3), T, M(1.0), N(1.0e-9), N(1.0), N(1.0), T, N2(1.0), N2(1.0e3), T2],
    // timing: time source, frequency source, timer, its serial number, epoch delay correction (s)
    &[T, T, T, T, N(1.0e-6)],
    // transponder: offset from UTC (s) and drift (1e-15) of the station and the satellite, reference time (s), corrections applied to either clock, whether time is simplified
    &[N(1.0e-9), N(1.0), N(1.0e-9), N(1.0), N(1.0), W, W, B],
    // software: for tracking and processing, with their versions
    &[L, L, L, L],
    // weather: maker, model and serial number of the sensors of pressure, temperature and humidity
    &[T, T, T, T, T, T, T, T, T],
    // calibration target: name, distance (m), its error (m), other delays (m), pulse energy (mJ), software and its version
    &[T, N(1.0), N(1.0e-3), N(1.0), N(1.0), T, T],
];

/// Records allowed after each kind: "C*" stands for all C records, "9*" for those from 90 to 99. The others are like 20, and `00` can be followed by any.
const ORDER: [(&str, &str); 11] = [
    ("H1", "H2"), ("H2", "H3 C*"), ("H3", "H4 C*"), ("H4", "H5 C* 10 11 12 20 21 30 40 41 42 50 60 9*"), ("H5", "C* 10 11 12 20 21 30 40 41 42 50 60 9*"),
    ("C1", "C2 C3 C4 C5 C6 C7 10 11 20 30 40 50 60"), ("C*", "H3 H4 H5 C* 10 11 12 20 21 30 40 41 42 50 60 9*"),
    ("10", "H8 10 12 20 21 30 40 41 42 50 60 9*"), ("11", "H8 11 12 20 21 30 40 41 42 50 60 9*"), ("12", "H8 10 11 12 20 30 40 50 60"), ("H8", "H1 H4 H9")];
const DATA: &str = "H8 10 11 12 20 21 30 40 41 42 50 60 9*";
const ALL: &str = "H1 H2 H3 H4 H5 H8 H9 C* 10 11 12 20 21 30 40 41 42 50 60 9*";

impl Crd {
    /// Reads a file. Orekit skips lines of an unknown kind or in the wrong place; here they are errors.
    pub fn parse(text: &str, utc: &Utc) -> Result<Self, Error> {
        let mut crd = Self::default();
        let mut pass = Pass::default();
        let mut day = Date::from_j2000_day(0);
        let (mut allowed, mut how, mut lines) = ("H1", Reading::strict(), 0);
        for (i, raw) in Lines(text).enumerate() {
            lines = i + 1;
            if raw.trim_matches(is_blank).is_empty() { continue; }
            // Orekit replaces every word that starts with "na", not only "na" (F98 in docs/UPSTREAM-FINDINGS.md)
            let line = raw.replace(" na", " NaN").replace(" -na", " NaN");
            let fields = Fields::of(&line);
            let kind = line.get(..2).unwrap_or("").to_ascii_uppercase();
            if fields.words[0].len() != 2 || !line.starts_with(fields.words[0]) || kind != "00" && !allowed.split(' ').any(|a| is(&kind, a)) { return Err(Error::damaged(format!("line {lines}: an unknown record, or one in the wrong place: {raw}"))); }
            crd.record(&mut pass, &mut day, &kind, &fields, &line, utc, &mut how).ok_or_else(|| fields.error(&mut how, lines, &line))?;
            if kind == "H9" { return Ok(crd); }
            allowed = if kind == "00" { ALL } else { ORDER.iter().find(|o| is(&kind, o.0)).map_or(DATA, |o| o.1) };
        }
        Err(Error::new(Orekit::CrdUnexpectedEndOfFile, [lines.into()]))
    }

    #[allow(clippy::too_many_arguments)]
    fn record(&mut self, pass: &mut Pass, day: &mut Date, kind: &str, f: &Fields, line: &str, utc: &Utc, how: &mut Reading) -> Option<()> {
        let new = pass.station.version == 2;
        let later = |i: usize| if new { f.number(i) } else { Some(f64::NAN) };
        let text = |i: usize| f.text(i).map(String::from);
        let start = pass.session.start;
        // read after all the other values, like in Orekit
        let mut date = |seconds: f64| {
            let date = how.part(time(*day, seconds, utc))?;
            let Some(start) = start else { return how.fail_unchecked("a time without the start of the pass") };
            // after midnight
            Some(if date.since(start) < -36000.0 { date.shifted(86400.0) } else { date })
        };
        match kind {
            "00" => self.comments.push(line[2..].trim_matches(|c| c <= ' ').to_string()),
            "H1" => {
                let format = f.text(1)?;
                pass.station.version = f.whole(2)?;
                if !format.eq_ignore_ascii_case("CRD") { return how.fail(Error::new(Orekit::UnexpectedFormatForIlrsFile, ["CRD".into(), format.into()])); }
                pass.station.format = format.into();
                for (i, p) in pass.station.production.iter_mut().enumerate().take(3) { *p = f.whole(3 + i)?; }
                how.part(Date::new(pass.station.production[0].clamp(-9999, 9999), pass.station.production[1], pass.station.production[2]))?;
                pass.station.production[3] = f.whole(6)?;
            }
            "H2" => {
                pass.station.name = text(1)?;
                for (i, c) in pass.station.codes.iter_mut().enumerate() { *c = f.whole(2 + i)?; }
                pass.station.network = if new { text(6)? } else { "na".into() };
            }
            "H3" => pass.target = Target { name: text(1)?, ilrs_id: text(2)?, sic: text(3)?, norad_id: text(4)?, time_scale: f.whole(5)?, class: f.whole(6)?,
                location: if new { maybe(f, 7, -1)? } else { pass.target.location } },
            "H4" => {
                let data = f.whole(1)?;
                let six = |first: usize| { let mut n = [0; 6]; for (i, n) in n.iter_mut().enumerate() { *n = f.whole(first + i)?; } Some(n) };
                let mut date = |[year, month, day, hour, minute, second]: [i32; 6]| {
                    if year.abs() > 9999 { return how.fail(Error::refused(format!("the year {year}"))); }
                    Some(Scale::Utc(utc).to_epoch(&how.part(DateTime::new(year, month, day, hour, minute, second as f64))?))
                };
                let n = six(2)?;
                let start = Some(date(n)?);
                *day = Date { year: n[0], month: n[1], day: n[2] };
                let n = six(8)?;
                let end = if n[1] == -1 { None } else { Some(date(n)?) };
                let release = f.whole(14)?;
                let mut corrected = [false; 5];
                for (i, c) in corrected.iter_mut().enumerate() { *c = f.whole(15 + i)? == 1; }
                let range = f.whole(20)?;
                if !(0..=4).contains(&range) { return how.fail(Error::new(Orekit::InvalidRangeIndicatorInCrdFile, [range.into()])); }
                pass.session = Session { data, start, end, release, corrected, range, quality: f.whole(21)? };
            }
            "H5" => pass.prediction = Some(Prediction { kind: f.whole(1)?, year: f.whole(2)?, date: text(3)?, provider: text(4)?, sequence: f.whole(5)? }),
            "H8" => {
                if pass.session.end.is_none() {
                    let Some(last) = pass.ranges.last() else { return how.fail_unchecked("a pass without an end and without ranges") };
                    pass.session.end = Some(last.date);
                }
                let next = Pass { station: pass.station.clone(), target: pass.target.clone(), ..Pass::default() };
                self.passes.push(std::mem::replace(pass, next));
                *day = Date::from_j2000_day(0);
            }
            "10" => {
                let (seconds, time_of_flight, system, event) = (f.number(1)?, f.number(2)?, text(3)?, f.whole(4)?);
                let detail = Detail::Full { filter: f.whole(5)?, channel: f.whole(6)?, stop: f.whole(7)?, amplitudes: [maybe(f, 8, -1)?, if new { maybe(f, 9, -1)? } else { -1 }] };
                pass.ranges.push(Range { date: date(seconds)?, time_of_flight, event, system, detail });
            }
            "11" => {
                let known = |x: f64, none: f64| if x == none { f64::NAN } else { x };
                let (seconds, time_of_flight, system, event) = (f.number(1)?, f.number(2)?, text(3)?, f.whole(4)?);
                let detail = Detail::Normal { window: f.number(5)?, count: f.whole(6)?, rms: known(f.number(7)? * PICO, -PICO), skew: f.number(8)?, kurtosis: f.number(9)?,
                    peak: f.number(10)? * PICO, rate: known(f.number(11)?, -1.0), channel: f.whole(12)?, signal_to_noise: later(13)? };
                pass.ranges.push(Range { date: date(seconds)?, time_of_flight, event, system, detail });
            }
            "12" => {
                let (seconds, system) = (f.number(1)?, text(2)?);
                let values = [f.number(3)? * PICO, f.number(4)?, f.number(5)?, f.number(6)?, later(7)?];
                pass.supplements.push(Supplement { date: date(seconds)?, system, values });
            }
            "20" => {
                let seconds = f.number(1)?;
                let weather = Weather { pressure: f.number(2)? * 1.0e-3, temperature: f.number(3)?, humidity: f.number(4)?, origin: f.whole(5)?, date: date(seconds)? };
                // of several at the same date, the first counts
                if let Err(i) = pass.weather.binary_search_by(|w| w.date.cmp(&weather.date)) { pass.weather.insert(i, weather); }
            }
            "30" => {
                let seconds = f.number(1)?;
                pass.angles.push(Angles { azimuth: to_radians(f.number(2)?), elevation: to_radians(f.number(3)?), direction: f.whole(4)?, origin: f.whole(5)?,
                    refraction_corrected: f.whole(6)? == 1, rates: [to_radians(later(7)?), to_radians(later(8)?)], date: date(seconds)? });
            }
            "40" | "41" => {
                let (seconds, data, system, points, known) = (f.number(1)?, f.whole(2)?, text(3)?, [maybe(f, 4, -1)?, maybe(f, 5, -1)?], f.number(6)?);
                let mut values = [if known == -1.0 { f64::NAN } else { known }; 7];
                for (i, unit) in [PICO, PICO, PICO, 1.0, 1.0, PICO].into_iter().enumerate() { values[1 + i] = f.number(7 + i)? * unit; }
                let kinds = [f.whole(13)?, f.whole(14)?, f.whole(15)?];
                let span = if !new { 0 } else if kind == "40" { maybe(f, 16, -1)? } else { f.whole(16)? };
                let calibration = Calibration { data, system, points, values, kinds, span, rate: later(17)?, date: date(seconds)? };
                if kind == "40" { &mut pass.calibrations } else { &mut pass.calibration_details }.push(calibration);
            }
            "50" => {
                let peak = || Some(if f.text(5)?.contains('*') { f64::NAN } else { f.number(5)? * PICO });
                pass.statistics.push(Statistics { system: text(1)?, values: [f.number(2)? * PICO, f.number(3)?, f.number(4)?, peak()?], quality: f.whole(6)? });
            }
            _ if kind.starts_with('C') => pass.configuration.push(Configuration::read(kind.as_bytes()[1] - b'0', f, new)?),
            // other records are skipped, as in Orekit
            _ => {}
        }
        Some(())
    }
}

/// Whether a kind of record is the one named, or one of those that `C*` or `9*` stand for.
fn is(kind: &str, name: &str) -> bool {
    let digit = kind.as_bytes().get(1).copied().unwrap_or(0);
    kind == name || name.strip_suffix('*').is_some_and(|n| kind.starts_with(n) && (b'0'..=if n == "C" { b'7' } else { b'9' }).contains(&digit))
}

/// A single CRD weather reader. Orekit keeps the pair of records used for the last interpolation.
pub struct Meteo<'a> { records: &'a [Weather], next: Option<usize> }

impl Meteo<'_> {
    /// Weather at a date, linear between records and constant outside their span.
    pub fn at(&mut self, date: Epoch) -> Option<Weather> {
        let (first, last) = (self.records.first()?, self.records.last()?);
        if date.since(first.date) <= 0.0 { self.next = None; return Some(*first); }
        if date.since(last.date) > 0.0 { self.next = None; return Some(*last); }
        // The upper endpoint belongs to the cached pair. Missing values matter even with zero weight.
        let i = self.next.filter(|&i| date.since(self.records[i - 1].date) > 0.0 && date.since(self.records[i].date) <= 0.0)
            .unwrap_or_else(|| self.records.partition_point(|w| w.date <= date).min(self.records.len() - 1));
        // the only record, infinitely far away like the date
        if i == 0 { return Some(*first); }
        self.next = Some(i);
        let (a, b) = (&self.records[i - 1], &self.records[i]);
        let dt = b.date.since(a.date);
        let (before, after) = (b.date.since(date) / dt, date.since(a.date) / dt);
        let between = |x: f64, y: f64| x * before + y * after;
        Some(Weather { date, pressure: between(a.pressure, b.pressure), temperature: between(a.temperature, b.temperature), humidity: between(a.humidity, b.humidity), origin: 0 })
    }
}

impl Pass {
    /// As with one call to CRDDataBlock.getMeteoData. Keep this reader for a series of dates.
    pub fn meteo(&self) -> Meteo<'_> { Meteo { records: &self.weather, next: None } }

    /// Weather at a date using a fresh reader.
    pub fn weather_at(&self, date: Epoch) -> Option<Weather> { self.meteo().at(date) }

    /// The configuration record with an identifier; the last one if there are several.
    pub fn configuration(&self, id: &str) -> Option<&Configuration> { self.configuration.iter().rev().find(|c| c.id == id) }

    /// All configuration records that count, sorted by their identifiers.
    pub fn configurations(&self) -> Vec<&Configuration> {
        let mut all: Vec<_> = self.configuration.iter().filter(|c| self.configuration(&c.id).is_some_and(|last| std::ptr::eq(last, *c))).collect();
        all.sort_by(|a, b| a.id.cmp(&b.id));
        all
    }

    /// The record of a system, by its identifier or the first one.
    pub fn system(&self, id: Option<&str>) -> Option<&Configuration> {
        match id { Some(id) => self.configuration(id), None => self.configuration.iter().find(|c| c.kind == 0) }.filter(|c| c.kind == 0)
    }

    /// The first component of a system that has a record of this kind.
    pub fn component(&self, system: &Configuration, kind: u8) -> Option<&Configuration> {
        let Some(Value::List(components)) = system.values.get(1) else { return None };
        components.iter().filter_map(|id| self.configuration(id)).find(|c| c.kind == kind)
    }

    /// The first statistics of a system, or of all; the case of its identifier does not matter.
    pub fn statistics_of(&self, system: Option<&str>) -> Option<&Statistics> { self.statistics.iter().find(|s| system.is_none_or(|id| s.system.eq_ignore_ascii_case(id))) }

    /// The calibrations of a system, or of the first one, without or with details.
    pub fn calibrations_of(&self, system: Option<&str>, details: bool) -> Option<Vec<&Calibration>> {
        let id = match system { Some(id) => id, None => &self.system(None)?.id };
        Some(if details { &self.calibration_details } else { &self.calibrations }.iter().filter(|c| c.system.eq_ignore_ascii_case(id)).collect())
    }

    /// Wavelength (m) of a range, from the record of its system.
    pub fn wavelength(&self, range: &Range) -> Option<f64> {
        match self.configuration(&range.system)? { Configuration { kind: 0, values, .. } => match values[0] { Value::Number(x) => Some(x), _ => None }, _ => None }
    }
}

impl Configuration {
    fn read(kind: u8, f: &Fields, new: bool) -> Option<Self> {
        let mut values = Vec::new();
        if kind == 0 { values.push(Value::Number(f.number(2)? * 1.0e-9)); }
        let id = if kind == 0 { 3 } else { 2 };
        let name = f.text(id)?.to_string();
        for (i, sort) in CONFIGURATIONS[kind as usize].iter().enumerate() {
            let i = id + 1 + i;
            values.push(match *sort {
                T2 | N2(_) if !new => if matches!(sort, T2) { Value::Text("na".into()) } else { Value::Number(f64::NAN) },
                T | T2 => Value::Text(f.text(i)?.into()),
                L => { let mut parts: Vec<String> = f.text(i)?.split(',').map(String::from).collect(); while parts.len() > 1 && parts.last().is_some_and(String::is_empty) { parts.pop(); } Value::List(parts) }
                R => Value::List(f.words.get(i..).unwrap_or(&[]).iter().map(|s| s.to_string()).collect()),
                N(unit) | N2(unit) => Value::Number(f.number(i)? * unit),
                M(unit) => { let x = f.number(i)? * unit; Value::Number(if x == -unit { f64::NAN } else { x }) }
                I(default) => Value::Whole(maybe(f, i, default)?),
                W => Value::Whole(f.whole(i)?),
                B => Value::Whole((f.whole(i)? == 1) as i32),
            });
        }
        // the serial number of the timer
        if let (3, Some(Value::Text(t))) = (kind, values.get_mut(3)) && t.eq_ignore_ascii_case("NaN") { *t = "na".into(); }
        Some(Self { kind, id: name, values })
    }
}

/// A whole number that may be missing.
fn maybe(f: &Fields, i: usize, default: i32) -> Option<i32> { if f.text(i)?.eq_ignore_ascii_case("NaN") { Some(default) } else { f.whole(i) } }

/// A time (s) of a day in UTC; from 86400 on, it is in a leap second.
fn time(date: Date, seconds: f64, utc: &Utc) -> Result<Epoch, Error> {
    let t = TimeOffset::from_f64(seconds);
    if !t.is_finite() || !(0..86401).contains(&t.seconds) { return Err(Error::new(Orekit::OutOfRangeSecondsNumberDetail, [t.to_f64().into(), 0.into(), 86401.into()])); }
    let s = t.seconds.min(86399) as i32;
    let second = TimeOffset { seconds: t.seconds - (s - s % 60) as i64, ..t };
    Ok(Scale::Utc(utc).to_epoch(&DateTime { date, hour: s / 3600, minute: s / 60 % 60, second }))
}

#[cfg(test)]
mod tests {
    use super::*;

    const FILE: &str = "\
H1 CRD 2 2018 2 1 18
H2 TEST 7090 5 13 4 ILRS
H3 lageos2 9207002 5986 22195 0 1 1
H4 1 2018 2 1 23 14 58 -1 -1 -1 -1 -1 -1 0 0 0 0 1 0 2 0
H5 1 18 020100 esa 5321
C0 0 532.000 std ml1 mcp
C1 0 ml1 Nd-Yag 1064.00 5.00 100.0 100.0 na 1
11 86399.5 0.044 std 2 120.0 18 94.0 0.1 -0.9 -1.0 6.0 0 na
20 86300.0 801.80 282.10 39 1
20 100.0 801.90 282.30 41 1
11 60.25 0.045 std 2 120.0 7 -1 0.1 -0.9 -1.0 -1 0 5.5
00 a comment
H8
H9
";

    fn utc() -> Utc { Utc::parse_tai_utc_dat(" 1972 JAN  1 =JD 2441317.5  TAI-UTC=  10.0       S + (MJD - 41317.) X 0.0      S").unwrap() }

    #[test]
    fn reads_a_pass_over_midnight() {
        let crd = Crd::parse(FILE, &utc()).unwrap();
        let [pass] = &crd.passes[..] else { panic!() };
        assert_eq!(pass.station.name, "TEST");
        assert_eq!(crd.comments, ["a comment"]);
        let [a, b] = &pass.ranges[..] else { panic!() };
        assert_eq!(b.date.since(a.date), 60.75);
        assert_eq!(pass.session.end, Some(b.date));
        assert!((pass.wavelength(a).unwrap() - 532e-9).abs() < 1e-20);
        assert!(matches!((a.detail, b.detail), (Detail::Normal { rate: 6.0, count: 18, .. }, Detail::Normal { rms, rate, .. }) if rms.is_nan() && rate.is_nan()));
        let between = pass.weather_at(a.date.shifted(0.5)).unwrap();
        assert!((between.temperature - 282.2).abs() < 1e-12 && between.humidity == 40.0);
        assert_eq!(pass.weather_at(a.date.shifted(-1e4)), Some(pass.weather[0]));
        assert_eq!(pass.weather_at(Epoch::PAST_INFINITY), Some(pass.weather[0]));
        assert_eq!(pass.weather_at(Epoch::FUTURE_INFINITY), Some(*pass.weather.last().unwrap()));
        let mut inf = pass.clone();
        inf.weather = vec![Weather { date: Epoch::FUTURE_INFINITY, ..pass.weather[0] }];
        assert_eq!(inf.weather_at(Epoch::FUTURE_INFINITY), Some(inf.weather[0]));
        inf.weather = vec![Weather { date: Epoch::PAST_INFINITY, ..pass.weather[0] }];
        assert_eq!(inf.weather_at(Epoch::PAST_INFINITY), Some(inf.weather[0]));
    }

    #[test]
    fn humidity_at_a_shared_endpoint() {
        let mut crd = Crd::parse(FILE, &utc()).unwrap();
        let pass = &mut crd.passes[0];
        pass.weather[0].humidity = f64::NAN;
        let last = pass.weather[1];
        let date = last.date.shifted(-10.0);
        pass.weather.insert(1, Weather { date, humidity: 80.0, ..last });
        let mut reader = pass.meteo();
        assert!(reader.at(date.shifted(-5.0)).unwrap().humidity.is_nan());
        assert!(reader.at(date).unwrap().humidity.is_nan());
        assert_eq!(pass.weather_at(date).unwrap().humidity, 80.0);
        assert_eq!(reader.at(date.shifted(5.0)).unwrap().humidity, 60.5);
        assert_eq!(reader.at(date).unwrap().humidity, 80.0);
    }

    #[test]
    fn written_records_are_read_again() {
        let text = Crd::parse(FILE, &utc()).unwrap().write(&utc()).unwrap();
        assert!(text.contains("C0 0 532.000 std ml1 mcp\n") || text.contains("C0 0    532.000 std ml1 mcp\n"), "{text}");
        assert!(text.contains("\nH4  1 2018 02 01 23 14 58") || text.contains("\nH4 1 2018 02 01 23 14 58"), "{text}");
        let again = Crd::parse(&text, &utc()).unwrap();
        assert_eq!(again.write(&utc()).unwrap(), text);
        assert_eq!(again.passes[0].ranges[1].date, Crd::parse(FILE, &utc()).unwrap().passes[0].ranges[1].date);
    }

    #[test]
    fn damage_is_an_error() {
        assert!(Crd::parse(FILE.strip_suffix("H9\n").unwrap(), &utc()).is_err());
        assert!(Crd::parse(&FILE.replace("H3 ", "20 "), &utc()).is_err());
        // any cut or changed byte gives an error or a result, without a panic
        for i in 0..FILE.len() {
            let mut text = FILE.to_string();
            text.truncate(i);
            let _ = Crd::parse(&text, &utc());
            for c in ['9', ' ', '-', 'é'] {
                let mut text = FILE.to_string();
                text.replace_range(i..=i, &c.to_string());
                let _ = Crd::parse(&text, &utc());
            }
        }
    }
}
