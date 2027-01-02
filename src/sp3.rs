//! Precise GNSS orbits and clocks from SP3 files (versions a to d).
use crate::ephemeris::{enough, missed, window};
use crate::errors::{Error, Orekit, Part};
use crate::gnss::{header::{as_java, plain}, scanned, scanned_integer, Lines};
use crate::math::fast::rint;
use crate::math::hermite::Hermite;
use crate::reading::Reading;
use crate::time::{Date, DateTime, Epoch, Scale, TimeOffset, Utc};
use std::ops::Range;

mod moved;
mod splice;
mod write;
pub use moved::{frame_name, nsgf_v00};

/// Values that stand for a missing clock.
const NO_CLOCK: f64 = 999999.999999;
/// Seconds per second in the unit of the file.
const CLOCK_RATE: f64 = 1.0e-10;
/// Stands for an accuracy that is not given.
const UNKNOWN: i16 = i16::MIN;
/// Stands for the accuracy of a satellite that is not in a file.
const NO_SATELLITE: i16 = i16::MAX;
/// Most samples used for one interpolation.
pub(crate) const MAX_SAMPLES: usize = 16;

pub struct Sp3 {
    /// Frame named in the file, such as IGS20.
    pub frame: String,
    pub satellites: Vec<Satellite>,
    /// Seconds between epochs.
    pub interval: f64,
    has_velocity: bool,
    header: Header,
}

/// What the header says beside the frame and the interval.
#[derive(Clone, Debug)]
pub struct Header {
    /// From a to d.
    pub version: char,
    /// Kinds of observations, with plus signs between them.
    pub data_used: String,
    pub orbit_type: String,
    pub agency: String,
    /// The first date: week and seconds of GPS, and modified Julian day with its fraction.
    pub week: i32,
    pub seconds_of_week: f64,
    pub mjd: i32,
    pub day_fraction: f64,
    /// Number of dates with data.
    pub epochs: usize,
    pub first: Epoch,
    /// Letter of the satellite system, M for several, L for low orbits, and ? if it is not known.
    pub kind: char,
    pub time_system: String,
    /// Exponents for each satellite, of base 2.
    accuracies: Vec<i16>,
    /// Bases of the accuracies of positions and clocks.
    pub bases: [f64; 2],
    /// Other bases of files that were joined.
    more_bases: Vec<[f64; 2]>,
    pub comments: Vec<String>,
}

/// How the orbits were found. Names that mean the same are the same type.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum OrbitType { /** Fitted to observations. */ Fit, /** Predicted or extrapolated. */ Extrapolated, /** Broadcast. */ Broadcast, /** Fitted after a Helmert transformation. */ Helmert, Other }

pub struct Satellite {
    pub id: String,
    samples: Vec<Sample>,
    quality: Vec<Quality>,
    /// Accuracies of position (m) and velocity (m/s) after a change of frame, which turns them like vectors; empty without one.
    turned: Vec<[[f64; 3]; 2]>,
    /// Stretches without a gap longer than the interval.
    pub(crate) segments: Vec<Range<usize>>,
}

/// Position (m) and clock offset (s), then their rates.
#[derive(Clone)]
struct Sample { date: Epoch, value: [f64; 4], rate: [f64; 4] }

/// Accuracies of position, clock and their rates as exponents, and flags: clock event, clock predicted, manoeuvre, orbit predicted. The bases are those of
/// the header, or with a number above zero others.
#[derive(Clone, Copy)]
struct Quality { accuracies: [i16; 8], flags: u8, bases: u8 }

impl Default for Quality { fn default() -> Self { Self { accuracies: [UNKNOWN; 8], flags: 0, bases: 0 } } }

/// Interpolated Earth-fixed position (m) and clock offset (s, NaN if unknown), then their first derivatives and the
/// acceleration.
#[repr(C)]
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Sp3State { pub position: [f64; 3], pub clock: f64, pub velocity: [f64; 3], pub clock_rate: f64, pub acceleration: [f64; 3] }

impl Sp3 {
    /// Reads a file with the checks of Orekit's reader. Refused are also files without dates, and velocities in a file that should have none.
    pub fn parse(text: &str, utc: &Utc) -> Result<Self, Error> {
        let mut reader = Reader {
            file: Self { frame: String::new(), satellites: Vec::new(), interval: 0.0, has_velocity: false, header: Header::new() },
            clock: Clock { utc, name: None }, first: None, most: 0, date: Epoch(TimeOffset::ZERO), expected: None, next: 0, latest: None, dates: Vec::new(),
        };
        let mut how = Reading::strict();
        let mut last = None;
        for (i, line) in Lines(text).enumerate() {
            how.at(i + 1);
            let read = Kind::of(line).filter(|k| k.follows(last)).and_then(|kind| { last = Some(kind); reader.line(kind, &plain(line), line, &mut how) });
            if read.is_none() { return Err(how.error(i + 1, line)); }
            if last == Some(Kind::End) { break; }
        }
        if last.is_none() { return Err(Error::unchecked("an empty SP3 file")); }
        let Reader { file, dates, expected, .. } = reader;
        file.validate(true, dates)?;
        if expected.is_none() || file.header.epochs == 0 { return Err(Error::refused("an SP3 file without dates")); }
        Ok(file)
    }

    /// How many satellites it has, without those that the header names again.
    fn different(&self) -> usize { self.satellites.iter().map(|s| &s.id).collect::<std::collections::BTreeSet<_>>().len() }

    /// What Orekit asks of a file when it has read it or before it writes it, given the dates that have data.
    fn validate(&self, parsing: bool, mut dates: Vec<Epoch>) -> Result<(), Error> {
        let h = &self.header;
        let mut accurate = false;
        for s in &self.satellites {
            let mut last = h.first;
            for sample in &s.samples {
                let steps = sample.date.since(last) / self.interval;
                if (steps - rint(steps)).abs() > 0.001 { return Err(Error::new(Orekit::InconsistentSamplingDate, [last.shifted(rint(steps) * self.interval).into(), sample.date.into()])); }
                last = sample.date;
            }
            accurate |= s.quality.iter().any(|q| q.accuracies.iter().any(|a| *a != UNKNOWN));
        }
        let new = h.version == 'd';
        let most = if new { 999 } else if parsing { 99 } else { 85 };
        // one that the header names twice counts once
        if self.satellites.len() > most {
            let found = self.different();
            if found > most { return Err(Error::new(Orekit::Sp3TooManySatellitesForVersion, [h.version.into(), most.into(), found.into(), Part::File])); }
        }
        if !('a'..='d').contains(&h.version) { return Err(Error::new(Orekit::Sp3UnsupportedVersion, [h.version.into()])); }
        let invalid = |name: &str, value: Part| Err(Error::new(Orekit::Sp3InvalidHeaderEntry, [name.into(), value, Part::File, h.version.into()]));
        for (base, name) in h.bases.into_iter().zip(["pos/vel accuracy base", "clock accuracy base"]) {
            if if h.version == 'a' { base != 0.0 } else { accurate && base <= 0.0 } { return invalid(name, base.into()); }
        }
        let too_long = |c: &&String| c.encode_utf16().count() > if new { 77 } else { 57 };
        if !new && (h.comments.len() != 4 || h.comments.iter().any(|c| too_long(&c))) { return invalid("comments", "/* \u{2026}".into()); }
        if let Some(c) = h.comments.iter().find(too_long) { return invalid("comments", c.as_str().into()); }
        dates.sort();
        dates.dedup();
        if dates.len() != h.epochs { return Err(Error::new(Orekit::Sp3NumberOfEpochMismatch, [dates.len().into(), Part::File, h.epochs.into()])); }
        Ok(())
    }

    pub fn header(&self) -> &Header { &self.header }

    /// Whether the file has velocities.
    pub fn has_velocity(&self) -> bool { self.has_velocity }

    /// Accuracy of the orbit of a satellite (m); 0 if it is not given.
    pub fn accuracy(&self, satellite: usize) -> f64 { write::step(2.0, self.header.accuracies.get(satellite).copied().unwrap_or(UNKNOWN), 1.0e-3) }

    fn find(&self, id: &str, guess: usize) -> Option<usize> {
        let id = id.trim();
        if self.satellites.get(guess).is_some_and(|s| s.id == id) { return Some(guess); }
        self.satellites.iter().position(|s| s.id == id)
    }

    /// Interpolates with the `samples` nearest points (Orekit uses 7 by default). An error outside the data, in a gap, or
    /// where a stretch has too few points.
    pub fn state(&self, satellite: usize, date: Epoch, samples: usize) -> Result<Sp3State, Error> {
        let s = self.satellites.get(satellite).ok_or_else(|| Error::unchecked("no such satellite"))?;
        let Some(first) = s.segments.first() else { return Err(Orekit::NotEnoughPropagators.into()) };
        let all = &s.samples[s.segments.iter().rev().find(|r| s.samples[r.start].date <= date).unwrap_or(first).clone()];
        enough(all.len(), samples as i64)?;
        if samples > MAX_SAMPLES { return Err(Error::refused(format!("interpolation through {samples} points is not supported"))); }
        let points = window(all, samples, date, |p| p.date).ok_or_else(|| missed(all, samples, date, |p| p.date))?;
        #[cfg(target_arch = "x86_64")]
        if crate::math::lanes::has_avx2() {
            #[target_feature(enable = "avx2")]
            fn avx2(points: &[Sample], date: Epoch, rates: bool) -> Sp3State { interpolate(points, date, rates) }
            // SAFETY: AVX2 was detected
            return Ok(unsafe { avx2(points, date, self.has_velocity) });
        }
        Ok(interpolate(points, date, self.has_velocity))
    }
}

#[inline(always)]
fn interpolate(points: &[Sample], date: Epoch, rates: bool) -> Sp3State {
    let mut h = Hermite::<{ 2 * MAX_SAMPLES }, 4>::new();
    for p in points { h.add(p.date.since(date), &[p.value, p.rate][..1 + rates as usize]); }
    let [[x, y, z, clock], [vx, vy, vz, clock_rate], [ax, ay, az, _]] = h.at_zero::<3>();
    Sp3State { position: [x, y, z], clock, velocity: [vx, vy, vz], clock_rate, acceleration: [ax, ay, az] }
}

impl Header {
    pub fn orbit_type(&self) -> OrbitType {
        match self.orbit_type.trim().to_uppercase().as_str() { "FIT" | "EST" | "BHN" => OrbitType::Fit, "EXT" | "PRO" => OrbitType::Extrapolated, "BCT" => OrbitType::Broadcast, "HLM" => OrbitType::Helmert, _ => OrbitType::Other }
    }

    fn new() -> Self {
        let text = String::new;
        Self { version: 'd', data_used: text(), orbit_type: text(), agency: text(), week: 0, seconds_of_week: 0.0, mjd: 0, day_fraction: 0.0, epochs: 0, first: Epoch(TimeOffset::ZERO),
            kind: '?', time_system: text(), accuracies: Vec::new(), bases: [0.0; 2], more_bases: Vec::new(), comments: Vec::new() }
    }
}

impl Satellite {
    /// First and last date.
    pub fn span(&self) -> Option<(Epoch, Epoch)> { Some((self.samples.first()?.date, self.samples.last()?.date)) }

    fn add(&mut self, sample: Sample, quality: Quality, interval: f64) {
        let n = self.samples.len();
        match (self.samples.last(), self.segments.last_mut()) {
            (Some(last), Some(segment)) if sample.date.since(last.date) <= interval => segment.end = n + 1,
            _ => self.segments.push(n..n + 1),
        }
        self.samples.push(sample);
        self.quality.push(quality);
    }
}

/// The kinds of lines.
#[derive(Clone, Copy, PartialEq)]
enum Kind { Version, Start, Satellites, Accuracies, System, Bases, Parameters, Comment, Epoch, Position, Correlation, Velocity, VelocityCorrelation, End }

impl Kind {
    fn of(line: &str) -> Option<Self> {
        Some(match line.as_bytes() {
            [b'#', b'#', ..] => Self::Start,
            [b'#', b'a'..=b'z', ..] => Self::Version,
            [b'+', b' ', ..] => Self::Satellites,
            [b'+', b'+', ..] => Self::Accuracies,
            [b'%', b'c', ..] => Self::System,
            [b'%', b'f', ..] => Self::Bases,
            [b'%', b'i', ..] => Self::Parameters,
            [] | [b'/', b'*', ..] | [b'%', b'/', b'*', ..] => Self::Comment,
            [b'*', b' ', ..] => Self::Epoch,
            [b'P', ..] => Self::Position,
            [b'V', ..] => Self::Velocity,
            [b'E', b'P', ..] => Self::Correlation,
            [b'E', b'V', ..] => Self::VelocityCorrelation,
            [b'e' | b'E', b'o' | b'O', b'f' | b'F', rest @ ..] if rest.iter().all(|b| matches!(b, b' ' | b'\t' | 11 | 12)) => Self::End,
            _ => return None,
        })
    }

    /// Whether such a line may come after the last one.
    fn follows(self, last: Option<Self>) -> bool {
        use Kind::*;
        let Some(last) = last else { return self == Version };
        match last {
            Version => self == Start,
            Start => self == Satellites,
            Satellites => matches!(self, Satellites | Accuracies),
            Accuracies => matches!(self, Accuracies | System),
            System => matches!(self, System | Bases),
            Bases => matches!(self, Bases | Parameters),
            Parameters => matches!(self, Parameters | Comment),
            Comment => matches!(self, Comment | Epoch),
            Epoch => self == Position,
            Position => matches!(self, Epoch | Position | Correlation | Velocity | End),
            Correlation => matches!(self, Epoch | Position | Velocity | End),
            Velocity => matches!(self, Epoch | Position | VelocityCorrelation | End),
            VelocityCorrelation => matches!(self, Epoch | Position | End),
            End => false,
        }
    }
}

/// What has been read so far.
struct Reader<'a> {
    file: Sp3,
    clock: Clock<'a>,
    /// The date of the first line, whose time system comes later.
    first: Option<DateTime>,
    /// Number of satellites that the file should have.
    most: i32,
    date: Epoch, expected: Option<Epoch>,
    /// Satellites come in the same order at every epoch, so this one after the last is looked at first.
    next: usize,
    /// The last position, if it is one.
    latest: Option<(Sample, Quality)>,
    /// Dates with data.
    dates: Vec<Epoch>,
}

/// The next word as a number of Java's `Scanner`, which has errors of its own.
fn next<'a, T>(words: &mut impl Iterator<Item = &'a str>, number: impl Fn(&str) -> Option<T>, how: &mut Reading) -> Option<T> { words.next().and_then(number).or_else(|| how.fail_unchecked(NO_NUMBER)) }
const NO_NUMBER: &str = "a word that is missing, or that is not a number";

fn exponent(text: &str, how: &mut Reading) -> Option<i16> {
    let n: i32 = text.parse().ok()?;
    i16::try_from(n).ok().filter(|&n| n != UNKNOWN && n != NO_SATELLITE).or_else(|| how.fail(Error::refused("an accuracy beyond all reason")))
}

impl Reader<'_> {
    /// Reads a line, given with other characters in place of those that are not ASCII, and as it is. `None` if it is not as it should be, or for an error that is left.
    fn line(&mut self, kind: Kind, line: &str, raw: &str, how: &mut Reading) -> Option<()> {
        let file = &mut self.file;
        match kind {
            Kind::Version => {
                let mut words = raw[1..].split_ascii_whitespace();
                let word = words.next()?;
                file.has_velocity = word.get(1..2)? == "V";
                let year = word.get(2..)?.parse().ok()?;
                let mut n = [0; 4];
                for n in &mut n { *n = next(&mut words, scanned_integer, how)?; }
                let second = next(&mut words, scanned, how)?;
                self.first = Some(how.part(DateTime::new(year, n[0], n[1], n[2], n[3], second))?);
                let epochs = next(&mut words, scanned_integer, how)?;
                let h = &mut file.header;
                h.version = word.chars().next()?;
                let used = next(&mut words, |w| Some(w.trim_end_matches('+').to_string()), how)?;
                if let Some(wrong) = used.split('+').find(|w| !used.is_empty() && !USED.contains(w)) { return how.fail(Error::new(Orekit::Sp3InvalidHeaderEntry, ["data used".into(), wrong.into(), Part::File, h.version.into()])); }
                h.data_used = used;
                file.frame = next(&mut words, |w| Some(w.to_string()), how)?;
                h.orbit_type = next(&mut words, |w| Some(w.to_string()), how)?;
                h.agency = words.next().unwrap_or("").to_string();
                h.epochs = match usize::try_from(epochs) { Ok(n) => n, Err(_) => return how.fail(Error::refused("a negative number of dates")) };
            }
            Kind::Start => {
                let mut words = raw[2..].split_ascii_whitespace();
                let h = &mut file.header;
                h.week = next(&mut words, scanned_integer, how)?;
                h.seconds_of_week = next(&mut words, scanned, how)?;
                file.interval = next(&mut words, scanned, how)?;
                h.mjd = next(&mut words, scanned_integer, how)?;
                h.day_fraction = next(&mut words, scanned, how)?;
            }
            Kind::Satellites => {
                if self.most == 0 { self.most = line.get(3..6)?.trim_matches(blank).parse().ok()?; }
                // each line goes on from the number of different satellites so far
                let known = file.different();
                for id in columns(line).take((self.most as i64 - known as i64).max(0) as usize) {
                    if !id.is_empty() { file.satellites.push(Satellite { id: id.into(), samples: Vec::new(), quality: Vec::new(), turned: Vec::new(), segments: Vec::new() }); }
                }
            }
            Kind::Accuracies => {
                let accuracies = &mut file.header.accuracies;
                for text in columns(line) {
                    if accuracies.len() as i64 >= self.most as i64 { break; }
                    if text.is_empty() { continue; }
                    let accuracy = exponent(text, how)?;
                    if accuracies.len() >= file.satellites.len() { return how.fail_unchecked("more accuracies than satellites"); }
                    accuracies.push(accuracy);
                }
            }
            Kind::System => if self.expected.is_none() {
                let kind = line.get(3..5)?.trim_matches(blank).to_ascii_uppercase();
                let name = line.get(9..12)?.trim_matches(blank);
                self.clock.name = Some(if name.eq_ignore_ascii_case("ccc") { "GPS" } else { name }.into());
                let first = how.part(self.clock.scale().map(|s| s.epoch(&self.first.unwrap_or(DateTime { date: Date::from_j2000_day(0), hour: 0, minute: 0, second: TimeOffset::ZERO }))))?;
                self.expected = Some(first);
                let h = &mut file.header;
                h.first = first;
                h.kind = if kind.len() == 1 && "GMRLESICJ".contains(&kind) { kind.as_bytes()[0] as char } else { '?' };
                h.time_system = self.clock.name.clone()?;
            },
            Kind::Bases => for (base, text) in file.header.bases.iter_mut().zip([line.get(3..13), line.get(14..26)]) {
                let x = as_java(text?)?;
                if x != 0.0 { *base = x; }
            },
            Kind::Parameters | Kind::Correlation | Kind::VelocityCorrelation | Kind::End => {}
            Kind::Comment => file.header.comments.push(raw.split_once('*').map_or(raw, |c| c.1).trim_matches(blank).into()),
            Kind::Epoch => {
                let mut words = raw[1..].split_ascii_whitespace();
                let mut n = [0; 5];
                for n in &mut n { *n = next(&mut words, scanned_integer, how)?; }
                let second = next(&mut words, scanned, how)?;
                let date = self.clock.nearest((n, second), self.expected?, 0.01 * file.interval);
                self.date = how.part(date)?;
                self.expected = Some(self.date.shifted(file.interval));
                self.latest = None;
                self.next = 0;
            }
            Kind::Position => {
                self.latest = None;
                let Some(k) = file.find(line.get(1..4)?, self.next) else { return Some(()) };
                self.next = k + 1;
                let value = row(line, 1000.0, 1.0e-6)?;
                if value[..3].iter().map(|x| x * x).sum::<f64>() > 0.0 {
                    let sample = Sample { date: self.date, value, rate: [0.0; 4] };
                    let mut quality = Quality { flags: flags(line), ..Quality::default() };
                    accuracies(line, &mut quality.accuracies[..4], how)?;
                    if file.has_velocity { self.latest = Some((sample, quality)); } else { file.satellites[k].add(sample, quality, file.interval); self.dates.dated(self.date); }
                }
            }
            Kind::Velocity => {
                let Some(k) = file.find(line.get(1..4)?, self.next.saturating_sub(1)) else { return Some(()) };
                let Some((mut sample, mut quality)) = self.latest.clone() else { return Some(()) };
                sample.rate = row(line, 0.1, CLOCK_RATE)?;
                accuracies(line, &mut quality.accuracies[4..], how)?;
                file.satellites[k].add(sample, quality, file.interval);
                self.dates.dated(self.date);
            }
        }
        Some(())
    }
}

/// What the kinds of observations can be.
const USED: [&str; 15] = ["u", "du", "s", "ds", "d", "dd", "U", "dU", "S", "dS", "D", "dD", "SLR", "mixed", "ORBIT"];

fn blank(c: char) -> bool { c <= ' ' }

/// Three columns each, from the tenth on.
fn columns(line: &str) -> impl Iterator<Item = &str> { (9..line.len().saturating_sub(2)).step_by(3).map(|k| line[k..k + 3].trim_matches(blank)) }

/// Three coordinates and a clock value from fixed columns.
fn row(line: &str, unit: f64, clock_unit: f64) -> Option<[f64; 4]> {
    let number = |a: usize, b: usize| as_java(line.get(a..b)?);
    let clock = if line.trim_end_matches(blank).len() <= 46 { NO_CLOCK } else { number(46, 60)? };
    let clock = if (clock - NO_CLOCK).abs() < 1.0e-6 { f64::NAN } else { clock * clock_unit };
    Some([number(4, 18)? * unit, number(18, 32)? * unit, number(32, 46)? * unit, clock])
}

/// Accuracies of the coordinates, if all three are given, and of the clock.
fn accuracies(line: &str, all: &mut [i16], how: &mut Reading) -> Option<()> {
    let text = |a: usize, b: usize| line.get(a..b).map_or("", |t| t.trim_matches(blank));
    let place = if line.len() < 69 { [""; 3] } else { [text(61, 63), text(64, 66), text(67, 69)] };
    if place.iter().all(|t| !t.is_empty()) { for (a, t) in all.iter_mut().zip(place) { *a = exponent(t, how)?; } }
    let clock = text(70, 73);
    if !clock.is_empty() { all[3] = exponent(clock, how)?; }
    Some(())
}

fn flags(line: &str) -> u8 {
    [(74, b'E'), (75, b'P'), (78, b'M'), (79, b'P')].iter().enumerate().map(|(i, (column, letter))| ((line.as_bytes().get(*column) == Some(letter)) as u8) << i).sum()
}

/// Year, month, day, hour, minute as written, and seconds.
pub(crate) type Calendar = ([i32; 5], f64);

trait Dates { fn dated(&mut self, date: Epoch); }

impl Dates for Vec<Epoch> {
    /// Adds a date if it is not the last one.
    fn dated(&mut self, date: Epoch) { if self.last() != Some(&date) { self.push(date); } }
}

/// The file's time system.
pub(crate) struct Clock<'a> { pub utc: &'a Utc, pub name: Option<String> }

/// A time scale, and what is to be added to get times in it (s).
pub(crate) struct Shifted<'a>(Scale<'a>, i64);

impl Shifted<'_> {
    /// The date and time of day in it.
    pub fn reading(&self, date: Epoch) -> DateTime { self.0.to_date_time(date.shifted_exact(TimeOffset::new(-self.1, 0))) }

    pub fn epoch(&self, t: &DateTime) -> Epoch { self.0.to_epoch(t).shifted_exact(TimeOffset::new(self.1, 0)) }
}

impl Clock<'_> {
    pub fn scale(&self) -> Result<Shifted<'_>, Error> {
        let name = self.name.as_deref().unwrap_or("");
        Ok(match name {
            "GPS" | "GAL" | "QZS" | "IRN" | "LCL" => Shifted(Scale::Gps, 0),
            "BDT" => Shifted(Scale::Beidou, 0),
            "TAI" => Shifted(Scale::Tai, 0),
            "UTC" | "GMT" => Shifted(Scale::Utc(self.utc), 0),
            // Moscow time
            "GLO" => Shifted(Scale::Utc(self.utc), -10800),
            _ => return Err(Error::new(Orekit::UnknownTimeSystem, [name.into()])),
        })
    }

    pub fn epoch(&self, ([year, month, day, hour, minute], second): Calendar) -> Result<Epoch, Error> { Ok(self.scale()?.epoch(&DateTime::new(year, month, day, hour, minute, second)?)) }

    /// The date as the file has it, with the seconds rounded to eight decimals.
    fn calendar(&self, date: Epoch) -> Result<Calendar, Error> {
        let t = self.scale()?.reading(date).rounded_up(60, 8);
        Ok(([t.date.year, t.date.month, t.date.day, t.hour, t.minute], t.second.to_f64()))
    }

    /// Some files write 60 seconds, 60 minutes or 24 hours, and day 0 for the day before the first one: takes the reading that fits the expected date, else the
    /// one written.
    fn nearest(&self, written: Calendar, expected: Epoch, tolerance: f64) -> Result<Epoch, Error> {
        let ([year, month, day, mut hour, mut minute], mut second) = written;
        let scale = self.scale()?;
        let mut date = if day == 0 { Date::from_j2000_day(Date::new(year, month, 1)?.j2000_day() - 1) } else { Date::new(year, month, day)? };
        let mut found = None;
        let mut try_date = |date: Date, hour: i32, minute: i32, second: f64| {
            if !(0..24).contains(&hour) || !(0..60).contains(&minute) || !(0.0..62.0).contains(&second) { return; }
            let d = scale.epoch(&DateTime { date, hour, minute, second: TimeOffset::from_f64(second) });
            if d.since(expected).abs() < tolerance { found = Some(d); }
        };
        if second >= 60.0 { second -= 60.0; try_date(date, hour, minute, second); minute += 1; }
        if minute > 59 { minute = 0; try_date(date, hour, minute, second); hour += 1; }
        if hour > 23 {
            hour = 0;
            try_date(date, hour, minute, second);
            date = Date::from_j2000_day(date.j2000_day() + 1);
        }
        try_date(date, hour, minute, second);
        match found { Some(date) => Ok(date), None => self.epoch(written) }
    }
}
