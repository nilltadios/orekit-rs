//! Precise GNSS orbits and clocks from SP3 files (versions a to d).
use crate::ephemeris::window;
use crate::math::hermite::Hermite;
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
    /// Reads a file. Truncated files are rejected; other header errors are checked less strictly than in Orekit.
    pub fn parse(text: &str, utc: &Utc) -> Result<Self, String> {
        let mut file = Self { frame: String::new(), satellites: Vec::new(), interval: 0.0, has_velocity: false, header: Header::new() };
        let mut clock = Clock { utc, name: None, first: None };
        let (mut date, mut expected, mut count) = (None, None, 0);
        let (mut epochs, mut announced) = (0, 0);
        // satellites come in the same order at every epoch, so look at the one after the last first
        let (mut next, mut pending) = (0, None);
        for (i, line) in text.lines().enumerate() {
            let read = (|| {
                match line.as_bytes() {
                    [b'#', b'#', ..] => {
                        let words: Vec<_> = line[2..].split_whitespace().collect();
                        file.interval = words.get(2)?.parse().ok()?;
                        let h = &mut file.header;
                        (h.week, h.seconds_of_week, h.mjd, h.day_fraction) = (words[0].parse().ok()?, words[1].parse().ok()?, words.get(3)?.parse().ok()?, words.get(4)?.parse().ok()?);
                    }
                    [b'#', ..] => {
                        file.has_velocity = line.get(2..3)? == "V";
                        clock.first = Some(calendar(line.get(3..)?)?);
                        let words: Vec<_> = line[3..].split_whitespace().skip(6).collect();
                        announced = words.first()?.parse().ok()?;
                        file.frame = words.get(2)?.to_string();
                        let h = &mut file.header;
                        (h.version, h.epochs, h.data_used) = (line[1..].chars().next()?.to_ascii_lowercase(), announced, words[1].trim_end_matches('+').into());
                        (h.orbit_type, h.agency) = (words.get(3)?.to_string(), words.get(4).unwrap_or(&"").to_string());
                    }
                    [b'+', b' ', ..] => {
                        if count == 0 { count = line.get(3..6)?.trim().parse().ok()?; }
                        for id in (9..line.len().saturating_sub(2)).step_by(3).map(|k| &line[k..k + 3]).take(count - file.satellites.len()) {
                            if !id.trim().is_empty() { file.satellites.push(Satellite { id: id.trim().into(), samples: Vec::new(), quality: Vec::new(), turned: Vec::new(), segments: Vec::new() }); }
                        }
                    }
                    [b'+', b'+', ..] => {
                        let accuracies = &mut file.header.accuracies;
                        for text in (9..line.len().saturating_sub(2)).step_by(3).map(|k| line.get(k..k + 3).map(str::trim)) {
                            if accuracies.len() < count && !text?.is_empty() { accuracies.push(text?.parse().ok()?); }
                        }
                    }
                    [b'%', b'c', ..] => if clock.name.is_none() {
                        let name = line.get(9..12)?.trim();
                        clock.name = Some(if name.eq_ignore_ascii_case("ccc") { "GPS" } else { name }.into());
                        let first = clock.epoch(clock.first?)?;
                        expected = Some(first);
                        let kind = line.get(3..5)?.trim().to_ascii_uppercase();
                        let kind = if kind.len() == 1 && "GMRLESICJ".contains(&kind) { kind.as_bytes()[0] as char } else { '?' };
                        file.header = Header { first, kind, time_system: clock.name.clone()?, ..std::mem::replace(&mut file.header, Header::new()) };
                    },
                    [b'%', b'f', ..] => for (base, text) in file.header.bases.iter_mut().zip([line.get(3..13)?, line.get(14..26)?]) {
                        let x: f64 = text.trim().parse().ok()?;
                        if x != 0.0 { *base = x; }
                    },
                    [] | [b'/', b'*', ..] | [b'%', b'/', b'*', ..] => if date.is_none() {
                        file.header.comments.push(line.split_once('*').map_or(line, |c| c.1).trim_matches(|c| c <= ' ').into());
                    },
                    [b'*', ..] => {
                        let d = clock.nearest(calendar(&line[1..])?, expected?, 0.01 * file.interval)?;
                        (date, expected, pending) = (Some(d), Some(d.shifted(file.interval)), None);
                        next = 0;
                        epochs += 1;
                    }
                    [b'P', ..] => {
                        pending = None;
                        let Some(k) = file.find(line.get(1..4)?, next) else { return Some(()) };
                        next = k + 1;
                        let value = row(line, 1000.0, 1.0e-6)?;
                        if value[..3].iter().map(|x| x * x).sum::<f64>() > 0.0 {
                            let sample = Sample { date: date?, value, rate: [0.0; 4] };
                            let mut quality = Quality { flags: flags(line), ..Quality::default() };
                            accuracies(line, &mut quality.accuracies[..4])?;
                            if file.has_velocity { pending = Some((k, sample, quality)); } else { file.satellites[k].add(sample, quality, file.interval); }
                        }
                    }
                    [b'V', ..] => if let Some((k, mut sample, mut quality)) = pending.take() && file.satellites[k].id == line.get(1..4)?.trim() {
                        sample.rate = row(line, 0.1, CLOCK_RATE)?;
                        accuracies(line, &mut quality.accuracies[4..])?;
                        file.satellites[k].add(sample, quality, file.interval);
                    },
                    _ => {}
                }
                Some(())
            })();
            if read.is_none() { return Err(format!("cannot read SP3 line {}: {line}", i + 1)); }
            if line.get(..3).is_some_and(|s| s.eq_ignore_ascii_case("eof")) { break; }
        }
        if epochs == 0 || epochs != announced { return Err(format!("{epochs} epochs in the SP3 file instead of {announced}")); }
        Ok(file)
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

    /// Interpolates with the `samples` nearest points (Orekit uses 7 by default). None outside the data, in a gap, or
    /// where a stretch has too few points.
    pub fn state(&self, satellite: usize, date: Epoch, samples: usize) -> Option<Sp3State> {
        let s = self.satellites.get(satellite)?;
        if samples == 0 || samples > MAX_SAMPLES { return None; }
        let points = s.segments.iter().rev().map(|r| &s.samples[r.clone()]).find(|p| p[0].date <= date)?;
        let points = window(points, samples, date, |p| p.date)?;
        #[cfg(target_arch = "x86_64")]
        if crate::math::lanes::has_avx2() {
            #[target_feature(enable = "avx2")]
            fn avx2(points: &[Sample], date: Epoch, rates: bool) -> Sp3State { interpolate(points, date, rates) }
            // SAFETY: AVX2 was detected
            return Some(unsafe { avx2(points, date, self.has_velocity) });
        }
        Some(interpolate(points, date, self.has_velocity))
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

/// Three coordinates and a clock value from fixed columns.
fn row(line: &str, unit: f64, clock_unit: f64) -> Option<[f64; 4]> {
    let number = |a: usize, b: usize| line.get(a..b)?.trim().parse::<f64>().ok();
    let clock = if line.trim_end().len() <= 46 { NO_CLOCK } else { number(46, 60)? };
    let clock = if (clock - NO_CLOCK).abs() < 1.0e-6 { f64::NAN } else { clock * clock_unit };
    Some([number(4, 18)? * unit, number(18, 32)? * unit, number(32, 46)? * unit, clock])
}

/// Accuracies of the coordinates, if all three are given, and of the clock.
fn accuracies(line: &str, all: &mut [i16]) -> Option<()> {
    let text = |a: usize, b: usize| line.as_bytes().get(a..b).map_or("", |t| std::str::from_utf8(t).unwrap_or("?").trim());
    let place = if line.len() < 69 { [""; 3] } else { [text(61, 63), text(64, 66), text(67, 69)] };
    if place.iter().all(|t| !t.is_empty()) { for (a, t) in all.iter_mut().zip(place) { *a = t.parse().ok()?; } }
    let clock = text(70, 73);
    if !clock.is_empty() { all[3] = clock.parse().ok()?; }
    Some(())
}

fn flags(line: &str) -> u8 {
    [(74, b'E'), (75, b'P'), (78, b'M'), (79, b'P')].iter().enumerate().map(|(i, (column, letter))| ((line.as_bytes().get(*column) == Some(letter)) as u8) << i).sum()
}

/// Year, month, day, hour, minute as written, and seconds.
pub(crate) type Calendar = ([i32; 5], f64);

fn calendar(text: &str) -> Option<Calendar> {
    let mut words = text.split_whitespace();
    let mut fields = [0; 5];
    for f in &mut fields { *f = words.next()?.parse().ok()?; }
    Some((fields, words.next()?.parse().ok()?))
}

/// The file's time system.
pub(crate) struct Clock<'a> { pub utc: &'a Utc, pub name: Option<String>, pub first: Option<Calendar> }

impl Clock<'_> {
    /// The scale and what is to be added to get times in it.
    pub fn scale(&self) -> Option<(Scale<'_>, i64)> {
        Some(match self.name.as_deref()? {
            "GPS" | "GAL" | "QZS" | "IRN" | "LCL" => (Scale::Gps, 0),
            "BDT" => (Scale::Beidou, 0),
            "TAI" => (Scale::Tai, 0),
            "UTC" | "GMT" => (Scale::Utc(self.utc), 0),
            // Moscow time
            "GLO" => (Scale::Utc(self.utc), -10800),
            _ => return None,
        })
    }

    pub fn epoch(&self, ([year, month, day, hour, minute], second): Calendar) -> Option<Epoch> {
        let (scale, offset) = self.scale()?;
        if !(0..24).contains(&hour) || !(0..60).contains(&minute) || !(0.0..61.0).contains(&second) { return None; }
        let date = if day == 0 { Date::from_j2000_day(Date::new(year, month, 1).ok()?.j2000_day() - 1) } else { Date::new(year, month, day).ok()? };
        let epoch = scale.to_epoch(&DateTime { date, hour, minute, second: TimeOffset::from_f64(second) });
        Some(epoch.shifted_exact(TimeOffset::new(offset, 0)))
    }

    /// The date as the file has it, with the seconds rounded to eight decimals.
    fn calendar(&self, date: Epoch) -> Result<Calendar, String> {
        let (scale, offset) = self.scale().ok_or("unknown time system")?;
        let t = scale.to_date_time(date.shifted_exact(TimeOffset::new(-offset, 0))).rounded_up(60, 8);
        Ok(([t.date.year, t.date.month, t.date.day, t.hour, t.minute], t.second.to_f64()))
    }

    /// Some files write 60 seconds, 60 minutes or 24 hours: takes the reading that fits the expected date, else the
    /// one written.
    fn nearest(&self, written: Calendar, expected: Epoch, tolerance: f64) -> Option<Epoch> {
        let ([year, month, day, mut hour, mut minute], mut second) = written;
        let mut found = None;
        let mut try_date = |c: Calendar| if let Some(d) = self.epoch(c) && d.since(expected).abs() < tolerance { found = Some(d) };
        let mut date = [year, month, day];
        if second >= 60.0 { second -= 60.0; try_date(([year, month, day, hour, minute], second)); minute += 1; }
        if minute > 59 { minute = 0; try_date(([year, month, day, hour, minute], second)); hour += 1; }
        if hour > 23 {
            hour = 0;
            try_date(([year, month, day, hour, minute], second));
            let next = Date::from_j2000_day(Date::new(year, month, day.max(1)).ok()?.j2000_day() + (day > 0) as i32);
            date = [next.year, next.month, next.day];
        }
        try_date(([date[0], date[1], date[2], hour, minute], second));
        found.or_else(|| self.epoch(written))
    }
}
