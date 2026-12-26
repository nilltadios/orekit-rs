//! ANTEX files: phase centers of satellite and receiver antennas, and how they vary with direction.
//!
//! Follows Orekit's reader in what it accepts and in every value. These files are refused, although Orekit reads them, because data would
//! be lost or made up without a message: those that end within an antenna, antennas and frequencies that are not finished or given
//! twice, two antennas of a satellite from the same date, frequencies without phase center or with missing directions, and anything outside an
//! antenna.
//!
//! An antenna is found by its time of validity. Orekit instead gives the last antenna added after some date, also when that is not valid any
//! more, and a wrong one if the file is not in the order of time (finding F66).
use super::header::{as_java, letter, FileScale, Row};
use super::{Lines, Records, SatId};
use crate::math::fast::{normalize_angle, to_radians};
use crate::math::Vector3;
use crate::time::{DateTime, Epoch, TimeOffset};
use std::f64::consts::{FRAC_PI_2, PI};

const SIGNALS: &str = "G01 G02 G05 R01 R02 R03 R04 R06 E01 E05 E07 E08 E06 C01 C02 C05 C06 C07 C08 B01 B02 B03 B1C B1A B2A B2B B08 B3A \
    J01 J02 J05 J06 I01 I05 I09 S01 S05";
const SATELLITES: [&str; 33] = ["BEIDOU-2G", "BEIDOU-2I", "BEIDOU-2M", "BEIDOU-3I", "BEIDOU-3SI-SECM", "BEIDOU-3SI-CAST", "BEIDOU-3M-CAST", "BEIDOU-3SM-CAST",
    "BEIDOU-3M-SECM", "BEIDOU-3G-CAST", "BLOCK I", "BLOCK II", "BLOCK IIA", "BLOCK IIR-A", "BLOCK IIR-B", "BLOCK IIR-M", "BLOCK IIF", "BLOCK IIIA", "GALILEO-0A",
    "GALILEO-0B", "GALILEO-1", "GALILEO-2", "GLONASS", "GLONASS-M", "GLONASS-K1", "GLONASS-K2", "IRNSS-1GEO", "IRNSS-2GEO", "IRNSS-1IGSO", "QZSS", "QZSS-2A", "QZSS-2I",
    "QZSS-2G"];
const MM: f64 = 0.001;
/// Far more directions than any antenna has.
const MOST: usize = 10_000;

/// Antenna of a satellite, for some time.
#[derive(Clone, Debug)]
pub struct SatelliteAntenna { pub satellite: SatId, pub code: i32, pub cospar: String, pub from: Epoch, pub until: Epoch }

#[derive(Clone, Debug)]
pub enum Owner { Satellite(SatelliteAntenna), /** With its serial number. */ Receiver(String) }

#[derive(Clone, Debug)]
pub struct Antenna { pub kind: String, pub sinex_code: String, pub owner: Owner, pub patterns: Vec<Pattern> }

/// Phase center for one signal.
#[derive(Clone, Debug)]
pub struct Pattern {
    /// Such as `G01`.
    pub signal: String,
    /// Mean phase center (m): north, east and up for a receiver, X, Y and Z for a satellite.
    pub center: [f64; 3],
    variations: Variations,
}

/// Variations (m) by zenith or nadir angle, and by azimuth if there is more than one row. Angles in radians.
#[derive(Clone, Debug)]
pub struct Variations { start: f64, step: f64, azimuth_step: f64, columns: usize, values: Vec<f64> }

#[derive(Clone, Debug, Default)]
pub struct AntennaFile { pub antennas: Vec<Antenna> }

impl Pattern {
    /// See [`Variations::at`].
    pub fn variation(&self, direction: Vector3) -> Option<f64> { self.variations.at(direction) }

    pub fn variations(&self) -> &Variations { &self.variations }
}

impl Variations {
    /// The same for all azimuths: `values` at the angle `start` from the z axis and then after each `step`.
    pub fn by_angle(start: f64, step: f64, values: Vec<f64>) -> Self { Self { start, step, azimuth_step: f64::NAN, columns: values.len(), values } }

    /// With such a row of `columns` values for the azimuth 0 and then after each `azimuth_step`, counted from the x axis to the y axis, up to the full turn.
    pub fn by_direction(start: f64, step: f64, azimuth_step: f64, columns: usize, values: Vec<f64>) -> Self { Self { start, step, azimuth_step, columns, values } }

    /// Correction (m) of the distance to a source in some direction, in the frame of the antenna, which is east, north and up for a receiver. None if the direction is zero or there is a single angle.
    pub fn at(&self, direction: Vector3) -> Option<f64> {
        let v = self;
        // all zero
        if v.values.is_empty() { return Some(0.0); }
        if direction.norm() == 0.0 { return None; }
        let (polar, azimuth) = (FRAC_PI_2 - direction.delta(), direction.alpha());
        let index = |x: f64, n: usize| (x.floor() as i32).min(n as i32 - 2).max(0) as usize;
        let j = index((polar - v.start) / v.step, v.columns);
        let below = v.start + j as f64 * v.step;
        let above = below + v.step;
        let row = |i: usize| {
            let row = &v.values[i * v.columns..][..v.columns];
            Some(((polar - below) * row.get(j + 1)? + (above - polar) * row[j]) / v.step)
        };
        let rows = v.values.len() / v.columns;
        if v.azimuth_step.is_nan() { return row(0); }
        let azimuth = normalize_angle(azimuth, PI);
        let i = index(azimuth / v.azimuth_step, rows);
        if i + 1 >= rows { return None; }
        let before = i as f64 * v.azimuth_step;
        let after = before + v.azimuth_step;
        let (low, high) = (row(i)?, row(i + 1)?);
        Some(((azimuth - before) * high + (after - azimuth) * low) / v.azimuth_step)
    }
}

impl AntennaFile {
    pub fn parse(text: &str) -> Result<Self, String> {
        let mut reader = Reader::default();
        for (i, raw) in Lines(text).enumerate() {
            reader.line(raw).ok_or_else(|| {
                let why = if reader.why.is_empty() { String::new() } else { format!(" ({})", reader.why) };
                format!("cannot read ANTEX line {}{why}: {raw}", i + 1)
            })?;
        }
        if reader.antenna.is_some() { return Err("the ANTEX file ends within an antenna".into()); }
        Ok(Self { antennas: reader.antennas })
    }

    /// The antenna of a satellite at a date; if there are several, the one with the latest start.
    pub fn satellite(&self, satellite: SatId, date: Epoch) -> Option<&Antenna> {
        let start = |a: &Antenna| match &a.owner { Owner::Satellite(s) if s.satellite == satellite && s.from <= date && date <= s.until => Some(s.from), _ => None };
        self.antennas.iter().filter_map(|a| Some((start(a)?, a))).max_by_key(|(from, _)| *from).map(|(_, a)| a)
    }

    /// The antenna of a receiver, by its type such as `AERAT1675_120   SPKE`; with a serial number only if there is one for that receiver alone.
    pub fn receiver(&self, kind: &str, serial: &str) -> Option<&Antenna> {
        self.antennas.iter().find(|a| a.kind == kind && matches!(&a.owner, Owner::Receiver(s) if s == serial))
    }

    /// All patterns, in the order of [`Self::describe`].
    pub fn pattern(&self, index: usize) -> Option<&Pattern> { self.antennas.iter().flat_map(|a| &a.patterns).nth(index) }

    /// Everything but the variations, for programs that cannot see the Rust structures.
    pub fn describe(&self) -> Records {
        let mut r = Records::default();
        for a in &self.antennas {
            match &a.owner {
                Owner::Satellite(s) => r.add("satellite", &[&a.kind, &a.sinex_code, &s.satellite, &s.code, &s.cospar, &s.from, &s.until]),
                Owner::Receiver(serial) => r.add("receiver", &[&a.kind, &a.sinex_code, serial]),
            }
            for p in &a.patterns { r.add("pattern", &[&p.signal, &p.center]); }
        }
        r
    }
}

/// The antenna being read, and the frequency within it.
struct Draft { kind: Option<String>, sinex_code: String, serial: String, satellite: Option<(SatId, i32, String)>, times: [Epoch; 2], polar: [f64; 3], azimuth_step: f64,
    patterns: Option<Vec<Pattern>>, frequency: Option<Frequency>, errors: bool }

struct Frequency { signal: String, center: Option<[f64; 3]>, columns: usize, values: Vec<f64>, /** Rows not read yet. */ missing: Vec<bool>, by_azimuth: bool }

#[derive(Default)]
struct Reader { antennas: Vec<Antenna>, antenna: Option<Draft>, /** Why a file was refused, if Orekit reads it. */ why: &'static str }

/// Fields must not be blank here.
fn real(row: &Row, start: usize, width: usize) -> Option<f64> { as_java(row.text(start, width)) }
fn integer(row: &Row, start: usize, width: usize) -> Option<i32> { row.text(start, width).parse().ok() }

/// Rounds halves up, as Java does.
fn round(x: f64) -> i32 { (x + 0.5).floor() as i64 as i32 }

impl Reader {
    fn line(&mut self, raw: &str) -> Option<()> {
        let row = &Row::new(raw);
        let label = row.label(60)?;
        match label {
            "COMMENT" | "PCV TYPE / REFANT" | "END OF HEADER" | "METH / BY / # / DATE" => return Some(()),
            "ANTEX VERSION / SYST" => return ((real(row, 0, 8)? - 1.4).abs() <= 0.001 && letter(row.text(20, 1)).is_some()).then_some(()),
            "START OF ANTENNA" => {
                if self.antenna.is_some() { return self.refuse("an unfinished antenna"); }
                self.antenna = Some(Draft { kind: None, sinex_code: String::new(), serial: String::new(), satellite: None, polar: [f64::NAN; 3], azimuth_step: f64::NAN,
                    times: [Epoch(TimeOffset::NEG_INFINITY), Epoch(TimeOffset::POS_INFINITY)], patterns: None, frequency: None, errors: false });
                return Some(());
            }
            _ => {}
        }
        let Some(antenna) = &mut self.antenna else { return self.refuse("outside an antenna") };
        let done = label == "END OF ANTENNA";
        if let Err(why) = if done { antenna.check() } else { antenna.line(row, label) } { self.why = why; return None; }
        if done {
            let antenna = self.antenna.take()?.finish()?;
            let start = |a: &Antenna| match &a.owner { Owner::Satellite(s) => Some((s.satellite, s.from)), Owner::Receiver(_) => None };
            if start(&antenna).is_some_and(|s| self.antennas.iter().any(|a| start(a) == Some(s))) { return self.refuse("two antennas of a satellite from the same date"); }
            self.antennas.push(antenna);
        }
        Some(())
    }

    fn refuse<T>(&mut self, why: &'static str) -> Option<T> { self.why = why; None }
}

/// Without a reason if Orekit refuses the line too.
type Outcome<T> = Result<T, &'static str>;
const SAME: &str = "";

impl Draft {
    fn line(&mut self, row: &Row, label: &str) -> Outcome<()> {
        let angle = |start| real(row, start, 6).map(to_radians).ok_or(SAME);
        match label {
            "TYPE / SERIAL NO" => {
                if self.kind.is_some() { return Err("two types of an antenna"); }
                let kind = row.words(0, 20);
                if SATELLITES.contains(&kind.as_str()) {
                    let code = row.text(20, 20);
                    self.satellite = Some((SatId::parse(code).filter(|s| s.system != b'M').ok_or(SAME)?, integer(row, 41, 9).ok_or(SAME)?, row.words(50, 10)));
                } else { self.serial = row.words(20, 20); }
                self.kind = Some(kind);
            }
            "DAZI" => self.azimuth_step = angle(2)?,
            "ZEN1 / ZEN2 / DZEN" => self.polar = [angle(2)?, angle(8)?, angle(14)?],
            "# OF FREQUENCIES" => {
                if integer(row, 0, 6).ok_or(SAME)? < 0 { return Err(SAME); }
                if self.patterns.replace(Vec::new()).is_some_and(|p| !p.is_empty()) { return Err("lost frequencies"); }
            }
            "VALID FROM" => self.times[0] = date(row).ok_or(SAME)?,
            "VALID UNTIL" => self.times[1] = date(row).ok_or(SAME)?,
            "SINEX CODE" => self.sinex_code = row.words(0, 10),
            "START OF FREQUENCY" => self.start(row)?,
            "NORTH / EAST / UP" => if !self.errors {
                let mm = |start| real(row, start, 10).map(|x| x * MM).ok_or(SAME);
                let center = [mm(0)?, mm(10)?, mm(20)?];
                self.frequency.as_mut().ok_or("a phase center outside a frequency")?.center = Some(center);
            },
            "END OF FREQUENCY" => self.end(row)?,
            "START OF FREQ RMS" => self.errors = true,
            "END OF FREQ RMS" => self.errors = false,
            _ if self.frequency.is_some() => self.values(row)?,
            _ => if !self.errors { return Err(SAME); }
        }
        Ok(())
    }

    fn start(&mut self, row: &Row) -> Outcome<()> {
        let signal = row.text(3, 3);
        if !SIGNALS.split(' ').any(|s| s == signal) { return Err(SAME); }
        if self.errors { return Err("unfinished errors of a frequency"); }
        if self.frequency.is_some() { return Err("an unfinished frequency"); }
        let columns = 1 + round((self.polar[1] - self.polar[0]) / self.polar[2]) as i64;
        let by_azimuth = self.azimuth_step > 0.001;
        let rows = if by_azimuth { 1 + round(2.0 * PI / self.azimuth_step) as i64 } else { 1 };
        if columns < 0 { return Err(SAME); }
        if self.polar[2].is_nan() || columns == 0 || columns.saturating_mul(rows) > MOST as i64 { return Err("a frequency without a list of angles"); }
        let (columns, rows) = (columns as usize, rows as usize);
        self.frequency = Some(Frequency { signal: signal.into(), center: None, columns, values: vec![0.0; rows * columns], missing: vec![true; rows], by_azimuth });
        Ok(())
    }

    /// Variations for one azimuth, or without any.
    fn values(&mut self, row: &Row) -> Outcome<()> {
        let f = self.frequency.as_mut().ok_or(SAME)?;
        let words = || row.plain.split(|c: char| c.is_ascii_whitespace() || c == '\x0b').filter(|w| !w.is_empty());
        if words().count() != f.columns + 1 { return Err(SAME); }
        let first = words().next().ok_or(SAME)?;
        let rows = f.missing.len();
        if first == "NOAZI" && f.by_azimuth { return if words().skip(1).all(|w| as_java(w).is_some()) { Ok(()) } else { Err(SAME) }; }
        let k = if first == "NOAZI" { 0 } else {
            let azimuth = as_java(first).filter(|_| f.by_azimuth).ok_or(SAME)?;
            let k = round(to_radians((if azimuth <= 90.0 { 90.0 } else { 450.0 }) - azimuth) / self.azimuth_step);
            usize::try_from(k).ok().filter(|&k| k < rows).ok_or(SAME)?
        };
        for (v, word) in f.values[k * f.columns..].iter_mut().zip(words().skip(1)) { *v = as_java(word).ok_or(SAME)? * MM; }
        f.missing[k] = false;
        if k == 0 && f.by_azimuth { f.values.copy_within(..f.columns, (rows - 1) * f.columns); f.missing[rows - 1] = false; }
        Ok(())
    }

    fn end(&mut self, row: &Row) -> Outcome<()> {
        let f = self.frequency.take().filter(|f| f.signal == row.text(3, 3)).ok_or(SAME)?;
        let patterns = self.patterns.as_mut().ok_or(SAME)?;
        if patterns.iter().any(|p| p.signal == f.signal) { return Err("a frequency given twice"); }
        if f.missing.contains(&true) { return Err("a frequency with missing directions"); }
        let center = f.center.ok_or("a frequency without phase center")?;
        let zero = !f.by_azimuth && f.values.iter().all(|&v| v == 0.0);
        let variations = Variations { start: self.polar[0], step: self.polar[2], azimuth_step: if f.by_azimuth { self.azimuth_step } else { f64::NAN }, columns: f.columns,
            values: if zero { Vec::new() } else { f.values } };
        patterns.push(Pattern { signal: f.signal, center, variations });
        Ok(())
    }

    fn check(&self) -> Outcome<()> {
        if self.frequency.is_some() || self.errors { return Err("an unfinished frequency"); }
        if self.kind.is_none() { return Err("an antenna without type"); }
        if self.patterns.is_none() { return Err("an antenna without frequencies"); }
        Ok(())
    }

    fn finish(self) -> Option<Antenna> {
        let owner = match self.satellite {
            Some((satellite, code, cospar)) => Owner::Satellite(SatelliteAntenna { satellite, code, cospar, from: self.times[0], until: self.times[1] }),
            None => Owner::Receiver(self.serial),
        };
        Some(Antenna { kind: self.kind?, sinex_code: self.sinex_code, owner, patterns: self.patterns? })
    }
}

fn date(row: &Row) -> Option<Epoch> {
    let i = |k: usize| integer(row, 6 * k, 6);
    FileScale::Gps.epoch(&DateTime::new(i(0)?, i(1)?, i(2)?, i(3)?, i(4)?, real(row, 30, 13)?)?)
}
