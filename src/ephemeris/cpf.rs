//! Laser-ranging predictions in the consolidated prediction format (CPF), versions 1 and 2.
use super::{number, push_fixed, push_number, vector, EphemerisFile, Frame, Point, Satellite, Segment};
use crate::ccsds::token::{is_blank, words};
use crate::time::{Date, DateTime, Epoch, Scale, TimeOffset, Utc};
use std::fmt::Write;

/// A prediction file, with a single satellite in a single segment, or one for each identifier that its H2 records have. As in Orekit, velocities are kept with the points
/// but not used for interpolation, and records of other corrections are skipped. Its satellite is the segment on its own, see [`EphemerisFile::only`].
#[derive(Clone, Debug)]
pub struct Cpf {
    pub header: CpfHeader,
    /// Leap second flag of each point, segment after segment.
    pub leaps: Vec<i32>,
    pub comments: Vec<String>,
    pub file: EphemerisFile,
}

#[derive(Clone, Debug, Default)]
pub struct CpfHeader {
    pub version: i32,
    pub source: String,
    /// Year, month, day and hour of production.
    pub production: [i32; 4],
    pub sequence: i32,
    pub sub_daily_sequence: i32,
    pub name: String,
    pub ilrs_id: String,
    pub sic: String,
    pub norad_id: String,
    pub span: Option<[Epoch; 2]>,
    /// Seconds between points.
    pub step: i32,
    pub tiv_compatible: bool,
    pub target_class: i32,
    /// 0: ITRF, 1: true of date, 2: mean of date.
    pub frame: i32,
    pub rotational_angle: i32,
    pub center_of_mass_corrected: bool,
    pub target_location: i32,
    /// Pulse repetition frequency (Hz), transmit delay (s), offset from UTC (s), drift (parts in 1e15), clock reference (s).
    pub transponder: [f64; 5],
    /// Distance from the centre of mass to the reflector (m).
    pub center_of_mass_offset: f64,
}

/// The records that can follow each kind of record; `00` can also be followed by any other.
const ORDER: [(&str, &str); 6] =
    [("H1", "H2 00"), ("H2", "H3 H4 H5 H9 00"), ("H3", "H4 H5 H9 00"), ("H4", "H5 H9 00"), ("H5", "H9 00"), ("H9", "10 00")];
const DATA: &str = "10 20 30 40 50 60 70 00 99";
const ALL: &str = "H1 H2 H3 H4 H5 H9 10 20 30 40 50 60 70 00 99";

impl Cpf {
    /// Reads a file. `samples` is the number of points for one interpolation (Orekit's default is 10).
    ///
    /// As in Orekit, lines of an unknown kind or in the wrong place are skipped.
    pub fn parse(text: &str, utc: &Utc, samples: i64) -> Result<Self, String> {
        let mut header = CpfHeader::default();
        let (mut series, mut comments): (Vec<Series>, _) = (Vec::new(), Vec::new());
        let mut allowed = "H1";
        for (i, line) in text.lines().enumerate() {
            if line.trim_matches(is_blank).is_empty() { continue; }
            let mut fields = [""; 24];
            for (f, word) in fields.iter_mut().zip(words(line)) { *f = word; }
            let kind = fields[0];
            let known = kind.len() == 2 && !line.starts_with(|c: char| c.is_ascii_whitespace()) && allowed.split(' ').any(|k| k == kind);
            if !known { continue; }
            let mut read = || match kind {
                "H1" => header.first(&fields),
                "H2" => header.second(&fields, utc),
                "H4" => header.fourth(&fields),
                "H5" => { header.center_of_mass_offset = number(fields[1])?; Some(()) }
                "10" => {
                    let date = date(fields[2].parse().ok()?, number(fields[3])?, utc)?;
                    let leap = fields[4].parse().ok()?;
                    let point = Point { date, state: [vector(&fields[5..8], 1.0)?, [0.0; 3], [0.0; 3]] };
                    if header.ilrs_id.is_empty() { return None; }
                    let at = series.iter().position(|s| s.id == header.ilrs_id).unwrap_or_else(|| {
                        series.push(Series { id: header.ilrs_id.clone(), points: Vec::new(), leaps: Vec::new() });
                        series.len() - 1
                    });
                    series[at].points.push(point);
                    series[at].leaps.push(leap);
                    Some(())
                }
                "20" => {
                    let last = series.iter_mut().find(|s| s.id == header.ilrs_id)?.points.last_mut()?;
                    last.state[1] = vector(&fields[2..5], 1.0)?;
                    Some(())
                }
                // Orekit ends a comment at the next "00"
                "00" => { comments.push(line[2..].split("00").next()?.trim_matches(|c| c <= ' ').to_string()); Some(()) }
                _ => Some(()),
            };
            read().ok_or_else(|| format!("cannot read CPF line {}: {line}", i + 1))?;
            if kind == "99" { return Ok(Self::finish(header, series, comments, samples)); }
            allowed = if kind == "00" { ALL } else { ORDER.iter().find(|o| o.0 == kind).map_or(DATA, |o| o.1) };
        }
        Err("the CPF file has no end record".into())
    }

    fn finish(header: CpfHeader, series: Vec<Series>, comments: Vec<String>, samples: i64) -> Self {
        let frame = match header.frame { 1 => Frame::Tod, 2 => Frame::Mod, _ => Frame::Itrf };
        let (mut file, mut leaps) = (EphemerisFile::default(), Vec::new());
        for s in series {
            file.satellites.push(Satellite { id: s.id, segments: vec![file.segments.len()] });
            file.segments.push(Segment::new(frame.clone(), [s.points[0].date, s.points[s.points.len() - 1].date], samples, 0, s.points));
            leaps.extend(s.leaps);
        }
        Self { header, leaps, comments, file }
    }
}

/// The points of one identifier.
struct Series { id: String, points: Vec<Point>, leaps: Vec<i32> }

/// All values in the order of the declaration, dates left out.
impl std::fmt::Display for CpfHeader {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        let [y, m, d, h] = self.production;
        write!(f, "{} {} {y}-{m}-{d} {h} {} {} {} {} {} {} {} {} {} {} {} {} {}", self.version, self.source, self.sequence, self.sub_daily_sequence,
            self.name, self.ilrs_id, self.sic, self.norad_id, self.step, self.tiv_compatible, self.target_class, self.frame, self.rotational_angle,
            self.center_of_mass_corrected, self.target_location)?;
        let mut text = String::new();
        for v in self.transponder.iter().chain([&self.center_of_mass_offset]) { text.push(' '); push_number(&mut text, *v); }
        f.write_str(&text)
    }
}

impl CpfHeader {
    fn first(&mut self, f: &[&str; 24]) -> Option<()> {
        if f[1] != "CPF" { return None; }
        self.version = f[2].parse().ok()?;
        self.source = f[3].to_string();
        for (p, f) in self.production.iter_mut().zip(&f[4..8]) { *p = f.parse().ok()?; }
        Date::new(self.production[0].clamp(-LAST, LAST), self.production[1], self.production[2]).ok()?;
        self.sequence = f[8].parse().ok()?;
        if self.version == 2 { self.sub_daily_sequence = f[9].parse().ok()?; }
        self.name = f[if self.version == 2 { 10 } else { 9 }].to_string();
        (!self.name.is_empty()).then_some(())
    }

    fn second(&mut self, f: &[&str; 24], utc: &Utc) -> Option<()> {
        let mut n = [0; 19];
        for (n, f) in n.iter_mut().zip(&f[4..]).take(if self.version == 2 { 19 } else { 18 }) { *n = f.parse().ok()?; }
        let date = |d: &[i32]| {
            if d[0].abs() > LAST { return None; }
            Some(Scale::Utc(utc).to_epoch(&DateTime::new(d[0], d[1], d[2], d[3], d[4], d[5] as f64).ok()?))
        };
        [self.ilrs_id, self.sic, self.norad_id] = [1, 2, 3].map(|i| f[i].to_string());
        self.span = Some([date(&n[..6])?, date(&n[6..12])?]);
        self.step = n[12];
        self.tiv_compatible = n[13] == 1;
        self.target_class = n[14];
        self.frame = n[15];
        self.rotational_angle = n[16];
        self.center_of_mass_corrected = n[17] == 1;
        self.target_location = n[18];
        Some(())
    }

    fn fourth(&mut self, f: &[&str; 24]) -> Option<()> {
        for (k, unit) in [1.0, 1.0e-6, 1.0e-6, 1.0, 1.0].into_iter().enumerate().take(if self.version == 2 { 5 } else { 4 }) {
            self.transponder[k] = number(f[k + 1])? * unit;
        }
        Some(())
    }
}

/// The last year that a header may have.
const LAST: i32 = 1_000_000;

/// Date from a modified Julian day and seconds of the day in UTC; from 86400 on they are in a leap second.
fn date(mjd: i32, seconds: f64, utc: &Utc) -> Option<Epoch> {
    let time = TimeOffset::from_f64(seconds);
    if mjd.abs() > 1_000_000_000 || !time.is_finite() || !(0..86401).contains(&time.seconds) { return None; }
    let at = |hour, minute, second| Scale::Utc(utc).to_epoch(&DateTime { date: Date::from_mjd(mjd), hour, minute, second });
    if time.seconds < 86400 {
        let s = time.seconds as i32;
        return Some(at(s / 3600, s / 60 % 60, TimeOffset { seconds: (s % 60) as i64, ..time }));
    }
    let last = at(23, 59, TimeOffset::new(59, 0));
    let more = time - TimeOffset::new(86399, 0);
    if utc.minute_duration(last) as f64 > 59.0 + more.to_f64() { return Some(last.shifted_exact(more)); }
    Some(at(23, 59, TimeOffset { seconds: 60, ..time }))
}

impl Cpf {
    /// The file with the points of the satellite in its header, and their velocities if wanted.
    pub fn write(&self, velocities: bool, utc: &Utc) -> Result<String, String> {
        let mut out = CpfWriter::new(&self.header, velocities, utc)?;
        let found = self.file.satellites.iter().find(|s| s.id == self.header.ilrs_id).ok_or("a CPF file without positions")?;
        for p in found.segments.iter().flat_map(|&i| &self.file.segments[i].points) { out.point(p.date, p.state[0], p.state[1]); }
        Ok(out.finish())
    }
}

/// Writes laser-ranging predictions point by point, with the bytes of Orekit's `StreamingCpfWriter`. Orekit writes the first two header
/// records and the points, without transponder data, corrections, leap second flags and comments.
pub struct CpfWriter<'u> { text: String, velocities: bool, utc: &'u Utc }

impl<'u> CpfWriter<'u> {
    /// The coordinates of the points are to be in the frame of the header.
    pub fn new(h: &CpfHeader, velocities: bool, utc: &'u Utc) -> Result<Self, String> {
        let ([year, month, day, hour], both) = (h.production, h.version == 2);
        let mut text = format!("H1 CPF {:2}  {:>3} {year:4} {month:2} {day:2} {hour:2}  {:3} ", h.version, h.source, h.sequence);
        if both { let _ = write!(text, "{:2} ", h.sub_daily_sequence); }
        let _ = write!(text, "{:>10} {:10}\nH2 {:>8} {:>4} {:>8} ", h.name, "", h.ilrs_id, h.sic, h.norad_id);
        for date in h.span.ok_or("the header has no dates")? {
            let t = Scale::Utc(utc).to_date_time(date);
            let _ = write!(text, "{:4} {:2} {:2} {:2} {:2} {:2} ", t.date.year, t.date.month, t.date.day, t.hour, t.minute, t.second.seconds);
        }
        let _ = write!(text, "{:5} {} {} {:2} {} {}", h.step, h.tiv_compatible as i32, h.target_class, h.frame, h.rotational_angle, h.center_of_mass_corrected as i32);
        if h.version != 1 { let _ = write!(text, " {:2}", h.target_location); }
        text.push_str("\nH9\n");
        Ok(Self { text, velocities, utc })
    }

    /// Adds a position (m) and velocity. As in Orekit, a time in a leap second becomes the next midnight.
    pub fn point(&mut self, date: Epoch, position: [f64; 3], velocity: [f64; 3]) {
        let t = Scale::Utc(self.utc).to_date_time(date).rounded_up(60, 6);
        let _ = write!(self.text, "10 0 {:5} ", t.date.mjd());
        push_fixed(&mut self.text, t.seconds_in_day(), 13, 6);
        self.text.push_str("  0");
        self.coordinates(position, 17, 3);
        if self.velocities {
            self.text.push_str("20 0");
            self.coordinates(velocity, 19, 6);
        }
    }

    fn coordinates(&mut self, values: [f64; 3], width: usize, places: usize) {
        for x in values { self.text.push(' '); push_fixed(&mut self.text, x, width, places); }
        self.text.push('\n');
    }

    pub fn finish(self) -> String { self.text + "99" }
}
