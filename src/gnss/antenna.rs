//! ANTEX files: phase centers of satellite and receiver antennas, and how they vary with direction.
//!
//! Follows Orekit's reader in what it accepts and in every value. Data would be lost or made up without a message in these files, which are refused, or read like
//! Orekit with [`AntennaFile::read`]: those that end within an antenna, antennas and frequencies that are not finished or given twice, two antennas of a satellite from the
//! same date, frequencies without phase center or with missing directions, and anything outside an antenna. Refused either way, although Orekit reads them:
//! numbers of satellites beyond 32,767, and more directions than such a file can have (10 million, and one more for each byte).
//!
//! An antenna is found by its time of validity. Orekit instead gives the last antenna added after some date, also when that is not valid any
//! more, and a wrong one if the file is not in the order of time (finding F66).
use super::header::{as_java, letter, system_name, system_of, FileScale, Row};
use super::{Lines, Records, SatId};
use crate::errors::{Error, Orekit, Part};
use crate::math::fast::{normalize_angle, to_radians};
use crate::math::Vector3;
use crate::reading::Reading;
use crate::time::{Epoch, TimeOffset};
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
pub struct Antenna { pub kind: String, pub sinex_code: String, pub owner: Owner, pub patterns: Vec<Pattern>,
    /// Whether the file says how many patterns there are. Orekit has no list of them if it does not.
    counted: bool }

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
pub struct Variations { start: f64, step: f64, azimuth_step: Option<f64>, columns: usize, values: Vec<f64> }

#[derive(Clone, Debug, Default)]
pub struct AntennaFile { pub antennas: Vec<Antenna> }

impl Antenna {
    /// The phase center for a signal, such as `G01`.
    pub fn pattern(&self, signal: &str) -> Result<&Pattern, Error> {
        if !self.counted { return Err(Error::unchecked("an antenna without frequencies")); }
        self.patterns.iter().find(|p| p.signal == signal).ok_or_else(|| Error::new(Orekit::UnsupportedFrequencyForAntenna, [signal.into(), self.kind.as_str().into()]))
    }
}

impl Pattern {
    /// See [`Variations::at`].
    pub fn variation(&self, direction: Vector3) -> Option<f64> { self.variations.at(direction) }

    pub fn variations(&self) -> &Variations { &self.variations }
}

impl Variations {
    /// The same for all azimuths: `values` at the angle `start` from the z axis and then after each `step`.
    pub fn by_angle(start: f64, step: f64, values: Vec<f64>) -> Self { Self { start, step, azimuth_step: None, columns: values.len(), values } }

    /// With such a row of `columns` values for the azimuth 0 and then after each `azimuth_step`, counted from the x axis to the y axis, up to the full turn.
    pub fn by_direction(start: f64, step: f64, azimuth_step: f64, columns: usize, values: Vec<f64>) -> Self { Self { start, step, azimuth_step: Some(azimuth_step), columns, values } }

    /// Correction (m) of the distance to a source in some direction, in the frame of the antenna, which is east, north and up for a receiver. None if the direction is zero or there is a single angle.
    pub fn at(&self, direction: Vector3) -> Option<f64> {
        let v = self;
        // all zero, or a table without angles
        if v.values.is_empty() { return if v.azimuth_step.is_none() { Some(0.0) } else { None }; }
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
        let Some(azimuth_step) = v.azimuth_step else { return row(0) };
        let azimuth = normalize_angle(azimuth, PI);
        let i = index(azimuth / azimuth_step, rows);
        if i + 1 >= rows { return None; }
        let before = i as f64 * azimuth_step;
        let after = before + azimuth_step;
        let (low, high) = (row(i)?, row(i + 1)?);
        Some(((azimuth - before) * high + (after - azimuth) * low) / azimuth_step)
    }
}

impl AntennaFile {
    pub fn parse(text: &str) -> Result<Self, Error> { Self::read(text, &mut Reading::strict()) }

    /// Reads a file strictly or like Orekit, see [`crate::reading`].
    pub fn read(text: &str, how: &mut Reading) -> Result<Self, Error> {
        let mut reader = Reader { how, line: 0, left: 10_000_000 + text.len(), open: false, draft: Draft::default(), pools: Vec::new(), antennas: Vec::new() };
        for raw in Lines(text) {
            reader.line += 1;
            // for what is not a number, Orekit's message has "tot" instead of the line
            if reader.line(raw).is_none() { return Err(reader.how.error(reader.line as usize, "tot")); }
        }
        if reader.open { reader.how.lost(reader.line as usize, "the file ends within an antenna")?; }
        Ok(reader.finish())
    }

    /// The antenna of a satellite at a date; if there are several, the one with the latest start. Orekit has an error if the file has none for the satellite, and gives one of another date if it has none for this one (finding F66).
    pub fn satellite(&self, satellite: SatId, date: Epoch) -> Result<&Antenna, Error> {
        let of = |a: &&Antenna| matches!(&a.owner, Owner::Satellite(s) if s.satellite == satellite);
        // as in Orekit, what is no date comes after all others
        let last = |d: Epoch| d.0.is_nan();
        let start = |a: &Antenna| match &a.owner { Owner::Satellite(s) if !last(s.from) && s.from <= date && (last(s.until) || date <= s.until) => Some(s.from), _ => None };
        let found = self.antennas.iter().filter(of).filter_map(|a| Some((start(a)?, a))).max_by_key(|(from, _)| *from).filter(|_| !date.0.is_nan());
        found.map(|(_, a)| a).ok_or_else(|| if self.antennas.iter().any(|a| of(&a)) { Error::refused("the satellite has no antenna at this date") } else {
            Error::new(Orekit::CannotFindSatelliteInSystem, [(satellite.prn as i32).into(), system_name(satellite.system)])
        })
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

/// The antenna being read, and the frequency within it. As in Orekit, each line only sets what it is about, whatever was read before.
struct Draft {
    kind: Option<String>,
    sinex_code: String,
    serial: String,
    for_satellite: bool,
    satellite: Option<(SatId, i32, String)>,
    times: [Epoch; 2],
    polar: [f64; 3],
    azimuth_step: f64,
    /// Which of the lists of patterns it has.
    pool: Option<usize>,
    signal: Option<&'static str>,
    center: [f64; 3],
    /// The variations without azimuth.
    single: Vec<f64>,
    table: Option<Table>,
    in_frequency: bool,
    in_errors: bool,
    /// Whether the frequency has its phase center, and its variations without azimuth.
    given: [bool; 2],
}

/// Variations by azimuth, and which rows were given.
struct Table { columns: usize, values: Vec<f64>, given: Vec<bool> }

impl Default for Draft {
    fn default() -> Self {
        Self { kind: None, sinex_code: String::new(), serial: String::new(), for_satellite: false, satellite: None, times: [Epoch(TimeOffset::NEG_INFINITY), Epoch(TimeOffset::POS_INFINITY)],
            polar: [f64::NAN; 3], azimuth_step: f64::NAN, pool: None, signal: None, center: [0.0; 3], single: Vec::new(), table: None, in_frequency: false, in_errors: false, given: [false; 2] }
    }
}

struct Reader<'a> {
    how: &'a mut Reading,
    line: u32,
    /// How many more directions there may be, so that a short file cannot ask for any amount of memory.
    left: usize,
    /// Between the start and the end of an antenna.
    open: bool,
    draft: Draft,
    /// Patterns, in lists that two antennas share if the second one does not have a start.
    pools: Vec<Vec<Pattern>>,
    antennas: Vec<(Antenna, Option<usize>)>,
}

/// Fields must not be blank here.
fn real(row: &Row, start: usize, width: usize) -> Option<f64> { as_java(row.text(start, width)) }
fn integer(row: &Row, start: usize, width: usize) -> Option<i32> { row.text(start, width).parse().ok() }

/// Rounds halves up, as Java does.
fn round(x: f64) -> i32 { (x + 0.5).floor() as i64 as i32 }

/// Nothing is given for a line with something else than a number, or after an error was left in `how`.
impl Reader<'_> {
    fn note(&mut self, what: &'static str) -> Option<()> { self.how.note(self.line, what).ok() }

    /// A line that Orekit's message shows.
    #[cold]
    fn unable<T>(&mut self, row: &Row) -> Option<T> { self.how.fail(Error::new(Orekit::UnableToParseLineInFile, [self.line.into(), Part::File, row.original(0, usize::MAX).into()])) }

    /// As in Orekit, no date at all if the seconds are no number.
    fn date(&mut self, row: &Row) -> Option<Epoch> {
        let i = |k: usize| integer(row, 6 * k, 6);
        let (minutes, second) = ([i(0)?, i(1)?, i(2)?, i(3)?, i(4)?], real(row, 30, 13)?);
        if second.is_nan() { self.note("a date without seconds")?; }
        self.how.part(FileScale::Gps.calendar(minutes, second))
    }

    fn line(&mut self, raw: &str) -> Option<()> {
        let row = &Row::new(raw);
        let Some(label) = row.label(60) else { return self.how.fail_unchecked("a line of less than 60 characters") };
        match label {
            "COMMENT" | "PCV TYPE / REFANT" | "END OF HEADER" | "METH / BY / # / DATE" => return Some(()),
            "ANTEX VERSION / SYST" => {
                // a version that is not a number is no other one for Orekit
                let other = (real(row, 0, 8)? - 1.4).abs() > 0.001;
                if other { return self.how.fail(Error::new(Orekit::UnsupportedFileFormat, [Part::File])); }
                return self.how.part(system_of(&row.words(20, 1))).map(|_| ());
            }
            "START OF ANTENNA" => {
                if self.open { self.note("an unfinished antenna")?; }
                (self.draft, self.open) = (Draft::default(), true);
                return Some(());
            }
            _ => {}
        }
        if !self.open { self.note("outside an antenna")?; }
        let angle = |start| real(row, start, 6).map(to_radians);
        let draft = &mut self.draft;
        match label {
            "TYPE / SERIAL NO" => self.kind(row)?,
            "DAZI" => draft.azimuth_step = angle(2)?,
            "ZEN1 / ZEN2 / DZEN" => draft.polar = [angle(2)?, angle(8)?, angle(14)?],
            "# OF FREQUENCIES" => {
                if integer(row, 0, 6)? < 0 { return self.how.fail_unchecked("a negative number of frequencies"); }
                if draft.pool.is_some_and(|p| !self.pools[p].is_empty()) { self.note("lost frequencies")?; }
                self.draft.pool = Some(self.pools.len());
                self.pools.push(Vec::new());
            }
            "VALID FROM" => self.draft.times[0] = self.date(row)?,
            "VALID UNTIL" => self.draft.times[1] = self.date(row)?,
            "SINEX CODE" => draft.sinex_code = row.words(0, 10),
            "START OF FREQUENCY" => self.start(row)?,
            "NORTH / EAST / UP" => if !draft.in_errors {
                draft.center = [real(row, 0, 10)? * MM, real(row, 10, 10)? * MM, real(row, 20, 10)? * MM];
                draft.given[0] = true;
                if !draft.in_frequency { self.note("a phase center outside a frequency")?; }
            },
            "END OF FREQUENCY" => self.end(row)?,
            "START OF FREQ RMS" => draft.in_errors = true,
            "END OF FREQ RMS" => draft.in_errors = false,
            "END OF ANTENNA" => self.finish_antenna()?,
            _ if draft.in_frequency => self.values(row)?,
            _ => if !draft.in_errors { return self.unable(row); }
        }
        Some(())
    }

    fn kind(&mut self, row: &Row) -> Option<()> {
        if self.draft.kind.is_some() { self.note("two types of an antenna")?; }
        let kind = row.words(0, 20);
        let (code, serial) = (row.text(20, 20), row.words(20, 20));
        if !SATELLITES.contains(&kind.as_str()) { self.draft.serial = serial; }
        else {
            self.draft.for_satellite = true;
            // without a system that exists, a satellite named before stays
            if letter(code).is_none() { self.note("no satellite")?; self.draft.serial = serial; }
            else {
                let satellite = SatId::parse(code).ok()?;
                if satellite.system == b'M' { return self.unable(row); }
                self.draft.satellite = Some((satellite, integer(row, 41, 9)?, row.words(50, 10)));
            }
        }
        self.draft.kind = Some(kind);
        Some(())
    }

    fn start(&mut self, row: &Row) -> Option<()> {
        let name = row.text(3, 3);
        let Some(signal) = SIGNALS.split(' ').find(|s| *s == name) else { return self.how.fail(Error::new(Orekit::UnknownRinexFrequency, [row.words(3, 3).into(), Part::File, self.line.into()])) };
        if self.draft.in_errors { self.note("unfinished errors of a frequency")?; }
        if self.draft.in_frequency { self.note("an unfinished frequency")?; }
        let draft = &mut self.draft;
        let columns = round((draft.polar[1] - draft.polar[0]) / draft.polar[2]).wrapping_add(1);
        let by_azimuth = draft.azimuth_step > 0.001;
        let rows = if by_azimuth { round(2.0 * PI / draft.azimuth_step) as usize + 1 } else { 1 };
        let Ok(columns) = usize::try_from(columns) else { return self.how.fail_unchecked("a negative number of angles") };
        let nothing = columns == 0 || draft.polar[2].is_nan();
        let directions = columns.saturating_mul(rows);
        let Some(left) = self.left.checked_sub(directions) else { return self.how.fail(Error::refused(format!("line {}: more directions than such a file can have", self.line))) };
        self.left = left;
        if directions > MOST { self.note("a frequency with too many directions")?; }
        let draft = &mut self.draft;
        draft.signal = Some(signal);
        draft.single = vec![0.0; columns];
        draft.in_frequency = true;
        draft.given = [false; 2];
        if by_azimuth { draft.table = Some(Table { columns, values: vec![0.0; rows * columns], given: vec![false; rows] }); }
        if nothing { self.note("a frequency without a list of angles")?; }
        Some(())
    }

    fn end(&mut self, row: &Row) -> Option<()> {
        let draft = &mut self.draft;
        let started = draft.signal.take();
        let Some(signal) = started.filter(|s| *s == row.text(3, 3)) else {
            return self.how.fail(Error::new(Orekit::MismatchedFrequencies, [Part::File, self.line.into(), started.unwrap_or("null").into(), row.words(3, 3).into()]));
        };
        let Some(pool) = draft.pool else { return self.unable(row) };
        let (single, table) = (std::mem::take(&mut draft.single), draft.table.take());
        draft.in_frequency = false;
        let ([start, _, step], center, azimuth_step) = (draft.polar, draft.center, Some(draft.azimuth_step));
        let missing = match &table { Some(t) => t.given.contains(&false), None => !draft.given[1] };
        if !std::mem::take(&mut draft.given[0]) { self.note("a frequency without phase center")?; }
        if missing { self.note("a frequency with missing directions")?; }
        let variations = match table {
            Some(Table { columns, values, .. }) => Variations { start, step, azimuth_step, columns, values },
            None => Variations { start, step, azimuth_step: None, columns: single.len(), values: if single.iter().all(|&v| v == 0.0) { Vec::new() } else { single } },
        };
        let pattern = Pattern { signal: signal.into(), center, variations };
        if let Some(i) = self.pools[pool].iter().position(|p| p.signal == signal) { self.note("a frequency given twice")?; self.pools[pool][i] = pattern; }
        else { self.pools[pool].push(pattern); }
        Some(())
    }

    fn finish_antenna(&mut self) -> Option<()> {
        if self.draft.in_frequency || self.draft.in_errors { self.note("an unfinished frequency")?; }
        if self.draft.kind.is_none() { self.note("an antenna without type")?; }
        if self.draft.pool.is_none() { self.note("an antenna without frequencies")?; }
        self.open = false;
        let d = &self.draft;
        let owner = if d.for_satellite {
            let Some((satellite, code, cospar)) = d.satellite.clone() else { return self.how.fail_unchecked("the antenna of a satellite without the satellite") };
            Owner::Satellite(SatelliteAntenna { satellite, code, cospar, from: d.times[0], until: d.times[1] })
        } else { Owner::Receiver(d.serial.clone()) };
        let antenna = Antenna { kind: d.kind.clone().unwrap_or_default(), sinex_code: d.sinex_code.clone(), owner, patterns: Vec::new(), counted: d.pool.is_some() };
        let pool = d.pool;
        if let Owner::Satellite(new) = &antenna.owner {
            let mut others = self.antennas.iter().enumerate().filter(|(_, (a, _))| matches!(&a.owner, Owner::Satellite(s) if s.satellite == new.satellite));
            let start = |a: &Antenna| matches!(&a.owner, Owner::Satellite(s) if s.from == new.from);
            // Orekit lets the first one hold also before its start, so that another one does not take its place
            let first = others.next().map(|(_, (a, _))| start(a));
            let same = others.find(|(_, (a, _))| start(a)).map(|(i, _)| i);
            if first == Some(true) || same.is_some() { self.note("two antennas of a satellite from the same date")?; }
            if let Some(i) = same { self.antennas.remove(i); }
        }
        self.antennas.push((antenna, pool));
        Some(())
    }

    /// Variations for one azimuth, or without any.
    fn values(&mut self, row: &Row) -> Option<()> {
        let draft = &mut self.draft;
        let words = || row.plain.split(|c: char| c.is_ascii_whitespace() || c == '\x0b').filter(|w| !w.is_empty());
        let (n, wanted) = (words().count(), draft.single.len() + 1);
        // Java finds one empty word in an empty line
        if n.max(1) != wanted { return self.how.fail(Error::new(Orekit::WrongColumnsNumber, [Part::File, self.line.into(), wanted.into(), n.max(1).into()])); }
        let first = words().next()?;
        if first == "NOAZI" {
            for (v, word) in draft.single.iter_mut().zip(words().skip(1)) { *v = as_java(word)? * MM; }
            draft.given[1] = true;
            return Some(());
        }
        let azimuth = as_java(first)?;
        let Some(table) = &mut draft.table else { return self.how.fail_unchecked("variations by azimuth without a step") };
        let k = usize::try_from(round(to_radians((if azimuth <= 90.0 { 90.0 } else { 450.0 }) - azimuth) / draft.azimuth_step)).unwrap_or(usize::MAX);
        let Some(given) = table.given.get_mut(k) else { return self.how.fail_unchecked("an azimuth outside the table") };
        *given = true;
        for (v, word) in table.values[k * table.columns..][..table.columns].iter_mut().zip(words().skip(1)) { *v = as_java(word)? * MM; }
        // the table may be that of an unfinished frequency with other angles
        if table.columns > draft.single.len() { return self.how.fail_unchecked("a table of a frequency before, with more angles"); }
        if k == 0 {
            let last = table.given.len() - 1;
            table.values.copy_within(..table.columns, last * table.columns);
            table.given[last] = true;
        }
        Some(())
    }

    fn finish(mut self) -> AntennaFile {
        let mut antennas = Vec::with_capacity(self.antennas.len());
        let mut left = self.antennas.into_iter().peekable();
        while let Some((mut antenna, pool)) = left.next() {
            let shared = left.peek().is_some_and(|next| next.1 == pool);
            if let Some(pool) = pool { antenna.patterns = if shared { self.pools[pool].clone() } else { std::mem::take(&mut self.pools[pool]) }; }
            antennas.push(antenna);
        }
        AntennaFile { antennas }
    }
}


