//! The ephemerides of a folder: several files put together, also those of the INPOP series, as Orekit's `JPLEphemeridesLoader` does it.
use crate::data::Ending;
use super::{bad, just_after, piece_start, Body, Center, Ephemeris, Record, Track};
use crate::reading::Reading;
use crate::time::{Epoch, Scale, TimeOffset, JULIAN_DAY};

type Outcome<T = ()> = Result<T, String>;

/// The constants in the header of an ephemeris file, by their names.
#[derive(Clone, Debug)]
pub struct Constants(Vec<(String, f64)>);

impl Constants {
    pub fn parse(bytes: &[u8]) -> Outcome<Self> { Header::new(bytes).map(|h| h.constants()) }

    pub fn get(&self, name: &str) -> Option<f64> { self.0.iter().find(|c| c.0 == name).map(|c| c.1) }

    pub fn iter(&self) -> impl Iterator<Item = (&str, f64)> { self.0.iter().map(|c| (c.0.as_str(), c.1)) }

    /// A constant with one name in files of the JPL and another one in those of the IMCCE; NaN if there is none.
    fn either(&self, jpl: &str, inpop: &str) -> f64 { self.get(jpl).or_else(|| self.get(inpop)).unwrap_or(f64::NAN) }

    /// The astronomical unit (m).
    pub fn astronomical_unit(&self) -> f64 { self.get("AU").unwrap_or(f64::NAN) * 1000.0 }

    /// The mass of the Earth in units of that of the Moon.
    pub fn earth_moon_ratio(&self) -> f64 { self.get("EMRAT").unwrap_or(f64::NAN) }

    /// Gravitational coefficient (m^3/s^2), NaN if the file does not have it.
    pub fn gm(&self, center: Center) -> f64 {
        let raw = match center {
            Center::SolarSystem => {
                return [Center::Sun, Center::Mercury, Center::Venus, Center::EarthMoon, Center::Mars, Center::Jupiter, Center::Saturn, Center::Uranus, Center::Neptune, Center::Pluto]
                    .iter().map(|&c| self.gm(c)).reduce(|a, b| a + b).unwrap_or(f64::NAN);
            }
            Center::Earth => return self.earth_moon_ratio() * self.gm(Center::Moon),
            Center::Moon => return self.gm(Center::EarthMoon) / (1.0 + self.earth_moon_ratio()),
            Center::Sun => self.either("GMS", "GM_Sun"),
            Center::Mercury => self.either("GM1", "GM_Mer"),
            Center::Venus => self.either("GM2", "GM_Ven"),
            Center::EarthMoon => self.either("GMB", "GM_EMB"),
            Center::Mars => self.either("GM4", "GM_Mar"),
            Center::Jupiter => self.either("GM5", "GM_Jup"),
            Center::Saturn => self.either("GM6", "GM_Sat"),
            Center::Uranus => self.either("GM7", "GM_Ura"),
            Center::Neptune => self.either("GM8", "GM_Nep"),
            Center::Pluto => self.either("GM9", "GM_Plu"),
        };
        let au = self.astronomical_unit();
        raw * au * au * au / (JULIAN_DAY * JULIAN_DAY)
    }
}

/// The number that INPOP files have where others have that of a development ephemeris.
const INPOP: i64 = 100;

/// The two records at the start of a file.
struct Header<'a> { head: Record<'a>, size: usize, inpop: bool }

impl<'a> Header<'a> {
    fn new(bytes: &'a [u8]) -> Outcome<Self> {
        if bytes.len() < 2860 { return Err(bad("too short")); }
        let (head, size, inpop) = Self::size(bytes);
        let size = size.filter(|&n| n >= 2860 && 2 * n <= bytes.len()).ok_or_else(|| bad("bad size of its records"))?;
        Ok(Self { head, size, inpop })
    }

    /// Whether a file ends too early for its header, as far as one can tell.
    fn is_cut(bytes: &[u8]) -> bool { bytes.len() < 2860 || Header::size(bytes).1.is_some_and(|n| 2 * n > bytes.len()) }

    /// What a header says of the size of the records, and whether it is that of an INPOP file.
    fn size(bytes: &'a [u8]) -> (Record<'a>, Option<usize>, bool) {
        let big = i32::from_be_bytes(bytes[2840..2844].try_into().unwrap()) as u32 <= 1 << 15;
        let head = Record { bytes, big };
        let inpop = head.int(2840) == INPOP;
        // an INPOP file says how long its records are
        let size = if inpop { usize::try_from(head.int(2856)).ok().and_then(|n| n.checked_mul(8)) } else {
            // also of a file without any records behind these two; Orekit counts like this
            let sizes: [[i32; 2]; 13] = std::array::from_fn(|i| [4, 8].map(|k| head.int(if i == 12 { 2844 } else { 2696 + 12 * i } + k) as i32));
            let words = sizes.iter().enumerate().fold(2, |sum: i32, (i, [n, m])| sum.wrapping_add(n.wrapping_mul(*m).wrapping_mul(if i == 11 { 2 } else { 3 })));
            usize::try_from(words.wrapping_shl(3)).ok().filter(|_| sizes.iter().all(|[n, m]| *n >= 0 || *m >= 0))
        };
        (head, size.filter(|&n| n > 0), inpop)
    }

    fn constants(&self) -> Constants {
        let mut all: Vec<(String, f64)> = Vec::new();
        for i in 0..400 {
            let name: String = self.head.bytes[252 + i * 6..258 + i * 6].iter().map(|&b| if b.is_ascii() { b as char } else { '\u{fffd}' }).collect();
            let name = name.trim_matches(|c| c <= ' ');
            // the first blank name is the end
            if name.is_empty() || self.size + 8 * i + 8 > self.head.bytes.len() { break; }
            let value = self.head.double(self.size + 8 * i);
            match all.iter_mut().find(|c| c.0 == name) { Some(c) => c.1 = value, None => all.push((name.into(), value)) }
        }
        // INPOP files have these two only elsewhere
        for (name, at) in [("AU", 2680), ("EMRAT", 2688)] { if !all.iter().any(|c| c.0 == name) { all.push((name.into(), self.head.double(at))); } }
        Constants(all)
    }
}

/// The reading of a date in TCB.
#[cold]
pub(super) fn tcb(date: Epoch) -> TimeOffset { date.0 + Scale::Tcb.offset_from_tai(date) }

/// How the numbers of a file are meant.
struct Meaning { unit: f64, components: usize, scale: Scale<'static>, tcb: bool }

impl Meaning {
    fn of(header: &Header, constants: &Constants) -> Self {
        let mut own = Self { unit: 1000.0, components: 3, scale: Scale::Tdb, tcb: false };
        if !header.inpop { return own; }
        let of = |name: &str| constants.get(name).filter(|x| !x.is_nan());
        // the remainder nearest to zero
        if of("FORMAT").is_some_and(|f| (f - 10.0 * (f / 10.0).round_ties_even()) as i32 != 1) { own.components = 6; }
        if of("UNITE").is_some_and(|u| u as i32 == 0) { own.unit = constants.astronomical_unit(); }
        if of("TIMESC").is_some_and(|t| t as i32 == 1) { (own.scale, own.tcb) = (Scale::Tcb, true); }
        own
    }

    /// The first and the last date of a file.
    fn dates(&self, header: &Header) -> [Epoch; 2] { [2652, 2660].map(|at| self.scale.to_epoch(&header.head.date(at))) }
}

/// The files read so far. Where they overlap, the first one counts.
#[derive(Default)]
pub(crate) struct Files { constants: Option<Constants>, read: Vec<OneFile> }

/// What was read of a file, with the first and the last date of its records, whose pieces hold for a number of days whatever the last date is; the dates from its header; what is wrong behind these records, or with the whole file if there are none; and the bodies whose data
/// are not where the header says, of which there is nothing here (Orekit breaks off with an index that is too large when it comes to them, but gives the others).
struct OneFile { tracks: [Track; 11], records: Vec<[Epoch; 2]>, days: f64, dates: [Epoch; 2], fault: Option<Fault>, at: At, outside: [bool; 11] }

/// Where a file is: its place by the number, and the archive (the outer one, if there is another in it).
#[derive(Clone, Default)]
pub(crate) struct At { pub(crate) place: usize, pub(crate) archive: Option<String>, pub(crate) ending: Ending }

#[derive(Clone, Copy, Debug, PartialEq)]
enum Fault {
    /// Orekit goes on with the next file.
    File,
    /// The file is damaged, and Orekit does not read the others of its archive, or of its place if it is in none.
    Place,
}

/// How far around a date Orekit reads the files (s).
const AROUND: f64 = 50.0 * JULIAN_DAY;

/// At most so many pieces of a body are in one hundred days, with one more on each side.
const MOST: usize = 28;

/// What is needed: from a date to a later one.
type Span = [Epoch; 2];

fn around(date: Epoch) -> Span { [-AROUND, AROUND].map(|t| date.shifted(t)) }

impl OneFile {
    /// Whether a piece with this start is in a record. Days of TCB are a little shorter.
    fn holds(&self, record: &[Epoch; 2], start: Epoch) -> bool { (-1.0..self.days * JULIAN_DAY - 1.0).contains(&start.since(record[0])) }

    /// How many records Orekit reads up to a date: those before the first one that is later. The dates of damaged ones may be in any order.
    fn reads(&self, to: Epoch) -> usize { self.records.iter().position(|r| r.iter().all(|&t| t > to)).unwrap_or(self.records.len()) }

    /// The pieces in the records that are kept, by their places.
    fn pieces_of(&self, body: usize, kept: &[bool]) -> Vec<usize> {
        let (starts, records) = (&self.tracks[body].starts, || self.records.iter().zip(kept).filter(|r| *r.1));
        (0..starts.len()).filter(|&p| records().any(|(r, _)| self.holds(r, starts[p].0))).collect()
    }

    /// Whether Orekit reads the records of the file for what is between two dates.
    fn is_needed(&self, [from, to]: Span) -> bool { self.dates[0] < to && self.dates[1] > from }

    /// The records that Orekit takes for what is between two dates.
    fn touched(&self, span: Span) -> impl Iterator<Item = usize> + '_ {
        let [from, to] = span;
        (0..self.reads(to)).filter(move |&k| self.is_needed(span) && self.records[k][0] <= to && self.records[k][1] >= from)
    }

    /// The starts of the pieces in these records.
    fn pieces(&self, body: usize, span: Span) -> impl Iterator<Item = Epoch> + '_ {
        let [_, to] = span;
        let records: Vec<&[Epoch; 2]> = self.touched(span).map(|k| &self.records[k]).collect();
        let starts = &self.tracks[body].starts;
        let earliest = records.iter().map(|r| r[0]).min().unwrap_or(to).shifted(-1.0);
        let (first, last) = (starts.partition_point(|s| s.0 < earliest), starts.partition_point(|s| records.iter().any(|r| s.0.since(r[0]) < self.days * JULIAN_DAY)));
        starts[first..last.max(first)].iter().map(|s| s.0).filter(move |&start| records.iter().any(|r| self.holds(r, start)))
    }

    /// Which body has no data where the header says.
    fn outside(&self) -> Option<String> { self.outside.iter().position(|&b| b).map(|i| bad(&format!("the data for {:?} lie outside its records", Body::ALL[i]))) }

    /// What Orekit finds wrong if it reads what it needs between two dates.
    fn fault_in(&self, span: Span) -> Option<Fault> { self.fault.filter(|_| self.is_needed(span) && self.reads(span[1]) == self.records.len()) }
}

impl Files {
    /// Adds a file. The first file with a header gives the constants.
    pub(crate) fn add(&mut self, bytes: &[u8], how: &Reading) -> Outcome {
        let (file, why) = self.read_file(bytes, how)?;
        why.or_else(|| file.outside()).map_or(Ok(()), Err)?;
        self.read.push(file);
        Ok(())
    }

    /// Notes which archives end too early behind the files with ephemerides in them.
    pub(crate) fn end_archives(&mut self, archives: &[String]) {
        for path in archives {
            let outer = path.split_once("!/").map_or(path.as_str(), |p| p.0);
            if let Some(last) = self.read.iter_mut().rfind(|f| f.at.archive.as_deref() == Some(outer)) && last.at.ending == Ending::Fine { last.at.ending = Ending::Cut("the archive ends too early".into()); }
        }
    }

    /// Whether there is a header, which is where Orekit takes the constants from.
    pub(crate) fn check_header(bytes: &[u8]) -> Outcome<()> { Header::new(bytes).map(|_| ()) }

    /// Whether what is there ends within the header.
    pub(crate) fn is_cut(bytes: &[u8]) -> bool { Header::is_cut(bytes) }

    /// The same like Orekit, which has the records before one that is wrong, also those before the place from which on a file is `damaged`. The
    /// answer is whether Orekit can use the file for some dates, and the reason if there is not all.
    pub(crate) fn add_like_orekit(&mut self, bytes: &[u8], at: At, damaged: bool, how: &Reading) -> (bool, Option<String>) {
        let cut = damaged && Header::is_cut(bytes);
        let always = [-1.0e15, 1.0e15].map(|t| Epoch::J2000.shifted(t));
        // it never comes to what is behind a file that is damaged in its header, not even to take constants from there
        if self.read.iter().any(|f| f.fault == Some(Fault::Place) && f.dates == always && f.at.place == at.place && (f.at.archive.is_none() || f.at.archive == at.archive)) { return (false, None); }
        let (file, why) = self.read_file(bytes, how).unwrap_or_else(|why| (OneFile { tracks: Default::default(), records: Vec::new(), days: 0.0, dates: always, fault: None, at: At::default(), outside: [false; 11] }, Some(why)));
        // a header that is cut off is as bad as any other damage
        let fault = if why.is_some() && !cut { Some(Fault::File) } else if damaged { Some(Fault::Place) } else { None };
        let why = why.or_else(|| file.outside());
        self.read.push(OneFile { fault, at, ..file });
        (file.dates != always, why)
    }

    /// What is in a file, and what is wrong with it after that.
    fn read_file(&mut self, bytes: &[u8], how: &Reading) -> Outcome<(OneFile, Option<String>)> {
        let header = Header::new(bytes)?;
        let constants = self.constants.get_or_insert_with(|| header.constants());
        let [au, ratio] = [2680, 2688].map(|at| header.head.double(at));
        let au = 1000.0 * au;
        if !(1.4e11..=1.6e11).contains(&au) || !(80.0..=82.0).contains(&ratio) { return Err(bad("bad constants")); }
        if (constants.astronomical_unit() - au).abs() >= 10.0 { return Err("the astronomical unit is not that of the other files".into()); }
        if (constants.earth_moon_ratio() - ratio).abs() >= 1.0e-5 { return Err("the ratio of the masses of the Earth and the Moon is not that of the other files".into()); }
        let meaning = Meaning::of(&header, constants);
        if how.is_strict() && bytes.len() < 3 * header.size { return Err(bad("no data")); }
        let (mut tracks, mut records): ([Track; 11], _) = (Default::default(), Vec::new());
        let mut outside = [false; 11];
        // Orekit also takes numbers from before the data, where the dates are
        let why = read_records(&header, &meaning, if how.is_strict() { 3 } else { 1 }, &mut tracks, &mut records, &mut outside)?;
        Ok((OneFile { outside, tracks: tracks.map(Track::in_order), records, days: header.head.double(2668), dates: meaning.dates(&header), fault: None, at: At::default() }, why))
    }

    /// What there is between two dates, or everything. Bodies without records are nowhere at all dates.
    pub(crate) fn finish(mut self, span: Option<(Epoch, Epoch)>, how: &Reading) -> Option<(Ephemeris, Constants)> {
        let constants = self.constants.take()?;
        if !how.is_strict() { self.without_errors(); }
        let mut tracks: [Vec<Track>; 11] = Default::default();
        for file in self.read { for (all, track) in tracks.iter_mut().zip(file.tracks) { join(all, track); } }
        if !how.is_strict() { for all in &mut tracks { without_lonely(all); } }
        for all in &mut tracks { ends_later(all); }
        if let Some((from, to)) = span { for track in tracks.iter_mut().flatten() { *track = track.between(from, to); } }
        let gm = Body::ALL.map(|b| constants.gm(b.into()));
        let mut others = Vec::new();
        let mut bodies = Body::ALL.iter();
        let tracks = tracks.map(|all| {
            let (body, mut all) = (*bodies.next().unwrap(), all.into_iter());
            let first = all.next().unwrap_or_default();
            others.extend(all.map(|track| (body, track)));
            first
        });
        Some((Ephemeris { tracks, others, earth_moon_ratio: constants.earth_moon_ratio(), gm, poles: Vec::new(), formulas: Vec::new() }, constants))
    }

    /// The files that Orekit reads for a body between two dates; none if that fails, since it forgets what it has read then. It ends at the first place in which a file is read without an error, if
    /// no damaged file or archive has ended the search there. It takes no more files when it has pieces from before to after what is needed, and
    /// one piece is not enough.
    fn read_for(&self, body: usize, span: Span) -> Option<Vec<bool>> {
        let [start, end] = span;
        let mut read = vec![false; self.read.len()];
        let [mut first, mut last] = [1.0e15, -1.0e15].map(|t| Epoch::J2000.shifted(t));
        for place in 0..=self.read.iter().map(|f| f.at.place).max()? {
            let (mut good, mut left, mut ends): (Vec<&At>, Vec<&At>, bool) = (Vec::new(), Vec::new(), false);
            for (file, read) in self.read.iter().zip(&mut read).filter(|f| f.0.at.place == place) {
                let enough = first < start && last > end;
                if left.iter().any(|at| at.archive == file.at.archive) { continue; }
                if !enough { *read = true; for piece in file.pieces(body, span) { (first, last) = (first.min(piece), last.max(piece)); } }
                let fault = file.fault_in(span).filter(|_| !enough);
                // the end of an archive is an error also if nothing is read any more
                let place = match file.at.ending { Ending::Fine => fault == Some(Fault::Place), Ending::Cut(_) => true, Ending::Next(_) => fault != Some(Fault::File) };
                if place && file.at.archive.is_none() { ends = true; break; }
                if place { left.push(&file.at); } else if fault.is_none() && !enough { good.push(&file.at); }
            }
            if !ends && good.iter().any(|at| left.iter().all(|l| l.archive != at.archive)) { return Some(read).filter(|_| first < last); }
        }
        None
    }

    /// Leaves the records that Orekit gives if it is asked for the right dates before: it keeps those that it has read around a date, if that succeeds, and goes on from there.
    fn without_errors(&mut self) {
        // an archive that ends too early behind its first ephemeris file is an error before this, since Orekit looks for the constants first
        if self.read.iter().all(|f| f.fault.is_none()) {
            let first = self.read.iter().map(|f| f.at.place).min();
            return self.read.retain(|f| Some(f.at.place) == first);
        }
        let ends = self.read.iter().filter(|f| f.fault.is_some()).flat_map(|f| f.dates.iter().chain(f.records.iter().flatten()).copied());
        let ends: Vec<Epoch> = ends.collect();
        let mut kept: Vec<[Vec<bool>; 11]> = (0..self.read.len()).map(|i| std::array::from_fn(|body| {
            // what it reads changes at these dates only
            let mut changes: Vec<Epoch> = ends.iter().copied().chain(self.read.iter().flat_map(|f| f.tracks[body].starts.iter().map(|s| s.0))).flat_map(|d| [d.shifted(-AROUND), d.shifted(AROUND)]).collect();
            changes.sort();
            let file = &self.read[i];
            let reached = |k: usize, [from, to]: [Epoch; 2]| {
                let (first, last) = (from.shifted(1.0 - AROUND), to.shifted(AROUND - 1.0));
                // damaged records may end long before they start
                if last < first { return false; }
                let between = &changes[changes.partition_point(|&d| d < first)..changes.partition_point(|&d| d <= last)];
                let dates = [first, last].into_iter().chain(between.iter().flat_map(|&d| [d.shifted(-1.0), d.shifted(1.0)]).filter(|&d| first <= d && d <= last));
                dates.into_iter().any(|date| file.reads(around(date)[1]) > k && self.read_for(body, around(date)).is_some_and(|read| read[i]))
            };
            file.records.iter().enumerate().map(|(k, r)| reached(k, *r)).collect()
        })).collect();
        for body in 0..11 { while self.goes_on(body, &mut kept) {} }
        for (file, kept) in self.read.iter_mut().zip(kept) {
            for (body, kept) in kept.iter().enumerate() {
                let pieces = file.pieces_of(body, kept);
                if pieces.len() < file.tracks[body].starts.len() { file.tracks[body] = file.tracks[body].only(&pieces); }
            }
        }
    }

    /// Adds the records that Orekit reads when it goes on from the last piece that it has by one or two steps, or from the first one by one back. This is much less than what
    /// it reads around a date, so that it may not come to what is damaged. The answer is whether there are any.
    fn goes_on(&self, body: usize, kept: &mut [[Vec<bool>; 11]]) -> bool {
        let mut starts: Vec<(Epoch, f64)> = self.read.iter().zip(&*kept).flat_map(|(file, kept)| file.pieces_of(body, &kept[body]).into_iter().map(|p| (file.tracks[body].starts[p].0, file.tracks[body].duration))).collect();
        starts.sort_by_key(|s| s.0);
        starts.dedup_by_key(|s| s.0);
        let mut spans: Vec<Span> = Vec::new();
        for all in starts.chunk_by(|a, b| b.0.since(a.0) < 1.5 * a.1) {
            let [first, last] = [all[0].0, all[all.len() - 1].0];
            // A step is the mean one of the pieces that it has, of which there may be more or fewer. It counts whether that ends just before or after the start of the next record, since not all days in TDB are equally long.
            for (n, other) in all.iter().rev().take(MOST).enumerate().skip(1) {
                let step = last.since(other.0) / n as f64;
                spans.extend([1.0, 2.0].map(|k| [last, last.shifted(step * k)]));
            }
            for (n, other) in all.iter().take(MOST).enumerate().skip(1) { spans.push([first.shifted(-(other.0.since(first) / n as f64)), first]); }
        }
        let mut more = false;
        for span in spans {
            let Some(read) = self.read_for(body, span) else { continue };
            for (i, file) in self.read.iter().enumerate().filter(|&(i, _)| read[i]) { for k in file.touched(span) { more |= !std::mem::replace(&mut kept[i][body][k], true); } }
        }
        more
    }
}

/// Reads the records of a file, up to one with an error, which is the result then. An error is one of the header. The data of a body begin at least at the number `start` of a
/// record; those that do not are left out.
fn read_records(header: &Header, meaning: &Meaning, start: i64, tracks: &mut [Track; 11], records: &mut Vec<[Epoch; 2]>, outside: &mut [bool; 11]) -> Outcome<Option<String>> {
    let Header { head, size, .. } = header;
    let date = |record: &Record, at: usize| meaning.scale.to_epoch(&record.date(at));
    if ![2652, 2660].iter().all(|&at| is_day(head.double(at))) { return Err(bad("bad header")); }
    let [first, last] = meaning.dates(header);
    let days = head.double(2668);
    let index: [[i64; 3]; 11] = std::array::from_fn(|i| [0, 4, 8].map(|k| head.int(2696 + 12 * i + k)));
    if last <= first || index.iter().flatten().any(|&v| v < 0) || (2828..2840).step_by(4).any(|at| head.int(at) < 0) || !(days > 0.0 && days < 100.0) { return Err(bad("bad header")); }
    for (id, [first, terms, pieces]) in index.map(|v| v.map(|n| n as usize)).into_iter().enumerate() {
        if pieces == 0 || terms == 0 { continue; }
        let end = (first as u128).wrapping_sub(1).wrapping_add((meaning.components * (pieces - 1) + 3) as u128 * terms as u128);
        if first < start as usize || end > *size as u128 / 8 {
            outside[id] = true;
            continue;
        }
        (tracks[id].duration, tracks[id].terms, tracks[id].tcb) = (piece(days, pieces).to_f64(), terms, meaning.tcb);
    }
    for record in head.bytes[(2 * size).min(head.bytes.len())..].chunks_exact(*size) {
        let record = Record { bytes: record, big: head.big };
        if ![0, 8].iter().all(|&at| is_day(record.double(at))) { return Ok(Some(bad("a record without dates"))); }
        let (from, to) = (date(&record, 0), date(&record, 8));
        if from < first || to > last { return Ok(Some(bad("a record outside the dates of the file"))); }
        records.push([from, to]);
        for (track, [first, terms, pieces]) in tracks.iter_mut().zip(index.map(|v| v.map(|n| n as usize))) {
            if track.terms == 0 { continue; }
            for i in 0..pieces {
                let begin = piece_start(meaning.scale, from, piece(days, pieces), i);
                track.starts.push((begin, begin.0 + meaning.scale.offset_from_tai(begin)));
                let at = first - 1 + meaning.components * i * terms;
                track.coefficients.extend((at..at + 3 * terms).map(|j| meaning.unit * record.double(8 * j)));
            }
        }
    }
    Ok(None)
}

/// Whether a number can be a Julian day, as those of Orekit's dates.
fn is_day(t: f64) -> bool { t.abs() < 2.0e9 }

/// How long each of the pieces of a record holds.
fn piece(days: f64, pieces: usize) -> TimeOffset { TimeOffset::from_f64(days).div(pieces as i64).mul(86400) }

impl Track {
    /// The same with only the pieces that are wanted, by their places.
    fn only(&self, wanted: &[usize]) -> Self {
        let n = 3 * self.terms;
        Self { starts: wanted.iter().map(|&i| self.starts[i]).collect(), coefficients: wanted.iter().flat_map(|&i| &self.coefficients[n * i..n * (i + 1)]).copied().collect(), ..*self }
    }

    fn between(&self, from: Epoch, to: Epoch) -> Self {
        self.only(&(0..self.starts.len()).filter(|&i| { let start = self.starts[i].0; start <= to && from.since(start) <= self.duration + 0.001 }).collect::<Vec<_>>())
    }

    /// The pieces in the order of their dates, the first of those for the same date.
    fn in_order(self) -> Self {
        if self.starts.windows(2).all(|w| w[0].0 < w[1].0) { return self; }
        let mut order: Vec<usize> = (0..self.starts.len()).collect();
        order.sort_by_key(|&i| self.starts[i].0);
        order.dedup_by_key(|i| self.starts[*i].0);
        self.only(&order)
    }

    /// Whether there is no piece for the one of another file that begins at a date.
    fn is_free(&self, start: Epoch) -> bool {
        let i = self.starts.partition_point(|s| s.0 <= start);
        i == 0 || start.since(self.starts[i - 1].0) > self.duration - 0.001
    }
}

/// Adds the pieces of a file for the dates that the ones before do not have.
fn join(all: &mut Vec<Track>, file: Track) {
    let new: Vec<usize> = (0..file.starts.len()).filter(|&i| all.iter().all(|t| t.is_free(file.starts[i].0))).collect();
    if new.is_empty() { return; }
    let new = if new.len() == file.starts.len() { file } else { file.only(&new) };
    let Some(track) = all.iter_mut().find(|t| (t.duration, t.terms, t.tcb) == (new.duration, new.terms, new.tcb)) else { return all.push(new) };
    let sorted = track.starts.last().unwrap().0 < new.starts[0].0;
    track.starts.extend(new.starts);
    track.coefficients.extend(new.coefficients);
    if !sorted { *track = std::mem::take(track).in_order(); }
}

/// At exactly the date at which the last piece starts, Orekit takes the one before it, since it looks for two pieces from there on.
fn ends_later(all: &mut [Track]) {
    let mut starts: Vec<(Epoch, usize, usize)> = all.iter().enumerate().flat_map(|(k, t)| t.starts.iter().enumerate().map(move |(i, s)| (s.0, k, i))).collect();
    starts.sort_by_key(|s| s.0);
    for i in 1..starts.len() {
        let (start, k, piece) = starts[i];
        if starts.get(i + 1).is_none_or(|next| next.0.since(start) > AROUND) { all[k].starts[piece].0 = just_after(start); }
    }
}

/// Takes away the pieces that Orekit cannot use, since it reads those up to fifty days from a date and wants two of them.
fn without_lonely(all: &mut Vec<Track>) {
    let mut starts: Vec<(Epoch, f64)> = all.iter().flat_map(|t| t.starts.iter().map(|s| (s.0, t.duration))).collect();
    starts.sort_by_key(|s| s.0);
    let near = |a: &(Epoch, f64), b: &(Epoch, f64)| b.0.since(a.0) - a.1 <= 100.0 * JULIAN_DAY;
    let lonely: Vec<Epoch> = (0..starts.len()).filter(|&i| !(i > 0 && near(&starts[i - 1], &starts[i]) || starts.get(i + 1).is_some_and(|next| near(&starts[i], next)))).map(|i| starts[i].0).collect();
    if lonely.is_empty() { return; }
    for track in all.iter_mut() {
        let kept: Vec<usize> = (0..track.starts.len()).filter(|&i| !lonely.contains(&track.starts[i].0)).collect();
        *track = track.only(&kept);
    }
    all.retain(|t| !t.starts.is_empty());
}

#[cfg(test)]
mod tests {
    use super::*;

    fn day(t: f64) -> Epoch { Epoch::J2000.shifted(t * JULIAN_DAY) }

    fn track(starts: &[f64]) -> Track {
        Track { duration: JULIAN_DAY, terms: 1, starts: starts.iter().map(|&t| (day(t), day(t).0)).collect(), coefficients: starts.iter().flat_map(|&t| [t; 3]).collect(), tcb: false }
    }

    fn one(archive: Option<&str>) -> OneFile {
        let at = At { archive: archive.map(Into::into), ..At::default() };
        OneFile { tracks: Default::default(), records: vec![[day(5.0), day(6.0)]], days: 1.0, dates: [day(5.0), day(10.0)], fault: None, at, outside: [false; 11] }
    }

    #[test]
    fn the_shortest_header() {
        let why = |n| Header::new(&vec![0; n]).err().unwrap();
        assert!(why(2859).contains("too short") && why(2860).contains("size of its records"));
        assert!(is_day(-1.9e9) && !is_day(2.0e9));
    }

    #[test]
    fn which_dates_a_file_has() {
        let file = one(None);
        assert_eq!([-1.5, -1.0, 0.0, 86398.5, 86399.0].map(|t| file.holds(&file.records[0], day(5.0).shifted(t))), [false, true, true, true, false]);
        assert_eq!([[1.0, 4.0], [1.0, 7.0], [6.0, 7.0], [9.0, 12.0], [11.0, 12.0]].map(|s| file.is_needed(s.map(day))), [false, true, true, true, false]);
        assert!(track(&[0.0]).is_free(day(1.0)) && !track(&[0.0]).is_free(day(0.999)) && track(&[0.0]).is_free(day(-0.5)));
    }

    #[test]
    fn only_the_last_file_of_an_archive_is_cut() {
        let mut files = Files { constants: None, read: [Some("a.zip"), Some("a.zip"), Some("b.zip"), None].map(one).into() };
        files.end_archives(&["a.zip!/c.zip".into()]);
        assert_eq!(files.read.iter().map(|f| matches!(f.at.ending, Ending::Cut(_))).collect::<Vec<_>>(), [false, true, false, false]);
    }

    #[test]
    fn pieces_are_put_in_order() {
        let mut all = vec![track(&[10.0])];
        join(&mut all, track(&[5.0, 10.5, 15.0]));
        assert_eq!((all.len(), &all[0].coefficients[..]), (1, &[5.0, 5.0, 5.0, 10.0, 10.0, 10.0, 15.0, 15.0, 15.0][..]));
        // a piece needs another one that begins at most 100 days after its end
        for (gap, n) in [(100.0, 2), (100.0005, 0)] {
            let mut all = vec![track(&[0.0, 1.0 + gap])];
            without_lonely(&mut all);
            assert_eq!(all.iter().map(|t| t.starts.len()).sum::<usize>(), n, "{gap}");
        }
    }

    #[test]
    fn barycentric_time_of_java() {
        let date = Scale::Tai.to_epoch(&crate::time::DateTime::new(2015, 3, 4, 5, 6, 7.25).unwrap());
        assert_eq!(tcb(date) - date.0, TimeOffset { seconds: 50, attos: 861_758_136_503_837_478 });
    }
}
