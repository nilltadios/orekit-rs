//! The ephemerides of a folder: several files put together, also those of the INPOP series, as Orekit's `JPLEphemeridesLoader` does it.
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
        let size = size.filter(|&n| n >= 2860 && 2 * n <= bytes.len()).ok_or_else(|| bad("bad size of its records"))?;
        Ok(Self { head, size, inpop })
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

/// What was read of a file; the dates from its header; and if there is an error behind it, the start of the last record before that.
struct OneFile { tracks: [Track; 11], dates: [Epoch; 2], error: Option<Epoch> }

/// How far around a date Orekit reads the files (s).
const AROUND: f64 = 50.0 * JULIAN_DAY;

impl OneFile {
    /// Whether Orekit comes to an error in this file if it reads what it needs for a date.
    fn fails(&self, date: Epoch) -> bool { self.error.is_some() && self.dates[0].since(date) < AROUND && date.since(self.dates[1]) < AROUND }
}

impl Files {
    /// Adds a file. The first file with a header gives the constants. If the reading is like Orekit's, the records before one that is wrong are kept, also those before the
    /// place from which on a file is `damaged`.
    pub(crate) fn add(&mut self, bytes: &[u8], damaged: bool, how: &mut Reading) -> Outcome {
        let header = Header::new(bytes)?;
        let constants = self.constants.get_or_insert_with(|| header.constants());
        let [au, ratio] = [2680, 2688].map(|at| header.head.double(at));
        let au = 1000.0 * au;
        if !(1.4e11..=1.6e11).contains(&au) || !(80.0..=82.0).contains(&ratio) { return Err(bad("bad constants")); }
        if (constants.astronomical_unit() - au).abs() >= 10.0 { return Err("the astronomical unit is not that of the other files".into()); }
        if (constants.earth_moon_ratio() - ratio).abs() >= 1.0e-5 { return Err("the ratio of the masses of the Earth and the Moon is not that of the other files".into()); }
        let meaning = Meaning::of(&header, constants);
        let mut found: [Track; 11] = Default::default();
        if how.is_strict() && bytes.len() < 3 * header.size { return Err(bad("no data")); }
        let end = tracks(&header, &meaning, &mut found);
        let last = match end { Ok(last) => last, Err((why, last)) => { if !how.is_strict() && let Some(last) = last { self.read.push(OneFile { tracks: found.map(Track::in_order), dates: meaning.dates(&header), error: Some(last) }); } return Err(why); } };
        self.read.push(OneFile { tracks: found.map(Track::in_order), dates: meaning.dates(&header), error: last.filter(|_| damaged) });
        Ok(())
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
        Some((Ephemeris { tracks, others, earth_moon_ratio: constants.earth_moon_ratio(), gm, poles: Vec::new() }, constants))
    }

    /// Orekit forgets what it has read for a date if it comes to an error and no other file is without one. It ends at the first record that begins too late, so only the last one before the error
    /// can never be used, and none if there are less than fifty days before that.
    fn without_errors(&mut self) {
        let kept: Vec<_> = self.read.iter().enumerate().map(|(i, file)| {
            let Some(last) = file.error else { return Default::default() };
            let alone = |date: Epoch| self.read.iter().enumerate().all(|(k, other)| k == i || other.fails(date));
            let first = file.tracks.iter().filter_map(|t| t.starts.first()).map(|s| s.0).min();
            let last = first.filter(|&first| last.since(first) <= AROUND).unwrap_or(last);
            std::array::from_fn::<_, 11, _>(|b| Some((0..file.tracks[b].starts.len()).filter(|&p| { let start = file.tracks[b].starts[p].0; start < last || !alone(start) }).collect::<Vec<_>>()))
        }).collect();
        for (file, kept) in self.read.iter_mut().zip(kept) { for (track, kept) in file.tracks.iter_mut().zip(kept) { if let Some(kept) = kept { *track = track.only(&kept); } } }
    }
}

/// Reads the records of a file and gives the start of the last one. The tracks have what came before an error, and with it is the start of the last record before it, if there is one.
fn tracks(header: &Header, meaning: &Meaning, tracks: &mut [Track; 11]) -> Result<Option<Epoch>, (String, Option<Epoch>)> {
    let Header { head, size, .. } = header;
    let date = |record: &Record, at: usize| meaning.scale.to_epoch(&record.date(at));
    if ![2652, 2660].iter().all(|&at| is_day(head.double(at))) { return Err((bad("bad header"), None)); }
    let [first, last] = meaning.dates(header);
    let days = head.double(2668);
    let index: [[i64; 3]; 11] = std::array::from_fn(|i| [0, 4, 8].map(|k| head.int(2696 + 12 * i + k)));
    if last <= first || index.iter().flatten().any(|&v| v < 0) || (2828..2840).step_by(4).any(|at| head.int(at) < 0) || !(days > 0.0 && days < 100.0) { return Err((bad("bad header"), None)); }
    for (id, [first, terms, pieces]) in index.map(|v| v.map(|n| n as usize)).into_iter().enumerate() {
        if pieces == 0 || terms == 0 { continue; }
        let end = (first as u128).wrapping_sub(1).wrapping_add((meaning.components * (pieces - 1) + 3) as u128 * terms as u128);
        if first < 3 || end > *size as u128 / 8 { return Err((bad(&format!("the data for {:?} lie outside its records", Body::ALL[id])), None)); }
        (tracks[id].duration, tracks[id].terms, tracks[id].tcb) = (piece(days, pieces).to_f64(), terms, meaning.tcb);
    }
    let mut before = None;
    for record in head.bytes[(2 * size).min(head.bytes.len())..].chunks_exact(*size) {
        let record = Record { bytes: record, big: head.big };
        if ![0, 8].iter().all(|&at| is_day(record.double(at))) { return Err((bad("a record without dates"), before)); }
        let (from, to) = (date(&record, 0), date(&record, 8));
        if from < first || to > last { return Err((bad("a record outside the dates of the file"), before)); }
        before = Some(from);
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
    Ok(before)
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
