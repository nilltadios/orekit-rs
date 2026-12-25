//! Files with data for the other modules, such as those of the `orekit-data` archive.
//!
//! They are found by their names: in folders and the folders in them, in ZIP archives and the archives in them, and compressed ones (`.gz`, `.Z`, Hatanaka).
//!
//! Orekit skips a file or archive that it cannot read if it finds another one with the wanted data. Here such a file is an error, or left out like in Orekit: see [`Data::read`].
//! What Java hands on of a damaged file that is compressed twice, or compressed in an archive, depends on the sizes of its buffers, and it goes on after the damage in a Hatanaka file
//! from a damaged archive or `.Z` file. Both only matter if what is read there is wrong too: such files are left out with the others in their place or archive.
use crate::compress::{uncompress_into, MOST_BITS};
use crate::gnss::observation::{uncompress_or_fault, Fault};
use crate::frames::{Conventions, Earth, Eop, EopFormat, ItrfVersions};
use crate::inflate::{gunzip_into, Archive};
use crate::reading::Reading;
use std::borrow::Cow;
use std::fs;
use crate::time::{Utc, JULIAN_DAY};
use std::path::PathBuf;

type Outcome<T> = Result<T, String>;

pub struct DataFile {
    /// Without the folder and the endings of compressed files, such as `finals2000A.all` for `finals2000A.all.gz`.
    pub name: String,
    /// Where the file is; for one in an archive the path of the archive, `!/` and the path in it.
    pub path: String,
    pub content: Vec<u8>,
    /// Why there is no more content, if the file or its archive is damaged. Only [`Data::read`] like Orekit gives such files.
    pub damage: Option<String>,
}

impl DataFile { pub fn text(&self) -> Cow<'_, str> { String::from_utf8_lossy(&self.content) } }

/// Places with data: folders, ZIP archives and single files.
pub struct Data { roots: Vec<PathBuf> }

impl Data {
    pub fn new(roots: impl IntoIterator<Item: Into<PathBuf>>) -> Self { Self { roots: roots.into_iter().map(Into::into).collect() } }

    /// The files whose names are wanted, from the first place that has some. Files of a folder are in the order of their names, folders among them.
    pub fn find(&self, wanted: impl Fn(&str) -> bool) -> Outcome<Vec<DataFile>> {
        let mut found = Vec::new();
        self.visit(wanted, |file| { found.push(file); true })?;
        Ok(found)
    }

    /// The first file whose name is wanted.
    pub fn first(&self, wanted: impl Fn(&str) -> bool) -> Outcome<Option<DataFile>> {
        let mut found = None;
        self.visit(wanted, |file| { found = Some(file); false })?;
        Ok(found)
    }

    /// Hands files over one after the other, in the order of [`Data::find`], until `more` says that it needs no more.
    pub fn visit(&self, wanted: impl Fn(&str) -> bool, mut more: impl FnMut(DataFile) -> bool) -> Outcome<()> {
        self.read(wanted, &mut Reading::strict(), |_| Ok(()), |file, ()| more(file))
    }

    /// Reads files, in the order of [`Data::find`], and hands them over with what was read, until `more` says that it needs no more.
    ///
    /// Strictly, a file that cannot be read is an error. Like Orekit ([`Reading::like_orekit`]), it is left out, and with it the rest of the files in its place, or in its archive, if it
    /// cannot be uncompressed. The following places are searched too if a place has no other file with a wanted name. The result is an error only if there is none at all; `more`
    /// may have got files before. A place that is an archive is one like those in a folder.
    pub fn read<T>(&self, wanted: impl Fn(&str) -> bool, how: &mut Reading, mut parse: impl FnMut(&DataFile) -> Outcome<T>, more: impl FnMut(DataFile, T) -> bool) -> Outcome<()> {
        // the content of a damaged file is of no use
        let parse = |file: &DataFile| match &file.damage { Some(why) => Err(Stop::Place(why.clone())), None => parse(file).map_err(Stop::File) };
        self.search(wanted, how, parse, more)
    }

    fn search<T>(&self, wanted: impl Fn(&str) -> bool, how: &mut Reading, parse: impl FnMut(&DataFile) -> Result<T, Stop>, keep: impl FnMut(DataFile, T) -> bool) -> Outcome<()> {
        Search { wanted, parse, keep, how, done: false }.places(&self.roots)
    }
}

/// Reads leap seconds and Earth orientation from the files with the usual names, as Orekit does by default.
impl Data {
    /// Leap seconds from the first file of `tai-utc.dat`, or else of `UTC-TAI.history`, or else of `LeapSecond.dat`.
    pub fn utc(&self) -> Outcome<Utc> {
        type Format = (&'static str, fn(&str) -> Outcome<Utc>);
        let formats: [Format; 3] = [("tai-utc.dat", Utc::parse_tai_utc_dat), ("UTC-TAI.history", Utc::parse_history), ("LeapSecond.dat", Utc::parse_agi)];
        for (name, parse) in formats { if let Some(file) = self.first(|n| n == name)? { return parse(&file.text()).map_err(|e| format!("{}: {e}", file.path)); } }
        Err("there is no file with leap seconds".into())
    }

    /// Leap seconds, and the Earth orientation of all files `finals`, `eopc04`, `bulletina` and `bulletinb` for some conventions, with the last published values for each day.
    /// `itrf-versions.conf` says for which realization of the ITRF they are. No more than five days may be missing at once.
    ///
    /// Without such files the result is an error; Orekit goes on without Earth orientation. As in Orekit, files with names like `finals2000A.daily.xml` are not used: [`Eop::parse_files`] can read them.
    pub fn earth(&self, conventions: Conventions, tides: bool) -> Outcome<Earth> {
        let (utc, versions) = (self.utc()?, self.first(|n| n == "itrf-versions.conf")?);
        let versions = versions.map_or(Ok(ItrfVersions::default()), |file| ItrfVersions::parse(&file.text()).map_err(|e| format!("{}: {e}", file.path)))?;
        let mut files = Vec::new();
        for format in [EopFormat::Finals, EopFormat::Xml, EopFormat::C04, EopFormat::BulletinB, EopFormat::BulletinA, EopFormat::Csv] {
            files.extend(self.find(|n| orientation(n, conventions) == Some(format))?.into_iter().map(|file| (format, file.text().into_owned(), file.path)));
        }
        if files.is_empty() { return Err("there is no file with Earth orientation".into()); }
        let eop = Eop::parse_files(files.iter().map(|(format, text, path)| (*format, path.as_str(), text.as_str())), &utc, conventions, tides, &versions)?;
        if let Some(gap) = eop.entries().windows(2).find(|w| w[1].date.since(w[0].date) > 5.0 * JULIAN_DAY) { return Err(format!("there is no Earth orientation between {:?} and {:?}", gap[0].date, gap[1].date)); }
        Ok(Earth { utc, eop })
    }
}

/// The format of a file with Earth orientation for some conventions, by its name.
fn orientation(name: &str, conventions: Conventions) -> Option<EopFormat> {
    let old = conventions == Conventions::Iers1996;
    let any = |name: &str, patterns: [&str; 4]| patterns.iter().any(|p| fits(name, p));
    let series = if old { "eopc04_##" } else { "eopc04_##_IAU2000" };
    if name.strip_prefix(if old { "finals." } else { "finals2000A." }).is_some_and(|rest| !rest.contains('.')) { return Some(EopFormat::Finals); }
    if name.strip_suffix(".xml").and_then(|n| n.split_once('.')).is_some_and(|(start, _)| fits(start, series)) { return Some(EopFormat::Xml); }
    if name.rsplit_once('.').is_some_and(|(start, end)| (start == "eopc04" || fits(start, series)) && fits(end, "##")) { return Some(EopFormat::C04); }
    if any(name, if old { ["bulletinb-###.txt", "bulletinb.###", "bulletinb_IAU1980-###.txt", "bulletinb_IAU1980.###"] } else { ["bulletinb-###.txt", "bulletinb.###", "bulletinb_IAU2000-###.txt", "bulletinb_IAU2000.###"] }) {
        return Some(EopFormat::BulletinB);
    }
    let volume = name.strip_prefix("bulletina-").and_then(|n| n.split_once('-')).filter(|(volume, _)| !volume.is_empty() && volume.bytes().all(|b| b"ivxlcdm".contains(&b)));
    if volume.is_some_and(|(_, week)| fits(week, "###.txt")) { return Some(EopFormat::BulletinA); }
    (["eopc04", "bulletina", "bulletinb"].iter().any(|s| name.starts_with(s)) && name.ends_with(".csv")).then_some(EopFormat::Csv)
}

/// Why a file or place is left out. Orekit has two kinds of exceptions: one leaves out the file, one also those that would follow in its place or archive.
pub(crate) enum Stop {
    File(String),
    Place(String),
    /// Nothing is read any more.
    All(String),
}

struct Search<'h, W, P, K> { wanted: W, parse: P, keep: K, how: &'h mut Reading, done: bool }

/// Whether a file was used.
type Used = Result<bool, Stop>;

impl<T, W: Fn(&str) -> bool, P: FnMut(&DataFile) -> Result<T, Stop>, K: FnMut(DataFile, T) -> bool> Search<'_, W, P, K> {
    fn places(&mut self, roots: &[PathBuf]) -> Outcome<()> {
        let mut last = None;
        for root in roots {
            let name = root.file_name().map_or(String::new(), |n| n.to_string_lossy().into_owned());
            match self.path(root.clone(), &name) { Ok(true) => return Ok(()), Ok(false) => {} Err(Stop::All(why)) => return Err(why), Err(Stop::File(why) | Stop::Place(why)) => last = Some(why) }
        }
        last.map_or(Ok(()), Err)
    }

    /// Notes why something is left out; the search ends if it is strict.
    fn stop(&mut self, why: Stop) -> Stop {
        let (Stop::File(text) | Stop::Place(text) | Stop::All(text)) = &why;
        let text = text.clone();
        match self.how.note(0, text.clone()) { Ok(()) => why, Err(_) => Stop::All(text) }
    }

    fn path(&mut self, path: PathBuf, name: &str) -> Used {
        let at = path.to_string_lossy().into_owned();
        if !path.is_dir() {
            let content = fs::read(&path).map_err(|e| format!("{at}: {e}"));
            if !is_archive(name) { return self.file(name, at, || content.map(|c| (c, None))); }
            // a damaged archive does not keep those beside it from being read
            let used = match content { Ok(content) => self.archive(&at, &content, None), Err(why) => Err(self.stop(Stop::Place(why))) };
            return used.map_err(|e| if let Stop::Place(why) = e { Stop::File(why) } else { e });
        }
        let entries = fs::read_dir(&path).and_then(|all| all.map(|e| e.map(|e| e.path())).collect::<Result<Vec<_>, _>>()).map_err(|e| self.stop(Stop::File(format!("{at}: {e}"))))?;
        let mut entries: Vec<_> = entries.into_iter().map(|p| (p.file_name().unwrap_or_default().to_string_lossy().into_owned(), p)).collect();
        // as Java compares texts
        entries.sort_by(|a, b| a.0.encode_utf16().cmp(b.0.encode_utf16()));
        let mut all = All::default();
        for (name, path) in entries { if !self.done { let used = self.path(path, &name); all.add(used)?; } }
        all.used()
    }

    /// `content` gives the bytes of the file, and why there are no more if it is damaged.
    fn file(&mut self, name: &str, path: String, content: impl FnOnce() -> Outcome<(Vec<u8>, Option<String>)>) -> Used {
        let (filters, name) = filters(name);
        if !(self.wanted)(&name) { return Ok(false); }
        let (mut content, mut damage) = content().map_err(|e| self.stop(Stop::Place(e)))?;
        // whether Java's readers of text lose the last part of 8192 characters: not if they know that there is nothing after it
        let mut parts = true;
        for (i, filter) in filters.iter().enumerate() {
            let mut out = Vec::with_capacity(4 * content.len());
            // Orekit cannot read a gzip file from a .Z file
            let end = if !self.how.is_strict() && i > 0 && matches!((&filters[i - 1], filter), (Filter::Unix, Filter::Gzip)) { Err(Stop::Place("a gzip file in a .Z file".into())) } else { {
                if *filter == Filter::Hatanaka && damage.is_some() { cut(&mut content, parts); }
                let mut own = if self.how.is_strict() { Reading::strict() } else { Reading::like_orekit() };
                let end = filter.apply(&content, &mut out, damage.is_some(), &mut own, &mut parts);
                if !self.how.is_strict() { for p in own.problems() { _ = self.how.note(p.line, format!("{path}: {}", p.what)); } }
                end
            } };
            content = out;
            match end {
                Err(Stop::Place(why)) => { damage.get_or_insert(why); }
                Err(Stop::File(why)) => return Err(self.stop(Stop::File(format!("{path}: {why}")))),
                Err(Stop::All(why)) => return Err(self.stop(Stop::All(format!("{path}: {why}")))),
                // what is damaged after the end of a gzip file is not read
                Ok(()) => if *filter == Filter::Gzip && !self.how.is_strict() && let Some(why) = damage.take() { _ = self.how.note(0, format!("{path}: {why}, after the end of the content")); }
            }
        }
        // the lines of a Hatanaka file have been cut before
        if damage.is_some() && filters.last() != Some(&Filter::Hatanaka) { cut(&mut content, parts); }
        let file = DataFile { name, path, content, damage };
        let read = match &file.damage {
            // the damage comes after what can be read, and is the reason if that can be read
            Some(why) if !self.how.is_strict() => (self.parse)(&file).and_then(|_| Err(Stop::Place(why.clone()))),
            Some(why) => Err(Stop::Place(why.clone())),
            None => (self.parse)(&file),
        };
        match read {
            Ok(read) => { self.done = !(self.keep)(file, read); Ok(true) }
            Err(Stop::File(why)) => Err(self.stop(Stop::File(format!("{}: {why}", file.path)))),
            Err(Stop::Place(why)) => Err(self.stop(Stop::Place(format!("{}: {why}", file.path)))),
            Err(Stop::All(why)) => Err(self.stop(Stop::All(format!("{}: {why}", file.path)))),
        }
    }

    /// `damage` says why the archive ends if it is one in a damaged archive.
    fn archive(&mut self, path: &str, archive: &[u8], damage: Option<String>) -> Used {
        let mut all = All::default();
        for entry in if self.how.is_strict() { Archive::new(archive) } else { Archive::like_java(archive) } {
            let entry = entry.map_err(|e| self.stop(Stop::Place(format!("{path}: {e}"))))?;
            let at = format!("{path}!/{}", entry.name);
            if entry.two_sizes { _ = self.how.note(0, format!("{at}: two sizes")); }
            let name = entry.name.rsplit('/').next().unwrap_or_default();
            if !entry.name.ends_with('/') && !self.done {
                let used = if is_archive(name) { self.archive(&at, &entry.content, entry.damage.clone()) } else { self.file(name, at.clone(), || Ok((entry.content, entry.damage.clone()))) };
                all.add(used)?;
            }
            if let Some(why) = entry.damage { return Err(self.stop(Stop::Place(format!("{at}: {why}")))); }
        }
        if let Some(why) = damage { return Err(self.stop(Stop::Place(format!("{path}: {why}")))); }
        all.used()
    }
}

/// What came of several files: an error only if none was used.
#[derive(Default)]
struct All { used: bool, last: Option<String> }

impl All {
    fn add(&mut self, used: Used) -> Result<(), Stop> {
        match used { Ok(used) => self.used |= used, Err(Stop::File(why)) => self.last = Some(why), Err(why) => return Err(why) }
        Ok(())
    }

    fn used(self) -> Used { match self.last { Some(why) if !self.used => Err(Stop::File(why)), _ => Ok(self.used) } }
}

fn is_archive(name: &str) -> bool { name.ends_with(".zip") || name.ends_with(".jar") }

/// Leaves the whole lines that Orekit reads of a damaged file, without the last part of 8192 characters if it is lost.
fn cut(content: &mut Vec<u8>, parts: bool) {
    const PART: usize = 8192;
    if parts {
        let starts: Vec<usize> = (0..content.len()).filter(|&i| content[i] & 0xC0 != 0x80).collect();
        if let Some(&end) = starts.get(starts.len() / PART * PART) { content.truncate(end); }
    }
    content.truncate(content.iter().rposition(|b| matches!(b, b'\n' | b'\r')).map_or(0, |i| i + 1));
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum Filter { Gzip, Unix, Hatanaka }

impl Filter {
    fn apply(self, file: &[u8], out: &mut Vec<u8>, damaged: bool, how: &mut Reading, parts: &mut bool) -> Result<(), Stop> {
        *parts = self != Self::Unix;
        match self {
            Self::Gzip => gunzip_into(file, out).map_err(|(why, whole)| { *parts = !whole; Stop::Place(why) }),
            Self::Unix => uncompress_into(file, out, how).map_err(match file { _ if damaged && file.len() < 3 => Stop::Place, [0x1F, 0x9D] => Stop::All, [0x1F, 0x9D, settings, ..] if settings & 0x1F > MOST_BITS => Stop::All, [0x1F, 0x9D, ..] => Stop::Place, _ => Stop::File }),
            Self::Hatanaka => {
                let text = uncompress_or_fault(&String::from_utf8_lossy(file), how).map_err(|(why, fault)| if fault == Fault::Java { Stop::All(why) } else if damaged && fault == Fault::End { Stop::Place(why) } else { Stop::File(why) })?;
                *out = text.into_bytes();
                Ok(())
            }
        }
    }
}

/// How to uncompress a file with this name, and its name then.
fn filters(name: &str) -> (Vec<Filter>, String) {
    let (mut filters, mut name) = (Vec::new(), name.to_string());
    loop {
        let (filter, plain) = if let Some(plain) = name.strip_suffix(".gz") { (Filter::Gzip, plain.to_string()) }
            else if let Some(plain) = name.strip_suffix(".Z") { (Filter::Unix, plain.to_string()) }
            else if let Some(plain) = rinex(&name) { (Filter::Hatanaka, plain) }
            else { return (filters, name) };
        filters.push(filter);
        name = plain;
    }
}

/// Compares a name with a pattern: `?` is a letter, a digit or _, `#` a digit, `*` a letter from a to x or 0.
fn fits(name: &str, pattern: &str) -> bool {
    name.len() == pattern.len() && name.bytes().zip(pattern.bytes()).all(|(b, p)| match p {
        b'?' => b.is_ascii_alphanumeric() || b == b'_',
        b'#' => b.is_ascii_digit(),
        b'*' => matches!(b, b'0' | b'a'..=b'x'),
        _ => b == p,
    })
}

/// The name of the RINEX file in a Hatanaka compressed one: `zimm0320.19o` in `zimm0320.19d`, `...MO.rnx` in `...MO.crx`.
fn rinex(name: &str) -> Option<String> {
    if let Some(plain) = name.strip_suffix(['d', 'D']) && ["????###*.##", "????###*##.##"].iter().any(|p| fits(plain, p)) { return Some(format!("{plain}o")); }
    name.strip_suffix(".crx").filter(|plain| fits(plain, "?????????_?_###########_##?_##?_??")).map(|plain| format!("{plain}.rnx"))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn names_of_earth_orientation() {
        use EopFormat::*;
        for (name, old, new) in [("finals.all", Some(Finals), None), ("finals2000A.data", None, Some(Finals)), ("finals2000A.all.xml", None, None), ("eopc04.62", Some(C04), Some(C04)), ("eopc04_08.62", Some(C04), None),
            ("eopc04_08_IAU2000.62", None, Some(C04)), ("eopc04_20.2022-now.xml", Some(Xml), None), ("eopc04_20.xml", None, None), ("eopc04_20.2022-now.csv", Some(Csv), Some(Csv)), ("bulletinb.270", Some(BulletinB), Some(BulletinB)),
            ("bulletinb_IAU2000-216.txt", None, Some(BulletinB)), ("bulletinb-21.txt", None, None), ("bulletina-xxvi-040.txt", Some(BulletinA), Some(BulletinA)), ("bulletina-26-040.txt", None, None)] {
            assert_eq!([Conventions::Iers1996, Conventions::Iers2003, Conventions::Iers2010].map(|c| orientation(name, c)), [old, new, new], "{name}");
        }
    }

    #[test]
    fn names_of_compressed_files() {
        for (name, plain, n) in [("finals.all.gz", "finals.all", 1), ("a.gz.Z.gz", "a", 3), ("zimm0320.19d.Z", "zimm0320.19o", 2), ("zimm032a15.19D", "zimm032a15.19o", 1), ("zimm032y.19d", "zimm032y.19d", 0),
            ("ZIMM00CHE_R_20190320000_15M_30S_MO.crx.gz", "ZIMM00CHE_R_20190320000_15M_30S_MO.rnx", 2), ("ZIMM.crx", "ZIMM.crx", 0), (".gz", "", 1)] {
            let (filters, found) = filters(name);
            assert_eq!((found.as_str(), filters.len()), (plain, n), "{name}");
        }
    }
}
