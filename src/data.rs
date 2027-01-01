//! Files with data for the other modules, such as those of the `orekit-data` archive.
//!
//! They are found by their names: in folders and the folders in them, in ZIP archives and the archives in them, and compressed ones (`.gz`, `.Z`, Hatanaka).
//!
//! Orekit skips a file or archive that it cannot read if it finds another one with the wanted data. Here such a file is an error, or left out like in Orekit: see [`Data::read`].
//! What Java hands on of a damaged file that is compressed twice, or compressed in an archive, depends on the sizes of its buffers, and it goes on after the damage in a Hatanaka file
//! from a damaged archive or `.Z` file. Both only matter if what is read there is wrong too: such files are left out with the others in their place or archive.
use crate::compress::{uncompress_into, MOST_BITS};
use crate::gnss::observation::{uncompress_or_fault, Fault};
use crate::frames::{Conventions, Days, Earth, EopFormat, ItrfVersions};
use crate::inflate::{gunzip_into, Archive};
use crate::reading::Reading;
use std::borrow::Cow;
use std::fs;
use crate::time::{Utc, JULIAN_DAY};
use std::path::{Path, PathBuf};
use std::sync::Mutex;
mod places;
pub use places::{truncated, FileFilter, Filters, Place, Source, DATA_PATH};

type Outcome<T> = Result<T, String>;

pub struct DataFile {
    /// Without the folder and the endings of compressed files, such as `finals2000A.all` for `finals2000A.all.gz`.
    pub name: String,
    /// Where the file is; for one in an archive the path of the archive, `!/` and the path in it.
    pub path: String,
    pub content: Vec<u8>,
    /// Why there is no more content, if the file or its archive is damaged. Only [`Data::read`] like Orekit gives such files.
    pub damage: Option<String>,
    /// All bytes of a damaged file: Java's readers of text lose some of them, and `content` has only its whole lines.
    whole: Option<Vec<u8>>,
    pub(crate) ending: Ending,
}

/// What becomes of the archive of a file when the file is closed. Java's classes go to the next file of the archive then, and an error there is one of this file.
#[derive(Clone, Debug, Default, PartialEq)]
pub(crate) enum Ending {
    #[default] Fine,
    /// The archive ends within the file.
    Cut(String),
    /// It ends within the name of the next one. Java closes a file with another error twice, and does not notice this one then.
    Next(String),
}

impl DataFile {
    /// Whether nothing is wrong when a reader comes to the end and closes the file.
    pub(crate) fn is_whole(&self) -> bool { self.damage.is_none() && self.ending == Ending::Fine }

    /// What Orekit makes of a file for which there is this result, if its reader closes the file.
    pub(crate) fn closed<T>(&self, read: Outcome<T>, how: &mut Reading) -> Result<T, Stop> {
        let damage = match &self.ending { Ending::Cut(why) | Ending::Next(why) => { if read.is_ok() { return Err(Stop::Place(why.clone())); } self.damage.as_ref().or(Some(why)) } Ending::Fine => self.damage.as_ref() };
        Stop::of(read, how, damage.map(String::as_str))
    }

    pub fn text(&self) -> Cow<'_, str> { String::from_utf8_lossy(&self.content) }

    /// All bytes for readers of records, which do not lose anything before the damage.
    pub(crate) fn records(&self) -> &[u8] { self.whole.as_deref().unwrap_or(&self.content) }
}

/// Places with data: folders, ZIP archives, and lists of files; and the filters through which the files go, see [`Filters`].
pub struct Data { places: Vec<Place>, filters: Filters, loaded: Mutex<Vec<String>> }

impl Data {
    pub fn new(roots: impl IntoIterator<Item: Into<PathBuf>>) -> Self { Self::with(roots.into_iter().map(|r| Place::Path(r.into())), Filters::default()) }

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
        self.search(wanted, how, parse, more).map_err(Stop::why)
    }

    /// The error is [`Stop::All`] if nothing else is to be read either.
    fn search<T>(&self, wanted: impl Fn(&str) -> bool, how: &mut Reading, parse: impl FnMut(&DataFile) -> Result<T, Stop>, keep: impl FnMut(DataFile, T) -> bool) -> Result<(), Stop> {
        Search { wanted, parse, keep, how, done: false, dead: Vec::new(), data: self }.places(&self.places)
    }
}

/// Reads leap seconds and Earth orientation from the files with the usual names, as Orekit does by default.
impl Data {
    /// Leap seconds from the first file of `tai-utc.dat`, or else of `UTC-TAI.history`, or else of `LeapSecond.dat`.
    pub fn utc(&self) -> Outcome<Utc> { self.read_utc(&mut Reading::strict()) }

    /// The same, strictly or like Orekit, which goes on with the next file of the same name if one cannot be read, but not with those of the next name.
    pub fn read_utc(&self, how: &mut Reading) -> Outcome<Utc> {
        type Format = (&'static str, fn(&str, &mut Reading) -> Outcome<Utc>);
        let formats: [Format; 3] = [("tai-utc.dat", Utc::read_tai_utc_dat), ("UTC-TAI.history", Utc::read_history), ("LeapSecond.dat", Utc::read_agi)];
        for (name, read) in formats {
            let mut found = None;
            self.each(|n| n == name, how, |file, how| file.closed(read(&file.text(), how), how), |_, utc| { found = Some(utc); false }).map_err(Stop::why)?;
            if let Some(utc) = found { return Ok(utc); }
        }
        Err("there is no file with leap seconds".into())
    }

    /// Leap seconds, and the Earth orientation of all files `finals`, `eopc04`, `bulletina` and `bulletinb` for some conventions, with the last published values for each day.
    /// `itrf-versions.conf` says for which realization of the ITRF they are. No more than five days may be missing at once.
    ///
    /// Without such files the result is an error. As in Orekit, files with names like `finals2000A.daily.xml` are not used: [`Eop::parse_files`](crate::frames::Eop::parse_files) can read them.
    pub fn earth(&self, conventions: Conventions, tides: bool) -> Outcome<Earth> { self.read_earth(conventions, tides, &mut Reading::strict()) }

    /// The same, strictly or like Orekit, which leaves out files that it cannot read, all of a kind if it can read none of them, and all but those of EOP C04 without a good
    /// `itrf-versions.conf`. If there are none at all, there is no Earth orientation: the pole does not move, and UT1 is UTC.
    pub fn read_earth(&self, conventions: Conventions, tides: bool, how: &mut Reading) -> Outcome<Earth> {
        self.read_earth_of(|how| self.read_utc(how), conventions, tides, |name, format| orientation(name, conventions) == Some(format), 5.0 * JULIAN_DAY, how)
    }

    /// The same with these leap seconds, the names of the files of each format, and no more time than `longest_gap` (s) between two days.
    pub(crate) fn read_earth_of(&self, utc: impl FnOnce(&mut Reading) -> Outcome<Utc>, conventions: Conventions, tides: bool, names: impl Fn(&str, EopFormat) -> bool, longest_gap: f64, how: &mut Reading) -> Outcome<Earth> {
        let (versions, mut last) = match self.itrf_versions(how) { Ok(versions) => (Some(versions), None), Err(Stop::All(why)) => return Err(why), Err(why) => { let why = why.why(); if how.is_strict() { return Err(why); } (None, Some(why)) } };
        let utc = utc(how)?;
        let none = ItrfVersions::default();
        let mut days = Days::new(&utc, conventions, versions.as_ref().unwrap_or(&none));
        for format in [EopFormat::Finals, EopFormat::Xml, EopFormat::C04, EopFormat::BulletinB, EopFormat::BulletinA, EopFormat::Csv] {
            if versions.is_none() && format != EopFormat::C04 { continue; }
            let start = days.len();
            let read = self.each(|n| names(n, format), how, |file, how| {
                let start = days.len();
                // the parser of Java does not leave out wrong characters
                let valid = if format == EopFormat::Xml { std::str::from_utf8(&file.content).map_or_else(|e| e.valid_up_to(), |s| s.len()) } else { file.content.len() };
                let read = days.add(format, &file.path, &String::from_utf8_lossy(&file.content[..valid]), how);
                let read = if valid < file.content.len() && file.damage.is_none() { Stop::of(read, how, Some("characters that are not UTF-8")) } else { file.closed(read, how) };
                if read.is_err() { days.truncate(start); }
                read
            }, |_, ()| true);
            match read { Ok(()) => {} Err(Stop::All(why)) => return Err(why), Err(why) if how.is_strict() => return Err(why.why()), Err(why) => { days.truncate(start); last = Some(why.why()); } }
        }
        if days.len() == 0 {
            if let Some(why) = last { return Err(why); }
            how.must(0, "there is no file with Earth orientation")?;
        }
        let eop = days.finish(tides)?;
        if let Some(gap) = eop.entries().windows(2).find(|w| w[1].date.since(w[0].date) > longest_gap) { return Err(format!("there is no Earth orientation between {:?} and {:?}", gap[0].date, gap[1].date)); }
        Ok(Earth { utc, eop })
    }

    /// Orekit keeps the lines before one that it cannot read, but uses them only if there was a file without any lines before.
    fn itrf_versions(&self, how: &mut Reading) -> Result<ItrfVersions, Stop> {
        let (versions, mut empty, mut wrong) = (std::cell::RefCell::new(ItrfVersions::default()), false, None);
        self.each(|n| n == "itrf-versions.conf", how, |file, how| {
            let mut versions = versions.borrow_mut();
            let read = file.closed(versions.add(&file.text()), how);
            let Err(why) = read else { empty = true; return Ok(()) };
            if versions.is_empty() { return Err(why); }
            let why = why.why();
            if empty { how.must(0, why).map_err(Stop::File)?; return Err(Stop::Enough); }
            wrong = Some(format!("{}: {why}", file.path));
            Err(Stop::All(why))
        }, |_, ()| versions.borrow().is_empty()).map_err(|e| wrong.take().map_or(e, Stop::File))?;
        Ok(versions.into_inner())
    }

    /// Reads files with the way of reading that the reader of each needs.
    pub(crate) fn each<T>(&self, wanted: impl Fn(&str) -> bool, how: &mut Reading, mut read: impl FnMut(&DataFile, &mut Reading) -> Result<T, Stop>, more: impl FnMut(DataFile, T) -> bool) -> Result<(), Stop> {
        let mut noted = how.another();
        let read = |file: &DataFile| {
            let mut own = noted.another();
            let read = read(file, &mut own);
            noted.take(own, &file.path);
            read
        };
        let end = self.search(wanted, how, read, more);
        if !how.is_strict() { how.append(noted); }
        end
    }

    /// Hands over all files of each place, with the number of the place, and says which archives end too early. `parse` says whether a file was used.
    pub(crate) fn by_place(&self, wanted: impl Fn(&str) -> bool, how: &mut Reading, mut parse: impl FnMut(usize, &DataFile, &mut Reading) -> bool) -> Vec<String> {
        let mut dead = Vec::new();
        for (i, place) in self.places.iter().enumerate() {
            let mut noted = how.another();
            let read = |file: &DataFile| if parse(i, file, &mut noted) { Ok(()) } else { Err(Stop::Unfit) };
            let mut search = Search { wanted: &wanted, parse: read, keep: |_, ()| true, how: &mut *how, done: false, dead: Vec::new(), data: self };
            _ = search.place(place);
            dead.append(&mut search.dead);
            how.append(noted);
        }
        dead
    }

    /// A search by someone who has enough already. Like Orekit, it opens the places that are archives nevertheless, so that a damaged one is an error.
    pub fn nothing(&self, how: &mut Reading) -> Result<(), Stop> {
        if how.is_strict() { return Ok(()); }
        Search { wanted: |_: &str| false, parse: |_: &DataFile| Ok(()), keep: |_, ()| false, how, done: true, dead: Vec::new(), data: self }.places(&self.places)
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
pub enum Stop {
    File(String),
    Place(String),
    /// Nothing is read any more.
    All(String),
    /// Nothing is wrong with a file, but it is not of use.
    Unfit,
    /// The end of the search: what came before the error in this file is enough, but the file does not count as read.
    Enough,
}

impl Stop {
    /// What a reader gives for a file, which may be damaged after its content.
    pub(crate) fn of<T>(read: Outcome<T>, how: &mut Reading, damage: Option<&str>) -> Result<T, Self> {
        if let Some(why) = damage {
            if !how.before_end(&read) { return Err(Self::Place(why.into())); }
            if read.is_ok() && !how.is_strict() { _ = how.note(0, format!("{why}, after what is read")); }
        }
        read.map_err(|why| if how.ends() { Self::All(why) } else { Self::File(why) })
    }

    pub fn why(self) -> String { match self { Self::File(why) | Self::Place(why) | Self::All(why) => why, Self::Unfit | Self::Enough => String::new() } }
}

struct Search<'h, W, P, K> { wanted: W, parse: P, keep: K, how: &'h mut Reading, done: bool, /// The paths of the archives that end too early.
    dead: Vec<String>, data: &'h Data }

/// Whether a file was used.
type Used = Result<bool, Stop>;

impl<T, W: Fn(&str) -> bool, P: FnMut(&DataFile) -> Result<T, Stop>, K: FnMut(DataFile, T) -> bool> Search<'_, W, P, K> {
    fn places(&mut self, places: &[Place]) -> Result<(), Stop> {
        let mut last = None;
        for place in places {
            match self.place(place) { Ok(true) => return Ok(()), Ok(false) | Err(Stop::Unfit | Stop::Enough) => {} Err(Stop::All(why)) => return Err(Stop::All(why)), Err(Stop::File(why) | Stop::Place(why)) => last = Some(why) }
        }
        last.map_or(Ok(()), |why| Err(Stop::File(why)))
    }

    /// Notes why something is left out; the search ends if it is strict.
    fn stop(&mut self, why: Stop) -> Stop {
        let (Stop::File(text) | Stop::Place(text) | Stop::All(text)) = &why else { return why };
        let text = text.clone();
        match self.how.note(0, text.clone()) { Ok(()) => why, Err(_) => Stop::All(text) }
    }

    fn place(&mut self, place: &Place) -> Used {
        let files = match place { Place::Path(path) => return self.path(path.clone(), &file_name(path)), Place::Files(files) => files };
        let mut all = All::default();
        for file in files {
            if self.done { break; }
            let (name, path) = file.name_and_path();
            let used = self.one(&name, path, || file.content());
            // Orekit counts an archive in a list as used, whatever is in it
            all.add(if is_archive(&name) { used.map(|_| true) } else { used })?;
        }
        all.used()
    }

    /// A file or archive.
    fn one(&mut self, name: &str, at: String, content: impl FnOnce() -> Outcome<Vec<u8>>) -> Used {
        if !is_archive(name) { return self.file(name, at, || content().map(|c| (c, None)), Ending::Fine); }
        // a damaged archive does not keep those beside it from being read
        let used = match content() { Ok(content) => self.archive(&at, &content, None), Err(why) => Err(self.stop(Stop::Place(why))) };
        used.map_err(|e| if let Stop::Place(why) = e { Stop::File(why) } else { e })
    }

    fn path(&mut self, path: PathBuf, name: &str) -> Used {
        let at = path.to_string_lossy().into_owned();
        if !path.is_dir() { return self.one(name, at, || content(&path)); }
        let entries = fs::read_dir(&path).and_then(|all| all.map(|e| e.map(|e| e.path())).collect::<Result<Vec<_>, _>>()).map_err(|e| self.stop(Stop::File(format!("{at}: {e}"))))?;
        let mut entries: Vec<_> = entries.into_iter().map(|p| (p.file_name().unwrap_or_default().to_string_lossy().into_owned(), p)).collect();
        // as Java compares texts
        entries.sort_by(|a, b| a.0.encode_utf16().cmp(b.0.encode_utf16()));
        let mut all = All::default();
        for (name, path) in entries { if !self.done { let used = self.path(path, &name); all.add(used)?; } }
        all.used()
    }

    /// `content` gives the bytes of the file, and why there are no more if it is damaged.
    fn file(&mut self, name: &str, path: String, content: impl FnOnce() -> Outcome<(Vec<u8>, Option<String>)>, ending: Ending) -> Used {
        let (filters, name) = self.data.filters.of(name).map_err(|why| self.stop(Stop::All(format!("{path}: {why}"))))?;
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
                let end = match filter {
                    Filter::Given(k) => self.data.filters.apply(*k, std::mem::take(&mut content)).map(|c| out = c).map_err(Stop::Place),
                    filter => filter.apply(&content, &mut out, damage.is_some(), &mut own, &mut parts),
                };
                if !self.how.is_strict() { for p in own.problems() { _ = self.how.note(p.line, format!("{path}: {}", p.what)); } }
                end
            } };
            content = out;
            match end {
                Err(Stop::Place(why)) => { damage.get_or_insert(why); }
                Err(Stop::File(why)) => return Err(self.stop(Stop::File(format!("{path}: {why}")))),
                Err(Stop::All(why)) => return Err(self.stop(Stop::All(format!("{path}: {why}")))),
                Err(Stop::Unfit | Stop::Enough) => return Ok(false),
                // what is damaged after the end of a gzip file is not read
                Ok(()) => if *filter == Filter::Gzip && !self.how.is_strict() && let Some(why) = damage.take() { _ = self.how.note(0, format!("{path}: {why}, after the end of the content")); }
            }
        }
        // the lines of a Hatanaka file have been cut before
        let mut whole = None;
        if damage.is_some() && filters.last() != Some(&Filter::Hatanaka) { whole = Some(content.clone()); cut(&mut content, parts); }
        let file = DataFile { name, path, content, damage, whole, ending };
        let read = match &file.damage {
            Some(why) if self.how.is_strict() => Err(Stop::Place(why.clone())),
            // the damage comes after what can be read
            _ => (self.parse)(&file),
        };
        match read {
            Ok(read) => { self.data.note(&file.path); self.done = !(self.keep)(file, read); Ok(true) }
            Err(Stop::Unfit) => Ok(false),
            Err(Stop::Enough) => { self.done = true; Ok(true) }
            Err(Stop::File(why)) => Err(self.stop(Stop::File(format!("{}: {why}", file.path)))),
            Err(Stop::Place(why)) => Err(self.stop(Stop::Place(format!("{}: {why}", file.path)))),
            Err(Stop::All(why)) => Err(self.stop(Stop::All(format!("{}: {why}", file.path)))),
        }
    }

    /// `damage` says why the archive ends if it is one in a damaged archive.
    fn archive(&mut self, path: &str, archive: &[u8], damage: Option<String>) -> Used {
        let used = self.entries(path, archive, damage);
        if matches!(used, Err(Stop::Place(_))) { self.dead.push(path.into()); }
        used
    }

    fn entries(&mut self, path: &str, archive: &[u8], damage: Option<String>) -> Used {
        let mut all = All::default();
        let mut entries = if self.how.is_strict() { Archive::new(archive) } else { Archive::like_java(archive) }.peekable();
        while let Some(entry) = entries.next() {
            let entry = entry.map_err(|e| self.stop(Stop::Place(format!("{path}: {e}"))))?;
            let at = format!("{path}!/{}", entry.name);
            if entry.two_sizes { _ = self.how.note(0, format!("{at}: two sizes")); }
            let name = entry.name.rsplit('/').next().unwrap_or_default();
            if !entry.name.ends_with('/') && !self.done {
                let used = if is_archive(name) { self.archive(&at, &entry.content, entry.damage.clone()) } else {
                    let ending = match (&entry.damage, entries.peek()) { (Some(why), _) => Ending::Cut(why.clone()), (None, Some(Err(why))) => Ending::Next(format!("{path}: {why}")), _ => Ending::Fine };
                    let next = matches!(ending, Ending::Next(_));
                    let used = self.file(name, at.clone(), || Ok((entry.content, entry.damage.clone())), ending);
                    if next && matches!(used, Err(Stop::File(_))) { all.add(used)?; break; }
                    used
                };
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
enum Filter { Gzip, Unix, Hatanaka, /// One of the user, by its place among the filters.
    Given(usize) }

impl Filter {
    fn apply(self, file: &[u8], out: &mut Vec<u8>, damaged: bool, how: &mut Reading, parts: &mut bool) -> Result<(), Stop> {
        *parts = self != Self::Unix;
        match self {
            Self::Gzip => gunzip_into(file, out).map_err(|(why, whole)| { *parts = !whole; Stop::Place(why) }),
            Self::Unix => uncompress_into(file, out, how).map_err(match file { _ if damaged && file.len() < 3 => Stop::Place, [0x1F, 0x9D] => Stop::All, [0x1F, 0x9D, settings, ..] if settings & 0x1F > MOST_BITS => Stop::All, [0x1F, 0x9D, ..] => Stop::Place, _ => Stop::File }),
            Self::Given(_) => unreachable!("filters of the user are applied where they are known"),
            Self::Hatanaka => {
                let text = uncompress_or_fault(&String::from_utf8_lossy(file), how).map_err(|(why, fault)| if fault == Fault::Java { Stop::All(why) } else if damaged && fault == Fault::End { Stop::Place(why) } else { Stop::File(why) })?;
                *out = text.into_bytes();
                Ok(())
            }
        }
    }
}

impl Filter {
    /// The name of a file after it went through this filter, if it does.
    fn name(self, name: &str) -> Option<String> {
        match self { Self::Gzip => name.strip_suffix(".gz").map(Into::into), Self::Unix => name.strip_suffix(".Z").map(Into::into), Self::Hatanaka => rinex(name), Self::Given(_) => None }
    }
}

fn file_name(path: &Path) -> String { path.file_name().map_or(String::new(), |n| n.to_string_lossy().into_owned()) }

fn content(path: &Path) -> Outcome<Vec<u8>> { fs::read(path).map_err(|e| format!("{}: {e}", path.display())) }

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
            let (filters, found) = Filters::default().of(name).unwrap();
            assert_eq!((found.as_str(), filters.len()), (plain, n), "{name}");
        }
    }

    #[test]
    fn what_is_left_of_a_damaged_file() {
        let left = |text: &str, parts| { let mut all = text.as_bytes().to_vec(); cut(&mut all, parts); all.len() };
        assert_eq!([left("ab\ncd\nef", false), left("ab", false), left(&"1234567\n".repeat(1500), true), left(&"1234567\n".repeat(1500), false)], [6, 0, 8192, 12000]);
    }

    /// Where a file compressed by `compress` ends within its first three bytes, it counts as damaged, not as another file.
    #[test]
    fn three_bytes_say_what_a_file_is() {
        let stop = |file: &[u8]| Filter::Unix.apply(file, &mut Vec::new(), true, &mut Reading::like_orekit(), &mut false).unwrap_err();
        assert!(matches!(stop(&[1, 2]), Stop::Place(_)) && matches!(stop(&[1, 2, 3]), Stop::File(_)) && matches!(stop(&[0x1F, 0x9D, 0x9F]), Stop::All(_)));
    }

    #[test]
    fn what_is_left_out_has_no_line() {
        let mut how = Reading::like_orekit();
        let data = Data { places: Vec::new(), filters: Filters::default(), loaded: Mutex::default() };
        let mut search = Search { wanted: |_: &str| true, parse: |_: &DataFile| Ok(()), keep: |_, _| true, how: &mut how, done: false, dead: Vec::new(), data: &data };
        assert!(matches!(search.stop(Stop::File("damaged".into())), Stop::File(_)));
        assert_eq!(how.problems().iter().map(|p| (p.line, p.what.as_ref())).collect::<Vec<_>>(), [(0, "damaged")]);
    }
}
