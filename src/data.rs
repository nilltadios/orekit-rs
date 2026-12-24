//! Files with data for the other modules, such as those of the `orekit-data` archive.
//!
//! They are found by their names: in folders and the folders in them, in ZIP archives and the archives in them, and compressed ones (`.gz`, `.Z`, Hatanaka).
//!
//! Orekit skips a file that it cannot read if it finds another one with the wanted data. Here such a file is an error.
use crate::compress::uncompress;
use crate::gnss::observation::uncompress as uncompress_hatanaka;
use crate::frames::{Conventions, Earth, Eop, EopFormat, ItrfVersions};
use crate::inflate::{gunzip, Archive};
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
    pub fn visit(&self, wanted: impl Fn(&str) -> bool, more: impl FnMut(DataFile) -> bool) -> Outcome<()> {
        let mut search = Search { wanted, more, found: false, done: false };
        for root in &self.roots {
            let name = root.file_name().map_or(String::new(), |n| n.to_string_lossy().into_owned());
            search.path(root.clone(), &name)?;
            if search.found { break; }
        }
        Ok(())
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

struct Search<W, M> { wanted: W, more: M, found: bool, done: bool }

impl<W: Fn(&str) -> bool, M: FnMut(DataFile) -> bool> Search<W, M> {
    fn path(&mut self, path: PathBuf, name: &str) -> Outcome<()> {
        let at = path.to_string_lossy().into_owned();
        if path.is_dir() {
            let entries = fs::read_dir(&path).and_then(|all| all.map(|e| e.map(|e| e.path())).collect::<Result<Vec<_>, _>>()).map_err(|e| format!("{at}: {e}"))?;
            let mut entries: Vec<_> = entries.into_iter().map(|p| (p.file_name().unwrap_or_default().to_string_lossy().into_owned(), p)).collect();
            // as Java compares texts
            entries.sort_by(|a, b| a.0.encode_utf16().cmp(b.0.encode_utf16()));
            for (name, path) in entries { if !self.done { self.path(path, &name)?; } }
            return Ok(());
        }
        self.file(name, at.clone(), || fs::read(&path).map_err(|e| format!("{at}: {e}")))
    }

    fn file(&mut self, name: &str, path: String, content: impl FnOnce() -> Outcome<Vec<u8>>) -> Outcome<()> {
        if name.ends_with(".zip") || name.ends_with(".jar") { return self.archive(&path, &content()?); }
        let (filters, name) = filters(name);
        if !(self.wanted)(&name) { return Ok(()); }
        let mut content = content()?;
        for filter in filters { content = filter(&content).map_err(|e| format!("{path}: {e}"))?; }
        (self.found, self.done) = (true, !(self.more)(DataFile { name, path, content }));
        Ok(())
    }

    fn archive(&mut self, path: &str, archive: &[u8]) -> Outcome<()> {
        for entry in Archive::new(archive) {
            let entry = entry.map_err(|e| format!("{path}: {e}"))?;
            let name = entry.name.rsplit('/').next().unwrap_or_default();
            if !entry.name.ends_with('/') && !self.done { self.file(name, format!("{path}!/{}", entry.name), || Ok(entry.content))?; }
        }
        Ok(())
    }
}

type Filter = fn(&[u8]) -> Outcome<Vec<u8>>;

/// How to uncompress a file with this name, and its name then.
fn filters(name: &str) -> (Vec<Filter>, String) {
    let (mut filters, mut name): (Vec<Filter>, _) = (Vec::new(), name.to_string());
    loop {
        let hatanaka = || rinex(&name);
        let (filter, plain): (Filter, _) = if let Some(plain) = name.strip_suffix(".gz") { (gunzip, plain.to_string()) }
            else if let Some(plain) = name.strip_suffix(".Z") { (uncompress, plain.to_string()) }
            else if let Some(plain) = hatanaka() { (|file| uncompress_hatanaka(&String::from_utf8_lossy(file)).map(String::into_bytes), plain) }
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
