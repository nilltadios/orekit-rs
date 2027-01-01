//! Sets of data and the names of their files.
use super::ccsds::Text;
use super::crd::Lines;
use super::errors;
use crate::atmosphere::Strength;
use crate::bodies::{Body, Center, Moment};
use crate::context::{names, Bodies, DataSet, Earths, GravityFields, GravityReader, LeapSeconds, Source, Times, Weather};
use crate::data::{truncated, Stop, Data, FileFilter, Filters, Place, Source as File};
use crate::errors::{Error, Part};
use crate::frames::{Conventions, EarthFrame, EopFormat, Tree};

use crate::ellipsoid::Geodetic;
use crate::magnetic::FieldWork;
use crate::propagation::GravityFormat;
use crate::tides::Load;
use crate::time::{Epoch, Scale, TimeOffset};
use std::ffi::OsStr;
use super::slice;
use std::sync::Arc;

/// All kinds of files, in the order of the comparison.
fn kinds() -> Vec<Box<dyn Fn(&str) -> bool>> {
    use names::*;
    let mut all: Vec<Box<dyn Fn(&str) -> bool>> = Vec::new();
    for f in [tai_utc, utc_tai_history, agi_leap_seconds, itrf_versions, icgem, shm, egm, grgs, sha, tide_coefficients, tide_heights, tide_amplitudes, jpl, jpl_2021, inpop, igrf, wmm, cssi, solfsmy, dtc, marshall, sem, yuma,
        antex, blq, rinex_2, rinex_3, crd, klobuchar, vienna] { all.push(Box::new(f)); }
    for conventions in [Conventions::Iers1996, Conventions::Iers2010] {
        for format in [EopFormat::Finals, EopFormat::Xml, EopFormat::C04, EopFormat::BulletinB, EopFormat::BulletinA, EopFormat::Csv] { all.push(Box::new(move |n| orientation(n, conventions, format))); }
    }
    all
}

/// For each of the names, which a zero separates, the numbers of the kinds of files that they are for, in a line with commas after each.
/// # Safety
/// `names` must point to `len` bytes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_context_names(names: *const u8, len: usize) -> *mut Text {
    let names = String::from_utf8_lossy(unsafe { slice::from_raw_parts(names, len) });
    let kinds = kinds();
    let mut out = String::new();
    for name in names.split('\0') {
        for (i, kind) in kinds.iter().enumerate() { if kind(name) { out += &format!("{i},"); } }
        out.push('\n');
    }
    Box::into_raw(Box::new(Ok(out)))
}

/// A filter for the comparison: files with one ending lose it, or get another one, and all their bytes are changed.
struct Renaming { from: String, to: String, key: u8 }

impl FileFilter for Renaming {
    fn name(&self, name: &str) -> Option<String> { name.strip_suffix(self.from.as_str()).map(|stem| format!("{stem}{}", self.to)) }
    fn content(&self, mut content: Vec<u8>) -> Result<Vec<u8>, Error> {
        if self.key == 0 && content.len() % 5 == 4 { return Err(Error::unchecked("a content that this filter does not take")); }
        for b in &mut content { *b ^= self.key; }
        Ok(content)
    }
}

/// Sets of data that are made and used one after the other.
#[derive(Default)]
struct Session { places: Vec<Place>, filters: Filters, sets: Vec<(Source, DataSet)>, out: Lines }

fn whole<T: std::str::FromStr>(text: &str) -> Result<T, Error> { text.parse().map_err(|_| Error::told(format!("not a number: {text}"))) }

/// For numbers of the comparison that stand for nothing.
fn none(what: &'static str) -> impl FnOnce() -> Error { move || Error::told(what) }

/// Dates as seconds and attoseconds.
fn dates(fields: &[&str]) -> Result<Vec<Epoch>, Error> { fields.chunks_exact(2).map(|d| Ok(Epoch(TimeOffset { seconds: whole(d[0])?, attos: whole(d[1])? }))).collect() }

/// A set that finds files by other names than the usual ones, with a longest gap (s) in the Earth orientation, and with ephemerides perhaps only between two dates.
fn own(source: &Source, gap: i32, span: Vec<Epoch>) -> DataSet {
    let times = Arc::new(Times::of_files(source, vec![(LeapSeconds::Agi, Arc::new(names::agi_leap_seconds)), (LeapSeconds::Usno, Arc::new(|name: &str| name.starts_with("tai")))]));
    let earths = Earths::of_files(source, &times, |name, conventions, format| match format {
        EopFormat::Finals if conventions != Conventions::Iers1996 => name == "finals2000A.all",
        EopFormat::C04 if conventions != Conventions::Iers1996 => name.starts_with("eopc04_"),
        _ => names::orientation(name, conventions, format),
    });
    let bodies = Bodies::of_files(source, vec![Arc::new(|name: &str| ["lnx", "unx", "inpop"].iter().any(|p| name.starts_with(p)))]);
    let bodies = if let [from, to] = span[..] { bodies.between(from, to) } else { bodies };
    let weather = Weather::new(source, &times);
    DataSet { earths: earths.with_longest_gap(gap as f64).into(), bodies: bodies.into(), gravity: own_fields(source).into(), weather: weather.into(), times, ..DataSet::new(source) }
}

fn own_fields(source: &Source) -> GravityFields {
    let reader = |format, named: fn(&str) -> bool| GravityReader { format, named: Arc::new(named), missing: true };
    GravityFields::of_files(source, vec![reader(GravityFormat::EgmWgs84, |name| name.to_lowercase().contains("egm")), reader(GravityFormat::Icgem, |name| name.ends_with(".gfc")), reader(GravityFormat::Grgs, |name| name.starts_with("grim"))])
}

impl Session {
    /// Runs a line: a word and what belongs to it.
    fn run(&mut self, line: &str) -> Result<(), Error> {
        let fields: Vec<&str> = line.split('\0').collect();
        let [word, given @ ..] = &fields[..] else { return Ok(()) };
        let get = |i: usize| given.get(i).copied().unwrap_or("");
        let out = &mut self.out;
        match *word {
            "path" => return { self.places.push(Place::Path(get(0).into())); Ok(()) },
            "list" => return { self.places.push(Place::Files(Vec::new())); Ok(()) },
            "file" | "bytes" => {
                let file = if *word == "file" { File::from(get(0)) } else { File::Content { name: get(1).into(), content: std::fs::read(get(0)).map_err(|e| Error::told(e.to_string()))?.into() } };
                if let Some(Place::Files(files)) = self.places.last_mut() { files.push(file); }
                return Ok(());
            }
            "no filters" => return { self.filters = Filters::none(); Ok(()) },
            "usual filters" => return { self.filters = std::mem::take(&mut self.filters).and_usual(); Ok(()) },
            "filter" => return { self.filters = std::mem::take(&mut self.filters).and(Renaming { from: get(0).into(), to: get(1).into(), key: whole(get(2))? }); Ok(()) },
            // the places that this one replaces are gone if it fails
            "paths" => return { let data = Data::from_paths(OsStr::new(get(0)))?; self.places.extend_from_slice(data.places()); Ok(()) },
            "set" => {
                let data = Data::with(std::mem::take(&mut self.places), std::mem::take(&mut self.filters));
                let source = if get(0) == "strict" { Source::strict(data) } else { Source::like_orekit(data) };
                let mut set = if get(2) == "own" { own(&source, whole(get(3))?, dates(given.get(4..).unwrap_or_default())?) } else { DataSet::new(&source) };
                if get(1) == "gegout" { let fields = if get(2) == "own" { own_fields(&source) } else { GravityFields::new(&source) }; set.gravity = fields.with_load(Load::Gegout).into(); }
                self.sets.push((source, set));
                return Ok(());
            }
            "mix" => {
                // each part of one of the sets
                let from = |i: usize| -> Result<&DataSet, Error> { Ok(&self.sets.get(whole::<usize>(get(i))?).ok_or_else(none("no such set"))?.1) };
                let set = DataSet {
                    times: Arc::clone(&from(0)?.times), earths: Arc::clone(&from(1)?.earths), bodies: Arc::clone(&from(2)?.bodies), gravity: Arc::clone(&from(3)?.gravity),
                    magnetic: Arc::clone(&from(4)?.magnetic), weather: Arc::clone(&from(5)?.weather),
                };
                let source = self.sets[whole::<usize>(get(0))?].0.clone();
                self.sets.push((source, set));
                return Ok(());
            }
            _ => {}
        }
        // all others are asked of one of the sets
        let (source, set) = self.sets.get(whole::<usize>(get(0))?).ok_or_else(none("no such set"))?;
        match *word {
            "find" => {
                // takes files until there are enough, and refuses some by their length
                let (most, fail): (usize, usize) = (whole(get(2))?, whole(get(3))?);
                let mut n = 0;
                let mut how = crate::reading::Reading::like_orekit();
                let found = if most == 0 { source.data().nothing(&mut how).map_err(Stop::why) } else { source.data().read(|name| name.ends_with(get(1)), &mut how, |file| if fail > 0 && file.content.len() % fail == 0 { Err(Error::told("a file that is refused")) } else { Ok(()) }, |file, ()| {
                    let hash = file.content.iter().fold(0xCBF2_9CE4_8422_2325_u64, |h, &b| (h ^ b as u64).wrapping_mul(0x100_0000_01B3));
                    out.line("file").text(&file.name).text(&file.path).whole(&[file.content.len() as i64]).whole(&[hash as i64]);
                    n += 1;
                    n < most
                }) };
                found?;
            }
            "loaded" => { out.line("loaded").whole(&source.data().loaded()); }
            "forget" => source.data().forget_loaded(),
            "utc" => { let utc = set.times.utc()?; out.line("utc"); for d in dates(&given[1..])? { let x = Scale::Utc(utc).offset_from_tai(d); out.text(x.seconds).text(x.attos); } }
            "earth" => {
                let earth = set.earths.earth(Conventions::from_year(whole(get(1))?).ok_or_else(none("conventions"))?, get(2) == "tides")?;
                for e in earth.eop.entries() { out.line("day").date(e.date).whole(&[e.itrf.year()]).number(&[e.ut1_utc, e.lod, e.x, e.y, e.x_rate, e.y_rate, e.dx, e.dy, e.dd_psi, e.dd_epsilon]); }
                for d in dates(&given[3..])? { let v = earth.eop.at(d); out.line("at").number(&[v.ut1_utc, v.x, v.y]); }
            }
            "frame" => {
                let (conventions, frame) = (Conventions::from_year(whole(get(1))?).ok_or_else(none("conventions"))?, EarthFrame::from_id(whole(get(3))?).ok_or_else(none("frame"))?);
                // the Earth orientation brings its own leap seconds
                let earth = match get(2) { "none" => None, t => Some(set.earths.earth(conventions, t == "tides")?) };
                let mut tree = Tree::new(match earth { Some(earth) => &earth.utc, None => set.earths.utc()? });
                let frame = match earth { Some(earth) => tree.earth(earth, frame), None => tree.uncorrected(conventions, frame) };
                out.line("frame").text(tree.name(frame)).whole(&[tree.is_inertial(frame)]);
            }
            "gravity" => {
                let (degree, order) = (whole(get(1))?, whole(get(2))?);
                let field = if get(3) == "normalized" { set.gravity.normalized(degree, order) } else { set.gravity.plain(degree, order) }?;
                out.line("gravity").text(format!("{:?}", field.tides)).whole(&[field.degree, field.order]).number(&[field.radius, field.mu]);
                for d in dates(&given[4..])? {
                    let at = field.at(d)?;
                    out.line("at");
                    for n in 0..=field.degree { for m in 0..=n.min(field.order) { out.number(&at(n, m)); } }
                }
            }
            "tides" => {
                let waves = set.gravity.ocean_tides(whole(get(1))?, whole(get(2))?)?;
                for (doodson, terms) in waves.iter() {
                    out.line("wave").text(doodson);
                    for n in 0..=waves.degree { for m in 0..=n.min(waves.order) { if let Some(terms) = terms(n, m) { out.number(&terms); } } }
                }
            }
            "magnetic" => {
                let year: f64 = whole(get(2))?;
                let field = if get(1) == "igrf" { set.magnetic.igrf(year) } else { set.magnetic.wmm(year) }?;
                for p in given[3..].chunks_exact(3) {
                    let e = field.at(&Geodetic { latitude: whole(p[0])?, longitude: whole(p[1])?, altitude: whole(p[2])? }, &mut FieldWork::default());
                    out.line("magnetic").number(&[e.field.x, e.field.y, e.field.z, e.inclination, e.declination, e.total, e.horizontal]);
                }
            }
            "constants" => {
                let c = set.bodies.constants()?;
                out.line("constants").number(&[c.astronomical_unit(), c.earth_moon_ratio()]).number(&Center::ALL.map(|b| c.gm(b)));
                for name in &given[1..] { out.number(&[c.get(name).unwrap_or(f64::NAN)]); }
            }
            "body" => {
                let (body, ephemeris) = (Body::ALL[whole::<usize>(get(1))?], set.bodies.ephemeris()?);
                for d in dates(&given[2..])? { let (p, v) = ephemeris.position_velocity(body, Moment::new(d)); out.line("body").number(&[p.x, p.y, p.z, v.x, v.y, v.z]); }
            }
            "observed" => {
                let (weather, utc) = (set.weather.observed()?, set.weather.utc()?);
                for d in dates(&given[1..])? {
                    out.line("observed");
                    match weather.at(d) { Ok(a) => { out.number(&[a.flux, a.mean_flux]).number(&[a.ap]); } Err(e) => { out.text(errors::line(e, Some(utc))); } }
                    match weather.for_dtm2000(d, utc) { Ok(a) => { out.number(&[a.flux, a.mean_flux, a.kp3, a.kp24]); } Err(e) => { out.text(errors::line(e, Some(utc))); } }
                }
            }
            "indices" => {
                let (indices, utc) = (set.weather.indices()?, set.weather.utc()?);
                for d in dates(&given[1..])? {
                    out.line("indices");
                    match indices.at(d) { Ok(i) => { out.number(&[i.f10, i.f10b, i.s10, i.s10b, i.m10, i.m10b, i.y10, i.y10b, i.storm]); } Err(e) => { out.text(errors::line(e, Some(utc))); } }
                }
            }
            "forecast" => {
                let (forecast, utc) = (set.weather.forecast([Strength::Strong, Strength::Average, Strength::Weak][whole::<usize>(get(1))?])?, set.weather.utc()?);
                for d in dates(&given[2..])? {
                    out.line("forecast");
                    for x in [forecast.flux(d), forecast.ap(d), forecast.mean_flux(utc, d)] { match x { Ok(x) => { out.number(&[x]); } Err(e) => { out.text(errors::line(e, Some(utc))); } } }
                    match forecast.file_date(d) { Ok(f) => { out.whole(&[f.year, f.month, f.day]); } Err(e) => { out.text(errors::line(e, Some(utc))); } }
                }
            }
            other => return Err(Error::refused(format!("unknown word {other}"))),
        }
        Ok(())
    }
}

/// Makes sets of data and asks them for something, as lines of a text say, with a zero between the words of each. The answers follow each other; an error is a line of its own, before which there may be files that were found.
/// # Safety
/// `text` must point to `len` bytes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_context_session(text: *const u8, len: usize) -> *mut Text {
    let text = String::from_utf8_lossy(unsafe { slice::from_raw_parts(text, len) });
    let mut session = Session::default();
    for question in text.lines() {
        session.out.line("-");
        if let Err(why) = session.run(question) {
            // dates in the text are in the UTC of the set, which is not loaded for anything else
            let dated = why.parts().iter().any(|p| matches!(p, Part::Date(_)));
            let earth = question.starts_with("earth") || question.starts_with("frame");
            let utc = question.split('\0').nth(1).and_then(|i| session.sets.get(i.parse::<usize>().ok()?).filter(|_| dated)).and_then(|(_, set)| if earth { set.earths.utc() } else { set.weather.utc() }.ok());
            let text = why.to_string().replace(|c: char| c.is_control() || c == '|', " ");
            session.out.line("error").text(text).text(errors::line(why, utc));
        }
    }
    Box::into_raw(Box::new(Ok(session.out.0)))
}

/// The first lines of a text, which follows a name and a zero, with the name that the file gets and a zero before them.
/// # Safety
/// `text` must point to `len` bytes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_truncated(text: *const u8, len: usize, lines: i32) -> *mut Text {
    let text = String::from_utf8_lossy(unsafe { slice::from_raw_parts(text, len) });
    let (name, text) = text.split_once('\0').unwrap_or_default();
    let (name, text) = truncated(name, text, lines);
    Box::into_raw(Box::new(Ok(format!("{name}\0{text}"))))
}
