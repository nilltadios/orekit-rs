//! Earth frames of all IERS conventions, ITRF realizations and local orbital frames for the C interface.
//!
//! A change of frame is 13 doubles: quaternion, angular velocity, translation and its velocity.
use super::gnss_files::GnssFile;
use super::Context;
use super::errors;
use crate::data::Data;
use crate::errors::Error;
use crate::frames::{map_dates, Conventions, Earth, EarthFrame, Eop, EopFormat, ItrfVersion, ItrfVersions, Spin, Transform};
use crate::lof::Lof;
use crate::math::{Rotation, Vector3};
use crate::reading::Reading;
use crate::time::{Epoch, Utc};
use super::slice;

type Flat = [f64; 13];

fn flat(t: Transform) -> Flat {
    let Transform { translation: p, velocity: v, spin: Spin { rotation: q, rate: w } } = t;
    [q.q0, q.q1, q.q2, q.q3, w.x, w.y, w.z, p.x, p.y, p.z, v.x, v.y, v.z]
}

pub(super) unsafe fn text<'a>(p: *const u8, n: usize) -> std::borrow::Cow<'a, str> { String::from_utf8_lossy(unsafe { slice::from_raw_parts(p, n) }) }

/// Creates a context for the conventions of `year` (1996, 2003 or 2010) from the texts of `tai-utc.dat`, of an Earth
/// orientation file (`finals.all` for 1996, else `finals2000A.all`) and of `itrf-versions.conf` (may be empty). The file
/// name decides which lines of the latter apply; `eopc04` stands for EOP C04 files, separated by a zero byte. With an
/// empty name there are no Earth orientation corrections at all. Tidal forces and the GMST time scale follow IERS 2010
/// whatever the year. Returns null if parsing fails.
/// # Safety
/// Each pointer must be followed by its length in bytes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_context_for(year: i32, tides: i32, leaps: *const u8, leaps_len: usize, eop: *const u8, eop_len: usize,
        name: *const u8, name_len: usize, versions: *const u8, versions_len: usize) -> *mut Context {
    let [leaps, eop, name, versions] = unsafe { [text(leaps, leaps_len), text(eop, eop_len), text(name, name_len), text(versions, versions_len)] };
    let earth = || {
        let conventions = Conventions::from_year(year).ok_or_else(|| Error::refused("unknown conventions"))?;
        let utc = Utc::parse_tai_utc_dat(&leaps)?;
        let eop = if name.is_empty() { Eop::uncorrected(conventions) }
            else if name == "eopc04" { Eop::parse_c04(eop.split('\0'), &utc, conventions, tides != 0)? }
            else { Eop::parse_finals(&eop, &utc, conventions, tides != 0, &name, &ItrfVersions::parse(&versions)?)? };
        Ok(Context { earth: Earth { eop, utc } })
    };
    errors::made(earth())
}

/// Changes of frame for `n` dates. For frame numbers see [`EarthFrame::from_id`]. Returns 0, or -1 for an unknown frame.
/// # Safety
/// `epochs` must point to `n` dates and `out` to `13n` doubles.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_frame_transforms(ctx: &Context, from: i32, to: i32, n: usize, epochs: *const Epoch, out: *mut Flat, threads: i32) -> i32 {
    let (Some(from), Some(to)) = (EarthFrame::from_id(from), EarthFrame::from_id(to)) else { return -1 };
    let (e, o) = unsafe { (slice::from_raw_parts(epochs, n), slice::from_raw_parts_mut(out, n)) };
    map_dates(e, o, threads.max(1) as usize, |d| flat(ctx.earth.transform(from, to, d)));
    0
}

/// Changes between ITRF realizations, given by year. Returns 0, or -1 for an unknown one.
/// # Safety
/// `epochs` must point to `n` dates and `out` to `13n` doubles.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_itrf_transforms(from: i32, to: i32, n: usize, epochs: *const Epoch, out: *mut Flat) -> i32 {
    let (Ok(from), Ok(to)) = (ItrfVersion::from_year(from), ItrfVersion::from_year(to)) else { return -1 };
    let (e, o) = unsafe { (slice::from_raw_parts(epochs, n), slice::from_raw_parts_mut(out, n)) };
    map_dates(e, o, 1, |d| flat(from.to(to, d)));
    0
}

/// Changes of frame between local orbital frames for `n` states (position, velocity, acceleration; the latter may be
/// zero). Frames are named as in Orekit's `LOFType`; an empty name is the inertial frame of the states. Returns 0, or -1
/// for an unknown name.
/// # Safety
/// `from` and `to` must point to `from_len` and `to_len` bytes, `states` to `9n` doubles and `out` to `13n`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_lof_transforms(from: *const u8, from_len: usize, to: *const u8, to_len: usize, n: usize, states: *const [Vector3; 3], out: *mut Flat) -> i32 {
    let (from, to) = unsafe { (text(from, from_len), text(to, to_len)) };
    let (s, o) = unsafe { (slice::from_raw_parts(states, n), slice::from_raw_parts_mut(out, n)) };
    let mut run = |f: &dyn Fn(&[Vector3; 3]) -> Transform| for (o, s) in o.iter_mut().zip(s) { *o = flat(f(s)); };
    match (Lof::from_name(&from), Lof::from_name(&to)) {
        (Some(from), Some(to)) => run(&|&[p, v, a]| from.to(to, p, v, a)),
        (None, Some(to)) if from.is_empty() => run(&|&[p, v, a]| to.transform(p, v, a)),
        (Some(from), None) if to.is_empty() => run(&|&[p, v, a]| from.transform(p, v, a).inverse()),
        _ => return -1,
    }
    0
}

/// Applies change of frame `i` to state `i` (position and velocity), in place.
/// # Safety
/// `transforms` must point to `13n` doubles and `states` to `6n`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_move_states(n: usize, transforms: *const Flat, states: *mut [Vector3; 2]) {
    let (t, s) = unsafe { (slice::from_raw_parts(transforms, n), slice::from_raw_parts_mut(states, n)) };
    let vector = |t: &[f64]| Vector3::new(t[0], t[1], t[2]);
    for (s, t) in s.iter_mut().zip(t) {
        let spin = Spin { rotation: Rotation::new(t[0], t[1], t[2], t[3]), rate: vector(&t[4..]) };
        *s = Transform { translation: vector(&t[7..]), velocity: vector(&t[10..]), spin }.position_velocity(s[0], s[1]).into();
    }
}

/// Like `orekit_rs_context_for`, from `n` Earth orientation files of one format: 0: Bulletin A, 1: Bulletin B, 2: XML, 3: CSV, 4: `finals`, 5: EOP C04. They are read as `how` says if it is not null. `files` has the
/// name and the text of each, all separated by zero bytes. Returns null after an error, which is copied to `message`.
/// # Safety
/// Each pointer must be followed by its length in bytes, `message` by its room.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_context_files(year: i32, tides: i32, format: i32, leaps: *const u8, leaps_len: usize, files: *const u8, files_len: usize,
        versions: *const u8, versions_len: usize, message: *mut u8, room: usize, message_len: &mut usize, how: Option<&mut Reading>) -> *mut Context {
    let mut strict = Reading::strict();
    let how = how.unwrap_or(&mut strict);
    let [leaps, files, versions] = unsafe { [text(leaps, leaps_len), text(files, files_len), text(versions, versions_len)] };
    let mut earth = || {
        let format = *[EopFormat::BulletinA, EopFormat::BulletinB, EopFormat::Xml, EopFormat::Csv, EopFormat::Finals, EopFormat::C04].get(format as usize).ok_or_else(|| Error::refused("unknown format"))?;
        let utc = Utc::parse_tai_utc_dat(&leaps)?;
        let parts: Vec<&str> = files.split('\0').collect();
        let eop = Eop::read_files(parts.chunks_exact(2).map(|p| (format, p[0], p[1])), &utc, Conventions::from_year(year).ok_or_else(|| Error::refused("unknown conventions"))?, tides != 0, &ItrfVersions::parse(&versions)?, how)?;
        Ok::<_, Error>(Earth { eop, utc })
    };
    match earth() {
        Ok(earth) => Box::into_raw(Box::new(Context { earth })),
        Err(e) => { *message_len = unsafe { super::ephemeris::copy_text(&errors::said(e), message, room) }.min(room); std::ptr::null_mut() }
    }
}

/// Like `orekit_rs_context_files`, from the files with the usual names in some places; `places` has their paths with zeros between.
/// # Safety
/// `places` must point to `len` bytes and `message` to `room` bytes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_context_data(year: i32, tides: i32, places: *const u8, len: usize, message: *mut u8, room: usize, message_len: &mut usize, how: Option<&mut Reading>) -> *mut Context {
    let mut strict = Reading::strict();
    let how = how.unwrap_or(&mut strict);
    let places = unsafe { text(places, len) };
    match Conventions::from_year(year).ok_or_else(|| Error::refused("unknown conventions")).and_then(|c| Data::new(places.split('\0')).read_earth(c, tides != 0, how)) {
        Ok(earth) => Box::into_raw(Box::new(Context { earth })),
        Err(e) => { *message_len = unsafe { super::ephemeris::copy_text(&errors::said(e), message, room) }.min(room); std::ptr::null_mut() }
    }
}
/// Like `orekit_rs_context_files`, with the Earth orientation of a SINEX file that was read before, for the realization of the ITRF of the year `itrf`.
/// # Safety
/// `message` must point to `room` bytes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_context_sinex(ctx: &Context, file: &GnssFile, year: i32, tides: i32, itrf: i32, message: *mut u8, room: usize, message_len: &mut usize, how: Option<&mut Reading>) -> *mut Context {
    let mut strict = Reading::strict();
    let how = how.unwrap_or(&mut strict);
    let mut earth = || {
        let GnssFile::Stations(file) = file else { return Err(Error::refused("not a SINEX file with stations")) };
        let eop = Eop::read_sinex(file, Conventions::from_year(year).ok_or_else(|| Error::refused("unknown conventions"))?, tides != 0, ItrfVersion::from_year(itrf)?, how)?;
        Ok(Earth { eop, utc: ctx.earth.utc.clone() })
    };
    match earth() {
        Ok(earth) => Box::into_raw(Box::new(Context { earth })),
        Err(e) => { *message_len = unsafe { super::ephemeris::copy_text(&errors::said(e), message, room) }.min(room); std::ptr::null_mut() }
    }
}

/// How sure the Earth orientation is at `n` dates, as the number of an [`EopKind`].
/// # Safety
/// `epochs` and `out` must point to `n` items.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_eop_kinds(ctx: &Context, n: usize, epochs: *const Epoch, out: *mut i32) {
    for (o, &date) in unsafe { slice::from_raw_parts_mut(out, n).iter_mut().zip(slice::from_raw_parts(epochs, n)) } { *o = ctx.earth.eop.kind(date) as i32; }
}

/// The days of the Earth orientation, 13 numbers each: seconds and attoseconds of the date, year of the ITRF and 65536 times the number of what [`EopKind`] they are of, then the bits of UT1-UTC, length of
/// day, pole, its rates, dX, dY and the corrections of the nutation. Returns how many days there are.
/// # Safety
/// `out` must point to `13 * room` integers.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_eop_entries(ctx: &Context, room: usize, out: *mut [i64; 13]) -> usize {
    let (entries, out) = (ctx.earth.eop.entries(), unsafe { slice::from_raw_parts_mut(out, room) });
    for (o, e) in out.iter_mut().zip(entries) {
        let values = [e.ut1_utc, e.lod, e.x, e.y, e.x_rate, e.y_rate, e.dx, e.dy, e.dd_psi, e.dd_epsilon];
        [o[0], o[1], o[2]] = [e.date.0.seconds, e.date.0.attos, e.itrf.year() as i64 + ((e.kind as i64) << 16)];
        for (o, v) in o[3..].iter_mut().zip(values) { *o = v.to_bits() as i64; }
    }
    entries.len()
}
