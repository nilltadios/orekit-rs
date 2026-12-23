//! Ephemeris files (OEM, CPF and STK).
use super::ccsds::style;
use super::Context;
use crate::ephemeris::{Cpf, EphemerisFile, Frame, Oem, Point, Stk, Target};
use crate::time::{Epoch, TimeOffset};
use std::slice;

pub enum Kind { Oem(Oem), Cpf(Cpf), Stk(Stk) }

impl Kind {
    fn file(&self) -> &EphemerisFile { match self { Self::Oem(f) => &f.file, Self::Cpf(f) => &f.file, Self::Stk(f) => &f.file } }
}

/// Numbers of one segment.
#[repr(C)]
pub struct SegmentInfo { start: Epoch, stop: Epoch, points: i64, samples: i64, derivatives: i64, covariances: i64 }

/// Copies as much of `text` as fits and returns its whole length.
unsafe fn copy_text(text: &str, out: *mut u8, room: usize) -> usize {
    unsafe { std::ptr::copy_nonoverlapping(text.as_ptr(), out, text.len().min(room)) };
    text.len()
}

/// Reads a file of kind 0: OEM, 1: CPF or 2: STK. `setting` is the default interpolation degree of an OEM or the number
/// of points for one interpolation of a CPF. Returns null on failure, with the reason in `message` and its length.
/// # Safety
/// `text` must point to `len` bytes and `message` to `room` bytes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_ephemeris_file_new(ctx: &Context, kind: i32, setting: i32, text: *const u8, len: usize,
    message: *mut u8, room: usize, message_len: &mut usize) -> *mut Kind {
    let (bytes, utc) = (unsafe { slice::from_raw_parts(text, len) }, &ctx.earth.utc);
    let read = match kind {
        0 => Oem::parse(bytes, utc, setting).map(Kind::Oem),
        1 => Cpf::parse(&String::from_utf8_lossy(bytes), utc, setting as i64).map(Kind::Cpf),
        2 => Stk::parse(&String::from_utf8_lossy(bytes), utc).map(Kind::Stk),
        _ => Err("unknown kind of file".into()),
    };
    match read {
        Ok(file) => Box::into_raw(Box::new(file)),
        Err(e) => { *message_len = unsafe { copy_text(&e, message, room) }.min(room); std::ptr::null_mut() }
    }
}

/// # Safety
/// `file` must come from `orekit_rs_ephemeris_file_new` and not be used afterwards.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_ephemeris_file_free(file: *mut Kind) { drop(unsafe { Box::from_raw(file) }); }

/// Text `what` of the file, returning its length (-1 if there is none): 0: name of satellite `i`, 1: numbers of its
/// segments, 2: frame of segment `i`, 3: header of a CPF or version of an STK file.
/// # Safety
/// `out` must point to `room` bytes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_ephemeris_file_text(file: &Kind, what: i32, i: usize, out: *mut u8, room: usize) -> i64 {
    let (satellite, segment) = (file.file().satellites.get(i), file.file().segments.get(i));
    let text = match (what, file) {
        (0, _) => satellite.map(|s| s.id.clone()),
        (1, _) => satellite.map(|s| s.segments.iter().map(|n| n.to_string()).collect::<Vec<_>>().join(" ")),
        (2, _) => segment.map(|s| match &s.frame { Frame::Other(name) => name.clone(), known => format!("{known:?}").to_uppercase() }),
        (3, Kind::Cpf(f)) => Some(f.header.to_string()),
        (3, Kind::Stk(f)) => Some(f.version.clone()),
        _ => None,
    };
    text.map_or(-1, |t| unsafe { copy_text(&t, out, room) } as i64)
}

/// Writes an OEM in one of the formats of `orekit_rs_ccsds_write` and returns its length, or -1 with the reason in `out`, of length `message_len`.
/// # Safety
/// `out` must point to `room` bytes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_ephemeris_file_write(ctx: &Context, file: &Kind, format: i32, out: *mut u8, room: usize, message_len: &mut usize) -> i64 {
    let text = if let Kind::Oem(oem) = file { oem.write(style(format, 0.0), &ctx.earth.utc) } else { Err("only OEM files can be written".into()) };
    match text {
        Ok(text) => unsafe { copy_text(&text, out, room) as i64 },
        Err(e) => { *message_len = unsafe { copy_text(&e, out, room) }.min(room); -1 }
    }
}

/// Returns 0 if there is no segment `i`.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_ephemeris_file_segment(file: &Kind, i: usize, out: &mut SegmentInfo) -> i32 {
    let Some(s) = file.file().segments.get(i) else { return 0 };
    let covariances = if let Kind::Oem(f) = file { f.metadata[i].covariances.len() } else { 0 };
    *out = SegmentInfo { start: s.start, stop: s.stop, points: s.points.len() as i64, samples: s.samples, derivatives: s.derivatives as i64,
        covariances: covariances as i64 };
    1
}

/// Copies the points of a segment, 11 numbers each: date, position, velocity, acceleration.
/// # Safety
/// `out` must point to room for all of them.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_ephemeris_file_points(file: &Kind, segment: usize, out: *mut Point) {
    if let Some(s) = file.file().segments.get(segment) { unsafe { std::ptr::copy_nonoverlapping(s.points.as_ptr(), out, s.points.len()) } }
}

/// Date (NaN if not given) and matrix of the covariances of a segment, 38 numbers each.
#[repr(C)]
pub struct DatedMatrix { date: Epoch, matrix: [[f64; 6]; 6] }

/// # Safety
/// `out` must point to room for all covariances of the segment.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_ephemeris_file_covariances(file: &Kind, segment: usize, out: *mut DatedMatrix) {
    let Kind::Oem(oem) = file else { return };
    for (i, c) in oem.metadata.get(segment).iter().flat_map(|m| &m.covariances).enumerate() {
        unsafe { out.add(i).write(DatedMatrix { date: c.epoch.unwrap_or(Epoch(TimeOffset::NAN)), matrix: c.matrix }) };
    }
}

/// Interpolated position, velocity and acceleration at `n` dates, NaN where there is no data. With `segment` -1, each
/// date uses the segment of the satellite that starts last before it, else only segment `segment` of the file is used.
/// `target` is 0 for the frame of the file, 1 for GCRF, 2 for ITRF; accelerations are only given in the first case.
/// Returns 1 if the satellite cannot be interpolated and 2 if a frame cannot be converted.
/// # Safety
/// `epochs` must point to `n` dates and `out` to `n` states.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_ephemeris_file_states(ctx: &Context, file: &Kind, satellite: usize, segment: i64, target: i32, n: usize,
    epochs: *const Epoch, out: *mut [[f64; 3]; 3]) -> i32 {
    let (epochs, out) = unsafe { (slice::from_raw_parts(epochs, n), slice::from_raw_parts_mut(out, n)) };
    let target = match target { 0 => Target::File, 1 => Target::Gcrf, 2 => Target::Itrf, _ => return 2 };
    let file = file.file();
    let track = if segment < 0 { file.track(satellite) } else { file.only(segment as usize) };
    let Ok(track) = track else { return 1 };
    for (o, &date) in out.iter_mut().zip(epochs) {
        *o = match track.state_in(target, &ctx.earth, date) { Ok(state) => state.unwrap_or([[f64::NAN; 3]; 3]), Err(_) => return 2 };
    }
    0
}
