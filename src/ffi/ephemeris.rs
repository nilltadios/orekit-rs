//! Ephemeris files (OEM, CPF, STK and IIRV).
use super::ccsds::{style, times};
use crate::reading::Reading;
use super::Context;
use crate::attitude::Motion;
use crate::errors::Own;
use crate::ephemeris::made::{AttitudeFile, AttitudeSegment};
use crate::ephemeris::{Cpf, EphemerisFile, Frame, Iirv, Oem, Point, Stk, Target};
use crate::frames::Tree;
use crate::math::{Rotation, Vector3};
use crate::time::{Epoch, TimeOffset};
use super::{errors::{keep, said}, slice};

pub enum Kind { Oem(Oem), Cpf(Cpf), Stk(Stk), Iirv(Iirv), Made(EphemerisFile) }

impl Kind {
    pub(super) fn file(&self) -> &EphemerisFile { match self { Self::Oem(f) => &f.file, Self::Cpf(f) => &f.file, Self::Stk(f) => &f.file, Self::Iirv(f) => &f.file, Self::Made(f) => f } }
}

/// Numbers of one segment.
#[repr(C)]
pub struct SegmentInfo { start: Epoch, stop: Epoch, points: i64, samples: i64, derivatives: i64, covariances: i64 }

/// Copies as much of `text` as fits and returns its whole length.
pub(super) unsafe fn copy_text(text: &str, out: *mut u8, room: usize) -> usize {
    unsafe { std::ptr::copy_nonoverlapping(text.as_ptr(), out, text.len().min(room)) };
    text.len()
}

/// Reads a file of kind 0: OEM, 1: CPF, 2: STK or 3: IIRV. `setting` is the default interpolation degree of an OEM, the number
/// of points for one interpolation of a CPF or the year of an IIRV. `mission` may be null, see `ccsds::Times`; only an OEM uses it, and `how`, which says how to read, strictly if there is nothing: the others read like Orekit in any case. Returns null on failure, with the reason in `message` and its length.
/// # Safety
/// `text` must point to `len` bytes and `message` to `room` bytes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_ephemeris_file_new(ctx: &Context, kind: i32, setting: i32, mission: Option<&Epoch>, text: *const u8, len: usize,
    message: *mut u8, room: usize, message_len: &mut usize, how: Option<&mut Reading>) -> *mut Kind {
    let (bytes, utc) = (unsafe { slice::from_raw_parts(text, len) }, &ctx.earth.utc);
    let read = match kind {
        0 => Oem::read(bytes, times(ctx, mission), setting, how.unwrap_or(&mut Reading::strict())).map(Kind::Oem).map_err(said),
        1 => Cpf::parse(&String::from_utf8_lossy(bytes), utc, setting as i64).map(Kind::Cpf).map_err(said),
        2 => Stk::parse(&String::from_utf8_lossy(bytes), utc).map(Kind::Stk).map_err(said),
        3 => Iirv::parse(&String::from_utf8_lossy(bytes), setting, 10, utc).map(Kind::Iirv).map_err(said),
        _ => Err("unknown kind of file".into()),
    };
    unsafe { hand_over(read, message, room, message_len) }
}

unsafe fn hand_over(read: Result<Kind, String>, message: *mut u8, room: usize, message_len: &mut usize) -> *mut Kind {
    match read {
        Ok(file) => Box::into_raw(Box::new(file)),
        Err(e) => { *message_len = unsafe { copy_text(&e, message, room) }.min(room); std::ptr::null_mut() }
    }
}

/// Makes an IIRV of `n` states with the settings and the satellite of another one. Fails like `orekit_rs_ephemeris_file_new`.
/// # Safety
/// `points` must point to `n` states and `message` to `room` bytes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_iirv_new(ctx: &Context, like: &Kind, points: *const Point, n: usize, message: *mut u8, room: usize, message_len: &mut usize) -> *mut Kind {
    let made = match like {
        Kind::Iirv(m) => Iirv::from_points(m.settings.clone(), m.vectors[0].satellite, unsafe { slice::from_raw_parts(points, n) }, 7, &ctx.earth.utc).map(Kind::Iirv).map_err(said),
        _ => Err("not an IIRV".into()),
    };
    unsafe { hand_over(made, message, room, message_len) }
}

/// # Safety
/// `file` must come from `orekit_rs_ephemeris_file_new` and not be used afterwards.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_ephemeris_file_free(file: *mut Kind) { if !file.is_null() { drop(unsafe { Box::from_raw(file) }); } }

/// Text `what` of the file, returning its length (-1 if there is none): 0: name of satellite `i`, 1: numbers of its
/// segments, 2: frame of segment `i`, 3: header of a CPF, version of an STK file or settings and satellite of an IIRV,
/// 4: leap second flags of the points of a CPF and, in lines after them, its comments.
/// # Safety
/// `out` must point to `room` bytes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_ephemeris_file_text(file: &Kind, what: i32, i: usize, out: *mut u8, room: usize) -> i64 {
    let (satellite, segment) = (file.file().satellites.get(i), file.file().segments.get(i));
    let text = match (what, file) {
        (0, _) => satellite.map(|s| s.id.clone()),
        (1, _) => satellite.map(|s| s.segments.iter().map(|n| n.to_string()).collect::<Vec<_>>().join(" ")),
        (2, _) => segment.map(|s| s.frame.to_string()),
        (3, Kind::Cpf(f)) => Some(f.header.to_string()),
        (4, Kind::Cpf(f)) => Some(f.leaps.iter().map(i32::to_string).collect::<Vec<_>>().join(" ") + "\n" + &f.comments.join("\n")),
        (3, Kind::Stk(f)) => Some(f.version.clone()),
        (3, Kind::Iirv(f)) => Some(f.to_string()),
        _ => None,
    };
    text.map_or(-1, |t| unsafe { copy_text(&t, out, room) } as i64)
}

/// Writes an OEM in one of the formats of `orekit_rs_ccsds_write`, a CPF, with velocities if `format` is not 0, or an IIRV, then with the start of the message in every vector, or for people to read if `format` is 2, and returns its length, or -1 with the reason in `out`, of length `message_len`.
/// # Safety
/// `out` must point to `room` bytes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_ephemeris_file_write(ctx: &Context, file: &Kind, format: i32, mission: Option<&Epoch>, out: *mut u8, room: usize, message_len: &mut usize) -> i64 {
    let text = match file {
        Kind::Oem(f) => f.write(style(format, 0.0), times(ctx, mission)).map_err(said),
        Kind::Cpf(f) => f.write(format != 0, &ctx.earth.utc).map_err(said),
        Kind::Iirv(f) => Ok(if format == 2 { f.readable().join("\n") } else { f.write(format != 0) }),
        Kind::Stk(_) => Err("STK files cannot be written".into()),
        Kind::Made(_) => Err("this is no file".into()),
    };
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
    let track = match track { Ok(t) => t, Err(e) => { keep(e); return 1; } };
    let mut convertible = true;
    for (o, &date) in out.iter_mut().zip(epochs) {
        *o = track.state_in(target, &ctx.earth, date).unwrap_or_else(|e| { convertible &= !e.is(Own::Refused); keep(e); [[f64::NAN; 3]; 3] });
    }
    if convertible { 0 } else { 2 }
}

/// A segment of an ephemeris that is made of states: the satellite, which is there again without segments if `new` is not 0, points for one interpolation, kinds of numbers that attitudes have (1 to 3), number of
/// points, and frame (0 GCRF, 1 EME2000, 2 TEME, 3 ITRF).
#[repr(C)]
pub struct Made { satellite: i32, new: i32, samples: i32, conditions: i32, count: i32, frame: i32 }

/// The name of a satellite in what is made here.
fn name(satellite: i32) -> String { format!("satellite {satellite}") }

/// Makes an ephemeris of `n` segments, whose points follow each other. Fails like `orekit_rs_ephemeris_file_new`.
/// # Safety
/// The arrays must have as many items as said, and `message` `room` bytes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_ephemeris_made(n: usize, segments: *const Made, points: *const Point, message: *mut u8, room: usize, message_len: &mut usize) -> *mut Kind {
    let mut file = EphemerisFile::default();
    let mut at = 0;
    let made = unsafe { slice::from_raw_parts(segments, n) }.iter().try_for_each(|s| {
        let known = file.satellites.iter().position(|k| k.id == name(s.satellite));
        let satellite = known.filter(|_| s.new == 0).unwrap_or_else(|| file.add_satellite(&name(s.satellite)));
        let frame = [Frame::Gcrf, Frame::Eme2000, Frame::Teme, Frame::Itrf][s.frame as usize].clone();
        let points = unsafe { slice::from_raw_parts(points.add(at), s.count as usize) }.to_vec();
        at += points.len();
        file.add_segment(satellite, frame, s.samples as i64, points).map(drop)
    });
    unsafe { hand_over(made.map(|()| Kind::Made(file)).map_err(said), message, room, message_len) }
}

/// First and last date of a satellite, by its number; not dates if it has no segments.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_ephemeris_made_dates(file: &Kind, satellite: usize, out: &mut [Epoch; 2]) { *out = file.file().dates(satellite).unwrap_or([Epoch(TimeOffset::NAN); 2]); }

/// An attitude at a date: quaternion, rate and acceleration.
#[repr(C)]
pub struct Turned { date: Epoch, values: [f64; 10] }

impl Turned {
    fn motion(&self) -> Motion {
        let [q0, q1, q2, q3, x, y, z, u, v, w] = self.values;
        Motion { rotation: Rotation::new(q0, q1, q2, q3), rate: Vector3::new(x, y, z), acceleration: Vector3::new(u, v, w) }
    }
}

/// The same for attitudes: makes a file of the segments, whose attitudes follow each other, 12 numbers each: date, quaternion, rate, acceleration. Then asks for those of a satellite at `m` dates, 10 numbers each, and for its
/// first and last date. Attitudes are not numbers where there are none, also if there is a segment that cannot be made.
/// # Safety
/// The arrays must have as many items as said.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_attitudes_made(n: usize, segments: *const Made, points: *const Turned, satellite: i32, m: usize, dates: *const Epoch, out: *mut [f64; 10], span: &mut [Epoch; 2]) -> i32 {
    let (dates, out) = unsafe { (slice::from_raw_parts(dates, m), slice::from_raw_parts_mut(out, m)) };
    out.fill([f64::NAN; 10]);
    *span = [Epoch(TimeOffset::NAN); 2];
    let (mut file, mut at) = (AttitudeFile::default(), 0);
    for s in unsafe { slice::from_raw_parts(segments, n) } {
        let id = name(s.satellite);
        if s.new != 0 || file.segments(&id).is_none() { file.add_satellite(&id); }
        let points = unsafe { slice::from_raw_parts(points.add(at), s.count as usize) }.iter().map(|p| (p.date, p.motion())).collect::<Vec<_>>();
        at += points.len();
        let segment = AttitudeSegment { frame: Tree::GCRF, method: "LINEAR".into(), samples: s.samples as i64, conditions: s.conditions as usize, points };
        if let Err(e) = file.add_segment(&id, segment) { keep(e); return 1; }
    }
    if let Some(found) = file.dates(&name(satellite)) { *span = found; }
    for (out, &date) in out.iter_mut().zip(dates) { if let Some((_, m)) = file.attitude(&name(satellite), date) { *out = m.to_array(); } }
    0
}
