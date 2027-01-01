//! Integer ambiguities, cycle slips, smoothed ranges and dilution of precision.
use super::gnss_files::GnssFile;
use crate::ellipsoid::Ellipsoid;
use crate::events::Mask;
use crate::gnss::ambiguity::{candidates, corrections, fix, Ambiguities, Method};
use crate::gnss::dop::Dop;
use crate::gnss::slips::{Detector, Series};
use crate::gnss::smoothing::{Aid, Smoothed, Smoother};
use crate::gnss::{ObsType, SatId};
use crate::ground::Station;
use crate::math::Vector3;
use crate::time::Epoch;
use super::errors::keep;
use super::slice;

fn method(id: i32, least: f64) -> Method { match id { 0 => Method::Lambda, 1 => Method::ModifiedLambda, _ => Method::Bootstrapping(least) } }

/// Finds up to `count` sets of integers for `n` ambiguities, whose covariance (`n` x `n`) is given by rows. `id` is 0 for LAMBDA, 1 for the
/// modified method and 2 for bootstrapping with a probability of at least `least`. Returns how many there are, or -1 if there can be none, with an error.
/// # Safety
/// `estimates` must point to `n` numbers, `covariance` to `n * n`, `integers` to `count * n` and `distances` to `count`.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_ambiguities(id: i32, least: f64, count: usize, n: usize, estimates: *const f64, covariance: *const f64, integers: *mut i64, distances: *mut f64) -> i32 {
    let (estimates, covariance) = unsafe { (slice::from_raw_parts(estimates, n), slice::from_raw_parts(covariance, n * n)) };
    let (integers, distances) = unsafe { (slice::from_raw_parts_mut(integers, count * n), slice::from_raw_parts_mut(distances, count)) };
    let found = match candidates(method(id, least), count, estimates, |i, j| covariance[i * n + j]) { Ok(found) => found, Err(e) => { keep(e); return -1; } };
    for (c, (z, d)) in found.iter().zip(integers.chunks_mut(n).zip(distances)) { z.copy_from_slice(&c.integers); *d = c.distance; }
    found.len() as i32
}

/// Integers to fix `n` ambiguities at, if the best ones pass the ratio test. Returns 1 if so, 0 if not, and -1 if there are no candidates or
/// the covariance is singular, with an error. Other arguments as before.
/// # Safety
/// `estimates` must point to `n` numbers, `covariance` to `n * n` and `integers` to `n`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_fix_ambiguities(id: i32, least: f64, ratio: f64, n: usize, estimates: *const f64, covariance: *const f64, integers: *mut i64) -> i32 {
    let (estimates, covariance) = unsafe { (slice::from_raw_parts(estimates, n), slice::from_raw_parts(covariance, n * n)) };
    match fix(method(id, least), ratio, estimates, |i, j| covariance[i * n + j]) {
        Ok(Some(z)) => { unsafe { slice::from_raw_parts_mut(integers, n) }.copy_from_slice(&z); 1 }
        Ok(None) => 0,
        Err(e) => { keep(e); -1 }
    }
}

/// What to subtract from `m` other parameters after `n` ambiguities were fixed at `integers`. `cross` (`m` x `n`) has their covariances with the ambiguities by rows.
/// Returns 0, or 1 with an error if the covariance is singular.
/// # Safety
/// `estimates` and `integers` must point to `n` numbers, `covariance` to `n * n`, `cross` to `m * n` and `out` to `m`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_ambiguity_corrections(n: usize, estimates: *const f64, integers: *const i64, covariance: *const f64, m: usize, cross: *const f64, out: *mut f64) -> i32 {
    let (estimates, integers) = unsafe { (slice::from_raw_parts(estimates, n), slice::from_raw_parts(integers, n)) };
    let (covariance, cross) = unsafe { (slice::from_raw_parts(covariance, n * n), slice::from_raw_parts(cross, m * n)) };
    let all = match corrections(estimates, integers, |i, j| covariance[i * n + j], m, |i, k| cross[i * n + k]) { Ok(all) => all, Err(e) => { keep(e); return 1; } };
    unsafe { slice::from_raw_parts_mut(out, m) }.copy_from_slice(&all);
    0
}

/// Places of `n` ambiguities in a list that has each of them once. `text` (`length` bytes) has a line for the emitter and one for the receiver of each. The names of the
/// parameters go to `names`, a line for each different one, if there is `room` for them. Returns the number of bytes of all names, or -1 for a text that is too short or not UTF-8.
/// # Safety
/// `text` must point to `length` bytes, `wavelengths` and `places` to `n` numbers and `names` to `room` bytes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_ambiguity_places(n: usize, text: *const u8, length: usize, wavelengths: *const f64, places: *mut i64, names: *mut u8, room: usize) -> i64 {
    let (wavelengths, places) = unsafe { (slice::from_raw_parts(wavelengths, n), slice::from_raw_parts_mut(places, n)) };
    let Ok(text) = std::str::from_utf8(unsafe { slice::from_raw_parts(text, length) }) else { return -1 };
    let (mut lines, mut all) = (text.lines(), Ambiguities::default());
    for (place, &wavelength) in places.iter_mut().zip(wavelengths) {
        let (Some(emitter), Some(receiver)) = (lines.next(), lines.next()) else { return -1 };
        *place = all.place(emitter, receiver, wavelength) as i64;
    }
    let text: String = all.all.iter().map(|a| a.name() + "\n").collect();
    if text.len() <= room { unsafe { slice::from_raw_parts_mut(names, text.len()) }.copy_from_slice(text.as_bytes()); }
    text.len() as i64
}

/// The begin (`what` 0) or end (1) of the observations of a signal, or a slip (2).
#[repr(C)]
#[derive(Clone, Copy)]
pub struct Mark { satellite: SatId, signal: [u8; 3], what: u8, date: Epoch }

/// Cycle slips in a file with observations, by the geometry-free combination or, for a `degree` that is not negative, by phases minus ranges.
/// Writes at most `room` marks and returns how many there are; -1 if this is no such file and -2 if no curve can be fitted.
/// # Safety
/// `out` must have space for `room` marks.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_cycle_slips(file: &GnssFile, degree: i32, gap: f64, threshold: f64, count: usize, out: *mut Mark, room: usize) -> i64 {
    let GnssFile::Observations(file) = file else { return -1 };
    let mut detector = Detector::new(usize::try_from(degree).map_or(Series::GeometryFree, |degree| Series::PhaseMinusCode { degree }), gap, threshold, count);
    if detector.read(file).is_err() { return -2; }
    let mut marks = Vec::new();
    for t in &detector.tracks {
        let mark = |what, date| Mark { satellite: t.satellite, signal: t.signal, what, date };
        marks.extend([mark(0, t.begin), mark(1, t.end)]);
        marks.extend(t.slips.iter().map(|&date| mark(2, date)));
    }
    unsafe { std::ptr::copy_nonoverlapping(marks.as_ptr(), out, marks.len().min(room)); }
    marks.len() as i64
}

/// Smoothed ranges of a satellite, by `aid` 0 one phase, 1 Doppler shifts `interval` seconds apart, or 2 two phases, whose `types` are given.
/// Writes at most `room` of them and returns how many there are; -1 if this is not a file with observations.
/// # Safety
/// `types` must point to 6 bytes and `out` have space for `room` results.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_smoothed_ranges(file: &GnssFile, system: u8, prn: i32, aid: i32, types: &[[u8; 3]; 2], interval: f64, threshold: f64, window: i32, out: *mut Smoothed,
    room: usize) -> i64 {
    let (GnssFile::Observations(file), Ok(prn)) = (file, prn.try_into()) else { return -1 };
    let [a, b] = types.map(ObsType);
    let aid = match aid { 0 => Aid::Phase(a), 1 => Aid::Doppler(a, interval), _ => Aid::TwoPhases(a, b) };
    let mut found = Vec::new();
    Smoother::new(aid, threshold, window).smooth(file, SatId { system, prn }, &mut found);
    unsafe { std::ptr::copy_nonoverlapping(found.as_ptr(), out, found.len().min(room)); }
    found.len() as i64
}

/// Dilution of precision at a place (latitude, longitude, altitude) on an ellipsoid, at `n` dates with `satellites` Earth-fixed positions each.
/// Satellites count above `lowest`, or above the mask of `points` pairs of azimuth and elevation if there are any. Not numbers where there
/// is no result; returns 1 for a mask that cannot be.
/// # Safety
/// `place` must point to 3 numbers, `mask` to `points` pairs, `positions` to `n * satellites` positions and `out` to `n` results.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_dop(radius: f64, flattening: f64, place: &[f64; 3], lowest: f64, points: usize, mask: *const [f64; 2], n: usize, satellites: usize,
    positions: *const Vector3, out: *mut Dop) -> i32 {
    let (positions, out) = unsafe { (slice::from_raw_parts(positions, n * satellites), slice::from_raw_parts_mut(out, n)) };
    let mask = if points == 0 { None } else {
        let Some(mask) = Mask::new(unsafe { slice::from_raw_parts(mask, points) }) else { return 1 };
        Some(mask)
    };
    let station = Station::new(&Ellipsoid { radius, flattening }, place[0], place[1], place[2]);
    let none = Dop { satellites: f64::NAN, geometric: f64::NAN, position: f64::NAN, horizontal: f64::NAN, vertical: f64::NAN, time: f64::NAN };
    for (i, o) in out.iter_mut().enumerate() {
        let seen: Vec<Vector3> = positions[i * satellites..(i + 1) * satellites].iter().map(|&p| station.local(p)).collect();
        *o = Dop::new(&seen, |azimuth| mask.as_ref().map_or(lowest, |m| m.elevation(azimuth))).unwrap_or_else(|e| { keep(e); none });
    }
    0
}
