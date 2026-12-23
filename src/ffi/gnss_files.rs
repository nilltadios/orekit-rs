//! Files with GNSS observations and what goes with them. All kinds share one handle: small things are given as text, large tables in place.
use super::Context;
use crate::gnss::antenna::AntennaFile;
use crate::gnss::clock::ClockFile;
use crate::gnss::combination::{Combination, Combined};
use crate::gnss::observation::{uncompress, Observations};
use crate::gnss::sinex::{BiasFile, Sinex};
use crate::gnss::Records;
use crate::math::Vector3;
use crate::time::{Epoch, TimeOffset};
use std::slice;

pub enum GnssFile { Observations(Box<Observations>), Clocks(Box<ClockFile>), Antennas(AntennaFile), Stations(Box<Sinex>), Biases(Box<BiasFile>) }

unsafe fn text<'a>(text: *const u8, len: usize) -> std::borrow::Cow<'a, str> { String::from_utf8_lossy(unsafe { slice::from_raw_parts(text, len) }) }

/// Copies as much of a text as fits, and returns its whole length.
unsafe fn give(from: &str, out: *mut u8, room: usize) -> i64 {
    unsafe { std::ptr::copy_nonoverlapping(from.as_ptr(), out, from.len().min(room)); }
    from.len() as i64
}

/// Writes a text cut to `room` bytes, with a zero after it.
unsafe fn explain(why: &str, reason: *mut u8, room: usize) {
    if room > 0 { unsafe { give(why, reason, room - 1); *reason.add(why.len().min(room - 1)) = 0; } }
}

/// Reads a file; `kind` is 0 for RINEX observations, plain or Hatanaka compressed, 1 for RINEX clocks,
/// 2 for ANTEX, 3 for SINEX and 4 for SINEX biases, of which there may be several with a zero between them. On failure returns null and writes the reason, cut to
/// `room` bytes and followed by a zero, to `reason`.
/// # Safety
/// `bytes` must point to `len` bytes and `reason` to `room` bytes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_gnss_file_read(ctx: &Context, kind: i32, bytes: *const u8, len: usize, reason: *mut u8, room: usize) -> *mut GnssFile {
    let (text, utc) = (unsafe { text(bytes, len) }, &ctx.earth.utc);
    let file = match kind {
        0 => Observations::parse(&text, utc).map(|f| GnssFile::Observations(Box::new(f))),
        1 => ClockFile::parse(&text, utc).map(|f| GnssFile::Clocks(Box::new(f))),
        2 => AntennaFile::parse(&text).map(GnssFile::Antennas),
        3 => Sinex::parse_files(text.split('\0'), utc).map(|f| GnssFile::Stations(Box::new(f))),
        4 => BiasFile::parse_files(text.split('\0'), utc).map(|f| GnssFile::Biases(Box::new(f))),
        _ => Err("unknown kind of file".into()),
    };
    match file {
        Ok(file) => Box::into_raw(Box::new(file)),
        Err(why) => { unsafe { explain(&why, reason, room); } std::ptr::null_mut() }
    }
}

/// # Safety
/// `file` must come from `orekit_rs_gnss_file_read` and not be used afterwards.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_gnss_file_free(file: *mut GnssFile) { drop(unsafe { Box::from_raw(file) }); }

/// Writes the contents of the file apart from its tables as text, see `gnss::Records`, cut to `room` bytes. Returns the length of the whole text.
/// # Safety
/// `out` must point to `room` bytes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_gnss_file_describe(file: &GnssFile, out: *mut u8, room: usize) -> i64 {
    let Records(text) = match file {
        GnssFile::Observations(f) => f.describe(),
        GnssFile::Clocks(f) => f.describe(),
        GnssFile::Antennas(f) => f.describe(),
        GnssFile::Stations(f) => f.describe(),
        GnssFile::Biases(f) => f.describe(),
    };
    unsafe { give(&text, out, room) }
}

/// A table of the file, which stays valid as long as the file; writes its size in bytes. Observations have 0 epochs, 1 events, 2 satellites
/// of the rows, 3 starts of the rows, 4 values, 5 flags; clocks have 0 lines and 1 values.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_gnss_file_table(file: &GnssFile, table: i32, size: &mut i64) -> *const u8 {
    fn whole<T>(items: &[T]) -> (*const u8, usize) { (items.as_ptr().cast(), size_of_val(items)) }
    let (start, bytes) = match (file, table) {
        (GnssFile::Observations(f), 0) => whole(&f.epochs),
        (GnssFile::Observations(f), 1) => whole(&f.events),
        (GnssFile::Observations(f), 2) => whole(&f.satellites),
        (GnssFile::Observations(f), 3) => whole(&f.starts),
        (GnssFile::Observations(f), 4) => whole(&f.values),
        (GnssFile::Observations(f), 5) => whole(&f.flags),
        (GnssFile::Clocks(f), 0) => whole(&f.lines),
        (GnssFile::Clocks(f), 1) => whole(&f.values),
        _ => (std::ptr::null(), 0),
    };
    *size = bytes as i64;
    start
}

/// Uncompresses a Hatanaka compressed file into `out`, cut to `room` bytes. Returns the length of the whole text, or -1 after writing the
/// reason, followed by a zero, to `out`.
/// # Safety
/// `bytes` must point to `len` bytes and `out` to `room` bytes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_hatanaka(bytes: *const u8, len: usize, out: *mut u8, room: usize) -> i64 {
    match uncompress(&unsafe { text(bytes, len) }) {
        Ok(text) => unsafe { give(&text, out, room) },
        Err(why) => { unsafe { explain(&why, out, room); } -1 }
    }
}

/// Bias, rate and acceleration of clock number `clock` at `n` dates (seconds and attoseconds), interpolated through `samples` lines; NaN
/// where there is no value. Returns 0, or -1 if this is not a file with clocks.
/// # Safety
/// `dates` must point to 2 * `n` numbers and `out` to 3 * `n`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_clock_offsets(file: &GnssFile, clock: usize, samples: usize, dates: *const i64, n: usize, out: *mut f64) -> i32 {
    let GnssFile::Clocks(file) = file else { return -1 };
    let (dates, out) = unsafe { (slice::from_raw_parts(dates.cast::<[i64; 2]>(), n), slice::from_raw_parts_mut(out.cast::<[f64; 3]>(), n)) };
    for (o, &[seconds, attos]) in out.iter_mut().zip(dates) {
        *o = file.offset(clock, samples, Epoch(TimeOffset { seconds, attos })).unwrap_or([f64::NAN; 3]);
    }
    0
}

/// Joins `n` files with clocks into one, see `ClockFile::splice`. On failure returns null and writes the reason like `orekit_rs_gnss_file_read`.
/// # Safety
/// `files` must point to `n` files and `reason` to `room` bytes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_clock_splice(files: *const &GnssFile, n: usize, max_gap: f64, reason: *mut u8, room: usize) -> *mut GnssFile {
    let clocks = unsafe { slice::from_raw_parts(files, n) }.iter().map(|f| if let GnssFile::Clocks(f) = f { Some(ClockFile::clone(f)) } else { None });
    match clocks.collect::<Option<Vec<_>>>().ok_or("not a file with clocks".to_string()).and_then(|files| ClockFile::splice(&files, max_gap)) {
        Ok(file) => Box::into_raw(Box::new(GnssFile::Clocks(Box::new(file)))),
        Err(why) => { unsafe { explain(&why, reason, room); } std::ptr::null_mut() }
    }
}

/// Phase center variations of pattern number `pattern` in `n` directions (x, y, z); NaN where there is none. Returns 0, or -1 if there is no
/// such pattern.
/// # Safety
/// `directions` must point to 3 * `n` numbers and `out` to `n`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_antenna_variations(file: &GnssFile, pattern: usize, directions: *const f64, n: usize, out: *mut f64) -> i32 {
    let GnssFile::Antennas(file) = file else { return -1 };
    let Some(pattern) = file.pattern(pattern) else { return -1 };
    let (directions, out) = unsafe { (slice::from_raw_parts(directions.cast::<[f64; 3]>(), n), slice::from_raw_parts_mut(out, n)) };
    for (o, &[x, y, z]) in out.iter_mut().zip(directions) { *o = pattern.variation(Vector3::new(x, y, z)).unwrap_or(f64::NAN); }
    0
}

/// Which entry holds at a date, -1 if none: the eccentricity (`table` 0) or antenna (1) of station number `item` in a SINEX file, or the bias of
/// series number `item`.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_sinex_find(file: &GnssFile, table: i32, item: usize, seconds: i64, attos: i64) -> i32 {
    let date = Epoch(TimeOffset { seconds, attos });
    let found = match file {
        GnssFile::Stations(f) => f.find(table, item, date),
        GnssFile::Biases(f) => f.series.get(item).and_then(|s| s.find(date)),
        _ => None,
    };
    found.map_or(-1, |i| i as i32)
}

/// Index of the antenna of a satellite at a date, -1 if there is none.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_antenna_find(file: &GnssFile, system: u8, prn: i32, seconds: i64, attos: i64) -> i32 {
    let (GnssFile::Antennas(file), Ok(prn)) = (file, prn.try_into()) else { return -1 };
    let found = file.satellite(crate::gnss::SatId { system, prn }, Epoch(TimeOffset { seconds, attos }));
    found.and_then(|a| file.antennas.iter().position(|b| std::ptr::eq(a, b))).map_or(-1, |i| i as i32)
}

/// Combinations of the observations of some rows, see `gnss::combination`: 0 geometry-free, 1 ionosphere-free, 2 narrow lane, 3 wide lane,
/// 4 Melbourne-Wubbena. Writes at most `room` of them, 24 bytes each, and returns how many there are; -1 if this is not a file with
/// observations or the kind is unknown.
/// # Safety
/// `out` must have space for `room` results.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_combinations(file: &GnssFile, kind: i32, first_row: usize, rows: usize, out: *mut Combined, room: usize) -> i64 {
    let (GnssFile::Observations(file), Some(kind)) = (file, Combination::from_id(kind)) else { return -1 };
    let mut found = Vec::new();
    file.combine(kind, first_row..first_row.saturating_add(rows), &mut found);
    unsafe { std::ptr::copy_nonoverlapping(found.as_ptr(), out, found.len().min(room)); }
    found.len() as i64
}
