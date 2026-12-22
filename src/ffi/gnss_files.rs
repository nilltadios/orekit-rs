//! Files with GNSS observations and what goes with them. All kinds share one handle: small things are given as text, large tables in place.
use super::Context;
use crate::gnss::observation::{uncompress, Observations};
use crate::gnss::Records;
use std::slice;

pub enum GnssFile { Observations(Box<Observations>) }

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

/// Reads a file; `kind` is 0 for RINEX observations, plain or Hatanaka compressed. On failure returns null and writes the reason, cut to
/// `room` bytes and followed by a zero, to `reason`.
/// # Safety
/// `bytes` must point to `len` bytes and `reason` to `room` bytes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_gnss_file_read(ctx: &Context, kind: i32, bytes: *const u8, len: usize, reason: *mut u8, room: usize) -> *mut GnssFile {
    let (text, utc) = (unsafe { text(bytes, len) }, &ctx.earth.utc);
    let file = match kind {
        0 => Observations::parse(&text, utc).map(|f| GnssFile::Observations(Box::new(f))),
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
    let Records(text) = match file { GnssFile::Observations(f) => f.describe() };
    unsafe { give(&text, out, room) }
}

/// A table of the file, which stays valid as long as the file; writes its size in bytes. Observations have 0 epochs, 1 events, 2 satellites
/// of the rows, 3 starts of the rows, 4 values, 5 flags.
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
