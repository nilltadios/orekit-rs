//! Histories of TAI-UTC, binary time codes and `.Z` files.
use super::ccsds::Text;
use super::crd::Lines;
use super::errors::said;
use super::Context;
use crate::compress::uncompress;
use crate::reading::Reading;
use crate::time::{calendar_segmented, day_segmented, unsegmented, Date, DateTime, Epoch, Scale, Utc};
use super::slice;

/// Reads the history of TAI-UTC from files of format 0: `tai-utc.dat`, 1: `UTC-TAI.history`, 2: `LeapSecond.dat` or 3: Bulletins A, of which there may be several with zeros between
/// them. Gives the parts of the history and the offsets of UTC from TAI at `n` dates, or an error, to be read with `orekit_rs_ccsds_text_length` and `orekit_rs_ccsds_text_take`.
/// # Safety
/// `text` must point to `len` bytes and `dates` to `n` dates.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_leaps(format: i32, text: *const u8, len: usize, n: usize, dates: *const Epoch, how: Option<&mut Reading>) -> *mut Text {
    let mut strict = Reading::strict();
    let how = how.unwrap_or(&mut strict);
    let (text, dates) = unsafe { (String::from_utf8_lossy(slice::from_raw_parts(text, len)), slice::from_raw_parts(dates, n)) };
    let utc = match format { 0 => Utc::read_tai_utc_dat(&text, how), 1 => Utc::read_history(&text, how), 2 => Utc::read_agi(&text, how), _ => Utc::read_bulletins_a(text.split('\0'), how) };
    Box::into_raw(Box::new(utc.map(|utc| {
        let mut out = Lines::default();
        for l in utc.leaps() { out.line("leap").whole(&[l.mjd]).date(l.date).date(l.validity_start).date(Epoch(l.leap)); }
        for &d in dates { out.line("offset").date(Epoch(Scale::Utc(&utc).offset_from_tai(d))); }
        out.0
    }).map_err(said)))
}

/// The instant of a time code of kind 0: unsegmented, 1: with days, 2: with a year or 3: of ISO 8601 in UTC, as text or an error like above. `epoch` is null or the epoch of the agency: seconds and attoseconds, or for kind 1 its
/// modified Julian day.
/// # Safety
/// `preamble` must point to 2 bytes, `time` to `len` bytes, and `epoch` to 2 numbers if it is not null.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_time_code(ctx: &Context, kind: i32, preamble: *const [u8; 2], time: *const u8, len: usize, epoch: *const Epoch) -> *mut Text {
    let (preamble, time, epoch) = unsafe { (*preamble, slice::from_raw_parts(time, len), epoch.as_ref()) };
    let utc = &ctx.earth.utc;
    let instant = match kind {
        0 => unsegmented(preamble, time, epoch.copied()),
        1 => day_segmented(preamble[0], time, epoch.map(|e| Date::from_mjd(e.0.seconds as i32)), utc),
        2 => calendar_segmented(preamble[0], time, utc),
        _ => DateTime::parse(&String::from_utf8_lossy(time)).map(|(t, from_utc)| Scale::Utc(utc).to_epoch_from(&t, from_utc)),
    };
    Box::into_raw(Box::new(instant.map(|t| { let mut out = Lines::default(); out.date(t); out.0 }).map_err(said)))
}

/// The content of a `.Z` file, cut to `room` bytes. Returns its whole length, or -1 with the reason in `out`, followed by a zero.
/// # Safety
/// `file` must point to `len` bytes and `out` to `room` bytes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_uncompress(file: *const u8, len: usize, out: *mut u8, room: usize) -> i64 {
    let (content, status) = match uncompress(unsafe { slice::from_raw_parts(file, len) }) {
        Ok(content) => { let n = content.len() as i64; (content, n) }
        Err(why) => ([said(why).as_bytes(), &[0]].concat(), -1),
    };
    unsafe { std::ptr::copy_nonoverlapping(content.as_ptr(), out, content.len().min(room)) };
    status
}
