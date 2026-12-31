//! Navigation satellites.
use super::Context;
use crate::frames::Spin;
use crate::gnss::{clocks, glonass, propagate, Broadcast, Messages, StateMessage, System};
use crate::math::{Rotation, Vector3};
use crate::reading::Reading;
use crate::time::{Date, Epoch, Scale};
use super::slice;

/// Highest number of `gnss::Message`.
const LAST_MESSAGE: i32 = 10;

/// Reads a file; `format` is 0 for RINEX navigation files, 1 for YUMA and 2 for SEM almanacs. `rollover`, in days since 2000-01-01, says how to read week numbers below one cycle; `i32::MIN`
/// stands for the last day of the Earth orientation data. On failure returns null and writes the reason, cut to `room` bytes and
/// followed by a zero, to `reason`. `how` says how to read and takes the problems, null to read strictly.
/// # Safety
/// `text` must point to `len` bytes and `reason` to `room` bytes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_gnss_read(ctx: &Context, format: i32, text: *const u8, len: usize, rollover: i32, reason: *mut u8, room: usize, how: Option<&mut Reading>) -> *mut Messages {
    let mut strict = Reading::strict();
    let how = how.unwrap_or(&mut strict);
    let text = String::from_utf8_lossy(unsafe { slice::from_raw_parts(text, len) });
    let utc = &ctx.earth.utc;
    let rollover = if rollover == i32::MIN { last_day(ctx) } else { Some(rollover) };
    match match format { 0 => Messages::read_rinex(&text, utc, rollover, how), 1 => Messages::read_yuma(&text, rollover, how), _ => Messages::read_sem(&text, rollover, how) } {
        Ok(file) => Box::into_raw(Box::new(file)),
        Err(e) => {
            let reason = unsafe { slice::from_raw_parts_mut(reason, room) };
            let n = e.len().min(room.saturating_sub(1));
            reason[..n].copy_from_slice(&e.as_bytes()[..n]);
            if let Some(end) = reason.get_mut(n) { *end = 0; }
            std::ptr::null_mut()
        }
    }
}

/// Last day of the Earth orientation data (days since 2000-01-01), which tells Orekit how to read week numbers.
pub(super) fn last_day(ctx: &Context) -> Option<i32> {
    ctx.earth.eop.entries().last().map(|e| Scale::Utc(&ctx.earth.utc).to_date_time(e.date).date).map(Date::j2000_day)
}

/// # Safety
/// `file` must come from `orekit_rs_gnss_read` and not be used afterwards.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_gnss_free(file: *mut Messages) { if !file.is_null() { drop(unsafe { Box::from_raw(file) }); } }

/// Number of messages of one kind: 0 Keplerian elements, 1 GLONASS, 2 SBAS. Copies them to `out` unless it is null.
/// # Safety
/// `out` must be null or have room for that many `Broadcast` (kind 0) or `StateMessage`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_gnss_messages(file: &Messages, kind: i32, out: *mut u8) -> i64 {
    unsafe fn copy<T: Copy>(messages: &[T], out: *mut u8) -> i64 {
        if !out.is_null() { unsafe { std::ptr::copy_nonoverlapping(messages.as_ptr(), out.cast(), messages.len()); } }
        messages.len() as i64
    }
    unsafe { match kind { 0 => copy(&file.broadcasts, out), 1 => copy(&file.glonass, out), _ => copy(&file.sbas, out) } }
}

/// Messages given by the caller, unless one has an unknown system or type.
pub(super) unsafe fn broadcasts<'a>(messages: *const Broadcast, n: usize) -> Option<&'a [Broadcast]> {
    let known = (0..n).all(|i| {
        let [system, message] = unsafe { messages.add(i).cast::<[i32; 2]>().read() };
        System::from_id(system).is_some() && (0..=LAST_MESSAGE).contains(&message)
    });
    known.then(|| unsafe { slice::from_raw_parts(messages, n) })
}

/// States (x, y, z, vx, vy, vz) of `n` satellites at `m` dates, all dates of the first satellite first. They are Earth-fixed if
/// `transforms` is null, else in the frame these transforms (see `orekit_rs_transforms`), one per date, lead to. `kind` is 0 for
/// `Broadcast` messages, else the messages are `StateMessage` with constant acceleration (SBAS). Returns 0, or -1 if a message is
/// not valid.
/// # Safety
/// `messages` must point to `n` messages, `dates` and `transforms` to `m` items and `out` to `n * m` states.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_gnss_states(kind: i32, n: usize, messages: *const u8, m: usize, dates: *const Epoch, transforms: *const [f64; 7],
    out: *mut [f64; 6], threads: i32) -> i32 {
    let (dates, out) = unsafe { (slice::from_raw_parts(dates, m), slice::from_raw_parts_mut(out, n * m)) };
    let spins: Option<Vec<Spin>> = (!transforms.is_null()).then(|| unsafe { slice::from_raw_parts(transforms, m) }.iter()
        .map(|t| Spin { rotation: Rotation::new(t[0], t[1], t[2], t[3]), rate: Vector3::new(t[4], t[5], t[6]) }).collect());
    let threads = threads.max(1) as usize;
    if kind == 0 {
        let Some(messages) = (unsafe { broadcasts(messages.cast(), n) }) else { return -1 };
        propagate(messages, dates, spins.as_deref(), out, threads);
    } else {
        propagate(unsafe { slice::from_raw_parts(messages.cast::<StateMessage>(), n) }, dates, spins.as_deref(), out, threads);
    }
    0
}

/// Clock corrections (s) at each of the inertial `states` from `orekit_rs_gnss_states`: polynomial, relativistic, group delay.
/// Returns 0, or -1 if a message is not valid.
/// # Safety
/// `messages` must point to `n` messages, `dates` to `m` dates, `states` and `out` to `n * m` items.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_gnss_clocks(n: usize, messages: *const Broadcast, m: usize, dates: *const Epoch, states: *const [f64; 6],
    out: *mut [f64; 3], threads: i32) -> i32 {
    let Some(messages) = (unsafe { broadcasts(messages, n) }) else { return -1 };
    let (dates, states, out) = unsafe { (slice::from_raw_parts(dates, m), slice::from_raw_parts(states, n * m), slice::from_raw_parts_mut(out, n * m)) };
    clocks(messages, dates, states, out, threads.max(1) as usize);
    0
}

/// Earth-fixed states (frame PZ-90.11) of `n` GLONASS satellites at `m` dates, which should be in order. `settings` holds the
/// integration step and the attraction of the Moon and of the Sun. NaN where integration fails.
/// # Safety
/// `messages` must point to `n` messages, `settings` to 3 numbers, `dates` to `m` dates and `out` to `n * m` states.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_glonass_states(ctx: &Context, n: usize, messages: *const StateMessage, settings: &[f64; 3], m: usize, dates: *const Epoch,
    out: *mut [f64; 6], threads: i32) {
    let (messages, dates, out) = unsafe { (slice::from_raw_parts(messages, n), slice::from_raw_parts(dates, m), slice::from_raw_parts_mut(out, n * m)) };
    let [step, moon, sun] = *settings;
    glonass::propagate(messages, &ctx.earth.utc, glonass::Settings { step, moon, sun }, dates, out, threads.max(1) as usize);
}
