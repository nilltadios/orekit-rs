//! CCSDS messages.
use super::Context;
use super::ephemeris::{copy_text, Kind};
use crate::reading::Reading;
use crate::bodies::Center;
use crate::ccsds::{Defaults, Dump, File, Motion, Order, Style, Times, Token, TokenKind, Units, ROOTS};
use crate::ellipsoid::Ellipsoid;
use crate::math::Vector3;
use crate::time::Epoch;
use crate::tle::Sgp4;
use super::slice;

/// What the dates of messages need, with the date of the mission, if there is one.
pub(super) fn ellipsoid(radius: f64, flattening: f64) -> Option<Ellipsoid> { (!radius.is_nan()).then_some(Ellipsoid { radius, flattening }) }

pub(super) fn times<'a>(ctx: &'a Context, mission: Option<&Epoch>) -> Times<'a> { Times { mission: mission.copied(), ..(&ctx.earth).into() } }

/// Text or an error message on its way to the caller, who asks for its length first.
pub type Text = Result<String, String>;

/// Reads a message of kind 0: OPM, 1: OMM, 2: CDM, 3: TDM, 4: AEM, 5: APM, 6: OCM, 7: ACM,
/// 8: NDM or 9: OEM. `mu` (m³/s²) and `mass` (kg) are used if the message does not give them. `mission` may be null, see `ccsds::Times`; so may `gm`, which has
/// the gravitational parameters of the bodies in the order of `bodies::Center`, NaN if not known.
/// `units` is 0, 1 or 2 as in `ccsds::Units`. `changes` has a line for every part of the message that is not read as it is: the key,
/// alone if it is left out, or with the key that is read instead and maybe a value, between tabs; a key may have several lines.
/// `how` says how to read, strictly if there is nothing. Returns null on failure, with the reason in `message` and its length.
/// # Safety
/// `text` must point to `len` bytes, `changes` to `changes_len` bytes and `message` to `room` bytes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_ccsds_new(ctx: &Context, kind: i32, mu: f64, mass: f64, mission: Option<&Epoch>, gm: Option<&[f64; 13]>, text: *const u8, len: usize,
    units: i32, changes: *const u8, changes_len: usize, message: *mut u8, room: usize, message_len: &mut usize, how: Option<&mut Reading>) -> *mut File {
    let (bytes, changes, defaults) = (unsafe { slice::from_raw_parts(text, len) }, unsafe { slice::from_raw_parts(changes, changes_len) }, Defaults { mu, mass });
    let changes = String::from_utf8_lossy(changes);
    let filter = |t: &Token, read: &mut dyn FnMut(&Token) -> Result<(), String>| {
        let mut own = changes.lines().map(|l| l.split('\t')).filter_map(|mut l| (t.kind != TokenKind::Raw && l.next() == Some(t.name)).then_some(l)).peekable();
        if own.peek().is_none() { return read(t); }
        for mut change in own { if let Some(name) = change.next() { read(&Token { name, content: change.next().unwrap_or(t.content), ..*t })?; } }
        Ok(())
    };
    let units = [Units::Standard, Units::Given, Units::Strict][units as usize % 3];
    let of_center = |body: Center| gm.map_or(f64::NAN, |gm| gm[body as usize]);
    let times = Times { units, gm: Some(&of_center), filter: if changes.is_empty() { None } else { Some(&filter) }, ..times(ctx, mission) };
    let root = usize::try_from(kind).ok().and_then(|k| ROOTS.get(k)).copied().unwrap_or_default();
    match File::read(root, bytes, times, defaults, how.unwrap_or(&mut Reading::strict())) {
        Ok(file) => Box::into_raw(Box::new(file)),
        Err(e) => {
            *message_len = e.len().min(room);
            unsafe { std::ptr::copy_nonoverlapping(e.as_ptr(), message, *message_len) };
            std::ptr::null_mut()
        }
    }
}

/// # Safety
/// `file` must come from `orekit_rs_ccsds_new` and not be used afterwards.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_ccsds_free(file: *mut File) { if !file.is_null() { drop(unsafe { Box::from_raw(file) }); } }

/// Message number `i` in an NDM, usable as long as the NDM exists and not to be freed; null if there are not so many.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_ccsds_part(file: &File, i: usize) -> *const File {
    if let File::Ndm(ndm) = file && let Some(part) = ndm.messages.get(i) { part } else { std::ptr::null() }
}

/// Kind of a message, as for `orekit_rs_ccsds_new`.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_ccsds_kind(file: &File) -> i32 { file.kind() as i32 }

/// A copy of an OEM for the functions of ephemeris files, to be freed by `orekit_rs_ephemeris_file_free`; null for other messages.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_ccsds_ephemeris(file: &File) -> *mut Kind {
    if let File::Oem(oem) = file { Box::into_raw(Box::new(Kind::Oem(oem.clone()))) } else { std::ptr::null_mut() }
}

/// How messages are written: as `KEY = value` text (0), or XML without (1) or with (2) units, or text with units from column 45 on (3).
pub(super) fn style(format: i32, offset: f64) -> Style { Style { xml: matches!(format, 1 | 2), units: format == 2, column: if format == 3 { 45 } else { 0 }, offset } }

/// All values of the message (see `ccsds::Dump`) as a text to be read with the functions below.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_ccsds_text(file: &File) -> *mut Text {
    let mut dump = Dump::default();
    file.message().dump(&mut dump);
    Box::into_raw(Box::new(Ok(dump.text)))
}

/// Writes the message to a text to be read with the functions below, see `style` and `ccsds::Style`.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_ccsds_write(ctx: &Context, file: &File, format: i32, offset: f64, mission: Option<&Epoch>) -> *mut Text {
    Box::into_raw(Box::new(file.message().write_with(style(format, offset), times(ctx, mission))))
}

/// Length of the text, or of the error message with its sign changed (and one less).
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_ccsds_text_length(text: &Text) -> i64 { match text { Ok(t) => t.len() as i64, Err(e) => -1 - e.len() as i64 } }

/// Copies the text or the error message to `out` and frees it.
/// # Safety
/// `text` must come from one of the functions above and not be used afterwards, `out` must have room for it.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_ccsds_text_take(text: *mut Text, out: *mut u8) {
    if text.is_null() { return; }
    let text = match *unsafe { Box::from_raw(text) } { Ok(t) | Err(t) => t };
    if !text.is_empty() && !out.is_null() { unsafe { std::ptr::copy_nonoverlapping(text.as_ptr(), out, text.len()) }; }
}

/// Table of a message: `rows` dates, `rows` kinds if there are any, and `rows` times `width` values.
#[repr(C)]
pub struct Rows { rows: usize, width: usize, epochs: *const Epoch, kinds: *const u8, values: *const f64 }

/// Gives access to table `i` of a message, as long as that exists; returns 1 if there is no such table.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_ccsds_table(file: &File, i: usize, out: &mut Rows) -> i32 {
    let Some(t) = file.message().columns(i) else { return 1 };
    let kinds = if t.kinds.is_empty() { std::ptr::null() } else { t.kinds.as_ptr() };
    *out = Rows { rows: t.epochs.len(), width: t.width, epochs: t.epochs.as_ptr(), kinds, values: t.values.as_ptr() };
    0
}

/// Position (m) and velocity in the TEME frame at `n` dates, from the SGP4 model with the elements of an OMM; NaN where
/// the model fails. Returns 1 if the message has no elements for it.
/// # Safety
/// `epochs` must point to `n` dates and `out` to `n` states.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_ccsds_sgp4(ctx: &Context, file: &File, n: usize, epochs: *const Epoch, out: *mut [f64; 6]) -> i32 {
    let File::Omm(omm) = file else { return 1 };
    let Ok(tle) = omm.tle(&ctx.earth.utc) else { return 1 };
    let model = Sgp4::new(tle);
    let (epochs, out) = unsafe { (slice::from_raw_parts(epochs, n), slice::from_raw_parts_mut(out, n)) };
    for (o, &date) in out.iter_mut().zip(epochs) {
        let (p, v) = model.at(date).unwrap_or((Vector3::new(f64::NAN, f64::NAN, f64::NAN), Vector3::new(f64::NAN, f64::NAN, f64::NAN)));
        *o = [p.x, p.y, p.z, v.x, v.y, v.z];
    }
    0
}

/// The numbers of an ACM for a motion (see `Motion::elements`), of which there may be 13: `names` holds the kinds of attitude and rate and the order of the axes, between bars. Returns how many there are, or -1.
/// # Safety
/// `names` must point to `len` bytes, `motion` to 10 numbers and `out` to 13.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_ccsds_elements(names: *const u8, len: usize, motion: *const [f64; 10], out: *mut f64) -> i32 {
    let names = String::from_utf8_lossy(unsafe { slice::from_raw_parts(names, len) });
    let mut names = names.split('|');
    let (Some(attitude), Some(rate), order) = (names.next(), names.next(), names.next().and_then(Order::new)) else { return -1 };
    let Some(all) = Motion::from_slice(unsafe { &*motion }).elements(attitude, rate, order) else { return -1 };
    unsafe { std::ptr::copy_nonoverlapping(all.as_ptr(), out, all.len()) };
    all.len() as i32
}

/// Attitudes of a satellite of an AEM or ACM at `n` dates: quaternion with the scalar first, rate (rad/s) and acceleration, NaN
/// outside of the message. Returns 1 if the message does not have that satellite or too few attitudes.
/// # Safety
/// `name` must point to `len` bytes, `epochs` to `n` dates and `out` to `n` times 10 numbers.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_ccsds_attitude(file: &File, name: *const u8, len: usize, n: usize, epochs: *const Epoch, out: *mut [f64; 10]) -> i32 {
    let (name, epochs, out) = unsafe { (slice::from_raw_parts(name, len), slice::from_raw_parts(epochs, n), slice::from_raw_parts_mut(out, n)) };
    let Ok(name) = std::str::from_utf8(name) else { return 1 };
    for (o, &date) in out.iter_mut().zip(epochs) {
        let found = match file {
            File::Aem(aem) => aem.attitude(name, date),
            File::Acm(acm) if acm.metadata.text("OBJECT_NAME") == Some(name) => acm.attitude(date),
            _ => return 1,
        };
        let Ok(found) = found else { return 1 };
        *o = found.map_or([f64::NAN; 10], Motion::to_array);
    }
    0
}

/// Positions (m), velocities and accelerations of the trajectory number `i` of an OCM, 9 numbers for each of its lines, NaN
/// where Orekit refuses the elements. Returns 1 if there is no such trajectory.
/// # Safety
/// `out` must have room for as many lines as the table has.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_ccsds_states(file: &File, i: usize, radius: f64, flattening: f64, out: *mut [f64; 9]) -> i32 {
    let File::Ocm(ocm) = file else { return 1 };
    let Some(trajectory) = ocm.trajectories.get(i) else { return 1 };
    let (out, body) = (unsafe { slice::from_raw_parts_mut(out, trajectory.epochs.len()) }, ellipsoid(radius, flattening));
    for (line, o) in out.iter_mut().enumerate() { *o = ocm.state(trajectory, line, body).unwrap_or([f64::NAN; 9]); }
    0
}

/// The name of the satellite of an OCM or ACM, as `copy_text`; -1 for other messages.
/// # Safety
/// `out` must point to `room` bytes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_ccsds_satellite(file: &File, out: *mut u8, room: usize) -> i64 {
    let name = match file { File::Ocm(ocm) => ocm.satellite(), File::Acm(acm) => acm.satellite(), _ => return -1 };
    unsafe { copy_text(name, out, room) as i64 }
}
