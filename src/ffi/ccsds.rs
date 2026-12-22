//! CCSDS messages other than OEM.
use super::Context;
use crate::ccsds::{Aem, Apm, Cdm, Defaults, Dump, Message, Motion, Ocm, Omm, Opm, Tdm};
use crate::math::Vector3;
use crate::time::Epoch;
use crate::tle::Sgp4;
use std::slice;

#[allow(clippy::large_enum_variant)] // only used behind a pointer
pub enum File { Opm(Opm), Omm(Omm), Cdm(Cdm), Tdm(Tdm), Aem(Aem), Apm(Apm), Ocm(Ocm) }

impl File {
    fn message(&self) -> &dyn Message { match self { Self::Opm(m) => m, Self::Omm(m) => m, Self::Cdm(m) => m, Self::Tdm(m) => m, Self::Aem(m) => m, Self::Apm(m) => m, Self::Ocm(m) => m } }
}

/// Text or an error message on its way to the caller, who asks for its length first.
pub type Text = Result<String, String>;

/// Reads a message of kind 0: OPM, 1: OMM, 2: CDM, 3: TDM, 4: AEM, 5: APM or 6: OCM. `mu` (m³/s²) and `mass` (kg) are used if the message does not give them.
/// Returns null on failure, with the reason in `message` and its length.
/// # Safety
/// `text` must point to `len` bytes and `message` to `room` bytes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_ccsds_new(ctx: &Context, kind: i32, mu: f64, mass: f64, text: *const u8, len: usize,
    message: *mut u8, room: usize, message_len: &mut usize) -> *mut File {
    let (bytes, utc, defaults) = (unsafe { slice::from_raw_parts(text, len) }, &ctx.earth.utc, Defaults { mu, mass });
    let read = match kind {
        0 => Opm::parse(bytes, utc, defaults).map(File::Opm),
        1 => Omm::parse(bytes, utc, defaults).map(File::Omm),
        2 => Cdm::parse(bytes, utc).map(File::Cdm),
        3 => Tdm::parse(bytes, utc).map(File::Tdm),
        4 => Aem::parse(bytes, utc).map(File::Aem),
        5 => Apm::parse(bytes, utc).map(File::Apm),
        6 => Ocm::parse(bytes, utc, defaults.mu).map(File::Ocm),
        _ => Err("unknown kind of message".into()),
    };
    match read {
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
pub unsafe extern "C" fn orekit_rs_ccsds_free(file: *mut File) { drop(unsafe { Box::from_raw(file) }); }

/// Makes a text, to be read with the functions below: all values of the message (`what` 0, see `ccsds::Dump`)
/// or the message in `KEY = value` format (1).
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_ccsds_text(ctx: &Context, file: &File, what: i32) -> *mut Text {
    let text = match what {
        0 => { let mut dump = Dump::default(); file.message().dump(&mut dump); Ok(dump.text) }
        1 => file.message().write(&ctx.earth.utc),
        _ => Err("unknown text".into()),
    };
    Box::into_raw(Box::new(text))
}

/// Length of the text, or of the error message with its sign changed (and one less).
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_ccsds_text_length(text: &Text) -> i64 { match text { Ok(t) => t.len() as i64, Err(e) => -1 - e.len() as i64 } }

/// Copies the text or the error message to `out` and frees it.
/// # Safety
/// `text` must come from `orekit_rs_ccsds_text` and not be used afterwards, `out` must have room for it.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_ccsds_text_take(text: *mut Text, out: *mut u8) {
    let text = match *unsafe { Box::from_raw(text) } { Ok(t) | Err(t) => t };
    unsafe { std::ptr::copy_nonoverlapping(text.as_ptr(), out, text.len()) };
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

/// Attitudes of a satellite of an AEM at `n` dates: quaternion with the scalar first, rate (rad/s) and acceleration, NaN
/// outside of the message. Returns 1 if the message does not have that satellite or too few attitudes.
/// # Safety
/// `name` must point to `len` bytes, `epochs` to `n` dates and `out` to `n` times 10 numbers.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_ccsds_attitude(file: &File, name: *const u8, len: usize, n: usize, epochs: *const Epoch, out: *mut [f64; 10]) -> i32 {
    let (name, epochs, out) = unsafe { (slice::from_raw_parts(name, len), slice::from_raw_parts(epochs, n), slice::from_raw_parts_mut(out, n)) };
    let (File::Aem(aem), Ok(name)) = (file, std::str::from_utf8(name)) else { return 1 };
    for (o, &date) in out.iter_mut().zip(epochs) {
        let Ok(found) = aem.attitude(name, date) else { return 1 };
        *o = found.map_or([f64::NAN; 10], Motion::to_array);
    }
    0
}

/// Positions (m), velocities and accelerations of the trajectory number `i` of an OCM, 9 numbers for each of its lines, NaN
/// where Orekit refuses the elements. Returns 1 if there is no such trajectory.
/// # Safety
/// `out` must have room for as many lines as the table has.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_ccsds_states(file: &File, i: usize, out: *mut [f64; 9]) -> i32 {
    let File::Ocm(ocm) = file else { return 1 };
    let Some(trajectory) = ocm.trajectories.get(i) else { return 1 };
    let out = unsafe { slice::from_raw_parts_mut(out, trajectory.epochs.len()) };
    for (line, o) in out.iter_mut().enumerate() { *o = ocm.state(trajectory, line).unwrap_or([f64::NAN; 9]); }
    0
}
