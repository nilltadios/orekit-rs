//! The errors and their texts, for the C interface. A function that fails keeps its error here with `keep`, and Java asks for it afterwards on the same thread.
use super::ccsds::Text;
use super::gnss_files::give;
use super::{slice, Context};
use crate::errors::{Error, Hipparchus, Language, Message, Orekit, Part};
use crate::time::{Epoch, TimeOffset, Utc};
use std::cell::RefCell;
use std::sync::{Mutex, PoisonError};

thread_local! {
    static LAST: RefCell<Option<Error>> = const { RefCell::new(None) };
    static NOTED: RefCell<Vec<(usize, Error)>> = const { RefCell::new(Vec::new()) };
}

/// Keeps an error for `orekit_rs_last_error`.
pub(super) fn keep(error: impl Into<Error>) { LAST.set(Some(error.into())); }

/// The value, or nothing after an error, which is kept.
pub(super) fn kept<T>(read: Result<T, impl Into<Error>>) -> Option<T> { read.map_err(keep).ok() }

/// What was made, or null after an error, which is kept.
pub(super) fn made<T>(read: Result<T, Error>) -> *mut T { read.map_or_else(|e| { keep(e); std::ptr::null_mut() }, |t| Box::into_raw(Box::new(t))) }

/// Keeps one of several errors of a call for `orekit_rs_noted`, with its place in the answer.
pub(super) fn note(place: usize, error: impl Into<Error>) { NOTED.with_borrow_mut(|all| all.push((place, error.into()))); }

/// Forgets those of an earlier call.
pub(super) fn forget() { NOTED.with_borrow_mut(Vec::clear); }

/// What several threads of a call note.
#[derive(Default)]
pub(super) struct Notes(Mutex<Vec<(usize, Error)>>);

impl Notes {
    pub fn add(&self, place: usize, error: impl Into<Error>) { self.0.lock().unwrap_or_else(PoisonError::into_inner).push((place, error.into())); }

    /// Hands them over to the thread of the call, for `orekit_rs_noted`.
    pub fn tell(self) { NOTED.set(self.0.into_inner().unwrap_or_else(PoisonError::into_inner)); }
}

/// The errors that the last call on this thread noted, which are forgotten then: a line for each with its place, a bar and what `line` gives. Dates are in UTC with a context. The text is freed with
/// the functions for texts of `orekit_rs_calendar`.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_noted(ctx: Option<&Context>) -> *mut Text {
    let all = NOTED.take();
    Box::into_raw(Box::new(Ok(all.into_iter().map(|(place, error)| format!("{place}|{}\n", line(error, ctx.map(|c| &c.earth.utc)))).collect())))
}

/// The text of an error, which is kept for `orekit_rs_last_error`.
pub(super) fn said(error: Error) -> String {
    let text = error.to_string();
    keep(error);
    text
}

/// An error at the end of an answer that is a line of texts between bars, as `RustErrors.line` in Java makes it: its name and its text in UTC, or only the name if Orekit has no such error.
pub(super) fn line(error: impl Into<Error>, utc: Option<&Utc>) -> String {
    let error = error.into();
    match error.message() {
        Message::Own(_) => format!("!{}", error.message().name()),
        _ => format!("!{}!{}", error.message().name(), error.text(Language::English, utc)),
    }.replace(['|', '\n'], " ")
}

/// The number that earlier comparisons give the reasons why there is no model for an orbit.
pub(super) fn number(error: &Error) -> i32 {
    use Orekit::*;
    let all: [(Message, i32); 11] = [(TrajectoryInsideBrillouinSphere.into(), 1), (TooLargeEccentricityForPropagationModel.into(), 2), (UnableToComputeMeanParameters.into(), 3), (AlmostEquatorialOrbit.into(), 4),
        (AlmostCriticallyInclinedOrbit.into(), 5), (HyperbolicOrbitNotHandledAs.into(), 6), (OrbitAEMismatchWithConicType.into(), 7), (InvalidParameterRange.into(), 8), (OrbitAnomalyOutOfHyperbolicRange.into(), 9),
        (UnableToComputeEccentricLatitudeArgument.into(), 10), (Hipparchus::SingularMatrix.into(), 11)];
    all.iter().find(|(message, _)| error.is(*message)).map_or(12, |x| x.1)
}

/// Writes the name of the last error that was kept on this thread, a tab and its text with this name for the file, cut to `room` bytes, and forgets it. Returns the length of the whole text, or -1 if there
/// is no error. The language is a number in the order of `Language`; dates are in UTC with a context.
/// # Safety
/// `file` must point to `len` bytes and `out` to `room`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_last_error(language: i32, ctx: Option<&Context>, file: *const u8, len: usize, out: *mut u8, room: usize) -> i64 {
    let (Some(error), Some(&language)) = (LAST.take(), Language::all().get(language as usize)) else { return -1 };
    let error = error.in_file(&String::from_utf8_lossy(unsafe { slice::from_raw_parts(file, len) }));
    unsafe { give(&format!("{}\t{}", error.message().name(), error.text(language, ctx.map(|c| &c.earth.utc))), out, room) }
}

fn part(code: &str) -> Option<Part> {
    let (kind, rest) = code.split_at_checked(1)?;
    Some(match kind {
        "w" => Part::Whole(rest.parse().ok()?),
        "n" => Part::Number(f64::from_bits(rest.parse::<i64>().ok()? as u64)),
        "d" => { let (seconds, attos) = rest.split_once(' ')?; Part::Date(Epoch(TimeOffset { seconds: seconds.parse().ok()?, attos: attos.parse().ok()? })) }
        _ => rest.into(),
    })
}

/// Writes the text of message `index` of Orekit, or of Hipparchus if `orekit` is false, with parts given as texts: w and a whole number, n and the bits of a number, d, the seconds and attoseconds of a date, or
/// t and a text, each with a byte 1 after it. Returns as `orekit_rs_last_error`.
/// # Safety
/// `parts` must point to `len` bytes and `out` to `room`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_error_text(orekit: bool, index: usize, language: i32, ctx: Option<&Context>, parts: *const u8, len: usize, out: *mut u8, room: usize) -> i64 {
    let text = String::from_utf8_lossy(unsafe { slice::from_raw_parts(parts, len) });
    let message = if orekit { Orekit::all().nth(index).map(Message::from) } else { Hipparchus::all().nth(index).map(Message::from) };
    let (Some(message), Some(&language)) = (message, Language::all().get(language as usize)) else { return -1 };
    let Some(parts) = text.split_terminator('\u{1}').map(part).collect::<Option<Vec<_>>>() else { return -1 };
    let error = Error::with(message, parts);
    unsafe { give(&format!("{}\t{}", message.name(), error.text(language, ctx.map(|c| &c.earth.utc))), out, room) }
}
