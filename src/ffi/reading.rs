//! How to read files, and what was wrong with them.
use super::gnss_files::give;
use crate::reading::Reading;

/// For the next file: read strictly, or like Orekit. Functions that read a file take one of these, or null to read strictly.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_reading_new(like_orekit: bool) -> *mut Reading { Box::into_raw(Box::new(if like_orekit { Reading::like_orekit() } else { Reading::strict() })) }

/// Writes the problems, a line for each with its line in the file, a tab and what it is, cut to `room` bytes. Returns the length of the whole text.
/// # Safety
/// `out` must point to `room` bytes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_reading_problems(how: &Reading, out: *mut u8, room: usize) -> i64 {
    let text: String = how.problems().iter().map(|p| format!("{}\t{}\n", p.line, p.what.replace(['\n', '\t'], " "))).collect();
    unsafe { give(&text, out, room) }
}

/// # Safety
/// `how` must come from `orekit_rs_reading_new` and not be used afterwards.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_reading_free(how: *mut Reading) { if !how.is_null() { drop(unsafe { Box::from_raw(how) }); } }
