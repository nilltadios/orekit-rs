//! Array files of SPICE.
use super::ccsds::Text;
use super::crd::Lines;
use crate::daf::{Daf, Order};
use crate::reading::Reading;
use super::slice;

/// All values of a file as text, a line for the file, for its comments and for each array, or an error, to be read with `orekit_rs_ccsds_text_length` and `orekit_rs_ccsds_text_take`.
/// # Safety
/// `file` must point to `len` bytes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_daf(file: *const u8, len: usize, how: Option<&mut Reading>) -> *mut Text {
    let mut strict = Reading::strict();
    Box::into_raw(Box::new(Daf::read_with(unsafe { slice::from_raw_parts(file, len) }, how.unwrap_or(&mut strict)).map(|daf| {
        let mut out = Lines::default();
        out.line("file").text(&daf.kind).text(&daf.description).whole(&[daf.doubles, daf.integers, daf.first_summary_record, daf.last_summary_record, daf.first_free_address]);
        out.line("comments").text(&daf.comments);
        for a in &daf.arrays { out.line("array").text(&a.name).number(&a.doubles).whole(&a.integers).number(&a.values); }
        out.0
    }).map_err(super::errors::said)))
}

/// Reads a file and writes it again, with the other order of bytes if asked for. The bytes go to `out` if there is `room` for them; returns their number, or -1 if it cannot be read or written.
/// # Safety
/// `file` must point to `len` bytes and `out` to `room` bytes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_daf_write(file: *const u8, len: usize, big_endian: i32, out: *mut u8, room: usize) -> i64 {
    let written = Daf::read(unsafe { slice::from_raw_parts(file, len) }).and_then(|daf| daf.write(Order { big_endian: big_endian != 0 }));
    let Ok(bytes) = written.map_err(super::errors::keep) else { return -1 };
    if bytes.len() <= room { unsafe { std::ptr::copy_nonoverlapping(bytes.as_ptr(), out, bytes.len()) } }
    bytes.len() as i64
}
