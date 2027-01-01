//! Files with data.
use super::ccsds::Text;
use super::crd::Lines;
use super::errors::{keep, said};
use crate::data::Data;
use crate::reading::Reading;
use super::slice;

/// The files whose names end with a text, as a line for each with its name, place, number of bytes and a hash of them (FNV-1a, 64 bits); only the first if `all` is 0. With `how`, an error after a file is a line `error` with its reason. `text` has the places,
/// each followed by a zero, and then the ending. The result is to be read with `orekit_rs_ccsds_text_length` and `orekit_rs_ccsds_text_take`.
/// # Safety
/// `text` must point to `len` bytes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_data(text: *const u8, len: usize, all: i32, how: Option<&mut Reading>) -> *mut Text {
    let text = String::from_utf8_lossy(unsafe { slice::from_raw_parts(text, len) });
    let (places, ending) = text.rsplit_once('\0').unwrap_or(("", &text));
    let mut out = Lines::default();
    let (mut strict, like_orekit) = (Reading::strict(), how.is_some());
    let found = Data::new(places.split('\0')).read(|name| name.ends_with(ending), how.unwrap_or(&mut strict), |_| Ok(()), |file, ()| {
        let hash = file.content.iter().fold(0xCBF2_9CE4_8422_2325_u64, |h, &b| (h ^ b as u64).wrapping_mul(0x100_0000_01B3));
        out.line("file").text(&file.name).text(&file.path).whole(&[file.content.len() as i64]).whole(&[hash as i64]);
        all != 0
    });
    // files before the error have been used
    if like_orekit && !out.0.is_empty() && let Err(why) = &found { out.line("error").text(why); keep(why.clone()); return Box::into_raw(Box::new(Ok(out.0))); }
    Box::into_raw(Box::new(found.map(|()| out.0).map_err(said)))
}
