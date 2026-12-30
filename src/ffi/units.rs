//! Units.
use super::ccsds::Text;
use super::crd::Lines;
use crate::reading::Reading;
use crate::units::{Converter, Unit};
use super::slice;

/// Reads two units, `a` and `b`, and describes them, their product and quotient, `a` to a power and the conversion of `value` from `a` to `b`,
/// a line for each; the lines of what does not exist are `none`. `how` says how the two are read, strictly if there is nothing. To be read with `orekit_rs_ccsds_text_length` and `orekit_rs_ccsds_text_take`.
/// # Safety
/// `a` and `b` must point to `a_len` and `b_len` bytes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_units(a: *const u8, a_len: usize, b: *const u8, b_len: usize, numerator: i32, denominator: i32, value: f64, how: Option<&mut Reading>) -> *mut Text {
    let mut strict = Reading::strict();
    let how = how.unwrap_or(&mut strict);
    let mut read = |text, len| Unit::read(&String::from_utf8_lossy(unsafe { slice::from_raw_parts(text, len) }), how);
    let (a, b) = (read(a, a_len), read(b, b_len));
    let both = a.zip(b);
    let mut out = Lines::default();
    for unit in [a, b, both.and_then(|(a, b)| a.times(&b)), both.and_then(|(a, b)| a.over(&b)), a.and_then(|a| a.to_the(numerator, denominator))] {
        let Some(u) = unit else { out.line("none"); continue };
        out.line("unit").number(&[u.scale, u.to_si(value), u.from_si(value)]).text(u.si_name());
        for p in u.powers() { out.whole(&p); }
    }
    match both.and_then(|(a, b)| Converter::new(&a, &b)) { Some(c) => out.line("converted").number(&[c.convert(value)]), None => out.line("none") };
    Box::into_raw(Box::new(Ok(out.0)))
}
