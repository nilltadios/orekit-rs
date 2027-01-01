//! Units.
use super::ccsds::Text;
use super::crd::Lines;
use super::errors::line;
use crate::errors::Error;
use crate::reading::Reading;
use crate::units::{Converter, Unit};
use super::slice;

/// Reads two units, `a` and `b`, and describes them, their product and quotient, `a` to a power and the conversion of `value` from `a` to `b`,
/// a line for each; the lines of what does not exist say why, as [`line`] does. `how` says how the two are read, strictly if there is nothing. To be read with `orekit_rs_ccsds_text_length` and `orekit_rs_ccsds_text_take`.
/// # Safety
/// `a` and `b` must point to `a_len` and `b_len` bytes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_units(a: *const u8, a_len: usize, b: *const u8, b_len: usize, numerator: i32, denominator: i32, value: f64, how: Option<&mut Reading>) -> *mut Text {
    let mut strict = Reading::strict();
    let how = how.unwrap_or(&mut strict);
    let [name_a, name_b] = &[(a, a_len), (b, b_len)].map(|(text, len)| String::from_utf8_lossy(unsafe { slice::from_raw_parts(text, len) }));
    let (a, b) = (Unit::read(name_a, how), Unit::read(name_b, how));
    let both = || Ok((a.clone()?, b.clone()?));
    let mut out = Lines::default();
    let all: [Result<Unit, Error>; 5] = [a.clone(), b.clone(), both().and_then(|(a, b)| a.times(&b)), both().and_then(|(a, b)| a.over(&b)), a.clone().and_then(|a| a.to_the(numerator, denominator))];
    for unit in all {
        let u = match unit { Ok(u) => u, Err(e) => { out.line(&line(e, None)); continue } };
        out.line("unit").number(&[u.scale, u.to_si(value), u.from_si(value)]).text(u.si_name());
        for p in u.powers() { out.whole(&p); }
    }
    match both().and_then(|(a, b)| Converter::new((name_a, a), (name_b, b))) { Ok(c) => out.line("converted").number(&[c.convert(value)]), Err(e) => out.line(&line(e, None)) };
    Box::into_raw(Box::new(Ok(out.0)))
}
