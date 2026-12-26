//! Sets of data and the names of their files.
use super::ccsds::Text;
use crate::context::names;
use crate::frames::{Conventions, EopFormat};
use std::slice;

/// All kinds of files, in the order of the comparison.
fn kinds() -> Vec<Box<dyn Fn(&str) -> bool>> {
    use names::*;
    let mut all: Vec<Box<dyn Fn(&str) -> bool>> = Vec::new();
    for f in [tai_utc, utc_tai_history, agi_leap_seconds, itrf_versions, icgem, shm, egm, grgs, sha, tide_coefficients, tide_heights, tide_amplitudes, jpl, jpl_2021, inpop, igrf, wmm, cssi, solfsmy, dtc, marshall, sem, yuma,
        antex, blq, rinex_2, rinex_3, crd, klobuchar, vienna] { all.push(Box::new(f)); }
    for conventions in [Conventions::Iers1996, Conventions::Iers2010] {
        for format in [EopFormat::Finals, EopFormat::Xml, EopFormat::C04, EopFormat::BulletinB, EopFormat::BulletinA, EopFormat::Csv] { all.push(Box::new(move |n| orientation(n, conventions, format))); }
    }
    all
}

/// For each of the names, which a zero separates, the numbers of the kinds of files that they are for, in a line with commas after each.
/// # Safety
/// `names` must point to `len` bytes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_context_names(names: *const u8, len: usize) -> *mut Text {
    let names = String::from_utf8_lossy(unsafe { slice::from_raw_parts(names, len) });
    let kinds = kinds();
    let mut out = String::new();
    for name in names.split('\0') {
        for (i, kind) in kinds.iter().enumerate() { if kind(name) { out += &format!("{i},"); } }
        out.push('\n');
    }
    Box::into_raw(Box::new(Ok(out)))
}
