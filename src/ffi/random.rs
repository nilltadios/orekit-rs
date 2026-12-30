//! Random numbers, and errors made of them.
use crate::random::{Correlated, Well};
use super::slice;

/// The first `n` numbers of the generator with a seed of `count` words: whole ones of 32 bits for `kind` 0, from 0 to 1 for 1, normal ones for 2.
/// # Safety
/// `seed` must point to `count` words, `out` to `n` numbers.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_random(seed: *const u32, count: usize, kind: i32, n: usize, out: *mut f64) {
    let mut well = Well::from_words(unsafe { slice::from_raw_parts(seed, count) });
    for o in unsafe { slice::from_raw_parts_mut(out, n) } { *o = match kind { 0 => well.next_word() as f64, 1 => well.next_number(), _ => well.next_normal() }; }
}

/// `n` vectors of `size` numbers with this mean and covariance (by rows), each made of the next `normal` numbers. Returns how many of these each takes, or -1 if there is no such covariance.
/// # Safety
/// The pointers must point to `size`, `size * size`, and twice `n * size` numbers.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_correlated(size: usize, mean: *const f64, covariance: *const f64, small: f64, n: usize, normal: *const f64, out: *mut f64) -> i32 {
    let given = |p: *const f64, n: usize| unsafe { slice::from_raw_parts(p, n) };
    let Some(errors) = Correlated::new(given(mean, size), given(covariance, size * size), small) else { return -1 };
    let mut next = given(normal, n * size).iter();
    for o in unsafe { slice::from_raw_parts_mut(out, n * size) }.chunks_exact_mut(size) { o.copy_from_slice(&errors.draw(|| next.next().copied().unwrap_or(f64::NAN))); }
    errors.rank() as i32
}
