//! Clock models. A clock is kept with and without derivatives; a number with derivatives is five doubles, the value first.
use super::environment::fill;
use crate::clocks::{interpolate, Clock, Offset, Samples, When};
use crate::math::gradient::Gradient;
use crate::time::Epoch;
use std::slice;

type Moving = Gradient<4>;
type Row = [f64; 5];

pub struct Clocks { plain: Clock<f64>, moving: Clock<Moving> }

fn number(&[v, a, b, c, d]: &Row) -> Moving { Gradient { v, d: [a, b, c, d] } }
fn row(Gradient { v, d: [a, b, c, d] }: Moving) -> Row { [v, a, b, c, d] }
fn when(date: Epoch, d: [f64; 4]) -> When<Moving> { When { date, shift: Gradient { v: 0.0, d } } }

fn new(moving: Clock<Moving>) -> *mut Clocks { Box::into_raw(Box::new(Clocks { plain: moving.map(&|g| g.v), moving })) }

/// Offsets as they are given: date, its derivatives, and three numbers.
unsafe fn offsets(n: usize, epochs: *const Epoch, slopes: *const [f64; 4], values: *const [Row; 3]) -> Vec<Offset<Moving>> {
    let (epochs, slopes, values) = unsafe { (slice::from_raw_parts(epochs, n), slice::from_raw_parts(slopes, n), slice::from_raw_parts(values, n)) };
    (0..n).map(|i| {
        let [bias, rate, acceleration] = values[i].each_ref().map(number);
        Offset { at: when(epochs[i], slopes[i]), bias, rate, acceleration }
    }).collect()
}

fn plain(o: &Offset<Moving>) -> Offset<f64> { Offset { at: o.at.date.into(), bias: o.bias.v, rate: o.rate.v, acceleration: o.acceleration.v } }

/// Writes for `n` dates the three numbers that `plain` gives, or if there are `slopes` those of `moving` with derivatives; NaN if there are none.
unsafe fn write(n: usize, epochs: *const Epoch, slopes: *const [f64; 4], out: *mut f64, threads: i32,
        plain: impl Fn(&When<f64>) -> Option<Offset<f64>> + Sync, moving: impl Fn(&When<Moving>) -> Option<Offset<Moving>> + Sync) {
    let epochs = unsafe { slice::from_raw_parts(epochs, n) };
    if slopes.is_null() {
        fill(unsafe { slice::from_raw_parts_mut(out.cast::<[f64; 3]>(), n) }, threads, |i| plain(&epochs[i].into()).map_or([f64::NAN; 3], |o| [o.bias, o.rate, o.acceleration]));
    } else {
        let slopes = unsafe { slice::from_raw_parts(slopes, n) };
        fill(unsafe { slice::from_raw_parts_mut(out.cast::<[Row; 3]>(), n) }, threads,
            |i| moving(&when(epochs[i], slopes[i])).map_or([[f64::NAN; 5]; 3], |o| [o.bias, o.rate, o.acceleration].map(row)));
    }
}

/// A clock with a constant offset.
/// # Safety
/// Free it with `orekit_rs_clock_free`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_clock_constant(value: &Row) -> *mut Clocks { new(Clock::Constant(number(value))) }

/// A polynomial of the time since a date, which may be null for a single term.
/// # Safety
/// `terms` must point to `n` numbers. Free it with `orekit_rs_clock_free`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_clock_polynomial(reference: Option<&Epoch>, slopes: &[f64; 4], n: usize, terms: *const Row) -> *mut Clocks {
    new(Clock::Polynomial { reference: reference.map(|&date| when(date, *slopes)), terms: unsafe { slice::from_raw_parts(terms, n) }.iter().map(number).collect() })
}

/// Interpolates `points` samples; null if there are fewer.
/// # Safety
/// The arrays must have `n` items. Free it with `orekit_rs_clock_free`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_clock_sampled(n: usize, epochs: *const Epoch, slopes: *const [f64; 4], values: *const [Row; 3], points: usize) -> *mut Clocks {
    Samples::new(unsafe { offsets(n, epochs, slopes, values) }, points).map_or(std::ptr::null_mut(), |s| new(Clock::Sampled(s)))
}

/// The sum (0) or difference (1) of two clocks, or (2) `n` clocks one after the other, each from its start on, where a null one is a gap.
/// # Safety
/// `clocks` and, for the last kind, `starts` must have `n` items. Free it with `orekit_rs_clock_free`; the clocks are copied.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_clock_combined(kind: i32, n: usize, clocks: *const Option<&Clocks>, starts: *const Epoch) -> *mut Clocks {
    let clocks = unsafe { slice::from_raw_parts(clocks, n) };
    let moving = match (kind, clocks) {
        (0, &[Some(a), Some(b)]) => Clock::Sum(Box::new([a.moving.clone(), b.moving.clone()])),
        (1, &[Some(a), Some(b)]) => Clock::Difference(Box::new([a.moving.clone(), b.moving.clone()])),
        (2, _) => Clock::Aggregated(unsafe { slice::from_raw_parts(starts, n) }.iter().zip(clocks).map(|(&s, c)| (s, c.map(|c| c.moving.clone()))).collect()),
        _ => return std::ptr::null_mut(),
    };
    new(moving)
}

/// # Safety
/// `clock` must come from one of the functions above and not be used afterwards.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_clock_free(clock: *mut Clocks) { drop(unsafe { Box::from_raw(clock) }); }

/// First and last date of a clock, 1 if there is none.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_clock_validity(clock: &Clocks, out: &mut [Epoch; 2]) -> i32 { clock.plain.validity().map(|v| *out = v).is_none().into() }

/// Offset, rate and acceleration of a clock at `n` dates, with derivatives if `slopes` is not null.
/// # Safety
/// The arrays must have `n` items, and `out` 3 or 15 doubles for each.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_clock_model_offsets(clock: &Clocks, n: usize, epochs: *const Epoch, slopes: *const [f64; 4], out: *mut f64, threads: i32) {
    unsafe { write(n, epochs, slopes, out, threads, |at| clock.plain.offset(at), |at| clock.moving.offset(at)); }
}

/// Interpolates `points` of `samples` sorted samples at `n` dates, which may be up to `threshold` seconds outside of them.
/// # Safety
/// The arrays must have as many items as said, and `out` 3 or 15 doubles for each date.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_clock_interpolate(samples: usize, sample_epochs: *const Epoch, sample_slopes: *const [f64; 4], values: *const [Row; 3], points: usize,
        threshold: f64, n: usize, epochs: *const Epoch, slopes: *const [f64; 4], out: *mut f64, threads: i32) {
    let moving = unsafe { offsets(samples, sample_epochs, sample_slopes, values) };
    let numbers: Vec<_> = moving.iter().map(plain).collect();
    unsafe { write(n, epochs, slopes, out, threads, |at| interpolate(&numbers, points, threshold, at), |at| interpolate(&moving, points, threshold, at)); }
}

/// The value of each of `n` offsets at another date, continued with its rate and acceleration: without derivatives, then with them.
/// # Safety
/// The arrays must have `n` items.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_clock_values(n: usize, epochs: *const Epoch, slopes: *const [f64; 4], values: *const [Row; 3], others: *const Epoch, other_slopes: *const [f64; 4],
        out: *mut [f64; 6]) {
    let offsets = unsafe { offsets(n, epochs, slopes, values) };
    let (others, other_slopes) = unsafe { (slice::from_raw_parts(others, n), slice::from_raw_parts(other_slopes, n)) };
    fill(unsafe { slice::from_raw_parts_mut(out, n) }, 1, |i| {
        let [v, a, b, c, d] = row(offsets[i].value(&when(others[i], other_slopes[i])));
        [plain(&offsets[i]).value(&others[i].into()), v, a, b, c, d]
    });
}
