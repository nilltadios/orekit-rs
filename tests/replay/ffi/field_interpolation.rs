//! Interpolation in time with derivatives and what is done with clock offsets that have them, for the Java side.
use super::fields::{for_kind, Row};
use crate::clocks::{Clock, Offset};
use crate::math::gradient::Gradient;
use crate::math::hermite::FieldHermite;
use crate::time::{time_parameter, Epoch, FieldEpoch, Interpolation, Paired, Stamped, TimeOffset};
use super::slice;

fn date([seconds, attos]: [i64; 2]) -> Epoch { Epoch(TimeOffset { seconds, attos }) }

/// Numbers of each sample: the derivatives of its date, then two values, their rates and their accelerations.
const GIVEN: usize = 7;
/// Numbers of each item: two values from the polynomial by its first number alone, by the time parameter, and with three derivatives, then three flags.
const RESULTS: usize = 12;

/// How many numbers [`orekit_rs_field_interpolate`] gives for each item (0), and [`orekit_rs_field_clock_offsets`] (1).
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_field_interpolation_results(what: i32) -> usize { [RESULTS, CLOCKS].get(what as usize).copied().unwrap_or(0) }

/// Interpolates for each of `n` items `m` samples at a date. `rules` has for each item the number of points, or 0 for what is usual, and that of the known derivatives, `limits` the threshold
/// and a tolerance for the dates of pairs. After the samples follow the derivatives of the date and a place for the polynomial of all samples.
/// # Safety
/// The arrays must have as many items as said: `epochs` one more than the samples, `x` two more numbers, and `out` as many numbers as the count above and three flags.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_field_interpolate(kind: i32, n: usize, m: usize, epochs: *const [i64; 2], x: *const f64, rules: *const [i64; 2], limits: *const [f64; 2], out: *mut f64) {
    unsafe fn run<T: Row>(n: usize, m: usize, epochs: *const [i64; 2], x: *const f64, rules: *const [i64; 2], limits: *const [f64; 2], out: *mut f64) {
        let (width, row) = (m * GIVEN + 2, RESULTS * T::SIZE + 3);
        let (epochs, x, rules, limits) = unsafe { (slice::from_raw_parts(epochs, n * (m + 1)), slice::from_raw_parts(x, n * width * T::SIZE), slice::from_raw_parts(rules, n), slice::from_raw_parts(limits, n)) };
        for (i, out) in unsafe { slice::from_raw_parts_mut(out, n * row) }.chunks_exact_mut(row).enumerate() {
            let number = |k: usize| T::read(&x[(i * width + k) * T::SIZE..]);
            let when = |s: usize, k: usize| FieldEpoch { date: date(epochs[i * (m + 1) + s]), shift: number(k) };
            let at = when(m, m * GIVEN);
            let samples: Vec<_> = (0..m).map(|s| Stamped { value: number(s * GIVEN + 1), at: when(s, s * GIVEN) }).collect();
            let rules_here = if rules[i][0] == 0 { Interpolation::default() } else { Interpolation { points: rules[i][0] as usize, threshold: limits[i][0] } };
            let near = Stamped::interpolate(&samples, &at, &rules_here);
            let mut h = FieldHermite::<T, 2>::with_capacity(3 * m);
            let all = samples.iter().enumerate().all(|(s, sample)| {
                let rows: [[T; 2]; 3] = std::array::from_fn(|r| std::array::from_fn(|k| number(s * GIVEN + 1 + 2 * r + k)));
                h.add(sample.at.since(&at), &rows[..=rules[i][1] as usize])
            });
            let nothing = T::from(f64::NAN);
            let mut results = vec![near.map_or(nothing, |s| s.value), if m > 1 { time_parameter(&at, &samples[0].at, &samples[1].at) } else { nothing }];
            let place = number(m * GIVEN + 1);
            results.extend(if all { h.value(place) } else { [nothing; 2] });
            results.extend(if all { h.derivatives::<4>(place) } else { [[nothing; 2]; 4] }.concat());
            for (number, out) in results.into_iter().zip(out.chunks_exact_mut(T::SIZE)) { number.write(out); }
            let pair = Paired::new(samples[0], at, Some(limits[i][1])).is_some();
            let usual = Paired::new(samples[0], at, None).is_some();
            for (flag, out) in [near.is_some(), all, pair || usual && limits[i][1] > 1e-9].into_iter().zip(&mut out[RESULTS * T::SIZE..]) { *out = f64::from(u8::from(flag)); }
        }
    }
    unsafe { for_kind!(kind, run(n, m, epochs, x, rules, limits, out)) }
}

const CLOCKS: usize = 16;

/// For `n` pairs of clock offsets and a date, with `terms` numbers for the first offset and three for the second after the derivatives of the three dates: the first
/// offset, the sum, the difference, the negative, and what the first gives at the date and its plain terms.
/// # Safety
/// The arrays must have as many items as said.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_field_clock_offsets(kind: i32, n: usize, terms: usize, epochs: *const [[i64; 2]; 3], x: *const f64, out: *mut f64) -> i32 {
    unsafe fn run<T: Row>(n: usize, terms: usize, epochs: *const [[i64; 2]; 3], x: *const f64, out: *mut f64) -> i32 {
        let width = 6 + terms;
        let (epochs, x) = unsafe { (slice::from_raw_parts(epochs, n), slice::from_raw_parts(x, n * width * T::SIZE)) };
        for (i, out) in unsafe { slice::from_raw_parts_mut(out, n * CLOCKS * T::SIZE) }.chunks_exact_mut(CLOCKS * T::SIZE).enumerate() {
            let number = |k: usize| T::read(&x[(i * width + k) * T::SIZE..]);
            let when = |k: usize| FieldEpoch { date: date(epochs[i][k]), shift: number(k) };
            let given: Vec<T> = (0..terms).map(|k| number(6 + k)).collect();
            let Some(a) = Offset::from_terms(when(0), &given) else { return 1 };
            let b = Offset { at: when(1), bias: number(3), rate: number(4), acceleration: number(5) };
            let parts = |o: Offset<T>| [o.bias, o.rate, o.acceleration];
            let plain = a.plain();
            let results = [parts(a), parts(a + b), parts(a - b), parts(-a), [T::from(plain.bias), T::from(plain.rate), T::from(plain.acceleration)]];
            let at = (a - b).at.since(&when(0));
            for (number, out) in results.concat().into_iter().chain([a.value(&when(2)) + at]).zip(out.chunks_exact_mut(T::SIZE)) { number.write(out); }
        }
        0
    }
    unsafe { for_kind!(kind, run(n, terms, epochs, x, out)) }
}

/// Offsets with derivatives by six parameters from two polynomials: their sum, their difference, and one after the other, where the second begins at its reference date.
/// `indices` are the parameters that the terms are, or -1. Each offset has a bias, a rate and an acceleration.
/// # Safety
/// The arrays must have as many items as said.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_clock_with_parameters(references: &[[i64; 2]; 2], terms: &[[f64; 3]; 2], indices: &[i64; 6], n: usize, epochs: *const [i64; 2], out: *mut [[[f64; 7]; 3]; 3]) {
    let [a, b] = std::array::from_fn(|k| Clock::Polynomial { reference: Some(date(references[k]).into()), terms: terms[k].to_vec() });
    let past = Epoch(TimeOffset::NEG_INFINITY);
    let indices = indices.map(|i| usize::try_from(i).ok());
    let clocks = [Clock::Sum(Box::new([a.clone(), b.clone()])), Clock::Difference(Box::new([a.clone(), b.clone()])), Clock::Aggregated(vec![(past, Some(a)), (date(references[1]), Some(b))])]
        .map(|c| c.with_parameters::<6>(&indices));
    let (epochs, out) = unsafe { (slice::from_raw_parts(epochs, n), slice::from_raw_parts_mut(out, n)) };
    for (&epoch, out) in epochs.iter().zip(out) {
        for (clock, out) in clocks.iter().zip(out) {
            let offset = clock.offset(&FieldEpoch::from(date(epoch)));
            let row = |g: Gradient<6>| std::array::from_fn(|i| if i == 0 { g.v } else { g.d[i - 1] });
            *out = offset.map_or([[f64::NAN; 7]; 3], |o| [o.bias, o.rate, o.acceleration].map(row));
        }
    }
}
