//! Delays in the troposphere with derivatives for the Java side.
use super::field_frames::epoch;
use super::field_weather::{arrival, perhaps};
use super::fields::{for_kind, Numbers, Results, Row};
use super::troposphere::GivenTroposphere;
use super::Context;
use crate::measurements::ZenithSpan;
use crate::time::Epoch;
use crate::troposphere::{Delay, FieldArrival, ZenithDelay};
use super::slice;

/// A place (latitude, longitude and altitude) and what the date is shifted by, azimuth and elevation, and three delays at zenith.
const GIVEN: usize = 4 + 2 + 3;
/// Whether there are delays, these (hydrostatic and wet, at zenith, then along the line of sight), and the same for the mapping factors, which are none for models without them.
const RESULTS: usize = 5 + 3;

/// How many numbers [`orekit_rs_field_troposphere`] takes (`what` 0) and gives (1) for each item.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_field_troposphere_count(what: i32) -> usize { [GIVEN, RESULTS].get(what as usize).copied().unwrap_or(0) }

/// Delays for `n` lines of sight, each by a model of its own. Where `spans` is not 0, the model only tells the hydrostatic part of a delay at zenith that is given: the first one, or the second and third from the two
/// dates `since` on. Returns 1 if something is unknown.
/// # Safety
/// The arrays must have as many items as said, with as many numbers in each as [`orekit_rs_field_troposphere_count`] says, and the models must point to what they need.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_field_troposphere(ctx: &Context, kind: i32, n: usize, x: *const f64, dates: *const [i64; 2], models: *const GivenTroposphere, spans: *const i32, since: *const [[i64; 2]; 2],
        out: *mut f64) -> i32 {
    #[allow(clippy::too_many_arguments)]
    unsafe fn all<T: Row>(ctx: &Context, n: usize, x: *const f64, dates: *const [i64; 2], models: *const GivenTroposphere, spans: *const i32, since: *const [[i64; 2]; 2], out: *mut f64) -> i32 {
        let [given, results] = [GIVEN, RESULTS].map(|size| size * T::SIZE);
        let (x, dates, models) = unsafe { (slice::from_raw_parts(x, n * given), slice::from_raw_parts(dates, n), slice::from_raw_parts(models, n)) };
        let (spans, since) = unsafe { (slice::from_raw_parts(spans, n), slice::from_raw_parts(since, n)) };
        for (i, out) in unsafe { slice::from_raw_parts_mut(out, n * results) }.chunks_exact_mut(results).enumerate() {
            let (mut r, mut x) = (Results(out), Numbers(&x[i * given..][..given]));
            let a: FieldArrival<T> = arrival(ctx, dates[i], &mut x);
            let ([azimuth, elevation], delays): (_, [T; 3]) = (x.some(), x.some());
            let factors = unsafe { models[i].factors(None) };
            let delay = if spans[i] == 0 {
                let Some(source) = (unsafe { models[i].source(None) }) else { return 1 };
                source.field_delay(&a, azimuth, elevation)
            } else {
                let (Some(hydrostatic), Some(factors)) = (unsafe { models[i].zenith(None) }, factors) else { return 1 };
                let first: [Epoch; 3] = [a.date.date, epoch(since[i][0]), epoch(since[i][1])];
                // the number of the delay stands for it
                let all = [0, 1, 2].map(|k| ZenithSpan { since: first[k], model: ZenithDelay { delay: 0.0, hydrostatic, factors }, found: Some(k) });
                let Some(ZenithSpan { found: Some(k), .. }) = ZenithSpan::at(&all, a.date.date) else { return 1 };
                ZenithDelay { delay: delays[*k], hydrostatic, factors }.field_delay(&a, elevation)
            };
            perhaps(delay.map(|Delay { zenith: [zh, zw], slant: [sh, sw] }| [zh, zw, sh, sw]), &mut r);
            let mapped = models[i].is_mapped();
            perhaps(if mapped { factors.and_then(|f| f.field_at(&a, elevation)) } else { Some([T::from(f64::NAN); 2]) }, &mut r);
            r.end();
        }
        0
    }
    unsafe { for_kind!(kind, all(ctx, n, x, dates, models, spans, since, out)) }
}
