//! Earth orientation beyond the end of the data.
use super::errors::keep;
use super::Context;
use crate::frames::prediction::Fitter;
use crate::frames::Eop;
use crate::time::Epoch;
use super::slice;

/// How a parameter is fitted; only the first `count` rates count.
#[repr(C)]
pub struct Fit { memory: f64, rms: f64, degree: i64, count: i64, rates: [f64; 8] }

/// Fits the days from number `from` to before `to` of the data and extends them by so many seconds. `coefficients` gets 24 numbers for each of the five parameters, `added` the values of each new day (date since the
/// first one, UT1-UTC, length of day, pole, its rates, offsets, corrections of the nutation), and `values` those of [`Eop::at`] at `n` dates. Returns how many days there are then, or -1.
/// # Safety
/// The arrays must have as many items as said, and `added` 12 numbers for each new day.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_eop_extended(ctx: &Context, from: usize, to: usize, tides: i32, fits: &[Fit; 5], seconds: f64, n: usize, dates: *const Epoch, coefficients: *mut [[f64; 24]; 5], added: *mut [f64; 12], values: *mut [f64; 6]) -> i64 {
    let eop = &ctx.earth.eop;
    let part = Eop::new(eop.entries()[from..to].to_vec(), eop.conventions, tides != 0);
    let fitters = fits.each_ref().map(|f| Fitter { memory: f.memory, rms: f.rms, degree: f.degree as usize, rates: f.rates[..f.count as usize].to_vec() });
    let (all, prediction) = match part.and_then(|part| {
        let prediction = part.fitted(&fitters)?;
        Ok((part.extended(seconds, &prediction)?, prediction))
    }) { Ok(both) => both, Err(e) => { keep(e); return -1; } };
    let p = &prediction;
    for (out, trend) in unsafe { &mut *coefficients }.iter_mut().zip([&p.ut1_utc, &p.x, &p.y, &p.dx, &p.dy]) { out[..trend.coefficients.len()].copy_from_slice(&trend.coefficients); }
    let first = all.entries()[0].date;
    for (i, e) in all.entries()[to - from..].iter().enumerate() {
        unsafe { added.add(i).write([e.date.since(first), e.ut1_utc, e.lod, e.x, e.y, e.x_rate, e.y_rate, e.dx, e.dy, e.dd_psi, e.dd_epsilon, f64::from(e.itrf.year()) + 65536.0 * f64::from(e.kind as u8)]); }
    }
    let (dates, values) = unsafe { (slice::from_raw_parts(dates, n), slice::from_raw_parts_mut(values, n)) };
    for (&date, out) in dates.iter().zip(values) { let v = all.at(date); *out = [v.ut1_utc, v.lod, v.x, v.y, v.dx, v.dy]; }
    all.entries().len() as i64
}
