//! Troposphere by ITU-R P.834 or from a table, ionosphere from SSR messages, and predicted solar activity for the C interface. Points and weather as in `environment`.
use super::environment::{boxed, fill};
use super::Context;
use crate::atmosphere::{Forecast, Strength};
use crate::ellipsoid::Geodetic;
use crate::gnss::rtcm::Content;
use crate::ionosphere::Path;
use crate::time::{Epoch, JULIAN_DAY};
use crate::troposphere::{Delay, Itu, Table, Weather};
use std::slice;

/// Reads the 17 files of ITU-R P.834, one after the other in `text`, in the order of `troposphere::GRIDS` and then the mapping factors. Null if one
/// cannot be used; `bad` is then its number from 0 and the number of its line, 0 for the file as a whole.
/// # Safety
/// `text` must point to as many bytes as the sum of `lengths`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_itu_new(text: *const u8, lengths: &[usize; 17], bad: &mut [i64; 2]) -> *mut Itu {
    let mut rest = unsafe { slice::from_raw_parts(text, lengths.iter().sum()) };
    let files = lengths.map(|n| { let (file, after) = rest.split_at(n); rest = after; String::from_utf8_lossy(file) });
    match Itu::parse(files.each_ref().map(|f| &**f)) {
        Ok(itu) => Box::into_raw(Box::new(itu)),
        Err((file, line)) => { *bad = [file as i64, line as i64]; std::ptr::null_mut() }
    }
}

/// # Safety
/// `itu` must come from `orekit_rs_itu_new` and not be used afterwards.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_itu_free(itu: *mut Itu) { drop(unsafe { Box::from_raw(itu) }); }

/// Weather, mapping factors (hydrostatic, wet) and delays.
#[repr(C)]
pub struct Signal { weather: Weather, factors: [f64; 2], delay: Delay }

/// # Safety
/// Each pointer must point to `n` items: a date, a point, a double and 12 doubles.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_itu(ctx: &Context, itu: &Itu, n: usize, epochs: *const Epoch, points: *const Geodetic, elevations: *const f64, out: *mut Signal, threads: i32) {
    let (d, p, e) = unsafe { (slice::from_raw_parts(epochs, n), slice::from_raw_parts(points, n), slice::from_raw_parts(elevations, n)) };
    let utc = &ctx.earth.utc;
    fill(unsafe { slice::from_raw_parts_mut(out, n) }, threads, |i| {
        let (weather, factors) = (itu.weather(utc, d[i], &p[i]), itu.factors(utc, d[i], &p[i], e[i]));
        Signal { weather, factors, delay: itu.delay(&p[i], &weather, factors) }
    });
}

/// Reads a table of delays; null if it cannot be used.
/// # Safety
/// `text` must point to `len` bytes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_delay_table_new(text: *const u8, len: usize) -> *mut Table {
    boxed(Table::parse(&String::from_utf8_lossy(unsafe { slice::from_raw_parts(text, len) })).ok_or(0), &mut 0)
}

/// # Safety
/// `table` must come from `orekit_rs_delay_table_new` and not be used afterwards.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_delay_table_free(table: *mut Table) { drop(unsafe { Box::from_raw(table) }); }

/// Delays from a table, NaN outside it.
/// # Safety
/// Each pointer must point to `n` items: a point, a double and four doubles.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_delay_table(table: &Table, n: usize, points: *const Geodetic, elevations: *const f64, out: *mut Delay) {
    let (p, e) = unsafe { (slice::from_raw_parts(points, n), slice::from_raw_parts(elevations, n)) };
    fill(unsafe { slice::from_raw_parts_mut(out, n) }, 1, |i| table.delay(&p[i], e[i]));
}

/// Delays (m) at some frequency (Hz) for paths as in `orekit_rs_klobuchar_path`, from the SSR message 201 of the IGS in `data`. Returns 1 if it is not such a message.
/// # Safety
/// `data` must point to `len` bytes, `paths` to `n` times 9 doubles and `out` to `n` doubles.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_vtec_path(data: *const u8, len: usize, frequency: f64, n: usize, paths: *const Path, out: *mut f64, threads: i32) -> i32 {
    let Ok((_, Content::Ionosphere(ionosphere))) = Content::igs(unsafe { slice::from_raw_parts(data, len) }) else { return 1 };
    let p = unsafe { slice::from_raw_parts(paths, n) };
    fill(unsafe { slice::from_raw_parts_mut(out, n) }, threads, |i| ionosphere.path_delay(&p[i], frequency));
    0
}

/// Predicted activity without any file yet, for strong (0), average (1) or weak (2) activity.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_forecast_new(strength: i32) -> *mut Forecast {
    Box::into_raw(Box::new(Forecast::new(match strength { 0 => Strength::Strong, 1 => Strength::Average, _ => Strength::Weak })))
}

/// # Safety
/// `forecast` must come from `orekit_rs_forecast_new` and not be used afterwards.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_forecast_free(forecast: *mut Forecast) { drop(unsafe { Box::from_raw(forecast) }); }

/// Adds a file. Returns 0, else the number of the bad line, or -1 if there is nothing in the file.
/// # Safety
/// `text` must point to `len` bytes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_forecast_add(ctx: &Context, forecast: &mut Forecast, text: *const u8, len: usize) -> i64 {
    match forecast.add(&String::from_utf8_lossy(unsafe { slice::from_raw_parts(text, len) }), &ctx.earth.utc) { Ok(()) => 0, Err(0) => -1, Err(line) => line as i64 }
}

/// At each date: flux, magnetic index ap, Kp, mean flux over 81 days, flux of the day before, and year and month of the file; NaN outside the predictions.
/// # Safety
/// `epochs` must point to `n` dates and `out` to `n` times 7 doubles.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_forecast(ctx: &Context, forecast: &Forecast, n: usize, epochs: *const Epoch, out: *mut [f64; 7], threads: i32) {
    let (d, utc) = (unsafe { slice::from_raw_parts(epochs, n) }, &ctx.earth.utc);
    fill(unsafe { slice::from_raw_parts_mut(out, n) }, threads, |i| {
        let (day, file) = (d[i], forecast.file_date(d[i]));
        [forecast.flux(day), forecast.ap(day), forecast.for_dtm2000(day).map(|x| x.kp3), forecast.mean_flux(utc, day), forecast.flux(day.shifted(-JULIAN_DAY)),
            file.map(|f| f.year as f64), file.map(|f| f.month as f64)].map(|x| x.unwrap_or(f64::NAN))
    });
}
