//! Troposphere by ITU-R P.834 or from a table, ionosphere from SSR messages, and predicted solar activity for the C interface. Points and weather as in `environment`.
use super::environment::{boxed, fill, nequick};
use super::Context;
use crate::atmosphere::{Forecast, Strength};
use crate::ellipsoid::field::FieldGeodetic;
use crate::ellipsoid::{Ellipsoid, Geodetic};
use crate::gnss::rtcm::{Content, Ionosphere};
use crate::ionosphere::{Interpolation, Ionex, Klobuchar, Path, Source};
use crate::math::gradient::{Gradient, Triple};
use crate::math::Vector3;
use crate::time::{Epoch, JULIAN_DAY};
use crate::troposphere::{Delay, Itu, Table, Weather};
use super::slice;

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
pub unsafe extern "C" fn orekit_rs_itu_free(itu: *mut Itu) { if !itu.is_null() { drop(unsafe { Box::from_raw(itu) }); } }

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
pub unsafe extern "C" fn orekit_rs_delay_table_free(table: *mut Table) { if !table.is_null() { drop(unsafe { Box::from_raw(table) }); } }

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

/// What an ionosphere is given by: `kind` 0 for Klobuchar's eight coefficients in `source`, 1 for a layer with a content (TECU) and height (m), 2, 3 and 4 for the maps
/// `source` with an interpolation as for `orekit_rs_ionex`, 5 for the SSR message 201 of `length` bytes there, and 6 and 7 for NeQuick with a
/// version and parameters as for `orekit_rs_nequick_content`, the latter in `source`, which needs the `context`.
#[repr(C)]
pub struct Given { kind: i32, source: *const u8, length: usize, content: f64, height: f64, context: *const Context }

impl Given {
    /// The message, if there is one; `Err` if it cannot be used.
    /// # Safety
    /// `source` must point to what `kind` needs.
    pub(super) unsafe fn message(&self) -> Result<Option<Ionosphere>, ()> {
        if self.kind != 5 { return Ok(None); }
        let Ok((_, Content::Ionosphere(message))) = Content::igs(unsafe { slice::from_raw_parts(self.source, self.length) }) else { return Err(()) };
        Ok(Some(message))
    }

    /// `None` for an unknown kind. `message` is what [`Self::message`] gives.
    /// # Safety
    /// `source` must point to what `kind` needs, as long as the result is used.
    pub(super) unsafe fn source<'a>(&self, message: Option<&'a Ionosphere>) -> Option<Source<'a>> {
        Some(match self.kind {
            0 => Source::Klobuchar(unsafe { *self.source.cast::<Klobuchar>() }),
            1 => Source::Layer { height: self.height, content: self.content },
            2..=4 => Source::Maps(unsafe { &*self.source.cast::<Ionex>() }, [Interpolation::Nearest, Interpolation::Linear, Interpolation::Rotated][self.kind as usize - 2]),
            5 => Source::Message(message?),
            6 | 7 => Source::NeQuick(nequick(self.kind - 6, unsafe { &*self.source.cast() })?, &unsafe { self.context.as_ref() }?.earth.utc),
            _ => return None,
        })
    }
}

/// Delays (m) at some frequency (Hz) between satellites, whose Earth-fixed coordinates are each followed by six derivatives, and places `fixed` to the Earth: in `values`, and in `partials`
/// rounded as Orekit does with derivatives, followed by these and that with respect to the content of a layer. They are not numbers where Orekit gives none. Returns 1 if the source cannot be used.
/// # Safety
/// `source` must point to what `kind` needs, and the others to `n` items.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_ionosphere_partials(given: &Given, radius: f64, flattening: f64, frequency: f64, n: usize, epochs: *const Epoch, satellites: *const [[f64; 7]; 3], fixed: *const Vector3,
        values: *mut f64, partials: *mut [f64; 8], threads: i32) -> i32 {
    let Ok(message) = (unsafe { given.message() }) else { return 1 };
    let Some(source) = (unsafe { given.source(message.as_ref()) }) else { return 1 };
    let earth = Ellipsoid { radius, flattening };
    let (d, s, f) = unsafe { (slice::from_raw_parts(epochs, n), slice::from_raw_parts(satellites, n), slice::from_raw_parts(fixed, n)) };
    fill(unsafe { slice::from_raw_parts_mut(values, n) }, threads, |i| source.delay(&earth, d[i], [Vector3::new(s[i][0][0], s[i][1][0], s[i][2][0]), f[i]], frequency).unwrap_or(f64::NAN));
    fill(unsafe { slice::from_raw_parts_mut(partials, n) }, threads, |i| source.delay_with_derivatives(&earth, d[i], Triple(s[i].map(gradient)), f[i], frequency).map_or([f64::NAN; 8], row));
    0
}

pub(super) fn gradient([v, d @ ..]: [f64; 7]) -> Gradient<6> { Gradient { v, d } }

/// Nothing but NaN if the value is not a number.
pub(super) fn row((g, other): (Gradient<6>, f64)) -> [f64; 8] {
    if g.v.is_nan() { return [f64::NAN; 8]; }
    let [a, b, c, d, e, f] = g.d;
    [g.v, a, b, c, d, e, f, other]
}

/// Electron content (TECU) by NeQuick, its `version` and `parameters` as for `orekit_rs_nequick_content`, between `receivers` and satellites, whose latitudes, longitudes and altitudes are each followed by six derivatives.
/// For each the content, its derivatives and 0. Returns 1 for an unknown version.
/// # Safety
/// The pointers must point to `n` items.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_nequick_content_partials(ctx: &Context, version: i32, parameters: &[f64; 3], n: usize, epochs: *const Epoch, receivers: *const Geodetic, satellites: *const [[f64; 7]; 3],
        out: *mut [f64; 8], threads: i32) -> i32 {
    let Some(model) = nequick(version, parameters) else { return 1 };
    let (d, r, s) = unsafe { (slice::from_raw_parts(epochs, n), slice::from_raw_parts(receivers, n), slice::from_raw_parts(satellites, n)) };
    fill(unsafe { slice::from_raw_parts_mut(out, n) }, threads, |i| {
        let [latitude, longitude, altitude] = s[i].map(gradient);
        model.field_content(&model.day(&ctx.earth.utc, d[i]), &FieldGeodetic::fixed(&r[i]), &FieldGeodetic { latitude, longitude, altitude }).map_or([f64::NAN; 8], |c| row((c, 0.0)))
    });
    0
}

/// The same for electron densities (per m3) at places given by the ionization level, latitude, longitude and altitude, each followed by six derivatives.
/// # Safety
/// The pointers must point to `n` items.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_nequick_density_partials(ctx: &Context, version: i32, n: usize, epochs: *const Epoch, places: *const [[f64; 7]; 4], out: *mut [f64; 8], threads: i32) -> i32 {
    let Some(model) = nequick(version, &[0.0; 3]) else { return 1 };
    let (d, p) = unsafe { (slice::from_raw_parts(epochs, n), slice::from_raw_parts(places, n)) };
    fill(unsafe { slice::from_raw_parts_mut(out, n) }, threads, |i| {
        let [level, latitude, longitude, altitude] = p[i].map(gradient);
        row((model.field_density_at_level(&model.day(&ctx.earth.utc, d[i]), level, [latitude, longitude, altitude]).unwrap_or(Gradient::constant(f64::NAN)), 0.0))
    });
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
pub unsafe extern "C" fn orekit_rs_forecast_free(forecast: *mut Forecast) { if !forecast.is_null() { drop(unsafe { Box::from_raw(forecast) }); } }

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
