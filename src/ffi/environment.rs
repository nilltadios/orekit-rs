//! Troposphere, ionosphere, refraction, magnetic field, geoid, air density and station displacement for the C interface. Angles are in rad;
//! a point is latitude (from -pi/2 to pi/2), longitude (from -pi to pi) and altitude (m); a weather is altitude, pressure, temperature, water vapour pressure, mean temperature and
//! decrease factor.
use super::{errors, Context};
use crate::reading::Reading;
use crate::atmosphere::gradient::Instant;
use crate::atmosphere::msis::{Seasons, Settings};
use crate::atmosphere::{dtm2000, jacchia_bowman, Activities, Atmosphere, Forecast, Known, SolarIndices, SpaceWeather};
use crate::bodies::{Body, Ephemeris, Moment};
use crate::displacement::{post_seismic, tectonic, Loading, OceanMoment, SolidMoment, SolidTide};
use crate::gnss::sinex::{Axis, PostSeismic};
use crate::ellipsoid::{Ellipsoid, Geodetic};
use crate::frames::Spin;
use crate::geoid::{Geoid, Reference};
use crate::math::line::Line;
use crate::ionosphere::{Day, Interpolation, Ionex, Klobuchar, NeQuick, Path, ToEarth, Version};
use crate::magnetic::{Elements, Field, FieldWork, MagneticModels};
use crate::math::gradient::Gradient;
use crate::math::Vector3;
use crate::propagation::GravityWork;
use crate::refraction::Refraction;
use crate::time::Epoch;
use crate::troposphere::{day_of_year, pressure_temperature, slant, Climate, Delay, Gpt, Humidity, Mapping, Model, Seasonal, Site, ViennaGrid, Weather};
use super::slice;

/// Fills `out[i]` with `f(i)`, shared among threads.
pub(super) fn fill<T: Send>(out: &mut [T], threads: i32, f: impl Fn(usize) -> T + Sync) {
    fill_with(out, threads, || (), |(), i| f(i));
}

/// The same with a memory for each thread, made by `new`.
pub(super) fn fill_with<T: Send, M>(out: &mut [T], threads: i32, new: impl Fn() -> M + Sync, f: impl Fn(&mut M, usize) -> T + Sync) {
    let run = |first: usize, out: &mut [T]| {
        let mut memory = new();
        for (i, o) in out.iter_mut().enumerate() { *o = f(&mut memory, first + i); }
    };
    let share = out.len().div_ceil(threads.max(1) as usize).max(1);
    if share >= out.len() { return run(0, out); }
    std::thread::scope(|s| for (i, out) in out.chunks_mut(share).enumerate() { let run = &run; s.spawn(move || run(i * share, out)); });
}

/// `n` values, or none for a null pointer.
/// # Safety
/// `p` must be null or point to `n` values.
unsafe fn optional<'a, T>(p: *const T, n: usize) -> Option<&'a [T]> { (!p.is_null()).then(|| unsafe { slice::from_raw_parts(p, n) }) }

pub(super) fn humidity(kind: i32) -> Option<Humidity> { [Humidity::Cipm2007, Humidity::Wang1988, Humidity::NbsNrc].get(usize::try_from(kind).ok()?).copied() }

pub(super) fn mapping(kind: i32) -> Option<Mapping> {
    [Mapping::Niell, Mapping::Global, Mapping::Chao, Mapping::RevisedChao, Mapping::ViennaOne, Mapping::ViennaThree].get(usize::try_from(kind).ok()?).copied()
}

/// Water vapour pressure (Pa) from pressure, temperature and relative humidity (0 to 1), by CIPM 2007 (0), Wang 1988 (1)
/// or the NBS/NRC steam table (2).
/// # Safety
/// `input` must point to `n` triples and `out` to `n` doubles.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_vapor_pressure(kind: i32, n: usize, input: *const [f64; 3], out: *mut f64) -> i32 {
    let Some(kind) = humidity(kind) else { return 1 };
    let (input, out) = unsafe { (slice::from_raw_parts(input, n), slice::from_raw_parts_mut(out, n)) };
    for (o, &[p, t, rh]) in out.iter_mut().zip(input) { *o = kind.vapor(p, t, rh); }
    0
}

/// Weather brought to other altitudes; `kind` as for [`orekit_rs_vapor_pressure`].
/// # Safety
/// `weather` and `out` must point to `n` weathers and `altitudes` to `n` doubles.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_weather_at_altitude(kind: i32, n: usize, weather: *const Weather, altitudes: *const f64, out: *mut Weather) -> i32 {
    let Some(kind) = humidity(kind) else { return 1 };
    let (weather, h, out) = unsafe { (slice::from_raw_parts(weather, n), slice::from_raw_parts(altitudes, n), slice::from_raw_parts_mut(out, n)) };
    fill(out, 1, |i| weather[i].at_altitude(h[i], kind));
    0
}

/// Zenith delays (hydrostatic, wet) by Askne and Nordius.
/// # Safety
/// `weather` must point to `n` weathers and `out` to `n` pairs.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_zenith_delay(n: usize, weather: *const Weather, out: *mut [f64; 2]) {
    let (weather, out) = unsafe { (slice::from_raw_parts(weather, n), slice::from_raw_parts_mut(out, n)) };
    fill(out, 1, |i| weather[i].zenith_delay());
}

pub(super) fn troposphere(model: i32, micrometres: f64) -> Option<Model> {
    Some(match model {
        0 => Model::CanonicalSaastamoinen, 1 => Model::ModifiedSaastamoinen, 2 => Model::marini_murray(micrometres),
        3 => Model::mendes_pavlis(micrometres), 4 => Model::ModifiedHopfield, _ => return None,
    })
}

/// Delays (zenith hydrostatic and wet, slant hydrostatic and wet) of the canonical (0) or modified (1) Saastamoinen
/// model, Marini-Murray (2), Mendes-Pavlis (3) or modified Hopfield (4). The wavelength, in micrometres, matters for 2 and 3.
/// # Safety
/// Each pointer must point to `n` items: a double, a point, a weather and four doubles.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_troposphere(model: i32, micrometres: f64, n: usize, elevations: *const f64, points: *const Geodetic,
        weather: *const Weather, out: *mut Delay, threads: i32) -> i32 {
    let Some(model) = troposphere(model, micrometres) else { return 1 };
    let (e, p, w) = unsafe { (slice::from_raw_parts(elevations, n), slice::from_raw_parts(points, n), slice::from_raw_parts(weather, n)) };
    fill(unsafe { slice::from_raw_parts_mut(out, n) }, threads, |i| model.delay(e[i], &p[i], &w[i]));
    0
}

/// Mapping factors (hydrostatic, wet) of Niell (0), the global functions (1), Chao (2), revised Chao (3), Vienna 1 (4)
/// and Vienna 3 (5). `a` holds the first Vienna coefficients (hydrostatic, wet) and may be null for the others. Runs of
/// the same point are faster.
/// # Safety
/// Each pointer must point to `n` items: a date, a double, a point, a pair and a pair.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_mapping(ctx: &Context, kind: i32, n: usize, epochs: *const Epoch, elevations: *const f64, points: *const Geodetic,
        a: *const [f64; 2], out: *mut [f64; 2], threads: i32) -> i32 {
    let (Some(kind), a) = (mapping(kind), unsafe { optional(a, n) }) else { return 1 };
    if a.is_none() && matches!(kind, Mapping::ViennaOne | Mapping::ViennaThree) { return 1; }
    let (dates, e, p) = unsafe { (slice::from_raw_parts(epochs, n), slice::from_raw_parts(elevations, n), slice::from_raw_parts(points, n)) };
    fill_with(unsafe { slice::from_raw_parts_mut(out, n) }, threads, || None::<Site>, |site, i| {
        let site = match site {
            Some(s) if *s.point() == p[i] => s,
            _ => site.insert(Site::new(kind, p[i])),
        };
        site.factors(e[i], day_of_year(&ctx.earth.utc, dates[i]), a.map_or([0.0; 2], |a| a[i]))
    });
    0
}

/// Delays from zenith delays and mapping factors. `sights` are azimuth and elevation; `gradients` (north and east
/// hydrostatic, north and east wet) may be null.
/// # Safety
/// Each pointer must point to `n` items: a pair, a pair, a pair, four doubles and four doubles.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_slant_delay(n: usize, sights: *const [f64; 2], zenith: *const [f64; 2], factors: *const [f64; 2], gradients: *const [f64; 4], out: *mut Delay) {
    let (s, z, f) = unsafe { (slice::from_raw_parts(sights, n), slice::from_raw_parts(zenith, n), slice::from_raw_parts(factors, n)) };
    let g = unsafe { optional(gradients, n) };
    fill(unsafe { slice::from_raw_parts_mut(out, n) }, 1, |i| slant(z[i], f[i], g.map(|g| g[i]), s[i][0], s[i][1]));
}

/// Pressure (Pa) and temperature (K) by GPT, with the undulation of the geoid (m).
/// # Safety
/// Each pointer must point to `n` items: a date, a point, a double and a pair.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_pressure_temperature(ctx: &Context, n: usize, epochs: *const Epoch, points: *const Geodetic, undulations: *const f64, out: *mut [f64; 2], threads: i32) {
    let (d, p, u) = unsafe { (slice::from_raw_parts(epochs, n), slice::from_raw_parts(points, n), slice::from_raw_parts(undulations, n)) };
    fill(unsafe { slice::from_raw_parts_mut(out, n) }, threads, |i| pressure_temperature(&ctx.earth.utc, d[i], &p[i], u[i]));
}

/// Boxes a parsed file, or gives null and the number of the bad line, 0 for the file as a whole.
pub(super) fn boxed<T>(parsed: Result<T, usize>, bad: &mut i64) -> *mut T {
    match parsed { Ok(v) => Box::into_raw(Box::new(v)), Err(line) => { *bad = line as i64; std::ptr::null_mut() } }
}

/// Reads a grid of GPT2 (0), GPT2w (1) or GPT3 (2).
/// # Safety
/// `text` must point to `len` bytes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_gpt_new(version: i32, text: *const u8, len: usize, bad: &mut i64, how: Option<&mut Reading>) -> *mut Gpt {
    let version = match version { 0 => Seasonal::Gpt2, 1 => Seasonal::Gpt2w, _ => Seasonal::Gpt3 };
    boxed(Gpt::read(&String::from_utf8_lossy(unsafe { slice::from_raw_parts(text, len) }), version, how.unwrap_or(&mut Reading::strict())), bad)
}

/// # Safety
/// `gpt` must come from `orekit_rs_gpt_new` and not be used afterwards.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_gpt_free(gpt: *mut Gpt) { if !gpt.is_null() { drop(unsafe { Box::from_raw(gpt) }); } }

/// Weather, Vienna coefficients (hydrostatic, wet) and gradients (north and east hydrostatic, north and east wet): 12
/// doubles, NaN for those the version lacks and all NaN for places south of the grid.
/// # Safety
/// Each pointer must point to `n` items: a date, a point and 12 doubles.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_gpt(ctx: &Context, gpt: &Gpt, n: usize, epochs: *const Epoch, points: *const Geodetic, out: *mut Climate, threads: i32) {
    let (d, p) = unsafe { (slice::from_raw_parts(epochs, n), slice::from_raw_parts(points, n)) };
    fill(unsafe { slice::from_raw_parts_mut(out, n) }, threads, |i| gpt.at(&ctx.earth.utc, d[i], &p[i]));
}

/// Reads a VMF1 (4) or VMF3 (5) grid.
/// # Safety
/// `text` must point to `len` bytes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_vienna_new(kind: i32, text: *const u8, len: usize, bad: &mut i64, how: Option<&mut Reading>) -> *mut ViennaGrid {
    let kind = if kind == 4 { Mapping::ViennaOne } else { Mapping::ViennaThree };
    boxed(ViennaGrid::read(&String::from_utf8_lossy(unsafe { slice::from_raw_parts(text, len) }), kind, how.unwrap_or(&mut Reading::strict())), bad)
}

/// # Safety
/// `grid` must come from `orekit_rs_vienna_new` and not be used afterwards.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_vienna_free(grid: *mut ViennaGrid) { if !grid.is_null() { drop(unsafe { Box::from_raw(grid) }); } }

/// Vienna coefficients (hydrostatic, wet) and zenith delays (hydrostatic, wet).
/// # Safety
/// `points` must point to `n` points and `out` to four doubles for each.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_vienna(grid: &ViennaGrid, n: usize, points: *const Geodetic, out: *mut [f64; 4]) {
    let p = unsafe { slice::from_raw_parts(points, n) };
    fill(unsafe { slice::from_raw_parts_mut(out, n) }, 1, |i| grid.at(p[i].latitude, p[i].longitude));
}

/// Reads the eight coefficients of Klobuchar's model from a navigation file. Returns 0, else the number of the bad
/// line, or -1 if coefficients are missing.
/// # Safety
/// `text` must point to `len` bytes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_klobuchar_parse(text: *const u8, len: usize, out: &mut Klobuchar, how: Option<&mut Reading>) -> i64 {
    match Klobuchar::read(&String::from_utf8_lossy(unsafe { slice::from_raw_parts(text, len) }), how.unwrap_or(&mut Reading::strict())) {
        Ok(k) => { *out = k; 0 }
        Err(line) => if line == 0 { -1 } else { line as i64 },
    }
}

/// Klobuchar's delays (m) at some frequency (Hz) for points and sights (azimuth, elevation).
/// # Safety
/// Each pointer must point to `n` items: a date, a point, a pair and a double.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_klobuchar(model: &Klobuchar, frequency: f64, n: usize, epochs: *const Epoch, points: *const Geodetic, sights: *const [f64; 2], out: *mut f64, threads: i32) {
    let (d, p, s) = unsafe { (slice::from_raw_parts(epochs, n), slice::from_raw_parts(points, n), slice::from_raw_parts(sights, n)) };
    fill(unsafe { slice::from_raw_parts_mut(out, n) }, threads, |i| model.delay(d[i], &p[i], s[i][0], s[i][1], frequency));
}

/// The same for paths: a point, and two positions seen from it (m; east, north, up).
/// # Safety
/// Each pointer must point to `n` items: a date, 9 doubles and a double.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_klobuchar_path(model: &Klobuchar, frequency: f64, n: usize, epochs: *const Epoch, paths: *const Path, out: *mut f64, threads: i32) {
    let (d, p) = unsafe { (slice::from_raw_parts(epochs, n), slice::from_raw_parts(paths, n)) };
    fill(unsafe { slice::from_raw_parts_mut(out, n) }, threads, |i| model.path_delay(d[i], &p[i], frequency));
}

/// Ionosphere maps without any map yet.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_ionex_new() -> *mut Ionex { Box::into_raw(Box::default()) }

/// # Safety
/// `maps` must come from `orekit_rs_ionex_new` and not be used afterwards.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_ionex_free(maps: *mut Ionex) { if !maps.is_null() { drop(unsafe { Box::from_raw(maps) }); } }

/// Adds the maps of an IONEX file. Returns 0, or 1 if the file is refused, for a reason that is kept; nothing is added then.
/// # Safety
/// `text` must point to `len` bytes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_ionex_add(ctx: &Context, maps: &mut Ionex, text: *const u8, len: usize, how: Option<&mut Reading>) -> i64 {
    match maps.read(&String::from_utf8_lossy(unsafe { slice::from_raw_parts(text, len) }), &ctx.earth.utc, how.unwrap_or(&mut Reading::strict())) { Ok(()) => 0, Err(why) => { errors::keep(why); 1 } }
}

/// The frame at the base of a path; paths with the same base in a row share it.
fn at_base<'a>(last: &'a mut Option<(Geodetic, ToEarth)>, earth: &Ellipsoid, path: &Path) -> &'a ToEarth {
    if last.as_ref().is_none_or(|(base, _)| *base != path.base) { *last = None; }
    &last.get_or_insert_with(|| (path.base, ToEarth::new(earth, &path.base))).1
}

/// Delays (m) from maps, using the nearest map (0), linear interpolation (1) or maps turned with the Sun (2); NaN
/// outside the dates of the maps, with an error if there is a single thread. Paths as for [`orekit_rs_klobuchar_path`].
/// # Safety
/// Each pointer must point to `n` items: a date, 9 doubles and a double.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_ionex(maps: &Ionex, radius: f64, flattening: f64, how: i32, frequency: f64, n: usize, epochs: *const Epoch, paths: *const Path, out: *mut f64, threads: i32) -> i32 {
    let how = match how { 0 => Interpolation::Nearest, 1 => Interpolation::Linear, 2 => Interpolation::Rotated, _ => return 1 };
    let (d, p) = unsafe { (slice::from_raw_parts(epochs, n), slice::from_raw_parts(paths, n)) };
    let earth = Ellipsoid { radius, flattening };
    fill_with(unsafe { slice::from_raw_parts_mut(out, n) }, threads, || None, |base, i| maps.path_delay(&earth, at_base(base, &earth, &p[i]), how, d[i], &p[i], frequency).unwrap_or_else(|e| { errors::keep(e); f64::NAN }));
    0
}

/// NeQuick for Galileo (0, with three coefficients) or as published by ITU (1, with the solar flux).
pub(super) fn nequick(version: i32, parameters: &[f64; 3]) -> Option<NeQuick> {
    match version { 0 => Some(NeQuick(Version::Galileo(*parameters))), 1 => Some(NeQuick(Version::Itu(parameters[0]))), _ => None }
}

/// Fills `out` with a function of the date and the item; runs of the same date share what depends on it.
fn nequick_fill(ctx: &Context, model: NeQuick, dates: &[Epoch], out: &mut [f64], threads: i32, f: impl Fn(&Day, usize) -> f64 + Sync) {
    fill_with(out, threads, || None::<Day>, |day, i| {
        let day = match day {
            Some(d) if d.date() == dates[i] => d,
            _ => day.insert(model.day(&ctx.earth.utc, dates[i])),
        };
        f(day, i)
    });
}

/// Electron content (TECU) between pairs of points.
/// # Safety
/// Each pointer must point to `n` items: a date, two points and a double.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_nequick_content(ctx: &Context, version: i32, parameters: &[f64; 3], n: usize, epochs: *const Epoch, rays: *const [Geodetic; 2], out: *mut f64, threads: i32) -> i32 {
    let Some(model) = nequick(version, parameters) else { return 1 };
    let (d, r) = unsafe { (slice::from_raw_parts(epochs, n), slice::from_raw_parts(rays, n)) };
    nequick_fill(ctx, model, d, unsafe { slice::from_raw_parts_mut(out, n) }, threads, |day, i| model.content(day, &r[i][0], &r[i][1]));
    0
}

/// Electron density (per m3) at points, at given ionization levels.
/// # Safety
/// Each pointer must point to `n` items: a date, a double, a point and a double.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_nequick_density(ctx: &Context, version: i32, n: usize, epochs: *const Epoch, levels: *const f64, points: *const Geodetic, out: *mut f64, threads: i32) -> i32 {
    let Some(model) = nequick(version, &[0.0; 3]) else { return 1 };
    let (d, l, p) = unsafe { (slice::from_raw_parts(epochs, n), slice::from_raw_parts(levels, n), slice::from_raw_parts(points, n)) };
    nequick_fill(ctx, model, d, unsafe { slice::from_raw_parts_mut(out, n) }, threads, |day, i| model.density_at_level(day, l[i], &p[i]));
    0
}

/// Delays (m) at some frequency (Hz). Paths as for [`orekit_rs_klobuchar_path`].
/// # Safety
/// Each pointer must point to `n` items: a date, 9 doubles and a double.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_nequick_path(ctx: &Context, version: i32, parameters: &[f64; 3], radius: f64, flattening: f64, frequency: f64, n: usize, epochs: *const Epoch,
        paths: *const Path, out: *mut f64, threads: i32) -> i32 {
    let Some(model) = nequick(version, parameters) else { return 1 };
    let (d, p) = unsafe { (slice::from_raw_parts(epochs, n), slice::from_raw_parts(paths, n)) };
    let earth = Ellipsoid { radius, flattening };
    nequick_fill(ctx, model, d, unsafe { slice::from_raw_parts_mut(out, n) }, threads, |day, i| model.path_delay(&earth, &ToEarth::new(&earth, &p[i].base), day, &p[i], frequency));
    0
}

pub(super) fn refraction(model: i32, a: f64, b: f64) -> Option<Refraction> { Some(match model { 0 => Refraction::standard(a, b), 1 => Refraction::itu_p834(a), _ => return None }) }

/// Refraction (rad) at true elevations (rad): for light (0) with a pressure (Pa) and a temperature (K), or for radio
/// waves by ITU-R P.834 (1) at an altitude (m).
/// # Safety
/// `elevations` and `out` must point to `n` doubles.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_refraction(model: i32, a: f64, b: f64, n: usize, elevations: *const f64, out: *mut f64) -> i32 {
    let Some(model) = refraction(model, a, b) else { return 1 };
    let (e, out) = unsafe { (slice::from_raw_parts(elevations, n), slice::from_raw_parts_mut(out, n)) };
    for (o, &e) in out.iter_mut().zip(e) { *o = model.at(e); }
    0
}

/// Reads a file of magnetic field models, WMM.COF or IGRF.COF; null if it cannot be used.
/// # Safety
/// `text` must point to `len` bytes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_magnetic_new(text: *const u8, len: usize, how: Option<&mut Reading>) -> *mut MagneticModels {
    let text = String::from_utf8_lossy(unsafe { slice::from_raw_parts(text, len) });
    MagneticModels::read(&text, how.unwrap_or(&mut Reading::strict())).map_or(std::ptr::null_mut(), |m| Box::into_raw(Box::new(m)))
}

/// # Safety
/// `models` must come from `orekit_rs_magnetic_new` and not be used afterwards.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_magnetic_free(models: *mut MagneticModels) { if !models.is_null() { drop(unsafe { Box::from_raw(models) }); } }

/// The field in one year (with decimals); null if the models do not cover it.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_magnetic_field(models: &MagneticModels, year: f64) -> *mut Field { models.at(year).map_or(std::ptr::null_mut(), |f| Box::into_raw(Box::new(f))) }

/// # Safety
/// `field` must come from `orekit_rs_magnetic_field` and not be used afterwards.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_magnetic_field_free(field: *mut Field) { if !field.is_null() { drop(unsafe { Box::from_raw(field) }); } }

/// The field at points above the WGS84 ellipsoid: vector (T; north, east, down), inclination, declination, total and
/// horizontal intensity.
/// # Safety
/// `points` must point to `n` points and `out` to 7 doubles for each.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_magnetic(field: &Field, n: usize, points: *const Geodetic, out: *mut Elements, threads: i32) {
    let p = unsafe { slice::from_raw_parts(points, n) };
    fill_with(unsafe { slice::from_raw_parts_mut(out, n) }, threads, FieldWork::default, |work, i| field.at(&p[i], work));
}

/// Gravity (m/s2) on a reference ellipsoid, given as for `orekit_rs_geoid_new`, at `n` latitudes; and its normalized zonal coefficients of degree 2, 4, ... 2m.
/// # Safety
/// `latitudes` and `gravity` must point to `n` doubles, `zonals` to `m`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_reference_ellipsoid(reference: &Reference, n: usize, latitudes: *const f64, gravity: *mut f64, m: usize, zonals: *mut f64) {
    let (latitudes, gravity) = unsafe { (slice::from_raw_parts(latitudes, n), slice::from_raw_parts_mut(gravity, n)) };
    for (g, latitude) in gravity.iter_mut().zip(latitudes) { *g = reference.gravity(*latitude); }
    for (i, c) in unsafe { slice::from_raw_parts_mut(zonals, m) }.iter_mut().enumerate() { *c = reference.zonal(i + 1); }
}

/// Radius, flattening, central attraction and angular velocity of the ellipsoid of WGS84, GRS80, IERS96, IERS2003 or IERS2010 (0 to 4).
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_reference(which: i32, out: &mut Reference) -> i32 {
    let all = [Reference::WGS84, Reference::GRS80, Reference::IERS96, Reference::IERS2003, Reference::IERS2010];
    let Some(reference) = usize::try_from(which).ok().and_then(|i| all.get(i)) else { return 1 };
    *out = *reference;
    0
}

/// The geoid of a gravity field, whose normalized coefficients are given as for `orekit_rs_gravity_new`. `reference` holds
/// radius, flattening, central attraction and angular velocity of the reference ellipsoid.
/// # Safety
/// `cs` must point to that many pairs of doubles.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_geoid_new(reference: &Reference, degree: usize, order: usize, ae: f64, mu: f64, cs: *const [f64; 2]) -> *mut Geoid {
    let mut start = vec![0];
    for m in 0..=order { start.push(start[m] + (degree + 1).saturating_sub(m.max(2))); }
    let cs = unsafe { slice::from_raw_parts(cs, start[order + 1]) };
    Box::into_raw(Box::new(Geoid::new(*reference, degree, order, ae, mu, |n, m| cs[start[m] + n - m.max(2)])))
}

/// # Safety
/// `geoid` must come from `orekit_rs_geoid_new` and not be used afterwards.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_geoid_free(geoid: *mut Geoid) { if !geoid.is_null() { drop(unsafe { Box::from_raw(geoid) }); } }

/// Heights (m) of the geoid above the ellipsoid at points, whose altitudes do not matter.
/// # Safety
/// `points` must point to `n` points and `out` to `n` doubles.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_undulation(geoid: &Geoid, n: usize, points: *const Geodetic, out: *mut f64, threads: i32) {
    let p = unsafe { slice::from_raw_parts(points, n) };
    fill_with(unsafe { slice::from_raw_parts_mut(out, n) }, threads, GravityWork::default, |work, i| geoid.undulation(p[i].latitude, p[i].longitude, work));
}

/// Points and lines over the geoid. An item has an Earth-fixed point, a place with its height above the geoid, two points of a line and one close to it; for it come the geodetic coordinates of the point, the place as a point, the point of the geoid at the
/// first one, and where the line meets the geoid, not a number if it does not.
/// # Safety
/// `items` and `out` must point to `n` items.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_geoid_points(geoid: &Geoid, n: usize, items: *const [[f64; 3]; 5], out: *mut [[f64; 3]; 4], threads: i32) {
    let items = unsafe { slice::from_raw_parts(items, n) };
    fill_with(unsafe { slice::from_raw_parts_mut(out, n) }, threads, GravityWork::default, |work, i| {
        let [p, place, a, b, close] = items[i];
        let [p, a, b, close] = [p, a, b, close].map(|[x, y, z]| Vector3::new(x, y, z));
        let (three, of) = (|p: Vector3| [p.x, p.y, p.z], |g: Geodetic| [g.latitude, g.longitude, g.altitude]);
        let place = Geodetic { latitude: place[0], longitude: place[1], altitude: place[2] };
        [of(geoid.geodetic(p, work)), three(geoid.position(&place, work)), three(geoid.below(p, work)), geoid.intersection(&Line::through(a, b), close, work).map_or([f64::NAN; 3], of)]
    });
}

/// Reads the solar indices of JB2008 from SOLFSMY.TXT and DTCFILE.TXT; null if they cannot be read.
/// # Safety
/// `fluxes` and `storms` must point to as many bytes as their lengths say.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_solar_indices_new(ctx: &Context, fluxes: *const u8, fluxes_len: usize, storms: *const u8, storms_len: usize, how: Option<&mut Reading>) -> *mut SolarIndices {
    let text = |p, len| String::from_utf8_lossy(unsafe { slice::from_raw_parts(p, len) });
    SolarIndices::read(&text(fluxes, fluxes_len), &text(storms, storms_len), &ctx.earth.utc, how.unwrap_or(&mut Reading::strict())).map_or(std::ptr::null_mut(), |s| Box::into_raw(Box::new(s)))
}

/// # Safety
/// `indices` must come from `orekit_rs_solar_indices_new` and not be used afterwards.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_solar_indices_free(indices: *mut SolarIndices) { if !indices.is_null() { drop(unsafe { Box::from_raw(indices) }); } }

/// Indices of JB2008 at `n` dates: F10, S10, M10 and Y10, each followed by its mean, and the change of temperature by
/// magnetic storms. NaN outside the files.
/// # Safety
/// `epochs` must point to `n` dates and `out` to 9 doubles for each.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_solar_indices(indices: &SolarIndices, n: usize, epochs: *const Epoch, out: *mut jacchia_bowman::Indices) {
    const NONE: jacchia_bowman::Indices = { const N: f64 = f64::NAN; jacchia_bowman::Indices { f10: N, f10b: N, s10: N, s10b: N, m10: N, m10b: N, y10: N, y10b: N, storm: N } };
    let epochs = unsafe { slice::from_raw_parts(epochs, n) };
    fill(unsafe { slice::from_raw_parts_mut(out, n) }, 1, |i| indices.at(epochs[i]).unwrap_or(NONE));
}

/// Indices of DTM2000 at `n` dates: flux, mean flux, Kp over 3 and 24 hours. NaN outside the file.
/// # Safety
/// `epochs` must point to `n` dates and `out` to 4 doubles for each.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_weather_indices(ctx: &Context, weather: &SpaceWeather, n: usize, epochs: *const Epoch, out: *mut dtm2000::Indices) {
    const NONE: dtm2000::Indices = dtm2000::Indices { flux: f64::NAN, mean_flux: f64::NAN, kp3: f64::NAN, kp24: f64::NAN };
    let epochs = unsafe { slice::from_raw_parts(epochs, n) };
    fill(unsafe { slice::from_raw_parts_mut(out, n) }, 1, |i| weather.for_dtm2000(epochs[i], &ctx.earth.utc).unwrap_or(NONE));
}

/// Air density (kg/m3) at `n` dates and Earth-fixed positions by JB2006 (0), JB2008 (1) or DTM2000 (2), with the indices for
/// each: 9 doubles as from [`orekit_rs_solar_indices`] (for JB2006 the last is ap), or 4 as from
/// [`orekit_rs_weather_indices`]. NaN below 90 km, or 120 km for DTM2000. Returns 1 for another model.
/// # Safety
/// `epochs`, `positions` and `indices` must point to `n` items and `out` to `n` doubles.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_air_density(ctx: &Context, ephemeris: &Ephemeris, model: i32, radius: f64, flattening: f64, n: usize,
    epochs: *const Epoch, positions: *const Vector3, indices: *const f64, out: *mut f64, threads: i32) -> i32 {
    if !(0..=2).contains(&model) { return 1; }
    let (epochs, positions) = unsafe { (slice::from_raw_parts(epochs, n), slice::from_raw_parts(positions, n)) };
    let row = if model == 2 { 4 } else { 9 };
    let indices = unsafe { slice::from_raw_parts(indices, row * n) };
    let out = unsafe { slice::from_raw_parts_mut(out, n) };
    let ellipsoid = Ellipsoid { radius, flattening };
    let utc = &ctx.earth.utc;
    // the Sun is kept as long as the date is the same
    fill_with(out, threads, || (None::<(Epoch, Vector3)>, None), |(sun, season), i| {
        let (date, p) = (epochs[i], positions[i]);
        let sun = match *sun {
            Some((at, sun)) if at == date => sun,
            _ => sun.insert((date, ctx.earth.gcrf_to_itrf(date, None).rotation.apply(ephemeris.position(Body::Sun, Moment::new(date))))).1,
        };
        let x = &indices[row * i..][..row];
        if model == 2 {
            return crate::atmosphere::dtm2000(utc, &ellipsoid, date, p, sun, &dtm2000_indices(x), season);
        }
        let version = if model == 0 { jacchia_bowman::Version::Jb2006 } else { jacchia_bowman::Version::Jb2008 };
        crate::atmosphere::jacchia_bowman(version, utc, &ellipsoid, date, p, sun, &jacchia_bowman_indices(x))
    });
    0
}

/// Air density (kg/m3) with four derivatives at `n` dates and positions by JB2006 (0), JB2008 (1), DTM2000 (2), Harris-Priester (3), an
/// exponential (4) or NRLMSISE-00 (5). A number with derivatives is five doubles, the value first; `slopes` are the derivatives of the dates
/// (s). The positions are in GCRF if `inertial` is not zero, else Earth-fixed. `indices` are as for [`orekit_rs_air_density`], null for models
/// 3 to 5. `settings` are the exponent of Harris and Priester, or the density, altitude and scale of the exponential. NaN where a model has no
/// density. Returns 1 for another model or if the ephemeris, the weather or the indices it needs are null.
/// # Safety
/// `epochs`, `slopes`, `positions` and `indices` must point to `n` items, and `out` to `n` times five doubles.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_density_gradient(ctx: &Context, ephemeris: Option<&Ephemeris>, weather: Option<&SpaceWeather>, model: i32, settings: &[f64; 3],
        radius: f64, flattening: f64, inertial: i32, n: usize, epochs: *const Epoch, slopes: *const [f64; 4], positions: *const [[f64; 5]; 3], indices: *const f64,
        out: *mut [f64; 5], threads: i32) -> i32 {
    let (epochs, slopes, positions) = unsafe { (slice::from_raw_parts(epochs, n), slice::from_raw_parts(slopes, n), slice::from_raw_parts(positions, n)) };
    let row = if model == 2 { 4 } else { 9 };
    let Some(indices) = (if model > 2 { Some(&[][..]) } else { unsafe { optional(indices, row * n) } }) else { return 1 };
    let ellipsoid = Ellipsoid { radius, flattening };
    let atmosphere = |i: usize| Some(match model {
        0 | 1 => {
            let version = if model == 0 { jacchia_bowman::Version::Jb2006 } else { jacchia_bowman::Version::Jb2008 };
            Atmosphere::JacchiaBowman { version, ephemeris: ephemeris?, activity: Known::Always(jacchia_bowman_indices(&indices[row * i..][..row])) }
        }
        2 => Atmosphere::Dtm2000 { ephemeris: ephemeris?, activity: Known::Always(dtm2000_indices(&indices[row * i..][..row])) },
        3 => Atmosphere::HarrisPriester { ephemeris: ephemeris?, exponent: settings[0] },
        4 => Atmosphere::Exponential { density: settings[0], altitude: settings[1], scale: settings[2] },
        5 => Atmosphere::Nrlmsise00(Activities::Measured(weather?)),
        _ => return None,
    });
    if n > 0 && atmosphere(0).is_none() { return 1; }
    // the frame is kept as long as the date is the same
    fill_with(unsafe { slice::from_raw_parts_mut(out, n) }, threads, || (None::<(Epoch, Spin)>, Seasons::default()), |(frame, seasons), i| {
        let at = Instant { date: epochs[i], d: slopes[i] };
        let spin = match *frame {
            Some((date, spin)) if date == at.date => spin,
            _ => frame.insert((at.date, ctx.earth.gcrf_to_itrf(at.date, None))).1,
        };
        let p = positions[i].map(|[v, d @ ..]| Gradient { v, d });
        let Some(atmosphere) = atmosphere(i) else { return [f64::NAN; 5] };
        let Gradient { v, d: [a, b, c, d] } = if inertial != 0 { atmosphere.density_with_derivatives_in_gcrf(&ctx.earth, &ellipsoid, at, p, &spin, seasons) }
            else { atmosphere.density_with_derivatives(&ctx.earth, &ellipsoid, at, p, &spin, seasons) };
        [v, a, b, c, d]
    });
    0
}

/// Air density (kg/m3) by NRLMSISE-00 with other settings, at `n` dates and Earth-fixed positions as for [`orekit_rs_density_gradient`]: with four derivatives, and then without. `switches` are `count` pairs of a number and its value, one after the other;
/// with an ephemeris, the solar time is the hour angle of the Sun. The activity comes from a forecast if there is one. Returns 1 for an unknown switch.
/// # Safety
/// `switches` must point to `count` pairs, `epochs`, `slopes` and `positions` to `n` items, and `out` to `n` times six doubles.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_msis_density(ctx: &Context, sun: Option<&Ephemeris>, weather: &SpaceWeather, forecast: Option<&Forecast>, count: usize, switches: *const [i32; 2], radius: f64, flattening: f64,
        n: usize, epochs: *const Epoch, slopes: *const [f64; 4], positions: *const [[f64; 5]; 3], out: *mut [f64; 6], threads: i32) -> i32 {
    let (epochs, slopes, positions) = unsafe { (slice::from_raw_parts(epochs, n), slice::from_raw_parts(slopes, n), slice::from_raw_parts(positions, n)) };
    let mut settings = Settings::USUAL;
    settings.sun = sun;
    for &[number, value] in unsafe { slice::from_raw_parts(switches, count) } {
        let Some(new) = usize::try_from(number).ok().and_then(|number| settings.with_switch(number, value)) else { return 1 };
        settings = new;
    }
    let ellipsoid = Ellipsoid { radius, flattening };
    let atmosphere = Atmosphere::Nrlmsise00By(forecast.map_or(Activities::Measured(weather), Activities::Predicted), &settings);
    fill_with(unsafe { slice::from_raw_parts_mut(out, n) }, threads, Seasons::default, |seasons, i| {
        let (date, p) = (epochs[i], positions[i]);
        let spin = ctx.earth.gcrf_to_itrf(date, None);
        let Gradient { v, d: [a, b, c, d] } = atmosphere.density_with_derivatives(&ctx.earth, &ellipsoid, Instant { date, d: slopes[i] }, p.map(|[v, d @ ..]| Gradient { v, d }), &spin, seasons);
        [v, a, b, c, d, atmosphere.density(&ctx.earth, &ellipsoid, date, Vector3::new(p[0][0], p[1][0], p[2][0]), &spin, seasons)]
    });
    0
}

pub(super) fn dtm2000_indices(x: &[f64]) -> dtm2000::Indices { dtm2000::Indices { flux: x[0], mean_flux: x[1], kp3: x[2], kp24: x[3] } }

pub(super) fn jacchia_bowman_indices(x: &[f64]) -> jacchia_bowman::Indices {
    jacchia_bowman::Indices { f10: x[0], f10b: x[1], s10: x[2], s10b: x[3], m10: x[4], m10b: x[5], y10: x[6], y10b: x[7], storm: x[8] }
}

/// Density at Earth-fixed positions that falls exponentially from `density` at `altitude`.
/// # Safety
/// `positions` must point to `n` positions and `out` to `n` doubles.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_exponential_density(radius: f64, flattening: f64, density: f64, altitude: f64, scale: f64, n: usize, positions: *const Vector3, out: *mut f64) {
    let positions = unsafe { slice::from_raw_parts(positions, n) };
    let ellipsoid = Ellipsoid { radius, flattening };
    fill(unsafe { slice::from_raw_parts_mut(out, n) }, 1, |i| crate::atmosphere::exponential(&ellipsoid, density, altitude, scale, positions[i]));
}

/// Displacements (m) by solid tides of points in the Earth frame, every point at the first date, then at the next.
/// `constants` are the radius of the Earth (m) and the mass ratios of the Sun to the Earth and the Moon, and of the Earth
/// to the Moon. NaN where the ephemeris lacks the Sun or the Moon.
/// # Safety
/// `epochs` must point to `dates` dates, `points` to `n` triples and `out` to `dates * n` triples.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_solid_displacement(ctx: &Context, ephemeris: &Ephemeris, constants: &[f64; 3], remove_permanent: i32, dates: usize, epochs: *const Epoch,
        n: usize, points: *const Vector3, out: *mut Vector3, threads: i32) {
    let model = SolidTide::new(constants[0], constants[1], constants[2], remove_permanent != 0);
    let (d, p) = unsafe { (slice::from_raw_parts(epochs, dates), slice::from_raw_parts(points, n)) };
    fill_with(unsafe { slice::from_raw_parts_mut(out, dates * n) }, threads, || None::<(usize, SolidMoment)>, |last, i| {
        at_date(last, i / n, |k| model.at(&ctx.earth, None, ephemeris, d[k])).displacement(p[i % n])
    });
}

/// Displacements (m) of a point that moves with its plate since the first date, with a velocity (m/s).
/// # Safety
/// `epochs` must point to `n` dates and `out` to `n` triples.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_tectonic_displacement(since: &Epoch, velocity: &Vector3, n: usize, epochs: *const Epoch, out: *mut Vector3) {
    let d = unsafe { slice::from_raw_parts(epochs, n) };
    fill(unsafe { slice::from_raw_parts_mut(out, n) }, 1, |i| tectonic(*since, *velocity, d[i]));
}

/// A motion after an earthquake: to the east, north or up (0 to 2), logarithmic (1) or exponential (0).
#[repr(C)]
#[derive(Clone, Copy)]
pub struct Motion { axis: i32, logarithmic: i32, date: Epoch, amplitude: f64, relaxation: f64 }

/// `None` for an unknown axis.
pub(super) fn motions(all: &[Motion]) -> Option<Vec<PostSeismic>> {
    all.iter().map(|m| {
        let axis = *[Axis::East, Axis::North, Axis::Up].get(usize::try_from(m.axis).ok()?)?;
        Some(PostSeismic { axis, logarithmic: m.logarithmic != 0, date: m.date, amplitude: m.amplitude, relaxation: m.relaxation })
    }).collect()
}

/// Displacements (m) of a station by earthquakes, or with `only_last` by the last one before each date. Returns 1 for an unknown axis.
/// # Safety
/// `motions` must point to `count` items, `epochs` to `n` dates and `out` to `n` triples.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_post_seismic_displacement(count: usize, motions: *const Motion, only_last: i32, station: &Geodetic, n: usize, epochs: *const Epoch, out: *mut Vector3) -> i32 {
    let (all, d) = unsafe { (slice::from_raw_parts(motions, count), slice::from_raw_parts(epochs, n)) };
    let Some(all) = self::motions(all) else { return 1 };
    fill(unsafe { slice::from_raw_parts_mut(out, n) }, 1, |i| post_seismic(&all, only_last != 0, station, d[i]));
    0
}

/// What was computed for date `k`, once for all points in a row.
fn at_date<T>(last: &mut Option<(usize, T)>, k: usize, new: impl FnOnce(usize) -> T) -> &T {
    if last.as_ref().is_none_or(|(at, _)| *at != k) { *last = None; }
    &last.get_or_insert_with(|| (k, new(k))).1
}

/// Reads the sites of an ocean loading file (BLQ).
/// # Safety
/// `text` must point to `len` bytes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_ocean_loading_new(text: *const u8, len: usize, count: &mut usize, bad: &mut i64, how: Option<&mut Reading>) -> *mut Vec<Loading> {
    let sites = Loading::read(&String::from_utf8_lossy(unsafe { slice::from_raw_parts(text, len) }), how.unwrap_or(&mut Reading::strict()));
    *count = sites.as_ref().map_or(0, Vec::len);
    boxed(sites, bad)
}

/// # Safety
/// `sites` must come from `orekit_rs_ocean_loading_new` and not be used afterwards.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_ocean_loading_free(sites: *mut Vec<Loading>) { if !sites.is_null() { drop(unsafe { Box::from_raw(sites) }); } }

/// Place of a site as given in the file, and its name (UTF-8), of which at most `len` bytes are copied. Returns the
/// length of the name, or -1 if there is no such site.
/// # Safety
/// `name` must point to `len` bytes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_ocean_site(sites: &Vec<Loading>, i: usize, place: &mut Geodetic, name: *mut u8, len: usize) -> i64 {
    let Some(site) = sites.get(i) else { return -1 };
    *place = site.site;
    unsafe { std::ptr::copy_nonoverlapping(site.name.as_ptr(), name, len.min(site.name.len())) };
    site.name.len() as i64
}

/// Displacements (m) by ocean loading of points in the Earth frame, every point at the first date, then at the next.
/// `which` holds the site of each point. Returns 1 if there is no such site.
/// # Safety
/// `epochs` must point to `dates` dates, `points` to `n` triples, `which` to `n` numbers and `out` to `dates * n` triples.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_ocean_displacement(ctx: &Context, sites: &Vec<Loading>, radius: f64, flattening: f64, dates: usize, epochs: *const Epoch,
        n: usize, points: *const Vector3, which: *const i32, out: *mut Vector3, threads: i32) -> i32 {
    let (d, p, which) = unsafe { (slice::from_raw_parts(epochs, dates), slice::from_raw_parts(points, n), slice::from_raw_parts(which, n)) };
    if which.iter().any(|&w| usize::try_from(w).map_or(true, |w| w >= sites.len())) { return 1; }
    let earth = Ellipsoid { radius, flattening };
    let places: Vec<Geodetic> = p.iter().map(|&p| earth.geodetic(p)).collect();
    fill_with(unsafe { slice::from_raw_parts_mut(out, dates * n) }, threads, || None::<(usize, OceanMoment)>, |last, i| {
        sites[which[i % n] as usize].displacement(at_date(last, i / n, |k| OceanMoment::at(&ctx.earth, None, d[k])), &places[i % n])
    });
    0
}
