//! Ground stations: looks.
use super::Context;
use crate::ellipsoid::Ellipsoid;
use crate::ground::{look, Look, Source, Station};
use crate::time::Epoch;
use super::slice;

/// Looks from every station (latitude, longitude, altitude) to every satellite at every date; `source` tells the frame
/// of the states: 0 ITRF, 1 GCRF, 2 TEME. States are ordered by satellite, then date; results (azimuth, elevation,
/// range, range rate) by date, station and satellite. Returns 1 for an unknown frame.
/// # Safety
/// `stations` must point to `3 * g` doubles, `epochs` to `n` dates, `states` to `6 * satellites * n` doubles and `out`
/// to `4 * n * g * satellites` doubles.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_looks(ctx: &Context, radius: f64, flattening: f64, source: i32, g: usize, stations: *const [f64; 3], n: usize,
    epochs: *const Epoch, satellites: usize, states: *const [f64; 6], out: *mut Look, threads: i32) -> i32 {
    let source = match source { 0 => Source::Itrf, 1 => Source::Gcrf, 2 => Source::Teme, _ => return 1 };
    let (points, epochs) = unsafe { (slice::from_raw_parts(stations, g), slice::from_raw_parts(epochs, n)) };
    let (states, out) = unsafe { (slice::from_raw_parts(states, satellites * n), slice::from_raw_parts_mut(out, n * g * satellites)) };
    let ellipsoid = Ellipsoid { radius, flattening };
    let stations: Vec<Station> = points.iter().map(|p| Station::new(&ellipsoid, p[0], p[1], p[2])).collect();
    look(&ctx.earth, source, &stations, epochs, states, out, threads.max(1) as usize);
    0
}
