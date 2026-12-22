//! Ground stations: looks, passes, shadows and node crossings.
use super::Context;
use crate::bodies::Ephemeris;
use crate::ellipsoid::Ellipsoid;
use crate::frames::{NutationGrid, TemeGrid};
use crate::ground::{look, Look, Source, Station};
use crate::orbits::{Anomaly, Elements, Keplerian};
use crate::passes::{Fleet, Plane, Search, Target, Watch};
use crate::time::Epoch;
use crate::tle::Sgp4;
use std::slice;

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

/// What to watch for: `kind` 0 elevation, 1 umbra, 2 penumbra, 3 crossing the xy plane of the satellite's own frame,
/// 4 of GCRF, 5 of ITRF. `level` is the minimum elevation or the shadow margin (rad).
#[repr(C)]
pub struct WatchRow { kind: i64, latitude: f64, longitude: f64, altitude: f64, level: f64, max_check: f64, threshold: f64, max_calls: i64 }

/// `change` is 1 if the function increases, 0 if it decreases and -1 if the propagation failed at that date.
#[repr(C)]
pub struct EventRow { satellite: i64, watch: i64, date: Epoch, change: i64 }

/// Finds events for many satellites, given either as `tles` or, if that is null, as `n` Keplerian orbits in GCRF (with
/// mean anomaly at `starts`). `together` watches everything during one propagation per satellite;
/// `fast` interpolates the slow motions of the frames. Writes the number
/// of rows to `count` and returns them, to be freed with `orekit_rs_events_free`; null for an unknown kind, or for
/// shadows without an ephemeris.
/// # Safety
/// `elements` must point to `6n` doubles, `starts` to `n` dates, `watches` to `w` rows, `span` to two dates.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_events_find(ctx: &Context, radius: f64, flattening: f64, ephemeris: Option<&Ephemeris>, tles: Option<&Vec<Sgp4>>,
    mu: f64, n: usize, elements: *const [f64; 6], starts: *const Epoch, w: usize, watches: *const WatchRow, span: &[Epoch; 2], together: i32,
    fast: i32, threads: i32, count: &mut i64) -> *mut EventRow {
    let ellipsoid = Ellipsoid { radius, flattening };
    let rows = unsafe { slice::from_raw_parts(watches, w) };
    let watches: Option<Vec<Watch>> = rows.iter().map(|r| {
        let target = match r.kind {
            0 => Target::Elevation(Station::new(&ellipsoid, r.latitude, r.longitude, r.altitude), r.level),
            1 if ephemeris.is_some() => Target::Umbra(r.level),
            2 if ephemeris.is_some() => Target::Penumbra(r.level),
            3 => Target::Node(Plane::Own), 4 => Target::Node(Plane::Gcrf), 5 => Target::Node(Plane::Itrf),
            _ => return None,
        };
        Some(Watch { target, max_check: r.max_check, threshold: r.threshold, max_calls: r.max_calls as u32 })
    }).collect();
    let Some(watches) = watches else { return std::ptr::null_mut() };
    let orbits: Vec<(Epoch, Keplerian)> = if tles.is_some() { Vec::new() } else {
        let (elements, starts) = unsafe { (slice::from_raw_parts(elements, n), slice::from_raw_parts(starts, n)) };
        starts.iter().zip(elements).map(|(&d, &e)| (d, Keplerian::new(e, Anomaly::Mean))).collect()
    };
    let fleet = tles.map_or(Fleet::Kepler { orbits: &orbits, mu }, |t| Fleet::Tle(t));
    let grids = (fast != 0).then(|| (NutationGrid::new(span[0], span[1]), TemeGrid::new(span[0], span[1])));
    let search = Search { fleet, watches: &watches, earth: &ctx.earth, grids: grids.as_ref(), ellipsoid, ephemeris, from: span[0], to: span[1], together: together != 0 };
    let (found, failed) = search.run(threads.max(1) as usize);
    let rows: Box<[EventRow]> = found.iter().map(|f| EventRow { satellite: f.satellite as i64, watch: f.watch as i64, date: f.date, change: f.increasing as i64 })
        .chain(failed.iter().map(|f| EventRow { satellite: f.satellite as i64, watch: f.watch as i64, date: f.date, change: -1 })).collect();
    *count = rows.len() as i64;
    Box::into_raw(rows) as *mut EventRow
}

/// # Safety
/// `rows` and `count` must come from one call of `orekit_rs_events_find` and not be used afterwards.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_events_free(rows: *mut EventRow, count: i64) {
    drop(unsafe { Box::from_raw(std::ptr::slice_from_raw_parts_mut(rows, count as usize)) });
}
