//! Regions on the sphere, tiles that cover them, and Walker constellations. Regions are passed as the numbers of [`Region::numbers`];
//! results of unknown length are kept here until they are taken.
use super::Context;
use crate::ellipsoid::{Ellipsoid, Geodetic};
use crate::math::sphere::{Place, Point, Region};
use crate::math::Vector3;
use crate::orbits::walker::{Pattern, Slot, State, Walker};
use crate::orbits::{Anomaly, Circular, Elements, Equinoctial, Keplerian};
use crate::tessellation::{Aiming, Error, Size, Tessellator, Tile};
use crate::time::Epoch;
use std::slice;

type Numbers = Vec<f64>;

fn keep(numbers: Option<Numbers>, length: &mut i64) -> *mut Numbers {
    *length = numbers.as_ref().map_or(0, |n| n.len() as i64);
    numbers.map_or(std::ptr::null_mut(), |n| Box::into_raw(Box::new(n)))
}

/// Copies a result and frees it.
/// # Safety
/// `numbers` must come from one of the functions below and `out` must have room for its length.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_numbers_take(numbers: *mut Numbers, out: *mut f64) {
    let numbers = unsafe { Box::from_raw(numbers) };
    unsafe { slice::from_raw_parts_mut(out, numbers.len()) }.copy_from_slice(&numbers);
}

/// A region from others: 0 from azimuths and angles from the z axis of its vertices, 1 union, 2 intersection, 3 difference, 4 complement of
/// the first. Null if there is none.
/// # Safety
/// `first` must point to `n` doubles and `second` to `m`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_sphere_region(operation: i32, tolerance: f64, n: usize, first: *const f64, m: usize, second: *const f64, length: &mut i64) -> *mut Numbers {
    let (first, second) = unsafe { (slice::from_raw_parts(first, n), slice::from_raw_parts(second, m)) };
    let make = || {
        if operation == 0 {
            let vertices: Vec<Point> = first.as_chunks().0.iter().map(|&[theta, phi]| Point::new(theta, phi)).collect();
            return Region::polygon(&vertices, tolerance).ok();
        }
        let first = Region::from_numbers(first, tolerance)?;
        if operation == 4 { return Some(first.complement()); }
        let second = Region::from_numbers(second, tolerance)?;
        match operation { 1 => first.union(&second), 2 => first.intersection(&second), _ => first.difference(&second) }.ok()
    };
    keep(make().map(|r| r.numbers()), length)
}

/// Where `m` points given by azimuth and angle from the z axis are: 0 inside, 1 outside, 2 on the boundary, 3 unknown. `inside` gets a point inside, or
/// not numbers. Returns 0, or 1 if the region makes no sense, 2 if a point inside cannot be found.
/// # Safety
/// `region` must point to `n` doubles, `points` to `2m` and `places` to `m` integers.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_sphere_look(tolerance: f64, n: usize, region: *const f64, m: usize, points: *const [f64; 2], places: *mut i32, inside: &mut Point) -> i32 {
    let (region, points, places) = unsafe { (slice::from_raw_parts(region, n), slice::from_raw_parts(points, m), slice::from_raw_parts_mut(places, m)) };
    let Some(region) = Region::from_numbers(region, tolerance) else { return 1 };
    for (&[theta, phi], place) in points.iter().zip(places) {
        *place = match region.place(&Point::new(theta, phi)) { Ok(Place::Inside) => 0, Ok(Place::Outside) => 1, Ok(Place::Boundary) => 2, Err(_) => 3 };
    }
    let nan = f64::NAN;
    let found = region.inside_point();
    *inside = found.ok().flatten().unwrap_or(Point { theta: nan, phi: nan, vector: Vector3::new(nan, nan, nan) });
    if found.is_ok() { 0 } else { 2 }
}

/// Tiles in the same direction everywhere, clockwise from north.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_aiming_azimuth(azimuth: f64) -> *mut Aiming { Box::into_raw(Box::new(Aiming::azimuth(azimuth))) }

/// Tiles along the field of a dipole.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_aiming_diverted(dipole: &Point) -> *mut Aiming { Box::into_raw(Box::new(Aiming::diverted(*dipole))) }

/// Tiles along the track of a satellite with Keplerian elements in GCRF. Null if there is none.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_aiming_track(ctx: &Context, body: &Ellipsoid, date: &Epoch, elements: &[f64; 6], kind: i32, mu: f64, ascending: i32) -> *mut Aiming {
    let aiming = Anomaly::from_id(kind).and_then(|kind| Aiming::along_track(&ctx.earth, *body, *date, Keplerian::new(*elements, kind), mu, ascending != 0));
    aiming.map_or(std::ptr::null_mut(), |a| Box::into_raw(Box::new(a)))
}

/// Directions at `n` points on the ground (latitude, longitude, altitude).
/// # Safety
/// `points` and `out` must point to `3n` doubles each.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_aiming_directions(aiming: &Aiming, body: &Ellipsoid, n: usize, points: *const Geodetic, out: *mut Vector3) {
    for (g, out) in unsafe { slice::from_raw_parts(points, n).iter().zip(slice::from_raw_parts_mut(out, n)) } { *out = aiming.direction(body.position(g), g); }
}

/// # Safety
/// `aiming` must come from one of the functions above and not be used afterwards.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_aiming_free(aiming: *mut Aiming) { drop(unsafe { Box::from_raw(aiming) }); }

/// Covers a zone with tiles or, if `sampled`, with points. The result has the length of each list, then latitude, longitude and altitude of every corner
/// or point. Without a result `length` is -1 if there is no direction somewhere, -2 if the zone has too many parts and -3 if it cannot be resolved.
/// # Safety
/// `zone` must point to `n` doubles.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_tessellate(aiming: &Aiming, body: &Ellipsoid, quantization: i32, tolerance: f64, n: usize, zone: *const f64, size: &Size, overlap: &Size,
        truncate: i32, sampled: i32, lists: &mut i64, length: &mut i64) -> *mut Numbers {
    let tessellator = Tessellator { body: *body, aiming, quantization };
    let corners = Region::from_numbers(unsafe { slice::from_raw_parts(zone, n) }, tolerance).ok_or(Error::Unresolved).and_then(|zone| {
        if sampled != 0 { return tessellator.sample(&zone, *size); }
        let tiles = tessellator.tiles(&zone, *size, *overlap, [truncate & 1 != 0, truncate & 2 != 0])?;
        Ok(tiles.into_iter().map(|list| list.into_iter().flat_map(|t| t.corners).collect()).collect())
    });
    match corners {
        Ok(all) => {
            *lists = all.len() as i64;
            let numbers = all.iter().map(|l| l.len() as f64).chain(all.iter().flatten().flat_map(|g| [g.latitude, g.longitude, g.altitude]));
            keep(Some(numbers.collect()), length)
        }
        Err(e) => { *length = match e { Error::Singular => -1, Error::TooMany => -2, Error::Unresolved => -3 }; std::ptr::null_mut() }
    }
}

/// Points at `n` pairs of shares of the way along and across a tile.
/// # Safety
/// `shares` must point to `2n` doubles and `out` to `3n`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_tile_points(tile: &Tile, n: usize, shares: *const [f64; 2], out: *mut Geodetic) {
    for (&[u, v], out) in unsafe { slice::from_raw_parts(shares, n).iter().zip(slice::from_raw_parts_mut(out, n)) } { *out = tile.at(u, v); }
}

/// Orbits in `n` slots of a constellation of `t` satellites in `p` planes with phasing `f`, given the orbit in a known slot. `set` is 0 for a position and velocity,
/// else as for elements; `out` gets elements (or the state again) with the `kind` of angle, position and velocity, not numbers where there is no orbit. Returns 1 if there
/// is no such constellation.
/// # Safety
/// `slots` must point to `n` slots and `out` to `12n` doubles.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_walker(t: i32, p: i32, f: i32, star: i32, mu: f64, set: i32, kind: i32, known: &Slot, orbit: &[f64; 6], n: usize, slots: *const Slot, out: *mut [f64; 12]) -> i32 {
    let (slots, out) = unsafe { (slice::from_raw_parts(slots, n), slice::from_raw_parts_mut(out, n)) };
    let Some(walker) = Walker::new(t, p, f, if star != 0 { Pattern::Star } else { Pattern::Delta }) else { return 1 };
    let Some(kind) = Anomaly::from_id(kind) else { return 2 };
    let flat = |[p, v]: State| [p.x, p.y, p.z, v.x, v.y, v.z];
    let join = |a: [f64; 6], b: [f64; 6]| std::array::from_fn(|i| if i < 6 { a[i] } else { b[i - 6] });
    fn elements<E: Elements>(walker: &Walker, known: Slot, orbit: &[f64; 6], kind: Anomaly, mu: f64, slot: Slot) -> Option<([f64; 6], State)> {
        let (orbit, state) = walker.orbit(known, &E::new(*orbit, kind), mu, slot)?;
        let mut numbers = orbit.elements();
        numbers[5] = orbit.angle(kind);
        Some((numbers, state))
    }
    for (&slot, out) in slots.iter().zip(out) {
        let found = match set {
            0 => {
                let [x, y, z, vx, vy, vz] = *orbit;
                walker.state(*known, [Vector3::new(x, y, z), Vector3::new(vx, vy, vz)], mu, slot).map(|s| (flat(s), s))
            }
            1 => elements::<Keplerian>(&walker, *known, orbit, kind, mu, slot),
            2 => elements::<Circular>(&walker, *known, orbit, kind, mu, slot),
            3 => elements::<Equinoctial>(&walker, *known, orbit, kind, mu, slot),
            _ => return 2,
        };
        *out = found.map_or([f64::NAN; 12], |(numbers, state)| join(numbers, flat(state)));
    }
    0
}
