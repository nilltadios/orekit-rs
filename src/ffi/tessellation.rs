//! Regions on the sphere, tiles that cover them, and Walker constellations. Regions are passed as the numbers of [`Region::numbers`];
//! results of unknown length are kept here until they are taken.
use super::{errors, Context};
use super::errors::{forget, kept, note};
use super::events::Reader;
use crate::ellipsoid::{Ellipsoid, Geodetic};
use crate::errors::Error;
use crate::events::Beyond;
use crate::frames::StaticTransform;
use crate::math::sphere::{Place, Point, Region, Unresolved};
use crate::math::{Rotation, Vector3};
use crate::orbits::walker::{Pattern, Slot, State, Walker};
use crate::orbits::{Anomaly, Circular, Elements, Equinoctial, Keplerian};
use crate::tessellation::{Aiming, Size, Tessellator, Tile};
use crate::time::Epoch;
use super::slice;

pub(super) type Numbers = Vec<f64>;

pub(super) fn keep(numbers: Option<Numbers>, length: &mut i64) -> *mut Numbers {
    *length = numbers.as_ref().map_or(0, |n| n.len() as i64);
    numbers.map_or(std::ptr::null_mut(), |n| Box::into_raw(Box::new(n)))
}

/// Copies a result and frees it.
/// # Safety
/// `numbers` must come from one of the functions below and `out` must have room for its length.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_numbers_take(numbers: *mut Numbers, out: *mut f64) {
    if numbers.is_null() { return; }
    let numbers = unsafe { Box::from_raw(numbers) };
    if !numbers.is_empty() && !out.is_null() { unsafe { slice::from_raw_parts_mut(out, numbers.len()) }.copy_from_slice(&numbers); }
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

/// The smallest cap around a region: azimuth, angle from the z axis and vector of its center, its radius, how many points are given that touch its edge,
/// and each of them like the center. Returns 1 if there is none.
/// # Safety
/// `region` must point to `n` doubles.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_sphere_cap(tolerance: f64, n: usize, region: *const f64, out: &mut [f64; 27]) -> i32 {
    let cap = match Region::from_numbers(unsafe { slice::from_raw_parts(region, n) }, tolerance).ok_or(Unresolved::Tree).and_then(|r| r.cap()) { Ok(cap) => cap, Err(e) => { errors::keep(e); return 1 } };
    let point = |p: &Point| [p.theta, p.phi, p.vector.x, p.vector.y, p.vector.z];
    let numbers = point(&cap.center).into_iter().chain([cap.radius, cap.support.len() as f64]).chain(cap.support.iter().flat_map(point));
    for (out, x) in out.iter_mut().zip(numbers) { *out = x; }
    0
}

/// For `m` directions and the angular radii of what is there, positive if all of it has to be in the field of view in `code` and negative if a part is enough:
/// the angle from the boundary, and the closest point of the boundary, not numbers for polygons. Returns 1 if there is no such field of view.
/// # Safety
/// `code` must point to `n` integers, `sights` and `closest` to `3m` doubles, `radii` and `offsets` to `m`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_field_look(n: usize, code: *const i64, m: usize, sights: *const Vector3, radii: *const f64, offsets: *mut f64, closest: *mut Vector3) -> i32 {
    let Some(field) = Reader::new(unsafe { slice::from_raw_parts(code, n) }, Ellipsoid::WGS84).field() else { return 1 };
    let (sights, radii) = unsafe { (slice::from_raw_parts(sights, m), slice::from_raw_parts(radii, m)) };
    let (offsets, closest) = unsafe { (slice::from_raw_parts_mut(offsets, m), slice::from_raw_parts_mut(closest, m)) };
    for (i, sight) in sights.iter().enumerate() {
        offsets[i] = field.offset(*sight, radii[i]);
        closest[i] = field.project(*sight).unwrap_or(Vector3::new(f64::NAN, f64::NAN, f64::NAN));
    }
    0
}

/// Latitudes and longitudes around what a field of view shows of a body, given the change from its axes to those of the body as a translation and then a rotation.
/// `distance` is that of points in directions that miss the body, or not a number for points on its limb. Null from inside the body and for polygons.
/// # Safety
/// `code` must point to `n` integers.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_footprint(n: usize, code: *const i64, translation: &Vector3, rotation: &[f64; 4], body: &Ellipsoid, step: f64, distance: f64, length: &mut i64) -> *mut Numbers {
    let [q0, q1, q2, q3] = *rotation;
    let to_body = StaticTransform { translation: *translation, rotation: Rotation { q0, q1, q2, q3 } };
    let kind = if distance.is_nan() { Beyond::Limb } else { Beyond::Space(distance) };
    let field = Reader::new(unsafe { slice::from_raw_parts(code, n) }, *body).field();
    let points = field.and_then(|f| f.footprint(&to_body, body, step, kind).map_err(errors::keep).ok());
    keep(points.map(|p| p.iter().flat_map(|g| [g.latitude, g.longitude, g.altitude]).collect()), length)
}

/// Tiles in the same direction everywhere, clockwise from north.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_aiming_azimuth(azimuth: f64) -> *mut Aiming { Box::into_raw(Box::new(Aiming::azimuth(azimuth))) }

/// Tiles along the field of a dipole.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_aiming_diverted(dipole: &Point) -> *mut Aiming { Box::into_raw(Box::new(Aiming::diverted(*dipole))) }

/// Tiles along the field of a dipole opposite to the smallest cap around a zone. Null if there is no such cap.
/// # Safety
/// `zone` must point to `n` doubles.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_aiming_around(tolerance: f64, n: usize, zone: *const f64) -> *mut Aiming {
    errors::made(Region::from_numbers(unsafe { slice::from_raw_parts(zone, n) }, tolerance).ok_or_else(|| Unresolved::Tree.into()).and_then(|zone| Aiming::around(&zone)))
}

/// Tiles in directions of the caller: `direction` gets the position on the ground, latitude, longitude and altitude, writes a unit vector along the tile and returns 0,
/// or something else to give up. There are no directions at the `singular` points.
/// # Safety
/// `singular` must point to `3n` doubles, and `direction` must be callable as long as the result is used.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_aiming_own(n: usize, singular: *const Geodetic, direction: extern "C" fn(&[f64; 6], &mut Vector3) -> i32) -> *mut Aiming {
    let singular = unsafe { slice::from_raw_parts(singular, n) }.to_vec();
    Box::into_raw(Box::new(Aiming::own(singular, move |position, ground| {
        let mut along = Vector3::ZERO;
        (direction(&[position.x, position.y, position.z, ground.latitude, ground.longitude, ground.altitude], &mut along) == 0).then_some(along)
    })))
}

/// Tiles along the track of a satellite with Keplerian elements in GCRF. Null if there is none.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_aiming_track(ctx: &Context, body: &Ellipsoid, date: &Epoch, elements: &[f64; 6], kind: i32, mu: f64, ascending: i32) -> *mut Aiming {
    let aiming = Anomaly::from_id(kind).map(|kind| Aiming::along_track(&ctx.earth, *body, *date, Keplerian::new(*elements, kind), mu, ascending != 0));
    aiming.map_or(std::ptr::null_mut(), errors::made)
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
pub unsafe extern "C" fn orekit_rs_aiming_free(aiming: *mut Aiming) { if !aiming.is_null() { drop(unsafe { Box::from_raw(aiming) }); } }

/// Covers a zone with tiles or, if `sampled`, with points. The result has the length of each list, then latitude, longitude and altitude of every corner
/// or point. Null with an error.
/// # Safety
/// `zone` must point to `n` doubles.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_tessellate(aiming: &Aiming, body: &Ellipsoid, quantization: i32, tolerance: f64, n: usize, zone: *const f64, size: &Size, overlap: &Size,
        truncate: i32, sampled: i32, lists: &mut i64, length: &mut i64) -> *mut Numbers {
    let tessellator = Tessellator { body: *body, aiming, quantization };
    let corners = Region::from_numbers(unsafe { slice::from_raw_parts(zone, n) }, tolerance).ok_or_else(|| Error::from(Unresolved::Tree)).and_then(|zone| {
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
        Err(e) => { errors::keep(e); std::ptr::null_mut() }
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
/// else as for elements; `out` gets elements (or the state again) with the `kind` of angle, position and velocity, not numbers where there is no orbit, with a note of why. Returns 1 if there
/// is no such constellation.
/// # Safety
/// `slots` must point to `n` slots and `out` to `12n` doubles.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_walker(t: i32, p: i32, f: i32, star: i32, mu: f64, set: i32, kind: i32, known: &Slot, orbit: &[f64; 6], n: usize, slots: *const Slot, out: *mut [f64; 12]) -> i32 {
    let (slots, out) = unsafe { (slice::from_raw_parts(slots, n), slice::from_raw_parts_mut(out, n)) };
    let Some(walker) = kept(Walker::new(t, p, f, if star != 0 { Pattern::Star } else { Pattern::Delta })) else { return 1 };
    let Some(kind) = Anomaly::from_id(kind) else { return 2 };
    let flat = |[p, v]: State| [p.x, p.y, p.z, v.x, v.y, v.z];
    let join = |a: [f64; 6], b: [f64; 6]| std::array::from_fn(|i| if i < 6 { a[i] } else { b[i - 6] });
    fn elements<E: Elements>(walker: &Walker, known: Slot, orbit: &[f64; 6], kind: Anomaly, mu: f64, slot: Slot) -> Result<([f64; 6], State), Error> {
        let (orbit, state) = walker.orbit(known, &E::new(*orbit, kind), mu, slot)?;
        let mut numbers = orbit.elements();
        numbers[5] = orbit.angle(kind);
        Ok((numbers, state))
    }
    forget();
    for (i, (&slot, out)) in slots.iter().zip(out).enumerate() {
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
        *out = found.map_or_else(|e| { note(i, e); [f64::NAN; 12] }, |(numbers, state)| join(numbers, flat(state)));
    }
    0
}
