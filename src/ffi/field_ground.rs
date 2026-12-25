//! Local orbital frames, ellipsoids and stations with derivatives for the Java side.
use super::field_frames::epoch;
use super::field_tree::field_tree;
use super::fields::{for_kind, Numbers, Results, Row};
use super::tree::Growing;
use crate::coordinates::{FieldPlace, FieldTracking, Triple};
use crate::ellipsoid::field::{FieldEllipse, FieldGeodetic};
use crate::ellipsoid::{Ellipsoid, Triaxial};
use crate::frames::{Chain, FieldStaticTransform, FieldTransform};
use crate::lof::Lof;
use crate::math::field_line::FieldLine;
use crate::math::scalar::Derivative2;
use crate::math::Vector3;
use crate::time::FieldEpoch;
use std::slice;

/// The satellite; two rotations, and the changes from the inertial frame, back, and to the other axes.
const AXES: [usize; 2] = [9, 2 * 4 + 3 * 19];
/// Positions, velocity and acceleration, points above the ground, an altitude, an angle, and what the date is shifted by.
const SHAPES: [usize; 2] = [4 * 3 + 2 * 3 + 3, 3 + 3 + 3 + 3 + 9 + 1 + 1 + 3 + 3 + 1 + 9 + 1 + SECTION + 3 + 7];
/// An ellipse and what is computed with it.
const SECTION: usize = 11 + 2 + 2 + 3 + 3 + 9 + 2;
/// A place and what the date is shifted by; direction and distance, the rate of the distance, the position from them, and the motion of the station.
const LOOKS: [usize; 2] = [10, 3 + 1 + 3 + 3 + 9];

/// How many numbers are taken (`what` 0) and given (1) for each item by [`orekit_rs_field_axes`] (`of` 0), [`orekit_rs_field_shapes`] (1) and [`orekit_rs_field_looks`] (2).
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_field_ground_count(of: i32, what: i32) -> usize { [AXES, SHAPES, LOOKS][of as usize][what as usize] }

fn change<T: Row>(t: Option<FieldTransform<T>>, r: &mut Results) { match t { Some(t) => { r.place(t.place); r.turn(t.turn); } None => r.nothing::<T>(19) } }
fn vector<T: Row>(v: Option<Triple<T>>, r: &mut Results) { match v { Some(v) => r.vector(v), None => r.nothing::<T>(3) } }
fn point<T: Row>(p: Option<FieldGeodetic<T>>, r: &mut Results) { vector(p.map(|p| Triple([p.latitude, p.longitude, p.altitude])), r); }

fn axes<T: Row>(x: &mut Numbers, [from, to]: [Lof; 2], r: &mut Results) {
    let place: FieldPlace<T> = x.place();
    for rotation in [from.field_rotation(&place), from.field_rotation_to(to, &place)] { match rotation { Some(q) => r.all(q.0), None => r.nothing::<T>(4) } }
    change(from.field_transform(&place), r);
    change(from.field_transform(&place).map(|t| t.inverse()), r);
    change(from.field_transform_to(to, &place), r);
}

/// Local orbital frames of `n` satellites, each with the names of two kinds of axes in 24 bytes, filled up with zeros.
/// # Safety
/// The arrays must have as many items as said, with as many numbers in each as [`orekit_rs_field_ground_count`] says.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_field_axes(kind: i32, n: usize, x: *const f64, names: *const [[u8; 24]; 2], out: *mut f64) {
    unsafe fn all<T: Row>(n: usize, x: *const f64, names: *const [[u8; 24]; 2], out: *mut f64) {
        let [given, results] = AXES.map(|size| size * T::SIZE);
        let (x, names) = unsafe { (slice::from_raw_parts(x, n * given), slice::from_raw_parts(names, n)) };
        for (i, out) in unsafe { slice::from_raw_parts_mut(out, n * results) }.chunks_exact_mut(results).enumerate() {
            let name = |bytes: [u8; 24]| Lof::from_name(std::str::from_utf8(&bytes).expect("name").trim_end_matches('\0')).expect("local axes");
            let mut r = Results(out);
            axes::<T>(&mut Numbers(&x[i * given..][..given]), names[i].map(name), &mut r);
            r.end();
        }
    }
    unsafe { for_kind!(kind, all(n, x, names, out)) }
}

fn section<T: Row>(e: &FieldEllipse<T>, place: &FieldPlace<T>, angle: T, r: &mut Results) {
    for v in [e.center, e.u, e.v] { r.vector(v); }
    r.put(e.a); r.put(e.b);
    let plane = e.to_plane(place.position);
    for v in [plane, e.project(plane)] { v.map(|c| r.put(c)); }
    r.vector(e.to_space(plane)); r.vector(e.at(angle));
    r.place(e.project_moving(place));
    e.center_of_curvature(plane).map(|c| r.put(c));
}

fn shapes<T: Row>(shape: &Ellipsoid, x: &mut Numbers, own: bool, to_body: Option<&FieldStaticTransform<T>>, r: &mut Results) {
    let ([p, q, v, a], [first, second]): ([Triple<T>; 4], [[T; 3]; 2]) = ([x.vector(), x.vector(), x.vector(), x.vector()], [x.some(), x.some()]);
    let [altitude, angle, _]: [T; 3] = x.some();
    let place = FieldPlace { position: p, velocity: v, acceleration: a };
    let [first, second] = [first, second].map(|[latitude, longitude, altitude]| FieldGeodetic::normalized(latitude, longitude, altitude));
    // a point in the frame of the ellipsoid itself is never changed
    let seen = to_body.filter(|_| !own).map_or(p, |t| t.position(p));
    point(Some(shape.field_geodetic(seen)), r);
    r.vector(shape.field_position(&first));
    let line = FieldLine::through(p, q);
    let hit = line.as_ref().and_then(|line| shape.field_intersection(line, p, to_body));
    vector(hit, r);
    point(hit.map(|p| shape.field_on_surface(p)), r);
    for v in [first.zenith(), first.north(), first.east()] { r.vector(v); }
    r.put(shape.field_azimuth(&first, &second));
    r.put(shape.field_isometric_latitude(first.latitude));
    point(shape.field_lowest_between(p, q), r);
    vector(line.as_ref().and_then(|line| shape.field_at_altitude(line, altitude, p, to_body)), r);
    let turned = to_body.map_or(p, |t| t.position(p));
    r.put(turned.0[1].atan2(turned.0[0]));
    // the ground below a satellite that moves, whose derivatives are those by time
    let [p0, v0, a0] = [p, v, a].map(Triple::plain);
    let moving = Triple(std::array::from_fn(|i| { let c = |v: Vector3| [v.x, v.y, v.z][i]; Derivative2 { v: c(p0), d: c(v0), dd: c(a0) } }));
    let FieldGeodetic { latitude, longitude, altitude } = shape.field_geodetic(moving);
    for d in [latitude, longitude, altitude] { for n in [d.v, d.d, d.dd] { r.put(T::from(n)); } }
    let solid = Triaxial::from(*shape);
    r.put(T::from(f64::from(u8::from(solid.field_is_inside(p)))));
    match solid.field_plane_section(p, q) { Some(e) => section(&e, &place, angle, r), None => r.nothing::<T>(SECTION) }
    vector(solid.field_limb(p, q), r);
    match shape.field_station(&first) { Some(s) => { r.vector(s.translation); r.all(s.rotation.0); } None => r.nothing::<T>(7) }
}

/// What there is about ellipsoids for `n` items, each with one of the shapes, seen from GCRF in a frame of the tree; frame 0 stands for that of the ellipsoid itself.
/// # Safety
/// As [`orekit_rs_field_axes`].
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_field_shapes(tree: &Growing, kind: i32, n: usize, x: *const f64, shapes_of: *const Ellipsoid, frames: *const i32, dates: *const [i64; 2], out: *mut f64) {
    unsafe fn all<T: Row>(growing: &Growing, n: usize, x: *const f64, shapes_of: *const Ellipsoid, frames: *const i32, dates: *const [i64; 2], out: *mut f64) {
        let [given, results] = SHAPES.map(|size| size * T::SIZE);
        let (x, shapes_of) = unsafe { (slice::from_raw_parts(x, n * given), slice::from_raw_parts(shapes_of, n)) };
        let (frames, dates) = unsafe { (slice::from_raw_parts(frames, n), slice::from_raw_parts(dates, n)) };
        let tree = field_tree::<T>(growing);
        for (i, out) in unsafe { slice::from_raw_parts_mut(out, n * results) }.chunks_exact_mut(results).enumerate() {
            let mut r = Results(out);
            let x = &x[i * given..][..given];
            let shift = Numbers(&x[given - T::SIZE..]).next::<T>();
            let at = FieldEpoch::from(epoch(dates[i])).shifted_by(shift);
            let body = growing.frames[frames[i] as usize];
            // the change of a frame to itself leaves all as it is, except at dates without derivatives
            let to_body = (frames[i] != 0 || at.has_zero_field()).then(|| tree.transform::<FieldStaticTransform<T>>(growing.frames[0], body, &at).expect("fixed frame"));
            shapes(&shapes_of[i], &mut Numbers(x), frames[i] == 0, to_body.as_ref(), &mut r);
            r.end();
        }
    }
    unsafe { for_kind!(kind, all(tree, n, x, shapes_of, frames, dates, out)) }
}

/// What stations of a tree see: for each of `n` items the station, the frame of the place, and a date.
/// # Safety
/// As [`orekit_rs_field_axes`].
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_field_looks(tree: &Growing, kind: i32, n: usize, x: *const f64, frames: *const [i32; 2], dates: *const [i64; 2], out: *mut f64) {
    unsafe fn all<T: Row>(growing: &Growing, n: usize, x: *const f64, frames: *const [i32; 2], dates: *const [i64; 2], out: *mut f64) {
        let [given, results] = LOOKS.map(|size| size * T::SIZE);
        let (x, frames, dates) = unsafe { (slice::from_raw_parts(x, n * given), slice::from_raw_parts(frames, n), slice::from_raw_parts(dates, n)) };
        let tree = field_tree::<T>(growing);
        for (i, out) in unsafe { slice::from_raw_parts_mut(out, n * results) }.chunks_exact_mut(results).enumerate() {
            let (mut r, mut x) = (Results(out), Numbers(&x[i * given..][..given]));
            let place: FieldPlace<T> = x.place();
            let at = FieldEpoch::from(epoch(dates[i])).shifted_by(x.next());
            let [station, frame] = frames[i].map(|f| growing.frames[f as usize]);
            let look: Option<FieldTracking<T>> = tree.tracking(station, frame, &at, place.position).ok();
            vector(look.map(|l| Triple([l.azimuth, l.elevation, l.range])), &mut r);
            match tree.range_rate(station, frame, &at, &place) { Ok(rate) => r.put(rate), Err(_) => r.nothing::<T>(1) }
            vector(look.map(|l| l.position()), &mut r);
            // where the station is, as the origin of its frame
            vector(tree.transform::<FieldStaticTransform<T>>(station, frame, &at).ok().map(|t| t.position_fixed(Vector3::ZERO)), &mut r);
            match tree.transform::<FieldTransform<T>>(station, frame, &at) { Ok(t) => r.place(t.apply_fixed([Vector3::ZERO; 3])), Err(_) => r.nothing::<T>(9) }
            r.end();
        }
    }
    unsafe { for_kind!(kind, all(tree, n, x, frames, dates, out)) }
}
