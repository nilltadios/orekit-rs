//! Geometry on ellipsoids for the C interface: every function takes rows of doubles and writes rows of doubles, not numbers where there is no result.
use crate::ccsds::Motion;
use crate::ellipsoid::{Ellipse, Ellipsoid, Geodetic, Loxodrome, LoxodromeArc, Triaxial};
use crate::frames::{Chain, FullTransform, StaticTransform};
use crate::ground::{Station, Tracking};
use crate::math::line::Line;
use crate::math::Vector3;
use super::slice;

/// Takes values from the front of a row, and puts results in another.
struct Row<'a> { input: &'a [f64], out: &'a mut [f64] }

impl Row<'_> {
    fn numbers<const N: usize>(&mut self) -> [f64; N] {
        let (head, rest) = self.input.split_at(N);
        self.input = rest;
        head.try_into().unwrap()
    }
    fn vector(&mut self) -> Vector3 { let [x, y, z] = self.numbers(); Vector3::new(x, y, z) }
    fn vectors<const N: usize>(&mut self) -> [Vector3; N] { std::array::from_fn(|_| self.vector()) }
    fn point(&mut self) -> Geodetic { let [latitude, longitude, altitude] = self.numbers(); Geodetic::normalized(latitude, longitude, altitude) }
    fn sight(&mut self) -> Tracking { let [azimuth, elevation, range] = self.numbers(); Tracking { azimuth, elevation, range } }
    fn line(&mut self) -> Line { let [p, d] = self.vectors(); Line::along(p, d) }
    fn ellipsoid(&mut self) -> Ellipsoid { let [radius, flattening] = self.numbers(); Ellipsoid { radius, flattening } }
    fn triaxial(&mut self) -> Triaxial { let [a, b, c] = self.numbers(); Triaxial { a, b, c } }
    fn ellipse(&mut self) -> Ellipse { let ([center, u, v], [a, b]) = (self.vectors(), self.numbers()); Ellipse { center, u, v, a, b } }
    fn full(&mut self) -> FullTransform {
        let turn = Motion::from_slice(&self.numbers::<10>());
        let [translation, velocity, acceleration] = self.vectors();
        FullTransform { translation, velocity, acceleration, turn }
    }
    fn change(&mut self) -> StaticTransform { let t = self.full(); StaticTransform { translation: t.translation, rotation: t.turn.rotation } }

    fn put(&mut self, values: &[f64]) {
        let (head, rest) = std::mem::take(&mut self.out).split_at_mut(values.len());
        head.copy_from_slice(values);
        self.out = rest;
    }
    fn put_vectors(&mut self, vectors: &[Vector3]) { for v in vectors { self.put(&[v.x, v.y, v.z]); } }
    fn put_point(&mut self, g: Geodetic) { self.put(&[g.latitude, g.longitude, g.altitude]); }
}

/// Lengths of the rows, and what turns one into the other.
type Operation = (usize, usize, fn(&mut Row));

fn operation(op: i32) -> Option<Operation> {
    Some(match op {
        // semi axes, point: whether it is inside
        0 => (6, 1, |r| { let (e, p) = (r.triaxial(), r.vector()); r.put(&[e.is_inside(p) as i32 as f64]); }),
        // semi axes, point and normal of a plane: center, axes and semi axes of the section
        1 => (9, 11, |r| {
            let (e, [p, n]) = (r.triaxial(), r.vectors());
            if let Some(s) = e.plane_section(p, n) { r.put_vectors(&[s.center, s.u, s.v]); r.put(&[s.a, s.b]); }
        }),
        // semi axes, observer, outside: point on the limb
        2 => (9, 3, |r| { let (e, [p, q]) = (r.triaxial(), r.vectors()); if let Some(p) = e.limb(p, q) { r.put_vectors(&[p]); } }),
        // ellipse, angle, point in its plane: point at the angle, closest point and center of curvature there
        3 => (14, 7, |r| {
            let (e, [theta], p) = (r.ellipse(), r.numbers(), r.numbers());
            r.put_vectors(&[e.at(theta)]);
            r.put(&e.project(p));
            r.put(&e.center_of_curvature(p));
        }),
        // ellipse, state of a point: state of the closest point
        4 => (20, 9, |r| { let (e, s) = (r.ellipse(), r.vectors()); r.put_vectors(&e.project_moving(s)); }),
        // ellipsoid, change of frame, point and direction of a line, close point: intersection, and the same as latitude, longitude, altitude
        5 => (30, 6, |r| {
            let (e, t, line, close) = (r.ellipsoid(), r.change(), r.line(), r.vector());
            if let Some(p) = e.intersection(&line, close, &t) { r.put_vectors(&[p]); r.put_point(e.on_surface(p)); }
        }),
        // ellipsoid, change of frame, point: closest point
        6 => (24, 3, |r| { let (e, t, p) = (r.ellipsoid(), r.change(), r.vector()); r.put_vectors(&[e.project(p, &t)]); }),
        // ellipsoid, change of frame, state: state of the closest point
        7 => (30, 9, |r| { let (e, t, s) = (r.ellipsoid(), r.full(), r.vectors()); r.put_vectors(&e.project_moving(s, &t)); }),
        // ellipsoid, two points: lowest point between them
        8 => (8, 3, |r| { let (e, [p, q]) = (r.ellipsoid(), r.vectors()); if let Some(g) = e.lowest_between(p, q) { r.put_point(g); } }),
        // ellipsoid, change of frame, line, close point, altitude: point of the line
        9 => (31, 3, |r| {
            let (e, t, line, close, [h]) = (r.ellipsoid(), r.change(), r.line(), r.vector(), r.numbers());
            if let Some(p) = e.at_altitude(&line, h, close, &t) { r.put_vectors(&[p]); }
        }),
        // ellipsoid, point, azimuth, altitude, distance: point there, and the isometric latitude of the first
        10 => (8, 4, |r| {
            let (body, start, [azimuth, altitude, distance]) = (r.ellipsoid(), r.point(), r.numbers());
            r.put_point(Loxodrome { body, start, azimuth, altitude }.at_distance(distance));
            r.put(&[body.isometric_latitude(start.latitude)]);
        }),
        // ellipsoid, two points, altitude or not a number, fraction: azimuth, length, altitude, point at the fraction
        11 => (10, 6, |r| {
            let (body, from, to, [altitude, fraction]) = (r.ellipsoid(), r.point(), r.point(), r.numbers());
            let arc = LoxodromeArc::new(body, from, to, Some(altitude).filter(|h| !h.is_nan()));
            r.put(&[arc.line.azimuth, arc.length, arc.line.altitude]);
            r.put_point(arc.at_fraction(fraction));
        }),
        // point: zenith, north, east
        12 => (3, 9, |r| { let g = r.point(); r.put_vectors(&[g.zenith(), g.north(), g.east()]); }),
        // ellipsoid, station, azimuth, elevation, distance: point there, and its coordinates towards east, north and the zenith
        13 => (8, 6, |r| {
            let (e, station, sight) = (r.ellipsoid(), r.numbers::<3>(), r.sight());
            r.put_point(Station::new(&e, station[0], station[1], station[2]).point(&e, sight));
            r.put_vectors(&[sight.position()]);
        }),
        // ellipsoid, station, radius, azimuth, elevation: farthest point seen
        14 => (8, 3, |r| {
            let (e, [latitude, longitude, altitude, radius, azimuth, elevation]) = (r.ellipsoid(), r.numbers());
            if let Some(g) = Station::new(&e, latitude, longitude, altitude).limit(&e, radius, azimuth, elevation) { r.put_point(g); }
        }),
        // ellipsoid, station, change to the frame of the body, position: azimuth, elevation, distance
        15 => (27, 3, |r| {
            let (e, [latitude, longitude, altitude], change, p) = (r.ellipsoid(), r.numbers(), r.change(), r.vector());
            let t = Tracking::new(change.then(&Station::new(&e, latitude, longitude, altitude).frame()).position(p));
            r.put(&[t.azimuth, t.elevation, t.range]);
        }),
        _ => return None,
    })
}

/// Applies geometry function `op` to `n` rows. Returns -1 for an unknown one or rows of another length.
/// # Safety
/// `input` must point to `n * width` doubles and `out` to `n * results` doubles.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_shapes(op: i32, n: usize, width: usize, input: *const f64, results: usize, out: *mut f64) -> i32 {
    let Some((_, _, f)) = operation(op).filter(|o| (o.0, o.1) == (width, results)) else { return -1 };
    let (input, out) = unsafe { (slice::from_raw_parts(input, n * width), slice::from_raw_parts_mut(out, n * results)) };
    out.fill(f64::NAN);
    for (input, out) in input.chunks_exact(width).zip(out.chunks_exact_mut(results)) { f(&mut Row { input, out }); }
    0
}
