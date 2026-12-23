//! Ellipses in space, the plane sections of ellipsoids.
use crate::math::fast::{hypot, sin_cos};
use crate::math::vector::linear_combination;
use crate::math::Vector3;

/// An ellipse with its semi axes `a` along `u` and `b` along `v`, two orthogonal unit vectors.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Ellipse { pub center: Vector3, pub u: Vector3, pub v: Vector3, pub a: f64, pub b: f64 }

/// Coordinates along `u` and `v` from the center.
pub type Plane = [f64; 2];

fn dot([x, y]: Plane, [u, v]: Plane) -> f64 { linear_combination([x, y], [u, v]) }

impl Ellipse {
    pub fn to_space(&self, [x, y]: Plane) -> Vector3 { Vector3::combine([1.0, x, y], [self.center, self.u, self.v]) }
    pub fn to_plane(&self, p: Vector3) -> Plane { let d = p - self.center; self.components(d) }
    fn components(&self, d: Vector3) -> Plane { [d.dot(self.u), d.dot(self.v)] }

    /// The point whose angle on the circle around the ellipse is `theta`.
    pub fn at(&self, theta: f64) -> Vector3 { let (s, c) = sin_cos(theta); self.to_space([self.a * c, self.b * s]) }

    /// Factors of the evolute, the curve of the centers of curvature.
    fn evolute(&self) -> Plane {
        let (a2, b2) = (self.a * self.a, self.b * self.b);
        [(a2 - b2) / (a2 * a2), (b2 - a2) / (b2 * b2)]
    }

    /// The point of the ellipse closest to `p`.
    pub fn project(&self, p: Plane) -> Plane {
        const THRESHOLD: f64 = 1.0e-12;
        let Self { a, b, .. } = *self;
        let (a2, b2, g) = (a * a, b * b, b / a);
        let e2 = 1.0 - g * g;
        let (x, y) = (p[0].abs(), p[1]);
        if x <= THRESHOLD * y.abs() {
            // almost on the minor axis: the circle around the cusp of the evolute replaces the ellipse
            let cusp = (a * e2 / g).copysign(-y);
            let ratio = a2 / b / hypot(y - cusp, x);
            return [(ratio * x).copysign(p[0]), cusp + ratio * (y - cusp)];
        }
        if y.abs() <= THRESHOLD * x {
            let cusp = a * e2;
            let dx = x - cusp;
            if dx >= 0.0 {
                let ratio = b2 / a / hypot(y, dx);
                return [(cusp + ratio * dx).copysign(p[0]), ratio * y];
            }
            // between the cusps
            let close = x / e2;
            return [close.copysign(p[0]), (g * (a2 - close * close).sqrt()).copysign(y)];
        }
        let [fx, fy] = self.evolute();
        let ([mut ox, mut oy], [mut px, mut py]) = ([a * e2, 0.0], [x, y]);
        for _ in 0..100 {
            // the ellipse is cut by the line from the point to its center of curvature, which is then improved
            let (dx, dy) = (x - ox, y - oy);
            let alpha = b2 * dx * dx + a2 * dy * dy;
            let beta = b2 * ox * dx + a2 * oy * dy;
            let gamma = b2 * ox * ox + a2 * oy * oy - a2 * b2;
            let root = linear_combination([beta, -alpha], [beta, gamma]).sqrt();
            let ratio = if beta <= 0.0 { (root - beta) / alpha } else { -gamma / (root + beta) };
            let (old_x, old_y) = (px, py);
            (px, py) = (ox + ratio * dx, oy + ratio * dy);
            (ox, oy) = (fx * px * px * px, fy * py * py * py);
            let (dx, dy) = (px - old_x, py - old_y);
            // also ends when they are not numbers
            if !matches!((dx * dx + dy * dy).partial_cmp(&(THRESHOLD * THRESHOLD * a2)), Some(std::cmp::Ordering::Greater)) { break; }
        }
        [px.copysign(p[0]), py]
    }

    /// Center of curvature at the point of the ellipse closest to `p`.
    pub fn center_of_curvature(&self, p: Plane) -> Plane {
        let ([x, y], [fx, fy]) = (self.project(p), self.evolute());
        [fx * x * x * x, fy * y * y * y]
    }

    /// Position, velocity and acceleration of the point of the ellipse closest to a moving point.
    pub fn project_moving(&self, [p, v, a]: [Vector3; 3]) -> [Vector3; 3] {
        let (a2, b2) = (self.a * self.a, self.b * self.b);
        let flat = self.to_plane(p);
        let e = self.project(flat);
        let (fx, fy) = (-a2 * e[1], b2 * e[0]);
        let f2 = fx * fx + fy * fy;
        let tangent = [fx / f2.sqrt(), fy / f2.sqrt()];
        let normal = [-tangent[1], tangent[0]];
        let factors = self.evolute();
        let [ex, ey] = [factors[0] * (e[0] * e[0]), factors[1] * (e[1] * e[1])];
        let center = [ex * e[0], ey * e[1]];
        // distances of the projection and of the point from the center of curvature
        let (rho, d) = (hypot(e[0] - center[0], e[1] - center[1]), hypot(flat[0] - center[0], flat[1] - center[1]));
        let ratio = rho / d;
        let velocity = self.components(v);
        let (along, across) = (dot(velocity, tangent), dot(velocity, normal));
        let speed = ratio * along;
        let moved = tangent.map(|t| speed * t);
        let turning = a2 * b2 * (e[0] * moved[1] - e[1] * moved[0]) / f2;
        let tangent_rate = normal.map(|n| turning * n);
        let center_rate = [3.0 * ex * speed * tangent[0], 3.0 * ey * speed * tangent[1]];
        let sideways = center_rate[0] * tangent[1] - center_rate[1] * tangent[0];
        let ratio_rate = ((rho - d) * sideways - rho * -across) / (d * d);
        let acceleration = ratio * (dot(self.components(a), tangent) + dot(velocity, tangent_rate)) + ratio_rate * along;
        let bent = [0, 1].map(|i| acceleration * tangent[i] + speed * tangent_rate[i]);
        let back = |w: Plane| Vector3::combine(w, [self.u, self.v]);
        [self.to_space(e), back(moved), back(bent)]
    }
}
