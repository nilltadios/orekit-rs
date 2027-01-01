//! Ellipsoids with three different axes, their plane sections and their limb.
use super::{Ellipse, Ellipsoid};
use crate::errors::{Error, Hipparchus, Orekit};
use crate::math::vector::linear_combination;
use crate::math::Vector3;

/// Semi axes along x, y and z.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Triaxial { pub a: f64, pub b: f64, pub c: f64 }

impl From<Ellipsoid> for Triaxial {
    fn from(e: Ellipsoid) -> Self { Self { a: e.radius, b: e.radius, c: e.polar_radius() } }
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 { linear_combination(a, b) }

impl Triaxial {
    fn scaled(&self, p: Vector3) -> [f64; 3] { [p.x / self.a, p.y / self.b, p.z / self.c] }

    /// Whether a point is inside or on the surface.
    pub fn is_inside(&self, p: Vector3) -> bool { let [x, y, z] = self.scaled(p); x * x + y * y + z * z <= 1.0 }

    /// Section with the plane through `point`, `None` if they do not meet. An error for a normal of zero.
    pub fn plane_section(&self, point: Vector3, normal: Vector3) -> Result<Option<Ellipse>, Error> {
        if normal.norm() == 0.0 { return Err(Hipparchus::ZeroNorm.into()); }
        // the points p + t u + n v of the plane that lie on the ellipsoid solve
        // alpha t^2 + beta n^2 + 2 gamma t n + 2 delta t + 2 epsilon n + zeta = 0
        let u = normal.orthogonal();
        let v = normal.cross(u).normalize();
        let [su, sv, sp] = [u, v, point].map(|w| self.scaled(w));
        let square = |[x, y, z]: [f64; 3]| x * x + y * y + z * z;
        let (alpha, beta) = (square(su), square(sv));
        let (gamma, delta, epsilon) = (dot(su, sv), dot(sp, su), dot(sp, sv));
        let zeta = linear_combination([sp[0], sp[1], sp[2], 1.0], [sp[0], sp[1], sp[2], -1.0]);
        // turn to the principal axes
        let tangent = if gamma.abs() < f64::MIN_POSITIVE { 0.0 } else {
            let d = beta - alpha;
            let root = (d * d + 4.0 * gamma * gamma).sqrt();
            -2.0 * gamma / if d >= 0.0 { d + root } else { d - root }
        };
        let tan2 = tangent * tangent;
        let cos2 = 1.0 / (1.0 + tan2);
        let (sin2, both, cos) = (tan2 * cos2, tangent * cos2, cos2.sqrt());
        let sin = tangent * cos;
        // move to the center
        let denominator = linear_combination([gamma, -alpha], [gamma, beta]);
        let t = linear_combination([beta, -gamma], [delta, epsilon]) / denominator;
        let n = linear_combination([alpha, -gamma], [epsilon, delta]) / denominator;
        let cross = 2.0 * gamma * both;
        let first = alpha * cos2 + beta * sin2 + cross;
        let second = alpha * sin2 + beta * cos2 - cross;
        let constant = (alpha * t + 2.0 * (gamma * n + delta)) * t + (beta * n + 2.0 * epsilon) * n + zeta;
        let (l, m) = ((-constant / first).sqrt(), (-constant / second).sqrt());
        if (l + m).is_nan() { return Ok(None); }
        let axis = |a: f64, b: f64| Vector3::combine([a, b], [u, v]);
        let center = Vector3::combine([1.0, t, n], [point, u, v]);
        Ok(Some(if l > m { Ellipse { center, u: axis(cos, sin), v: axis(-sin, cos), a: l, b: m } }
            else { Ellipse { center, u: axis(sin, -cos), v: axis(cos, sin), a: m, b: l } }))
    }

    /// The point of the limb seen by `observer` that lies towards `outside`. An error for an observer inside.
    pub fn limb(&self, observer: Vector3, outside: Vector3) -> Result<Vector3, Error> {
        if self.is_inside(observer) { return Err(Orekit::PointInsideEllipsoid.into()); }
        let section = self.plane_section(Vector3::ZERO, observer.cross(outside))?.ok_or_else(|| Error::unchecked("a limb seen from a place that is no number"))?;
        // both tangents from the observer, on the unit circle
        let [x, y] = section.to_plane(observer);
        let (x, y) = (x / section.a, y / section.b);
        let alpha = y * y + x * x;
        let gamma = 1.0 - y * y;
        let root = (alpha - 1.0).sqrt();
        let (size, signed) = (y.abs() * root, root.copysign(y));
        let tangents = if x > 0.0 {
            let s = x + size;
            [[s / alpha, (y - x * signed) / alpha], [gamma / s, (x * y + signed) / s]]
        } else {
            let s = x - size;
            [[gamma / s, (x * y - signed) / s], [s / alpha, (y + x * signed) / alpha]]
        };
        let [p, q] = tangents.map(|[x, y]| section.to_space([section.a * x, section.b * y]));
        Ok(if p.distance(outside) <= q.distance(outside) { p } else { q })
    }
}
