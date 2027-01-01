//! The ellipsoid for points and lines with derivatives, as the methods of Orekit's `OneAxisEllipsoid`, `Ellipsoid`, `FieldGeodeticPoint` and `FieldEllipse`.
//!
//! What is given in another frame takes its change `to_body` to the frame of the ellipsoid; without one it is given in the latter.
use super::{Ellipsoid, Geodetic, Triaxial};
use crate::coordinates::{FieldPlace, Triple};
use crate::errors::{Error, Hipparchus, Orekit};
use crate::frames::dual::{exponent, Timed};
use crate::frames::FieldStaticTransform;
use crate::math::field_line::FieldLine;
use crate::math::roots::solve;
use crate::math::scalar::Scalar;
use crate::orbits::field::normalize_angle;
use std::f64::consts::{FRAC_PI_2, PI};

/// Geodetic coordinates (rad, m) with derivatives.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FieldGeodetic<T> { pub latitude: T, pub longitude: T, pub altitude: T }

impl<T: Scalar> FieldGeodetic<T> {
    /// Any angles, brought to the usual ranges.
    pub fn normalized(latitude: T, longitude: T, altitude: T) -> Self {
        let (zero, pi) = (T::ZERO, T::from(PI));
        let p = Self { latitude: normalize_angle(latitude, T::from(FRAC_PI_2)), longitude: normalize_angle(longitude, zero), altitude };
        // beyond the pole; a latitude that is not a number is not
        if p.latitude.value() > FRAC_PI_2 { Self { latitude: pi - p.latitude, longitude: normalize_angle(longitude + pi, zero), altitude } } else { p }
    }

    /// Without derivatives. The angles are brought to the usual ranges once more, as in Orekit.
    pub fn fixed(p: &Geodetic) -> Self { Self::normalized(T::from(p.latitude), T::from(p.longitude), T::from(p.altitude)) }
    pub fn plain(&self) -> Geodetic { Geodetic::normalized(self.latitude.value(), self.longitude.value(), self.altitude.value()) }

    /// The local vertical, in the frame of the ellipsoid.
    pub fn zenith(&self) -> Triple<T> { Triple::from_angles(self.longitude, self.latitude) }

    pub fn east(&self) -> Triple<T> { let (s, c) = Timed::sin_cos(self.longitude); Triple([-s, c, T::ZERO]) }

    pub fn north(&self) -> Triple<T> {
        let ((s, c), (sl, cl)) = (Timed::sin_cos(self.latitude), Timed::sin_cos(self.longitude));
        Triple([-(cl * s), -(sl * s), c])
    }
}

/// An ellipse with its semi axes `a` along `u` and `b` along `v`, two orthogonal unit vectors.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FieldEllipse<T> { pub center: Triple<T>, pub u: Triple<T>, pub v: Triple<T>, pub a: T, pub b: T }

/// The sign of a number with derivatives.
fn signed<T: Scalar>(x: T, sign: T) -> T { Timed::copysign(x, sign.value()) }

fn dot<T: Scalar>([x, y]: [T; 2], [u, v]: [T; 2]) -> T { T::combine([x, y], [u, v]) }

impl<T: Scalar> FieldEllipse<T> {
    pub fn to_space(&self, [x, y]: [T; 2]) -> Triple<T> { Triple::sum([T::ONE, x, y], [self.center, self.u, self.v]) }
    pub fn to_plane(&self, p: Triple<T>) -> [T; 2] { self.components(p - self.center) }
    fn components(&self, d: Triple<T>) -> [T; 2] { [d.dot(self.u), d.dot(self.v)] }

    /// The point whose angle on the circle around the ellipse is `theta`.
    pub fn at(&self, theta: T) -> Triple<T> { let (s, c) = Timed::sin_cos(theta); self.to_space([self.a * c, self.b * s]) }

    /// Factors of the evolute, the curve of the centers of curvature.
    fn evolute(&self) -> [T; 2] {
        let (a2, b2) = (self.a.square(), self.b.square());
        [(a2 - b2) / a2.square(), (b2 - a2) / b2.square()]
    }

    /// The point of the ellipse closest to `p`.
    pub fn project(&self, p: [T; 2]) -> [T; 2] {
        const THRESHOLD: f64 = 1.0e-12;
        let Self { a, b, .. } = *self;
        let (a2, b2, g) = (a.square(), b.square(), b / a);
        let e2 = -(g * g) + 1.0;
        let (x, y) = (p[0].abs(), p[1]);
        if x.value() <= THRESHOLD * y.value().abs() {
            // almost on the minor axis: the circle around the cusp of the evolute replaces the ellipse
            let cusp = signed(a * e2 / g, -y);
            let dy = y - cusp;
            let ratio = a2 / b / dy.hypot(x);
            return [signed(ratio * x, p[0]), cusp + ratio * dy];
        }
        if y.value().abs() <= THRESHOLD * x.value() {
            let cusp = a * e2;
            let dx = x - cusp;
            if dx.value() >= 0.0 {
                let ratio = b2 / a / y.hypot(dx);
                return [signed(cusp + ratio * dx, p[0]), ratio * y];
            }
            // between the cusps
            let close = x / e2;
            return [signed(close, p[0]), signed(g * (a2 - close * close).sqrt(), y)];
        }
        let [fx, fy] = self.evolute();
        let ([mut ox, mut oy], [mut px, mut py]) = ([a * e2, T::ZERO], [x, y]);
        let threshold = THRESHOLD * THRESHOLD * a2.value();
        for _ in 0..100 {
            // the ellipse is cut by the line from the point to its center of curvature, which is then improved
            let (dx, dy) = (x - ox, y - oy);
            let alpha = b2 * dx * dx + a2 * dy * dy;
            let beta = b2 * ox * dx + a2 * oy * dy;
            let gamma = b2 * ox * ox + a2 * oy * oy - a2 * b2;
            let delta = T::combine([beta, -alpha], [beta, gamma]);
            let ratio = if beta.value() <= 0.0 { (delta.sqrt() - beta) / alpha } else { -gamma / (delta.sqrt() + beta) };
            let old = [px, py];
            (px, py) = (ox + ratio * dx, oy + ratio * dy);
            (ox, oy) = (fx * px * px * px, fy * py * py * py);
            let (dx, dy) = ((px - old[0]).value(), (py - old[1]).value());
            // not a number counts as done
            if !(dx * dx + dy * dy > threshold) { break; }
        }
        [signed(px, p[0]), py]
    }

    /// The point closest to a moving one, with its velocity and acceleration.
    pub fn project_moving(&self, place: &FieldPlace<T>) -> FieldPlace<T> {
        let (a2, b2) = (self.a.square(), self.b.square());
        let p = self.to_plane(place.position);
        let e = self.project(p);
        let (fx, fy) = (-a2 * e[1], b2 * e[0]);
        let f2 = fx.square() + fy.square();
        let f = f2.sqrt();
        let tangent = [fx / f, fy / f];
        let normal = [-tangent[1], tangent[0]];
        // the center of curvature
        let factors = self.evolute();
        let [ex, ey] = [0, 1].map(|i| factors[i] * (e[i] * e[i]));
        let omega = [ex * e[0], ey * e[1]];
        let rho = (e[0] - omega[0]).hypot(e[1] - omega[1]);
        let d = (p[0] - omega[0]).hypot(p[1] - omega[1]);
        let ratio = rho / d;
        let speed = self.components(place.velocity);
        let (along, across) = (dot(speed, tangent), dot(speed, normal));
        let ground = ratio * along;
        let velocity = tangent.map(|t| ground * t);
        let turning = a2 * b2 * (e[0] * velocity[1] - e[1] * velocity[0]) / f2;
        let tangent_rate = normal.map(|n| turning * n);
        // it moves too, and so the ratio changes
        let [ox, oy] = [ex * ground * tangent[0] * 3.0, ey * ground * tangent[1] * 3.0];
        let z = ox * tangent[1] - oy * tangent[0];
        let ratio_rate = ((rho - d) * z - rho * -across) / (d * d);
        let push = self.components(place.acceleration);
        let faster = ratio * (dot(push, tangent) + dot(speed, tangent_rate)) + ratio_rate * along;
        let acceleration = [0, 1].map(|i| T::combine([faster, ground], [tangent[i], tangent_rate[i]]));
        let space = |[x, y]: [T; 2]| Triple::sum([x, y], [self.u, self.v]);
        FieldPlace { position: self.to_space(e), velocity: space(velocity), acceleration: space(acceleration) }
    }

    /// The center of curvature at the point of the ellipse closest to `p`.
    pub fn center_of_curvature(&self, p: [T; 2]) -> [T; 2] {
        let (e, f) = (self.project(p), self.evolute());
        [0, 1].map(|i| f[i] * e[i] * e[i] * e[i])
    }
}

impl Triaxial {
    fn field_scaled<T: Scalar>(&self, Triple([x, y, z]): Triple<T>) -> [T; 3] { [x / self.a, y / self.b, z / self.c] }

    /// See [`Triaxial::is_inside`].
    pub fn field_is_inside<T: Scalar>(&self, p: Triple<T>) -> bool { let [x, y, z] = self.field_scaled(p); (x * x + y * y + z * z - 1.0).value() <= 0.0 }

    /// Section with the plane through `point`, see [`Triaxial::plane_section`].
    pub fn field_plane_section<T: Scalar>(&self, point: Triple<T>, normal: Triple<T>) -> Result<Option<FieldEllipse<T>>, Error> {
        if !(normal.norm().value() >= f64::MIN_POSITIVE) && !normal.norm().value().is_nan() { return Err(Hipparchus::ZeroNorm.into()); }
        let u = normal.orthogonal();
        let v = normal.cross(u).unit()?;
        let [su, sv, sp] = [u, v, point].map(|w| self.field_scaled(w));
        let square = |[x, y, z]: [T; 3]| x * x + y * y + z * z;
        let (alpha, beta) = (square(su), square(sv));
        let [gamma, delta, epsilon] = [(su, sv), (sp, su), (sp, sv)].map(|(a, b)| T::combine3(a, b));
        let zeta = T::sum::<false>(&[(sp[0], sp[0]), (sp[1], sp[1]), (sp[2], sp[2]), (T::ONE, -T::ONE)]);
        // turn to the principal axes
        let tangent = if gamma.value().abs() < f64::MIN_POSITIVE { T::ZERO } else {
            let d = beta - alpha;
            let root = (d * d + gamma * gamma * 4.0).sqrt();
            gamma * -2.0 / if d.value() >= 0.0 { d + root } else { d - root }
        };
        let tan2 = tangent * tangent;
        let cos2 = (tan2 + 1.0).inverse();
        let (sin2, both, cos) = (tan2 * cos2, tangent * cos2, cos2.sqrt());
        let sin = tangent * cos;
        // move to the center
        let inverse = T::combine([gamma, -alpha], [gamma, beta]).inverse();
        let t = T::combine([beta, -gamma], [delta, epsilon]) * inverse;
        let n = T::combine([alpha, -gamma], [epsilon, delta]) * inverse;
        let cross = gamma * both * 2.0;
        let first = alpha * cos2 + beta * sin2 + cross;
        let second = alpha * sin2 + beta * cos2 - cross;
        let constant = -((alpha * t + (gamma * n + delta) * 2.0) * t + (beta * n + epsilon * 2.0) * n + zeta);
        let (l, m) = ((constant / first).sqrt(), (constant / second).sqrt());
        if (l + m).value().is_nan() { return Ok(None); }
        let axis = |a: T, b: T| Triple::sum([a, b], [u, v]);
        let center = Triple::sum([T::ONE, t, n], [point, u, v]);
        Ok(Some(if (l - m).value() > 0.0 { FieldEllipse { center, u: axis(cos, sin), v: axis(-sin, cos), a: l, b: m } }
            else { FieldEllipse { center, u: axis(sin, -cos), v: axis(cos, sin), a: m, b: l } }))
    }

    /// The point of the limb seen by `observer` that lies towards `outside`. An error for an observer inside.
    pub fn field_limb<T: Scalar>(&self, observer: Triple<T>, outside: Triple<T>) -> Result<Triple<T>, Error> {
        if self.field_is_inside(observer) { return Err(Orekit::PointInsideEllipsoid.into()); }
        let section = self.field_plane_section(Triple::ZERO, observer.cross(outside))?.ok_or_else(|| Error::unchecked("a limb seen from a place that is no number"))?;
        // both tangents from the observer, on the unit circle
        let [x, y] = section.to_plane(observer);
        let (x, y) = (x / section.a, y / section.b);
        let (x2, y2) = (x * x, y * y);
        let (alpha, gamma) = (y2 + x2, -y2 + 1.0);
        let root = (alpha - 1.0).sqrt();
        let (size, turned) = (y.abs() * root, signed(root, y));
        let tangents = if x.value() > 0.0 {
            let s = x + size;
            [[s / alpha, (y - x * turned) / alpha], [gamma / s, (x * y + turned) / s]]
        } else {
            let s = x - size;
            [[gamma / s, (x * y - turned) / s], [s / alpha, (y + x * turned) / alpha]]
        };
        let [p, q] = tangents.map(|[x, y]| section.to_space([section.a * x, section.b * y]));
        Ok(if ((p - outside).norm() - (q - outside).norm()).value() <= 0.0 { p } else { q })
    }
}

impl Ellipsoid {
    /// The square of the eccentricity, the ratio of the axes and its square.
    fn ratios(&self) -> (f64, f64, f64) { let g = 1.0 - self.flattening; (self.flattening * (2.0 - self.flattening), g, g * g) }

    /// The point at geodetic coordinates, in the frame of the ellipsoid.
    pub fn field_position<T: Scalar>(&self, p: &FieldGeodetic<T>) -> Triple<T> {
        let (e2, _, g2) = self.ratios();
        let ((sl, cl), (sp, cp)) = (Timed::sin_cos(p.longitude), Timed::sin_cos(p.latitude));
        let n = (-(sp * sp * e2 - 1.0)).sqrt().inverse() * self.radius;
        let r = (n + p.altitude) * cp;
        Triple([r * cl, r * sl, sp * (p.altitude + n * g2)])
    }

    /// Geodetic coordinates of a point in the frame of the ellipsoid.
    pub fn field_geodetic<T: Scalar>(&self, p: Triple<T>) -> FieldGeodetic<T> {
        const THRESHOLD: f64 = 1.0e-4;
        let (e2, g, g2) = self.ratios();
        let (a, a2) = (self.radius, self.radius * self.radius);
        let Triple([x, y, z]) = p;
        let r = (x * x + y * y).sqrt();
        let longitude = y.atan2(x);
        let (latitude, altitude) = if r.value() <= THRESHOLD * z.value().abs() {
            // near the polar axis
            let osculating = a2 / self.polar_radius();
            let dz = z - (a * e2 / g).copysign(-z.value());
            (signed(-(r / dz.abs()).atan() + T::from(PI * 0.5), dz), dz.hypot(r) - osculating)
        } else if z.value().abs() <= THRESHOLD * r.value() {
            // near the equator
            let osculating = a2 * g2 / a;
            let dr = r - a * e2;
            if dr.value() >= 0.0 {
                (if dr.value() == 0.0 { T::ZERO } else { (z / dr).atan() }, dr.hypot(z) - osculating)
            } else {
                let close = r / e2;
                let z_close = signed((-(close * close) + a2).sqrt() * g, z);
                (((z_close - z) / (close - r)).atan(), -(r - close).hypot(z - z_close))
            }
        } else { self.field_iterate(r, z) };
        FieldGeodetic::normalized(latitude, longitude, altitude)
    }

    /// Fukushima's iteration, see [`Ellipsoid::geodetic`].
    fn field_iterate<T: Scalar>(&self, r: T, z: T) -> (T, T) {
        let ((e2, g, _), a) = (self.ratios(), self.radius);
        let (accuracy, c) = (1.0e-14 * a, a * e2);
        let abs_z = z.abs();
        let zc = abs_z * g;
        let (mut sn, mut cn) = (abs_z, r * g);
        let (mut sn2, mut cn2) = (sn * sn, cn * cn);
        let mut an2 = cn2 + sn2;
        let mut an = an2.sqrt();
        let (mut phi, mut h) = (T::from(f64::INFINITY), T::from(f64::INFINITY));
        for _ in 0..1000 {
            let (old_sn, old_cn, old_phi, old_h) = (sn, cn, phi, h);
            let an3 = an2 * an;
            let csncn = sn * cn * c;
            let bn = csncn * 1.5 * ((r * sn - zc * cn) * an - csncn);
            sn = (zc * an3 + sn2 * sn * c) * an3 - bn * sn;
            cn = (r * an3 - cn2 * cn * c) * an3 - bn * cn;
            let too_far = |sn: T, cn: T| sn.value() * old_sn.value() < 0.0 || cn.value() < 0.0;
            if too_far(sn, cn) {
                while too_far(sn, cn) { (sn, cn) = ((sn + old_sn) * 0.5, (cn + old_cn) * 0.5); }
                continue;
            }
            // rescale to keep the products in range
            let e = (exponent(sn.value()) + exponent(cn.value())) / 2;
            (sn, cn) = (sn.scalb(-e), cn.scalb(-e));
            (sn2, cn2) = (sn.square(), cn.square());
            an2 = cn2 + sn2;
            an = an2.sqrt();
            let cc = cn * g;
            h = (r * cc + abs_z * sn - an * (a * g)) / (an2 - cn2 * e2).sqrt();
            if (old_h.value() - h.value()).abs() < accuracy {
                phi = signed((sn / cc).atan(), z);
                if (old_phi.value() - phi.value()).abs() < 1.0e-15 { break; }
            }
        }
        if phi.value().is_infinite() { phi = signed((sn / (cn * g)).atan(), z); }
        (phi, h)
    }

    /// Where a line meets the ellipsoid, in the frame of the latter: the point nearest to `close`, or `None` if it passes by.
    pub fn field_intersection<T: Scalar>(&self, line: &FieldLine<T>, close: Triple<T>, to_body: Option<&FieldStaticTransform<T>>) -> Option<Triple<T>> {
        // Orekit makes the line anew also in the same frame
        let line = match to_body { Some(change) => change.line(line), None => FieldLine::through(line.origin, line.at_fixed(1.0e6)) }.ok()?;
        let (e2, _, g2) = self.ratios();
        let (Triple([x, y, z]), Triple([dx, dy, dz])) = (line.origin, line.direction);
        // the abscissas k solve a k^2 - 2 b k + c = 0
        let a = -((dx.square() + dy.square()) * e2 - 1.0);
        let b = -((x * dx + y * dy) * g2 + z * dz);
        let c = (x.square() + y.square() - self.radius * self.radius) * g2 + z.square();
        let (b2, ac) = (b.square(), a * c);
        if b2.value() < ac.value() { return None; }
        let s = (b2 - ac).sqrt();
        let first = if b.value() < 0.0 { (b - s) / a } else { c / (b + s) };
        let second = c / (a * first);
        let wanted = line.abscissa(to_body.map_or(close, |t| t.position(close))).value();
        Some(line.at(if (first.value() - wanted).abs() < (second.value() - wanted).abs() { first } else { second }))
    }

    /// Geodetic coordinates of a point that lies on the ellipsoid, as that of [`Ellipsoid::field_intersection`].
    pub fn field_on_surface<T: Scalar>(&self, Triple([x, y, z]): Triple<T>) -> FieldGeodetic<T> {
        FieldGeodetic::normalized(z.atan2((x * x + y * y).sqrt() * self.ratios().2), y.atan2(x), T::ZERO)
    }

    /// The lowest point of the segment between two points in the frame of the ellipsoid. An error if the search fails.
    pub fn field_lowest_between<T: Scalar>(&self, from: Triple<T>, to: Triple<T>) -> Result<FieldGeodetic<T>, Error> {
        let delta = to - from;
        let at = |k: f64| self.field_geodetic(Triple::sum_of([1.0 - k, k], [from, to]));
        let climb = |p: &FieldGeodetic<T>| delta.dot(p.zenith()).value();
        let first = at(0.0);
        if climb(&first) >= 0.0 { return Ok(first); }
        let last = at(1.0);
        if climb(&last) <= 0.0 { return Ok(last); }
        solve(|k| climb(&at(k)), 0.0, 1.0, 1e-14, 1000).map(at).ok_or_else(|| super::lines::not_between([0.0, 1.0], climb(&first), climb(&last)))
    }

    /// The point of a line at an altitude, on the same side as `close`, in the frame of the line. An error if the line never gets there.
    pub fn field_at_altitude<T: Scalar>(&self, line: &FieldLine<T>, altitude: T, close: Triple<T>, to_body: Option<&FieldStaticTransform<T>>) -> Result<Triple<T>, Error> {
        let r = altitude + self.radius;
        let delta = r * r - line.origin.norm_sq();
        if delta.value() < 0.0 { return Err(Error::new(Orekit::LineNeverCrossesAltitude, [altitude.value().into()])); }
        let mut k = signed(delta.sqrt(), line.abscissa(close));
        let direction = to_body.map_or(line.direction, |t| t.vector(line.direction));
        for _ in 0..100 {
            let p = line.at(k);
            let ground = self.field_geodetic(to_body.map_or(p, |t| t.position(p)));
            let missing = altitude - ground.altitude;
            if missing.value().abs() <= 1.0e-6 { return Ok(p); }
            k = k + missing / ground.zenith().dot(direction);
        }
        Err(Hipparchus::ConvergenceFailed.into())
    }

    /// The latitude on a map that keeps angles, see [`Ellipsoid::isometric_latitude`].
    pub fn field_isometric_latitude<T: Scalar>(&self, latitude: T) -> T {
        if latitude.value().abs() <= 1.0e-12 { return T::ZERO; }
        let e = T::from(self.ratios().0.sqrt());
        let part = e * Scalar::sin(latitude);
        (T::from(PI) / 4.0 + latitude / 2.0).tan().log() + e / 2.0 * ((T::ONE - part) / (T::ONE + part)).log()
    }

    /// The azimuth of the line of constant azimuth from one point to another, from 0 to a whole turn.
    pub fn field_azimuth<T: Scalar>(&self, from: &FieldGeodetic<T>, to: &FieldGeodetic<T>) -> T {
        let turned = normalize_angle(to.longitude - from.longitude, T::ZERO);
        let azimuth = turned.atan2(self.field_isometric_latitude(to.latitude) - self.field_isometric_latitude(from.latitude));
        if azimuth.value() < 0.0 { azimuth + T::from(PI) * T::from(2.0) } else { azimuth }
    }
}
