//! Probability that two satellites collide while they pass each other quickly, so that their relative motion is a straight line: the methods of
//! Orekit's `ssa.collision.shorttermencounter.probability.twod`.
pub mod field;

use crate::ccsds::{Cdm, Object, Value};
use crate::covariance::{convert, Place, Representation};
use crate::frames::{Earth, EarthFrame, ItrfVersion, Spin, Transform};
use crate::lof::{Axes, Lof};
use crate::math::fast::{atan, exp, log, log10, pow, sin_cos};
use crate::math::matrix::{solve_by_lu, transform_covariance, Matrix6};
use crate::math::special::erf;
use crate::math::vector::linear_combination;
use crate::math::{Rotation, Vector3};
use crate::propagation::Variables;
use crate::time::Epoch;
use std::f64::consts::{E, FRAC_PI_2, PI, TAU};

/// Covariances (m^2) up to this size are taken for zero, see [`Passage::encounter`].
pub const ZERO: f64 = 1e-15;

/// Attraction of the Earth in WGS84. It does not change anything for states and covariances in inertial axes.
const EARTH_MU: f64 = 3.986004418e14;

/// One of the satellites when they are closest.
#[derive(Clone, Copy, Debug)]
pub struct Satellite<'a> { pub place: Place, pub covariance: &'a Matrix6, pub about: Representation }

/// Axes in the plane of the collision, which is at right angles to the relative velocity.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Plane {
    /// The second satellite is on the x axis (`DefaultEncounterLOF`).
    Default,
    /// x is at right angles to both velocities (`ValsecchiEncounterFrame`).
    Valsecchi,
}

/// An encounter in the plane of the collision, along the principal axes of the combined covariance: position of the second satellite as
/// seen from the first (m), standard deviations of it (m), and the sum of the radii of both (m).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Encounter { pub x: f64, pub y: f64, pub sigma_x: f64, pub sigma_y: f64, pub radius: f64 }

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Method {
    /// Simpson's rule for one integral of the error function.
    Alfano2005,
    /// Constant density over the disk.
    Alfriend1999,
    /// The largest value that the former can have for any size of the covariance.
    Alfriend1999Max,
    Chan1997,
    /// Series with bounds, by Serra and others.
    Laas2015,
    /// Integral along the edge of the disk.
    Patera2005,
}

/// The limits are zero for methods that give none.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Probability { pub value: f64, pub lower: f64, pub upper: f64 }

/// Two satellites that pass each other, in axes of which two span the plane of the collision.
#[derive(Clone, Copy, Debug)]
pub struct Passage {
    /// `None` if the covariances cannot be used.
    view: Option<View>,
    relative: Place,
    projection: [[f64; 3]; 2],
}

/// From the local orbital frame of the first satellite to axes of which two span the plane, and the numbers of these two and of the third.
#[derive(Clone, Copy, Debug)]
struct Turn { change: Transform, axes: [usize; 3] }

const TNW: Lof = Lof { axes: Axes::Tnw, inertial: true };

impl Turn {
    fn new(mu: f64, a: &Place, b: &Place, relative: &Place, plane: Plane) -> Self {
        let (dp, dv) = (relative.position, relative.velocity);
        let rotation = match plane {
            Plane::Default => {
                let z = dv.normalize();
                Rotation::aligning([z.cross(dp), z], [Vector3::PLUS_J, Vector3::PLUS_K])
            }
            Plane::Valsecchi => Rotation::aligning([a.velocity.cross(b.velocity).normalize(), dv.normalize()], [Vector3::PLUS_I, Vector3::PLUS_J]),
        };
        let to_plane = Transform { translation: -a.position, velocity: Vector3::ZERO, spin: Spin { rotation, rate: Vector3::ZERO } };
        Self { change: a.transform(TNW, mu).inverse().then(&to_plane), axes: match plane { Plane::Default => [0, 1, 2], Plane::Valsecchi => [0, 2, 1] } }
    }

    fn projection(&self, mu: f64, a: &Place) -> [[f64; 3]; 2] {
        let m = a.transform(Lof { inertial: false, ..TNW }, mu).then(&self.change).spin.rotation.matrix();
        [m[self.axes[0]], m[self.axes[1]]].map(|row| row.map(|v| 0.0 + v))
    }
}

/// How the first satellite sees the second one.
#[derive(Clone, Copy, Debug)]
struct View {
    /// Covariance of the relative position, with the two axes of the plane first.
    covariance: [[f64; 3]; 3],
    /// Position of the second satellite in the plane.
    seen: [f64; 2],
}

impl View {
    fn new(mu: f64, [first, second]: [Satellite; 2], Turn { change, axes }: &Turn) -> Option<Self> {
        const CARTESIAN: Representation = Representation::Inertial(Variables::Cartesian);
        let a = &first.place;
        // Orekit takes a covariance in the inertial frame of the orbits as Cartesian even if it is about elements (F91 in
        // docs/UPSTREAM-FINDINGS.md)
        let inertial = match second.about {
            Representation::Inertial(_) => *second.covariance,
            about => convert(second.covariance, &second.place, mu, about, CARTESIAN)?,
        };
        let [mut combined, other] = [convert(first.covariance, a, mu, first.about, Representation::Local(TNW))?, convert(&inertial, a, mu, CARTESIAN, Representation::Local(TNW))?];
        for (c, o) in combined.as_flattened_mut().iter_mut().zip(other.as_flattened()) { *c += o; }

        let combined = transform_covariance(&change.jacobian(), &combined);
        let seen = change.position(a.transform(Lof { inertial: false, ..TNW }, mu).position(second.place.position));
        let seen = [seen.x, seen.y, seen.z];
        Some(Self { covariance: axes.map(|i| axes.map(|j| combined[i][j])), seen: [seen[axes[0]], seen[axes[1]]] })
    }
}

impl Passage {
    /// Both satellites are in one inertial frame, `mu` is the attraction of the central body. Only the distance is known if the covariances cannot be used.
    pub fn new(mu: f64, satellites: [Satellite; 2], plane: Plane) -> Self {
        let [a, b] = satellites.map(|s| s.place);
        let relative = Place { position: b.position - a.position, velocity: b.velocity - a.velocity, acceleration: Vector3::ZERO };
        let turn = Turn::new(mu, &a, &b, &relative, plane);
        Self { view: View::new(mu, satellites, &turn), relative, projection: turn.projection(mu, &a) }
    }

    /// Takes vectors in the inertial frame of the satellites to the plane, without a turn to the principal axes.
    pub fn projection(&self) -> [[f64; 3]; 2] { self.projection }

    /// The encounter along the principal axes, for satellites with this sum of radii (m). The axes are not turned if the covariance between those of the plane is up to `zero`.
    pub fn encounter(&self, radius: f64, zero: f64) -> Option<Encounter> {
        let ([x, y], [small, large]) = self.principal(zero)?;
        Some(Encounter { x, y, sigma_x: small.sqrt(), sigma_y: large.sqrt(), radius })
    }

    /// Square of the Mahalanobis distance of both satellites. `None` for variances below 1e-11 m^2.
    pub fn squared_distance(&self, zero: f64) -> Option<f64> {
        let (seen, variances) = self.principal(zero)?;
        mahalanobis(seen, variances)
    }

    /// Position and variances along the principal axes.
    fn principal(&self, zero: f64) -> Option<([f64; 2], [f64; 2])> {
        let View { covariance: [[a, cross, _], [other, b, _], _], seen: [x, y] } = self.view?;
        let angle = if cross.abs() > zero {
            let r = (b - a) / (2.0 * cross);
            let correlation = cross / (a * b).sqrt();
            let sign = if correlation == 0.0 { 0.0 } else { correlation.signum() };
            atan(r - sign * (1.0 + pow(r, 2.0)).sqrt())
        } else if a - b > 0.0 { FRAC_PI_2 } else { 0.0 };
        let (s, c) = sin_cos(angle);
        Some(([0.0 + c * x + s * y, 0.0 + -s * x + c * y], eigenvalues([[a, cross], [other, b]])?))
    }

    /// Distance of the satellites (m).
    pub fn miss_distance(&self) -> f64 { self.relative.position.norm() }

    /// How long the encounter lasts (s), by Coppola: the time that the error of the relative position (at 5.864 of [`std::f64::consts::SQRT_2`] standard deviations) and
    /// the disk of the collision, with this radius (m), need to pass through the plane. `None` if the variances in the plane are below 1e-11 m^2 or the covariances cannot be used.
    pub fn duration(&self, radius: f64) -> Option<f64> {
        const REACH: f64 = 5.864;
        let c = &self.view?.covariance;
        let cross = [c[0][2], c[1][2]];
        // the columns of the inverse
        let [first, second] = [[1.0, 0.0], [0.0, 1.0]].map(|mut unit| {
            let mut plane = [c[0][..2].to_vec(), c[1][..2].to_vec()];
            (solve_by_lu(&mut plane, &mut unit) && plane[0][0].abs() >= SINGULAR && plane[1][1].abs() >= SINGULAR).then_some(unit)
        });
        let dot = |a: [f64; 2], b: [f64; 2]| a[0] * b[0] + a[1] * b[1];
        let slope = [dot(cross, first?), dot(cross, second?)];
        let steep = dot(slope, slope);
        let sigma = (c[2][2] - dot(slope, cross)).sqrt();
        Some((2.0 * 2f64.sqrt() * REACH * sigma + radius * ((1.0 + steep).sqrt() + steep.sqrt())) / self.relative.velocity.norm())
    }
}

/// States and covariances of the two objects of a conjunction data message, at the time of their closest approach.
#[derive(Clone, Copy, Debug)]
pub struct Conjunction { pub places: [Place; 2], pub covariances: [Matrix6; 2] }

impl Conjunction {
    /// States in frames that turn with the Earth are turned to GCRF. Fails where Orekit does, and if both objects are in different inertial frames.
    pub fn from_message(cdm: &Cdm, earth: &Earth) -> Result<Self, &'static str> {
        let date = cdm.relative.date("TCA").ok_or("no time of closest approach")?;
        let [first, second] = cdm.objects.as_slice() else { return Err("not two objects") };
        let ((a, first, c), (b, second, d)) = (state(first, date, earth)?, state(second, date, earth)?);
        if a != b { return Err("objects in different inertial frames") }
        Ok(Self { places: [first, second], covariances: [c, d] })
    }

    pub fn passage(&self, plane: Plane) -> Passage {
        let about = Representation::Local(Lof { axes: Axes::Qsw, inertial: true });
        Passage::new(EARTH_MU, std::array::from_fn(|i| Satellite { place: self.places[i], covariance: &self.covariances[i], about }), plane)
    }
}

/// The inertial frame of an object of a message, its state there and the covariance.
fn state<'a>(object: &'a Object, date: Epoch, earth: &Earth) -> Result<(&'a str, Place, Matrix6), &'static str> {
    let metadata = &object.metadata;
    if let Some(Value::Center(center)) = metadata.get("ORBIT_CENTER") && !center.known { return Err("unknown center of the orbit") }
    let name = metadata.frame("REF_FRAME").map(|f| f.name.as_str()).unwrap_or_default();
    // the inertial frame, and where the state comes from if that is another one
    let (inertial, turning) = match name {
        "GCRF" | "TEME" | "ICRF" | "MCI" => (name, None),
        "EME2000" | "J2000" => ("EME2000", None),
        "TOD" | "TOD_EARTH" => ("TOD", None),
        "GTOD" | "TDR" => ("GCRF", Some(EarthFrame::Gtod)),
        "GRC" => ("GCRF", Some(EarthFrame::ItrfEquinox)),
        "ITRF" | "FIXED_EARTH" | "WGS84" => ("GCRF", Some(EarthFrame::Realization(ItrfVersion::I2020))),
        _ => {
            let version = name.strip_prefix("ITRF").and_then(|year| ItrfVersion::from_year(year.parse().ok()?));
            ("GCRF", Some(EarthFrame::Realization(version.ok_or("unknown reference frame")?)))
        }
    };
    let [p, v] = object.state().map(|[x, y, z]| Vector3::new(x, y, z));
    let (position, velocity) = turning.map_or((p, v), |frame| earth.transform(frame, EarthFrame::Gcrf, date).position_velocity(p, v));
    let covariance = object.covariance().ok_or("no covariance")?;
    Ok((inertial, Place { position, velocity, acceleration: Vector3::ZERO }, std::array::from_fn(|i| std::array::from_fn(|j| covariance[i][j]))))
}

/// What the methods below start from, which is also all that a method of one's own needs.
impl Encounter {
    /// Both satellites are in one inertial frame, `mu` is the attraction of the central body. `None` if the covariances cannot be used.
    pub fn new(mu: f64, satellites: [Satellite; 2], radius: f64, plane: Plane) -> Option<Self> { Passage::new(mu, satellites, plane).encounter(radius, ZERO) }

    /// `None` where Orekit finds no probability between 0 and 1.
    pub fn probability(&self, method: Method) -> Option<Probability> {
        let only = |value: f64| Probability { value, lower: 0.0, upper: 0.0 };
        Probability::checked(match method {
            Method::Alfano2005 => only(self.alfano()),
            Method::Alfriend1999 => only(exp(-0.5 * self.squared_distance()?) * self.radius * self.radius / (2.0 * self.determinant().sqrt())),
            Method::Alfriend1999Max => only(self.radius * self.radius / (self.squared_distance()? * self.determinant().sqrt() * E)),
            Method::Chan1997 => only(self.chan()),
            Method::Laas2015 => self.laas(),
            Method::Patera2005 => return self.patera(|f| trapezoid(f, 50_000)),
        })
    }

    /// The method Patera2005 with an integral over a full turn of one's own, which is `None` if it is not found.
    pub fn patera(&self, turn: impl Fn(&dyn Fn(f64) -> f64) -> Option<f64>) -> Option<Probability> {
        Probability::checked(Probability { value: self.around(turn)?, lower: 0.0, upper: 0.0 })
    }

    /// Square of the Mahalanobis distance of both satellites. `None` for variances below 1e-11 m^2.
    pub fn squared_distance(&self) -> Option<f64> { mahalanobis([self.x, self.y], [self.sigma_x * self.sigma_x, self.sigma_y * self.sigma_y]) }

    fn determinant(&self) -> f64 {
        let (xx, yy) = (self.sigma_x * self.sigma_x, self.sigma_y * self.sigma_y);
        if xx < SINGULAR || yy < SINGULAR { 0.0 } else { xx * yy }
    }

    fn alfano(&self) -> f64 {
        let Self { x: xm, y: ym, sigma_x: sx, sigma_y: sy, radius: r } = *self;
        let m = ((5.0 * r / sx.min(sy).min(sx.min((xm * xm + ym * ym).sqrt()))) as i32).clamp(10, 100_000);
        let step = r / (2 * m) as f64;
        let root = 2f64.sqrt();
        let slice = |x: f64| {
            let half = (r * r - x * x).sqrt();
            (erf((-ym + half) / (root * sy)) - erf((-ym - half) / (root * sy)))
                * (exp(-(x - xm) * (x - xm) / (2.0 * sx * sx)) + exp(-(x + xm) * (x + xm) / (2.0 * sx * sx)))
        };
        let first = 2.0 * slice(0.015 * step - r);
        let even = (1..m).fold(0.0, |sum, i| sum + slice(2.0 * i as f64 * step - r));
        let middle = exp(-xm * xm / (2.0 * sx * sx)) * (erf((-ym + r) / (root * sy)) - erf((-ym - r) / (root * sy)));
        let odd = (1..=m).fold(0.0, |sum, i| sum + slice((2.0 * i as f64 - 1.0) * step - r));
        step / (3.0 * sx * (8.0 * PI).sqrt()) * (first + 2.0 * (even + middle) + 4.0 * odd)
    }

    fn chan(&self) -> f64 {
        let Self { x, y, sigma_x: sx, sigma_y: sy, radius: r } = *self;
        let u = r * r / (sx * sy);
        let v = (x * x / (sx * sx)) + (y * y / (sy * sy));
        let terms = if u <= 0.01 || v <= 1.0 { 3 } else if u > 0.01 && u <= 1.0 || v > 1.0 && v <= 9.0 { 10 } else if u > 1.0 && u <= 25.0 || v > 9.0 && v <= 25.0 { 20 } else { 60 };
        let (outer, inner) = (exp(-v * 0.5), exp(-(u + v) * 0.5));
        let (mut t, mut s, mut sum) = (1.0, 1.0, 1.0);
        let mut value = outer * t - inner * t * sum;
        for i in 1..terms {
            t = (v * 0.5) / i as f64 * t;
            s = (u * 0.5) / i as f64 * s;
            sum += s;
            value = linear_combination([1.0, outer], [value, t]) - inner * t * sum;
        }
        value
    }

    fn laas(&self) -> Probability {
        const ACCURACY: f64 = 1e-30;
        const LARGE: f64 = 1e10;
        let Self { x, y, sigma_x: sx, sigma_y: sy, radius } = *self;
        let (sx2, sy2, r2) = (sx * sx, sy * sy, radius * radius);
        let p = 1.0 / (2.0 * (sx * sx));
        let phi = 1.0 - (sx / sy * sx / sy);
        let square = |v: f64| v * v;
        let (wx, wy) = (square(x / (2.0 * sx2)), square(y / (2.0 * sy2)));
        let w = phi * 0.5 + (wx + wy) / p;
        let a0 = 0.5 * exp(-(x * x / sx2 + y * y / sy2) * 0.5) / sx / sy;
        let lower = a0 * (1.0 - exp(-p * r2)) / p;
        let upper = a0 * (exp(p * w * r2) - exp(-p * r2)) / (p * (1.0 + w));
        let upper = if upper > 1.0 { 1.0 } else { upper };
        if upper - lower <= ACCURACY {
            // Hipparchus corrects its mean; Orekit gives the limits in this order here
            let mean = (upper + lower) / 2.0;
            return Probability { value: mean + ((upper - mean) + (lower - mean)) / 2.0, lower: upper, upper: lower };
        }

        let n1 = (2.0 * (E * p * r2 * (1.0 + w)).ceil()) as i32;
        let n2 = a0 * exp(p * r2 * w) / (ACCURACY * p * (TAU * n1 as f64).sqrt() * (1.0 + w));
        let n2 = (log(n2) / log(2.0)).ceil() as i32;
        let terms = n1.max(n2).wrapping_sub(1).min(37_000);

        let (p2, r4) = (p * p, r2 * r2);
        let (p3, pr2, r6) = (p2 * p, p * r2, r4 * r2);
        let (phi2, p_phi, sum_w) = (phi * phi, p * phi, wx + wy);
        let half = p2 * linear_combination([0.5, 1.0], [phi2, 1.0]);
        let t0 = linear_combination([0.5, 1.0], [phi, 1.0]);
        let t1 = linear_combination([p, 1.0], [t0, sum_w]);
        let t2 = linear_combination([1.0, 2.0], [half, p_phi * wy]);
        let t3 = t1 * t1;
        let u0 = r6 * p3 * phi2 * wx;
        let u1 = r4 * p2 * phi;
        let u2 = 2.0 * wx * t0;
        let u3 = phi * linear_combination([2.0, 1.5], [wx, p]) + sum_w;
        let u4 = p_phi * t0 * 2.0;
        let u5 = p * (2.0 * phi + 1.0);

        let c0 = a0 * r2;
        let mut c = [c0, c0 * r2 * 0.5 * t1, c0 * (r4 / 12.0) * (t3 + t2),
            c0 * (r6 / 144.0) * (t1 * (t3 + 3.0 * t2) + 2.0 * (p3 * (1.0 + phi2 * phi * 0.5) + 3.0 * p2 * phi2 * wy))];
        let first = c;
        let (mut sum, mut scale) = (0.0, 0.0);
        let mut rescale = |c: &mut [f64; 4], sum: &mut f64| if *sum > LARGE {
            scale += log10(LARGE);
            for c in c { *c /= LARGE; }
            *sum /= LARGE;
        };
        for &term in first.iter().take(terms.clamp(0, 4) as usize) {
            sum += term;
            rescale(&mut c, &mut sum);
        }
        for k in 0..terms - 4 {
            rescale(&mut c, &mut sum);
            let k = k as f64;
            let (k2, k3, k4, k5, half) = (k + 2.0, k + 3.0, k + 4.0, k + 5.0, k + 2.5);
            let product = k4 * k3;
            let mut next = c[3] * linear_combination([1.0, k3], [t1, u5]);
            next -= c[2] * pr2 * linear_combination([half, 1.0], [u4, u3]) / k4;
            next += c[1] * u1 * linear_combination([half, 1.0], [p_phi, u2]) / product;
            next -= c[0] * u0 / (product * k2);
            next *= r2 / (k4 * k5);
            c = [c[1], c[2], c[3], next];
            sum += next;
        }
        Probability { value: sum * exp(linear_combination([log(10.0), -p], [scale, r2])), lower, upper }
    }

    fn around(&self, turn: impl Fn(&dyn Fn(f64) -> f64) -> Option<f64>) -> Option<f64> {
        let Self { x, y, sigma_x, sigma_y: sigma, radius } = *self;
        let scale = sigma / sigma_x;
        // the edge of the disk where the covariance is a circle
        let edge = |angle: f64| {
            let (s, c) = sin_cos(angle);
            let (px, py) = (scale * (x + radius * c), y + radius * s);
            (px * px + py * py, linear_combination([x, y], [c, s]))
        };
        let miss = (x * x + y * y).sqrt();
        if miss > radius + 0.1 || miss < radius - 0.1 {
            let around = turn(&|angle| {
                let (r2, along) = edge(angle);
                exp(-0.5 * r2 / sigma / sigma) * (radius * scale * along + scale * radius * radius) / r2
            })?;
            return Some(if miss > radius { -around / TAU } else { 1.0 - around / TAU });
        }
        let factor = 1.0 / (2.0 * (sigma * sigma));
        Some(turn(&|angle| {
            let (r2, along) = edge(angle);
            let q = factor * r2;
            radius * scale * (along + radius) * factor * (1.0 - q * (0.5 - q * (1.0 / 6.0 - q * (1.0 / 24.0 - q / 720.0))))
        })? / TAU)
    }
}

fn mahalanobis([x, y]: [f64; 2], [xx, yy]: [f64; 2]) -> Option<f64> {
    // the first one may not be NaN either: the search for a pivot passes over it
    if xx.is_nan() || xx.abs() < SINGULAR || yy.abs() < SINGULAR { return None; }
    Some(x * (1.0 / xx * x) + y * (1.0 / yy * y))
}

impl Probability {
    fn checked(self) -> Option<Self> {
        let outside = |v: f64| !(0.0..=1.0).contains(&v) && !v.is_nan();
        if outside(self.value) || outside(self.lower) || outside(self.upper) { None } else { Some(self) }
    }
}

/// Smallest element that Hipparchus' `LUDecomposition` divides by.
const SINGULAR: f64 = 1e-11;

/// Integral over a full turn by the trapezoid rule, to 1e-6 of its value. `None` if that takes more than this number of evaluations.
pub fn trapezoid(f: impl Fn(f64) -> f64, evaluations: u32) -> Option<f64> {
    let mut last = 0.5 * TAU * (f(0.0) + f(TAU));
    for stage in 0..63 {
        let points = 1u64 << stage;
        if 2 * points + 1 > u64::from(evaluations) { break; }
        let spacing = TAU / points as f64;
        let (mut sum, mut x) = (0.0, 0.5 * spacing);
        for _ in 0..points {
            sum += f(x);
            x += spacing;
        }
        let next = 0.5 * (last + sum * spacing);
        let change = (next - last).abs();
        if stage >= 4 && (change <= 1e-6 * (last.abs() + next.abs()) * 0.5 || change <= 1e-15) { return Some(next); }
        last = next;
    }
    None
}

/// Eigenvalues of a symmetric matrix, the smaller one first, by the QL method as in Hipparchus' `EigenDecompositionSymmetric`.
fn eigenvalues([[a, b], [c, d]]: [[f64; 2]; 2]) -> Option<[f64; 2]> {
    const EPSILON: f64 = f64::EPSILON / 2.0;
    if (b - c).abs() > b.abs().max(c.abs()) * 1e-8 { return None; }
    // a Householder reflection, which does nothing but round here
    let (mut e, mut last) = (if b > 0.0 { -(b * b).sqrt() } else { (b * b).sqrt() }, d);
    if e != 0.0 {
        let h = b - e;
        let beta = -1.0 / (e * h);
        let z = beta * (0.0 + last * h);
        let gamma = (0.0 + z * h) * (beta / 2.0);
        let z = z - gamma * h;
        last -= h * z + z * h;
    }
    let mut v = [a, last];
    let largest = v[0].abs().max(v[1].abs()).max(e.abs());
    if largest != 0.0 { for x in v.iter_mut().chain([&mut e]) { if x.abs() <= EPSILON * largest { *x = 0.0; } } }
    for step in 0.. {
        let size = v[0].abs() + v[1].abs();
        if e.abs() + size == size { break; }
        // also ends for what is not a number
        if step == 30 { return None; }
        let q = (v[1] - v[0]) / (2.0 * e);
        let t = (1.0 + q * q).sqrt();
        let q = v[1] - v[0] + e / if q < 0.0 { q - t } else { q + t };
        let (s, c) = if e.abs() >= q.abs() {
            let c = q / e;
            let s = 1.0 / (c * c + 1.0).sqrt();
            (s, c * s)
        } else {
            let s = e / q;
            let c = 1.0 / (s * s + 1.0).sqrt();
            (s * c, c)
        };
        let q = v[1];
        let t = (v[0] - q) * s + 2.0 * c * e;
        let u = s * t;
        v = [v[0] - u, q + u];
        e = c * t - e;
    }
    if v[1] <= v[0] { v.swap(0, 1); }
    let largest = v[0].abs().max(v[1].abs());
    Some(v.map(|x| if x.abs() < EPSILON * largest { 0.0 } else { x }))
}

#[cfg(test)]
mod tests {
    use super::*;

    const ALL: [Method; 4] = [Method::Alfano2005, Method::Chan1997, Method::Laas2015, Method::Patera2005];

    #[test]
    fn methods_agree() {
        for (x, y, sigma) in [(10.0, 0.0, 50.0), (0.0, 100.0, 25.0), (3.0, 4.0, 30.0)] {
            let e = Encounter { x, y, sigma_x: sigma, sigma_y: 1.01 * sigma, radius: 5.0 };
            let [first, rest @ ..] = ALL.map(|m| e.probability(m).unwrap().value);
            for p in rest { assert!((p / first - 1.0).abs() < 0.03, "{first} {p}"); }
            assert!(e.probability(Method::Alfriend1999Max).unwrap().value > 0.0);
        }
    }

    #[test]
    fn a_disk_around_the_center() {
        // 1 - exp(-r^2 / 2 sigma^2)
        let e = Encounter { x: 0.0, y: 0.0, sigma_x: 2.0, sigma_y: 2.0, radius: 3.0 };
        let p = 1.0 - (-9.0f64 / 8.0).exp();
        for m in ALL { assert!((e.probability(m).unwrap().value - p).abs() < 0.02, "{m:?}"); }
    }

    #[test]
    fn an_encounter_lasts_longer_with_larger_errors_and_radii() {
        let place = |x, vy| Place { position: Vector3::new(7e6 + x, 0.0, 0.0), velocity: Vector3::new(0.0, vy, 100.0), acceleration: Vector3::ZERO };
        let passage = |variance: f64| {
            let c: Matrix6 = std::array::from_fn(|i| std::array::from_fn(|j| if i == j { variance } else { 0.0 }));
            let about = Representation::Inertial(Variables::Cartesian);
            Passage::new(EARTH_MU, [(0.0, 7500.0), (10.0, -7500.0)].map(|(x, vy)| Satellite { place: place(x, vy), covariance: &c, about }), Plane::Default)
        };
        // independent errors: along the relative velocity of 15 km/s, 2 sqrt(2) 5.864 standard deviations, and the disk
        let expected = |variance: f64, radius: f64| (2.0 * 2f64.sqrt() * 5.864 * (2.0 * variance).sqrt() + radius) / 15000.0;
        for (variance, radius) in [(100.0, 5.0), (100.0, 50.0), (1e4, 5.0)] {
            assert!((passage(variance).duration(radius).unwrap() / expected(variance, radius) - 1.0).abs() < 1e-9);
        }
        let p = passage(100.0);
        assert!((p.miss_distance() - 10.0).abs() < 1e-9 && (p.squared_distance(ZERO).unwrap() - 0.5).abs() < 1e-9);
        assert!(passage(1e-12).duration(5.0).is_none());
    }

    #[test]
    fn an_integral_of_ones_own() {
        let e = Encounter { x: 10.0, y: 3.0, sigma_x: 50.0, sigma_y: 60.0, radius: 5.0 };
        // the middle of 1000 slices
        let p = e.patera(|f| Some((0..1000).map(|i| f((f64::from(i) + 0.5) * TAU / 1000.0)).sum::<f64>() * TAU / 1000.0)).unwrap();
        assert!((p.value / e.probability(Method::Patera2005).unwrap().value - 1.0).abs() < 1e-6);
        assert!(e.patera(|f| trapezoid(f, 30)).is_none());
    }

    #[test]
    fn eigenvalues_of_a_small_matrix() {
        let [a, b] = eigenvalues([[2.0, 1.0], [1.0, 2.0]]).unwrap();
        assert!((a - 1.0).abs() < 1e-14 && (b - 3.0).abs() < 1e-14);
        assert!(eigenvalues([[1.0, 2.0], [3.0, 1.0]]).is_none());
    }

    #[test]
    fn each_of_three_numbers_is_a_probability() {
        for (value, lower, upper, good) in [(0.5, 0.0, 1.0, true), (1.5, 0.0, 1.0, false), (0.5, -0.1, 1.0, false), (0.5, 0.0, 1.1, false), (0.5, f64::NAN, 1.0, true)] {
            assert_eq!(Probability { value, lower, upper }.checked().is_some(), good, "{value} {lower} {upper}");
        }
    }

    /// Variances count from the limit on.
    #[test]
    fn the_smallest_variance() {
        let of = |sigma_x, sigma_y| Encounter { x: 0.0, y: 0.0, sigma_x, sigma_y, radius: 1.0 }.determinant();
        let least = (1..100).map(|i| f64::from_bits(SINGULAR.sqrt().to_bits() - 50 + i)).find(|s| s * s >= SINGULAR).unwrap();
        assert_eq!((of(2.0, 3.0), of(least, 1.0), of(1.0, least)), (36.0, least * least, least * least));
        assert_eq!((of(least * 0.999, 1.0), of(1.0, least * 0.999)), (0.0, 0.0));
    }
}
