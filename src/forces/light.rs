//! Pressure of light from the Sun, with several kinds of shadow, and of light and heat from the Earth.
use super::Satellite;
use crate::bodies::{Body, Ephemeris, Moment};
use crate::ellipsoid::Ellipsoid;
use crate::events::moon;
use crate::frames::{Spin, Transform};
use crate::math::fast::{acos, asin, atan2, max, sin, sin_cos};
use crate::math::{Convention, Rotation, Vector3};
use crate::propagation::sunlight::{lit_fraction, Angles, Sunlight, SUN_RADIUS};
use crate::propagation::{Action, Event};
use crate::time::{Epoch, JULIAN_YEAR};
use std::f64::consts::PI;

const LIGHT_SPEED: f64 = 299792458.0;
const TWO_PI: f64 = 2.0 * PI;

/// How a satellite reflects light.
#[derive(Clone, Copy, Debug)]
pub enum Craft {
    /// A sphere, by its cross section (m^2) times the factor for reflected light.
    Sphere(f64),
}

impl Craft {
    /// `IsotropicRadiationSingleCoefficient`.
    pub fn sphere(area: f64, reflection: f64) -> Self { Self::Sphere(area * reflection) }
    /// `IsotropicRadiationClassicalConvention`: coefficients of absorption and of specular reflection.
    pub fn classical(area: f64, absorption: f64, specular: f64) -> Self { Self::Sphere(area * (1.0 + 4.0 * (1.0 - absorption - specular) / 9.0)) }
    /// `IsotropicRadiationCNES95Convention`: the specular part is a share of what is not absorbed.
    pub fn cnes95(area: f64, absorption: f64, specular: f64) -> Self {
        Self::Sphere(area * (1.0 + 4.0 * (1.0 - absorption) * (1.0 - specular) / 9.0))
    }

    /// Acceleration by a flux (N/m^2).
    fn pushed(&self, s: &Satellite, flux: Vector3) -> Vector3 {
        match self { Self::Sphere(k) => flux.scale(k / s.mass) }
    }
}

/// Where a body that hides the light is, and how it is oriented.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Place { Earth, /// Along the axes of GCRF.
    At(Body), /// Turning with the Moon.
    Moon }

#[derive(Clone, Copy, Debug)]
pub struct Hiding { pub place: Place, pub shape: Ellipsoid }

pub enum Shadow {
    /// The Sun's disk behind the limbs of one or more ellipsoids, of which only two may overlap. The first one is the Earth.
    Limbs(Vec<Hiding>),
    /// The Sun's disk, of a radius `sun`, behind that of a sphere around the origin.
    Cone { radius: f64, sun: f64 },
    /// Parallel rays and a sphere.
    Cylinder { radius: f64 },
}

pub struct Light<'a> {
    /// Pressure at a distance times the square of that distance (N).
    pub reference: f64,
    pub shadow: Shadow, pub craft: Craft, pub ephemeris: &'a Ephemeris,
    /// Longest interval between checks for the shadow (s) and the accuracy of its dates (s).
    pub max_check: f64, pub threshold: f64,
}

/// Restarts the integration when the satellite enters or leaves a shadow.
fn border(max_check: f64, threshold: f64) -> Event { Event { max_check, threshold, max_calls: 100, action: Action::ResetDerivatives } }

impl Light<'_> {
    pub(super) fn turns(&self) -> bool { matches!(self.shadow, Shadow::Limbs(_)) }

    pub(super) fn acceleration(&self, s: &Satellite, earth: Rotation) -> Vector3 {
        let sun = self.ephemeris.position(Body::Sun, Moment::new(s.date));
        let from_sun = s.p - sun;
        let r2 = from_sun.norm_sq();
        let flux = match &self.shadow {
            Shadow::Limbs(all) => from_sun.scale(self.unhidden(all, s, earth) * self.reference / r2 / r2.sqrt()),
            Shadow::Cone { radius, sun: size } => self.dimmed(from_sun, r2, cone(s.p, sun, *radius, *size)),
            Shadow::Cylinder { radius } => self.dimmed(from_sun, r2, if in_cylinder(s.p, sun, *radius) { 0.0 } else { 1.0 }),
        };
        self.craft.pushed(s, flux)
    }

    fn dimmed(&self, from_sun: Vector3, r2: f64, lit: f64) -> Vector3 {
        if lit == 0.0 { Vector3::ZERO } else { from_sun.scale(self.reference / (r2 * r2.sqrt())).scale(lit) }
    }

    /// From GCRF to the frame of a body.
    fn frame(&self, place: Place, date: Epoch, earth: Rotation) -> Transform {
        match place {
            Place::Earth => Spin { rotation: earth, rate: Vector3::ZERO }.into(),
            Place::At(body) => Transform { translation: -self.ephemeris.position(body, Moment::new(date)), ..Transform::IDENTITY },
            Place::Moon => moon::fixed(self.ephemeris.position(Body::Moon, Moment::new(date)), date),
        }
    }

    /// What the satellite sees of the Sun and of the edge of a body.
    fn angles(&self, hiding: &Hiding, s: &Satellite, earth: Rotation) -> Angles {
        let frame = self.frame(hiding.place, s.date, earth);
        // Orekit adds up the origins first
        let (origin, p) = self.ephemeris.about_origin(Body::Sun, Moment::new(s.date));
        let sun = Transform { translation: origin + frame.translation, ..frame }.position(p);
        Sunlight::hidden(&hiding.shape, SUN_RADIUS, frame.position(s.p), sun)
    }

    /// Fraction of the Sun's disk that is visible.
    fn unhidden(&self, all: &[Hiding], s: &Satellite, earth: Rotation) -> f64 {
        let angles: Vec<Angles> = all.iter().map(|h| self.angles(h, s, earth)).collect();
        // inside a body
        if angles.iter().any(|a| a.earth.is_nan()) { return f64::NAN; }
        let sun = angles[0].sun * angles[0].sun;
        let mut sum = 0.0;
        for (i, a) in angles.iter().enumerate() {
            let lit = lit_fraction(a);
            if lit == 0.0 { return 0.0; }
            sum += lit;
            for (j, b) in angles.iter().enumerate().skip(i + 1) {
                let other = lit_fraction(b);
                if other == 0.0 { return 0.0; }
                if other == 1.0 { continue; }
                // what the second body hides of the first one is not lost twice
                let (from, to) = (self.frame(all[i].place, s.date, earth), self.frame(all[j].place, s.date, earth));
                let first = from.inverse().then(&to).position(Vector3::ZERO);
                let both = Sunlight::hidden(&all[j].shape, all[i].shape.radius, to.position(s.p), first);
                sum -= (1.0 - lit_fraction(&both)) * (both.sun * both.sun) / sun;
            }
        }
        sum - (all.len() - 1) as f64
    }

    pub(super) fn events(&self) -> Vec<Event> {
        let n = match &self.shadow { Shadow::Limbs(all) => 2 * all.len(), Shadow::Cone { .. } => 2, Shadow::Cylinder { .. } => 1 };
        vec![border(self.max_check, self.threshold); n]
    }

    pub(super) fn switch(&self, k: usize, s: &Satellite, earth: Rotation) -> f64 {
        let (radius, size) = match &self.shadow {
            Shadow::Limbs(all) => return Sunlight::switch(k % 2, &self.angles(&all[k / 2], s, earth)),
            Shadow::Cone { radius, sun } => (*radius, *sun),
            Shadow::Cylinder { radius } => (*radius, 0.0),
        };
        let sun = self.ephemeris.position(Body::Sun, Moment::new(s.date));
        let towards = sun.normalize();
        let along = s.p.dot(towards);
        if matches!(self.shadow, Shadow::Cylinder { .. }) {
            return if along >= 0.0 { s.p.norm() / radius.abs() } else { (s.p - towards.scale(along)).norm() / radius.abs() - 1.0 };
        }
        // behind the Earth, and from the axis of the shadow
        let behind = -along;
        let aside = (s.p.norm_sq() - behind * behind).sqrt();
        if k == 0 {
            let sine = (size - radius) / sun.norm();
            ((behind * sine - radius) / (1.0 - sine * sine).sqrt()).abs() / aside - 1.0
        } else {
            let sine = (size + radius) / sun.norm();
            (behind * sine + radius) / (1.0 - sine * sine).sqrt() / aside - 1.0
        }
    }
}

fn in_cylinder(p: Vector3, sun: Vector3, radius: f64) -> bool {
    let towards = sun.normalize();
    let along = p.dot(towards);
    along < 0.0 && (p - towards.scale(along)).norm() <= radius
}

/// Fraction of a disk of radius `size` at `sun` that is visible behind a sphere around the origin (Montenbruck and Gill, 3.4).
fn cone(p: Vector3, sun: Vector3, radius: f64, size: f64) -> f64 {
    let to_sun = sun - p;
    let a = asin(size / to_sun.norm());
    let b = asin(radius / p.norm());
    let c = (-to_sun).angle(p);
    let (a2, b2, c2) = (a * a, b * b, c * c);
    if a + b <= c { return 1.0; }
    if a <= b && c + a <= b { return 0.0; }
    if a >= b && c + b <= a { return 1.0 - b2 / a2; }
    let x = (c2 + a2 - b2) / (2.0 * c);
    let rest = (c2 + b2 - a2) / (2.0 * c);
    let y = max(0.0, a2 - x * x).sqrt();
    let (alpha, beta) = (atan2(y, x), atan2(y, rest));
    let triangle = ((-c + a + b) * (c + a - b) * (c - a + b) * (c + a + b) / 4.0).sqrt();
    1.0 - (alpha + (b2 * beta - triangle) / a2) / PI
}

pub struct Rediffused<'a> {
    pub ephemeris: &'a Ephemeris, pub craft: Craft,
    /// Equatorial radius of the Earth (m).
    pub radius: f64,
    /// Size of the pieces of the ground, seen from the centre (rad).
    pub resolution: f64,
    /// Start of 1981-12-22 in UTC, when the seasons of the model begin.
    pub reference: Epoch,
}

impl Rediffused<'_> {
    /// Changes with the seasons and with the sine of the latitude.
    fn varying(mean: f64, first: f64, second: f64, x: f64) -> f64 { mean + first * x + second * (x * (x * 1.5 + 0.0) + -0.5) }

    pub(super) fn acceleration(&self, s: &Satellite) -> Vector3 {
        let sun = self.ephemeris.position(Body::Sun, Moment::new(s.date));
        let distance = sun.norm() / 149597870691.0;
        let flux = 4.5606e-6 * LIGHT_SPEED / (distance * distance);
        let (sine, cosine) = sin_cos(TWO_PI / JULIAN_YEAR * s.date.since(self.reference));
        let albedo = 0.0 + 0.10 * cosine + 0.0 * sine;
        let emissivity = 0.0 + -0.07 * cosine + 0.0 * sine;

        let below = s.p.normalize().scale(self.radius);
        let aside = s.p.orthogonal();
        let r = s.p.norm();
        let horizon = acos(self.radius / r);
        let cells = ((TWO_PI / self.resolution + 0.5).floor() as i32).max(1);
        let step = TWO_PI / cells as f64;
        let turns: Vec<Rotation> = (0..cells).map(|i| Rotation::from_axis_angle(below, (i as f64 + 0.5) * step, Convention::VectorOperator)).collect();
        let sun_distance = sun.norm();
        let mut sum = Vector3::ZERO;
        let mut inner = 0.0;
        while inner < horizon {
            let outer = if inner + 1.5 * self.resolution < horizon { inner + self.resolution } else { horizon };
            let middle = 0.5 * (inner + outer);
            let first = Rotation::from_axis_angle(aside, middle, Convention::VectorOperator).apply(below);
            let area = self.area(r, inner, outer, middle, cells);
            for turn in &turns {
                let cell = turn.apply(first);
                let up = s.p - cell;
                let (up_norm, cell_norm) = (up.norm(), cell.norm());
                let slant = cell.dot(up) / (cell_norm * up_norm);
                if slant > 0.0 {
                    let x = sin(cell.delta());
                    let heat = Self::varying(0.68, emissivity, -0.18, x);
                    let day = cell.dot(sun) / (cell_norm * sun_distance);
                    let reflected = if day > 0.0 { Self::varying(0.34, albedo, 0.29, x) } else { 0.0 };
                    let both = reflected * flux * day + heat * flux * 0.25;
                    sum = sum + up.scale(area * slant / (PI * up_norm * up_norm * up_norm)).scale(both / LIGHT_SPEED);
                }
            }
            inner = outer;
        }
        self.craft.pushed(s, sum)
    }

    /// Area of a cell between two rings around the point below the satellite.
    fn area(&self, r: f64, inner: f64, outer: f64, middle: f64, cells: i32) -> f64 {
        let radius = self.radius;
        let h = r - radius;
        let versine = |angle: f64| { let s = sin(0.5 * angle); 2.0 * s * s };
        let seen = |angle: f64| { let x = versine(angle); radius * radius * x * (2.0 - x) / (h * h + 2.0 * radius * r * x) };
        let x = versine(middle);
        let d2 = h * h + 2.0 * radius * r * x;
        PI * d2 * d2 * (seen(outer) - seen(inner)) / ((h - r * x) * (h + radius * x) * cells as f64)
    }
}

/// Accelerations towards the Sun (`d`), along the axis of the solar panels (`y`) and across both (`b`), as a constant and pairs of
/// cosine and sine that turn with the satellite from the point below the Sun: twice as fast and so on for `d`, and once, three
/// times and so on for `b`.
pub struct Solar<'a> { pub ephemeris: &'a Ephemeris, /// Of the Earth, for its shadow (m).
    pub radius: f64, pub d: (f64, Vec<[f64; 2]>), pub b: (f64, Vec<[f64; 2]>), pub y: f64 }

impl Solar<'_> {
    /// As in Orekit, the shadow does not matter here, though the integration stops at its edges.
    pub(super) fn acceleration(&self, s: &Satellite) -> Vector3 {
        let sun = self.ephemeris.position(Body::Sun, Moment::new(s.date));
        let z = s.p.cross(s.v);
        let y = z.cross(sun).normalize();
        let x = y.cross(z).normalize();
        let d = (sun - s.p).normalize();
        let along = d.cross(s.p).normalize();
        let across = d.cross(along);
        let u = atan2(s.p.dot(y), s.p.dot(x));
        let sum = |(constant, waves): &(f64, Vec<[f64; 2]>), first: usize| waves.iter().enumerate().fold(*constant, |sum, (i, [c, s])| {
            let (sine, cosine) = sin_cos((2 * i + first) as f64 * u);
            sum + (c * cosine + s * sine)
        });
        Vector3::combine([sum(&self.d, 2), self.y, sum(&self.b, 1)], [d, along, across])
    }

    pub(super) fn events(&self) -> Vec<Event> { Sunlight::EVENTS.to_vec() }

    pub(super) fn switch(&self, k: usize, s: &Satellite) -> f64 {
        let sun = self.ephemeris.position(Body::Sun, Moment::new(s.date));
        Sunlight::switch(k, &Sunlight::hidden(&Ellipsoid { radius: self.radius, flattening: 0.0 }, SUN_RADIUS, s.p, sun))
    }
}
