//! Pressure of light from the Sun, with several kinds of shadow, and of light and heat from the Earth.
use super::{Craft, Satellite};
use crate::bodies::{Body, Ephemeris, Moment};
use crate::ellipsoid::Ellipsoid;
use crate::errors::Error;
use crate::events::moon;
use crate::frames::{Spin, StaticTransform, Transform};
use crate::math::fast::{acos, atan2, sin, sin_cos};
use crate::math::gradient::{Real, Triple};
use crate::math::{Convention, Rotation, Vector3};
use crate::propagation::sunlight::{lit_fraction, Angles, Sunlight, SUN_RADIUS};
use crate::propagation::{Action, Event, Parameter};
use crate::time::{Epoch, JULIAN_YEAR};
use std::f64::consts::PI;

pub(crate) const LIGHT_SPEED: f64 = 299792458.0;
pub(crate) const TWO_PI: f64 = 2.0 * PI;

/// Where a body that hides the light is, and how it is oriented.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Place { Earth, /// Along the axes of GCRF.
    At(Body), /// Turning with the Moon.
    Moon }

#[derive(Clone, Copy, Debug)]
pub struct Hiding { pub place: Place, pub shape: Ellipsoid }

#[derive(Clone, Debug)]
pub enum Shadow {
    /// The Sun's disk behind the limbs of one or more ellipsoids, of which only two may overlap. The first one is the Earth.
    Limbs(Vec<Hiding>),
    /// The Sun's disk, of a radius `sun`, behind that of a sphere around the origin.
    Cone { radius: f64, sun: f64 },
    /// Parallel rays and a sphere.
    Cylinder { radius: f64 },
}

#[derive(Clone)]
pub struct Light<'a> {
    /// Pressure at a distance times the square of that distance (N).
    pub reference: f64,
    pub shadow: Shadow, pub craft: Craft<'a>, pub ephemeris: &'a Ephemeris,
    /// Longest interval between checks for the shadow (s) and the accuracy of its dates (s).
    pub max_check: f64, pub threshold: f64,
}

/// Earth-fixed axes without their rate, on which no shadow depends.
fn still(rotation: Rotation) -> Spin { Spin { rotation, rate: Vector3::ZERO } }

/// Restarts the integration when the satellite enters or leaves a shadow.
fn border(max_check: f64, threshold: f64) -> Event { Event { max_check, threshold, max_calls: 100, action: Action::ResetDerivatives } }

/// Orekit has no shadows in a frame around the Sun or the centre of the solar system.
pub(super) fn around_sun(s: &Satellite, sun: Vector3) -> bool { s.seen.is_some() && sun.norm() < 2.0 * SUN_RADIUS }

impl Shadow {
    /// Whether it is that of a sphere around the origin of the motion's frame.
    pub(crate) fn is_round(&self) -> bool { !matches!(self, Self::Limbs(_)) }
}

impl Light<'_> {
    pub(super) fn turns(&self) -> bool { matches!(self.shadow, Shadow::Limbs(_)) }

    /// Whether Orekit has no direction to the Sun. A cone has no shadow for a satellite below the surface, but Orekit goes on there, while other shapes refuse that.
    pub(super) fn fails(&self, s: &Satellite) -> bool { self.shadow.is_round() && s.seen.is_some() && s.body(self.ephemeris, Body::Sun) == Vector3::ZERO }

    pub(super) fn acceleration(&self, s: &Satellite, earth: Rotation) -> Vector3 {
        let sun = s.body(self.ephemeris, Body::Sun);
        let from_sun = s.p - sun;
        let r2 = from_sun.norm_sq();
        let flux: Vector3 = match &self.shadow {
            // the Sun is the origin, and Orekit fails to find the direction to it
            Shadow::Cone { .. } | Shadow::Cylinder { .. } if s.seen.is_some() && sun == Vector3::ZERO => return Vector3::new(f64::NAN, f64::NAN, f64::NAN),
            Shadow::Limbs(all) => {
                let lit: f64 = if around_sun(s, sun) { 1.0 } else { self.unhidden(all, s, s.p.into(), earth).unwrap_or(f64::NAN) };
                // panels would make nothing of it
                if lit.is_nan() { return Vector3::new(lit, lit, lit); }
                from_sun.scale(lit * self.reference / r2 / r2.sqrt())
            }
            Shadow::Cone { radius, sun: size } => self.dimmed(from_sun.into(), r2, cone(s.p.into(), sun.into(), *radius, *size)).into(),
            Shadow::Cylinder { radius } => self.dimmed(from_sun.into(), r2, if in_cylinder(s.p, sun, *radius) { 0.0 } else { 1.0 }).into(),
        };
        self.craft.pushed(s, flux)
    }

    pub(super) fn dimmed<T: Real>(&self, from_sun: Triple<T>, r2: T, lit: T) -> Triple<T> {
        if lit.value() == 0.0 { Vector3::ZERO.into() } else { from_sun.scale((r2 * r2.sqrt()).under(self.reference)).scale(lit) }
    }

    /// From GCRF to the frame of a body, for a satellite there.
    fn frame(&self, place: Place, date: Epoch, earth: Rotation) -> Transform {
        match place {
            Place::Earth => Spin { rotation: earth, rate: Vector3::ZERO }.into(),
            Place::At(body) => Transform { translation: -self.ephemeris.position(body, Moment::new(date)), ..Transform::IDENTITY },
            Place::Moon => moon::fixed(self.ephemeris.position(Body::Moon, Moment::new(date)), date),
        }
    }

    /// The same from the frame of the satellite.
    /// Orekit takes the position in the frame of the satellite for one there if it has derivatives (F233).
    fn frame_from<T: Real>(&self, place: Place, s: &Satellite, earth: Rotation) -> Transform {
        let Some(seen) = s.seen else { return self.frame(place, s.date, earth) };
        if T::VARIES { return Transform::IDENTITY; }
        let StaticTransform { translation, rotation } = seen.to_shape(place, s.date, still(earth));
        Transform { translation, ..Spin { rotation, rate: Vector3::ZERO }.into() }
    }

    /// What the satellite sees of the Sun and of the edge of a body.
    fn angles<T: Real>(&self, hiding: &Hiding, s: &Satellite, p: Triple<T>, earth: Rotation) -> Angles<T> {
        let sun = match s.seen {
            Some(seen) => seen.by_shape(Body::Sun, hiding.place, s.date, still(earth)),
            None => {
                let frame = self.frame(hiding.place, s.date, earth);
                // Orekit adds up the origins first
                let [origin, sun] = self.ephemeris.about_origin(Body::Sun, Moment::new(s.date));
                Transform { translation: origin + frame.translation, ..frame }.position(sun)
            }
        };
        Sunlight::hidden(&hiding.shape, SUN_RADIUS, seen_from(&self.frame_from::<T>(hiding.place, s, earth), p), sun.into())
    }

    /// Why Orekit cannot tell how much of the Sun is visible, if it cannot.
    #[cold]
    pub(super) fn dark<T: Real>(&self, s: &Satellite, p: Triple<T>, earth: Rotation) -> Option<Error> {
        let Shadow::Limbs(all) = &self.shadow else { return None };
        if around_sun(s, s.body(self.ephemeris, Body::Sun)) { return None; }
        let hiding = &all[self.unhidden(all, s, p, earth).err()?];
        let Triple([x, y, z]) = seen_from(&self.frame_from::<T>(hiding.place, s, earth), p);
        Sunlight::no_limb(&hiding.shape, Vector3::new(x.value(), y.value(), z.value()))
    }

    /// Fraction of the Sun's disk that is visible, or the number of a body of which the satellite sees no limb.
    pub(super) fn unhidden<T: Real>(&self, all: &[Hiding], s: &Satellite, p: Triple<T>, earth: Rotation) -> Result<T, usize> {
        let angles: Vec<Angles<T>> = all.iter().map(|h| self.angles(h, s, p, earth)).collect();
        if let Some(k) = angles.iter().position(|a| a.earth.value().is_nan()) { return Err(k); }
        let sun = angles[0].sun * angles[0].sun;
        let mut sum = T::ZERO;
        for (i, a) in angles.iter().enumerate() {
            let lit = lit_fraction(a);
            if lit.value() == 0.0 { return Ok(T::ZERO); }
            sum = sum + lit;
            for (j, b) in angles.iter().enumerate().skip(i + 1) {
                let other = lit_fraction(b);
                if other.value() == 0.0 { return Ok(T::ZERO); }
                if other.value() == 1.0 { continue; }
                // what the second body hides of the first one is not lost twice
                let first = match s.seen {
                    Some(seen) => seen.between_shapes([all[i].place, all[j].place], s.date, still(earth)),
                    None => self.frame(all[i].place, s.date, earth).inverse().then(&self.frame(all[j].place, s.date, earth)).position(Vector3::ZERO),
                };
                let both = Sunlight::hidden(&all[j].shape, all[i].shape.radius, seen_from(&self.frame_from::<T>(all[j].place, s, earth), p), first.into());
                // also where two bodies are at the same place
                if both.earth.value().is_nan() { return Err(j); }
                sum = sum - (T::ONE - lit_fraction(&both)) * (both.sun * both.sun) / sun;
            }
        }
        Ok(sum - T::constant((all.len() - 1) as f64))
    }

    pub(super) fn events(&self) -> Vec<Event> {
        let n = match &self.shadow { Shadow::Limbs(all) => 2 * all.len(), Shadow::Cone { .. } => 2, Shadow::Cylinder { .. } => 1 };
        vec![border(self.max_check, self.threshold); n]
    }

    pub(super) fn switch(&self, k: usize, s: &Satellite, earth: Rotation) -> f64 {
        let (radius, size) = match &self.shadow {
            Shadow::Limbs(all) => return Sunlight::switch(k % 2, &self.angles(&all[k / 2], s, s.p.into(), earth)),
            Shadow::Cone { radius, sun } => (*radius, *sun),
            Shadow::Cylinder { radius } => (*radius, 0.0),
        };
        let sun = s.body(self.ephemeris, Body::Sun);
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

/// A position in the frame of a body.
fn seen_from<T: Real>(frame: &Transform, p: Triple<T>) -> Triple<T> { T::moved(p, |p| frame.position(p), |p| frame.spin.position(p)) }

pub(super) fn in_cylinder(p: Vector3, sun: Vector3, radius: f64) -> bool {
    let towards = sun.normalize();
    let along = p.dot(towards);
    along < 0.0 && (p - towards.scale(along)).norm() <= radius
}

/// Fraction of a disk of radius `size` at `sun` that is visible behind a sphere around the origin (Montenbruck and Gill, 3.4).
pub(crate) fn cone<T: Real>(p: Triple<T>, sun: Triple<T>, radius: f64, size: f64) -> T {
    let to_sun = sun - p;
    let a = (T::constant(size) / to_sun.norm()).asin();
    let b = (T::constant(radius) / p.norm()).asin();
    let c = (-to_sun).angle(p);
    let (a2, b2, c2) = (a.square(), b.square(), c.square());
    let (av, bv, cv) = (a.value(), b.value(), c.value());
    if av + bv <= cv { return T::ONE; }
    if av <= bv && cv + av <= bv { return T::ZERO; }
    if av >= bv && cv + bv <= av { return T::ONE - b2 / a2; }
    let x = (c2 + a2 - b2) / (c * 2.0);
    let rest = (c2 + b2 - a2) / (c * 2.0);
    let y = (a2 - x.square()).at_least(0.0).sqrt();
    let (alpha, beta) = (y.polar(x), y.polar(rest));
    let triangle = ((-c + a + b) * (c + a - b) * (c - a + b) * (c + a + b) / 4.0).sqrt();
    T::ONE - (alpha + (b2 * beta - triangle) / a2) / PI
}

#[derive(Clone)]
pub struct Rediffused<'a> {
    pub ephemeris: &'a Ephemeris, pub craft: Craft<'a>,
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
        let sun = s.body(self.ephemeris, Body::Sun);
        let distance = sun.norm() / 149597870691.0;
        let flux = 4.5606e-6 * LIGHT_SPEED / (distance * distance);
        let (sine, cosine) = sin_cos(TWO_PI / JULIAN_YEAR * s.date.since(self.reference));
        let albedo = 0.0 + 0.10 * cosine + 0.0 * sine;
        let emissivity = 0.0 + -0.07 * cosine + 0.0 * sine;

        let below = s.p.normalize().scale(self.radius);
        let aside = s.p.orthogonal();
        let r = s.p.norm();
        let horizon = acos(self.radius / r);
        let (cells, step) = self.cells();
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

    /// How many cells make a ring, and the angle between them.
    pub(crate) fn cells(&self) -> (i32, f64) {
        let cells = ((TWO_PI / self.resolution + 0.5).floor() as i32).max(1);
        (cells, TWO_PI / cells as f64)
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
#[derive(Clone)]
pub struct Solar<'a> { pub ephemeris: &'a Ephemeris, /// Of the Earth, for its shadow (m).
    pub radius: f64, pub d: (f64, Vec<[f64; 2]>), pub b: (f64, Vec<[f64; 2]>), pub y: f64,
    /// The value that Orekit makes all of them with, from which they count.
    pub reference: f64,
    /// Parameters that are those of another force, since they have the same name.
    pub(super) shared: Vec<(usize, Parameter)> }

impl<'a> Solar<'a> {
    /// Coefficients along the direction to the Sun, along the axis of the solar panels, and across both: constants with cosines and sines.
    pub fn new(ephemeris: &'a Ephemeris, radius: f64, reference: f64, d: (f64, Vec<[f64; 2]>), y: f64, b: (f64, Vec<[f64; 2]>)) -> Self { Self { ephemeris, radius, d, b, y, reference, shared: Vec::new() } }

    /// The names, in the same order as the values.
    pub(super) fn names(&self) -> impl Iterator<Item = String> + use<> {
        let one = |axis: char, n: usize| {
            let waves = move |wave: &'static str| (0..n).map(move |i| format!("ECOM coefficient {axis}{wave}{i}"));
            std::iter::once(format!("ECOM coefficient {axis}0")).chain(waves("cos")).chain(waves("sin"))
        };
        one('B', self.b.1.len()).chain(one('D', self.d.1.len())).chain(std::iter::once("ECOM coefficient Y0".into()))
    }

    /// In Orekit's order: `b` with all cosines before the sines, then `d` in the same way, then `y`.
    pub(super) fn parameters_mut(&mut self) -> Vec<&mut f64> {
        let mut all = Vec::new();
        for (constant, waves) in [&mut self.b, &mut self.d] {
            let (cosines, sines): (Vec<_>, Vec<_>) = waves.iter_mut().map(|[c, s]| (c, s)).unzip();
            all.push(constant);
            all.extend(cosines);
            all.extend(sines);
        }
        all.push(&mut self.y);
        all
    }

    /// As in Orekit, the shadow does not matter here, though the integration stops at its edges.
    pub(super) fn acceleration(&self, s: &Satellite) -> Vector3 {
        let sun = s.body(self.ephemeris, Body::Sun);
        let z = s.p.cross(s.v);
        let y = z.cross(sun).normalize();
        // without waves nothing else would show that Orekit finds no axes, as for the Sun in the origin
        if y.x.is_nan() { return y; }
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

    /// The sphere that hides the Sun is in GCRF, wherever the satellite is given.
    pub(super) fn switch(&self, k: usize, s: &Satellite) -> f64 {
        let sun = self.ephemeris.position(Body::Sun, Moment::new(s.date));
        Sunlight::switch(k, &Sunlight::hidden(&self.earth(), SUN_RADIUS, Self::in_gcrf(s).into(), sun.into()))
    }
    fn earth(&self) -> Ellipsoid { Ellipsoid { radius: self.radius, flattening: 0.0 } }
    fn in_gcrf(s: &Satellite) -> Vector3 { s.seen.map_or(s.p, |seen| seen.to_gcrf(s.date).position(s.p)) }

    /// Why Orekit cannot tell whether the satellite is in the shadow.
    #[cold]
    pub(super) fn dark(&self, s: &Satellite) -> Option<Error> { Sunlight::no_limb(&self.earth(), Self::in_gcrf(s)) }
}
