//! Derivatives of the pressure of light, and of the distances from the edges of shadows.
use super::super::light::{around_sun, cone, in_cylinder, Light, Place, Rediffused, Shadow, Solar, LIGHT_SPEED, TWO_PI};
use super::super::Satellite;
use super::{plus, Varied};
use crate::bodies::{Body, BodyAxes, BodyFrame, Center, Moment};
use crate::coordinates::Triple as FieldTriple;
use crate::ellipsoid::Ellipsoid;
use crate::frames::dual::Timed;
use crate::frames::{FieldStaticTransform, Spin};
use crate::lof::Number;
use crate::math::fast::sin_cos;
use crate::math::gradient::{Gradient, Real, Triple};
use crate::math::{Rotation, Vector3};
use crate::propagation::sunlight::{Sunlight, SUN_RADIUS};
use crate::time::{FieldEpoch, JULIAN_YEAR};
use std::f64::consts::PI;

/// The frame of an ellipsoid at the Moon.
const TURNING_MOON: BodyFrame = BodyFrame::new(Center::Moon, BodyAxes::Fixed);
const AXES: [Vector3; 3] = [Vector3::PLUS_I, Vector3::PLUS_J, Vector3::PLUS_K];

impl Light<'_> {
    pub(super) fn varied<const N: usize>(&self, x: &Varied<N>, earth: Rotation) -> Triple<Gradient<N>> {
        let sun = x.at.body(self.ephemeris, Body::Sun);
        let from_sun = x.p - sun.into();
        let r2 = from_sun.norm_sq();
        let flux = match &self.shadow {
            Shadow::Limbs(all) => {
                let lit = if around_sun(x.at, sun) { Gradient::ONE } else { self.unhidden(all, x.at, x.p, earth).unwrap_or(Gradient::constant(f64::NAN)) };
                // inside a body, which panels in the dark would not show
                if x.at.seen.is_some() && lit.v.is_nan() { return Triple([lit; 3]); }
                from_sun.scale(lit * self.reference / r2 / r2.sqrt())
            }
            Shadow::Cone { radius, sun: size } => self.dimmed(from_sun, r2, cone(x.p, sun.into(), *radius, *size)),
            Shadow::Cylinder { radius } => self.dimmed(from_sun, r2, if in_cylinder(x.at.p, sun, *radius) { Gradient::ZERO } else { Gradient::ONE }),
        };
        self.craft.varied(x, flux)
    }
}

/// Rotation about an axis by an angle, that of [`crate::math::Convention::VectorOperator`].
fn about<const N: usize>(axis: Triple<Gradient<N>>, angle: Gradient<N>) -> [Gradient<N>; 4] {
    let (sine, cosine) = (angle * -0.5).sin_cos();
    let k = sine / axis.norm();
    let [x, y, z] = axis.0;
    [cosine, k * x, k * y, k * z]
}

/// Twice the square of the sine of half an angle.
fn versine<const N: usize>(angle: Gradient<N>) -> Gradient<N> { let s = (angle * 0.5).sin_cos().0; s * 2.0 * s }

impl Rediffused<'_> {
    pub(super) fn varied<const N: usize>(&self, x: &Varied<N>) -> Triple<Gradient<N>> {
        let sun = self.ephemeris.position(Body::Sun, Moment::new(x.at.date));
        let distance = sun.norm() / 149597870691.0;
        let flux = 1.0 / (distance * distance) * (4.5606e-6 * LIGHT_SPEED);
        let (sine, cosine) = sin_cos(TWO_PI / JULIAN_YEAR * x.at.date.since(self.reference));
        // changes with the seasons and with the sine of the latitude
        let varying = |mean: f64, [c, s]: [f64; 2], second: f64, x: Gradient<N>| plus(x * (cosine * c + sine * s) + plus(x * 1.5 * x, -0.5) * second, mean);

        let r = x.p.norm();
        let below = x.p.normalize().scale(Gradient::constant(self.radius));
        let aside = x.p.orthogonal();
        let horizon = r.under(self.radius).acos();
        let (cells, step) = self.cells();
        let turns: Vec<_> = (0..cells).map(|i| about(below, Gradient::constant((i as f64 + 0.5) * step))).collect();
        let sun_distance = sun.norm();
        let mut sum = Triple::from(Vector3::ZERO);
        let mut inner = Gradient::ZERO;
        while inner.v < horizon.v {
            let outer = if inner.v + 1.5 * self.resolution < horizon.v { plus(inner, self.resolution) } else { horizon };
            let middle = (inner + outer) * 0.5;
            let first = below.rotate(about(aside, middle));
            let area = self.area_varied(r, inner, outer, middle, cells);
            for &turn in &turns {
                let cell = first.rotate(turn);
                let up = x.p - cell;
                let (up_norm, cell_norm) = (up.norm(), cell.norm());
                let slant = cell.dot(up) / (cell_norm * up_norm);
                if slant.v.is_nan() || slant.v <= 0.0 { continue; }
                let height = (cell.0[2] / cell.norm()).asin().sin_cos().0;
                let heat = varying(0.68, [-0.07, 0.0], -0.18, height);
                let day = cell.dot(sun.into()) / (cell_norm * sun_distance);
                let reflected = if day.v > 0.0 { varying(0.34, [0.10, 0.0], 0.29, height) } else { Gradient::ZERO };
                let both = reflected * flux * day + heat * flux * 0.25;
                sum = sum + up.scale(area * slant / (up_norm.square() * up_norm * PI)).scale(both / LIGHT_SPEED);
            }
            inner = outer;
        }
        self.craft.varied(x, sum)
    }

    fn area_varied<const N: usize>(&self, r: Gradient<N>, inner: Gradient<N>, outer: Gradient<N>, middle: Gradient<N>, cells: i32) -> Gradient<N> {
        let radius = self.radius;
        let h = plus(r, -radius);
        let r2 = r * (2.0 * radius);
        let seen = |angle| { let x = versine(angle); x * (radius * radius) * plus(-x, 2.0) / (h.square() + r2 * x) };
        let x = versine(middle);
        let d2 = h.square() + r2 * x;
        d2 * PI * d2 * (seen(outer) - seen(inner)) / ((h - r * x) * (h + x * radius) * cells as f64)
    }
}

impl Solar<'_> {
    pub(super) fn varied<const N: usize>(&self, x: &Varied<N>) -> Triple<Gradient<N>> {
        let sun = Triple::from(self.ephemeris.position(Body::Sun, Moment::new(x.at.date)));
        let z = x.p.cross(x.v);
        let y = z.cross(sun).normalize();
        let along_x = y.cross(z).normalize();
        let d = (sun - x.p).normalize();
        let along = d.cross(x.p).normalize();
        let across = d.cross(along);
        let u = x.p.dot(y).atan2(x.p.dot(along_x));
        let sum = |(constant, waves): &(f64, Vec<[f64; 2]>), first: usize, turn: usize| waves.iter().enumerate().fold(x.own(&self.shared, first, *constant), |sum, (i, &[c, s])| {
            let (sine, cosine) = (u * (2 * i + turn) as f64).sin_cos();
            sum + cosine * x.own(&self.shared, first + 1 + i, c) + sine * x.own(&self.shared, first + 1 + waves.len() + i, s)
        });
        let first = 2 * self.b.1.len() + 1;
        let last = first + 2 * self.d.1.len() + 1;
        Triple::combine3([sum(&self.d, first, 2), x.own(&self.shared, last, self.y), sum(&self.b, 0, 1)], [d, along, across])
    }
}

/// Edges of shadows, for a position and a time as the four variables.
impl Light<'_> {
    pub(super) fn edge(&self, k: usize, s: &Satellite, spin: &Spin) -> Option<Gradient<4>> {
        let moment = Moment::new(s.date);
        if let Shadow::Limbs(all) = &self.shadow {
            let hiding = &all[k / 2];
            if let Some(seen) = s.seen {
                // elsewhere Orekit takes the position in the wrong frame, finds another value and leaves the derivatives as they are (F233)
                let own = match hiding.place { Place::At(body) => BodyFrame::new(body.into(), BodyAxes::Icrf), Place::Moon => TURNING_MOON, Place::Earth => return None };
                if !seen.within(own) { return None; }
                let (sun, moving) = seen.body_varied(Body::Sun, s.date);
                return Some(Sunlight::switch(k % 2, &Sunlight::hidden(&hiding.shape, SUN_RADIUS, Triple::moving(s.p, AXES, s.v), Triple::moving(sun, [Vector3::ZERO; 3], moving))));
            }
            let [[origin, turning], [sun, moving]] = self.ephemeris.about_origin_varied(Body::Sun, moment);
            let (satellite, sun) = match hiding.place {
                Place::Moon => {
                    let date = FieldEpoch { date: s.date, shift: Gradient::variable(3, 0.0) };
                    let turned = self.ephemeris.field_transform::<_, FieldStaticTransform<_>>(BodyFrame::GCRF, TURNING_MOON, &date).ok()?;
                    let satellite = turned.position(FieldTriple(Triple::moving(s.p, AXES, s.v).0));
                    (Triple(satellite.0), Triple(self.ephemeris.field_position_in(Center::Sun, TURNING_MOON, &date).ok()?.0))
                }
                Place::Earth => {
                    (Triple::moving(s.p, AXES, s.v).seen_in(spin), Triple::moving(sun + origin, [Vector3::ZERO; 3], moving + turning).seen_in(spin))
                }
                Place::At(body) => {
                    let (at, rate) = self.ephemeris.varied(body, moment);
                    (Triple::moving(s.p - at, AXES, s.v - rate), Triple::moving(sun + (origin - at), [Vector3::ZERO; 3], moving + (turning - rate)))
                }
            };
            return Some(Sunlight::switch(k % 2, &Sunlight::hidden(&hiding.shape, SUN_RADIUS, satellite, sun)));
        }
        let (sun, moving) = s.body_varied(self.ephemeris, Body::Sun);
        let p = Triple::moving(s.p, AXES, s.v);
        let edge = self.round_edge(k, p, Triple::moving(sun, [Vector3::ZERO; 3], moving))?;
        // Orekit knows the edge again by the place of the Sun without derivatives, which is another one in turning frames of two bodies (F166)
        let Some(seen) = s.seen else { return Some(edge) };
        Some(Gradient { v: self.round_edge(k, p, Triple::from(seen.body(Body::Sun, s.date)))?.v, ..edge })
    }

    /// The edge of the shadow of a ball or a cylinder around the origin.
    fn round_edge(&self, k: usize, p: Triple<Gradient<4>>, sun: Triple<Gradient<4>>) -> Option<Gradient<4>> {
        let towards = sun.normalize();
        let along = p.dot(towards);
        Some(match self.shadow {
            Shadow::Cylinder { radius } => if along.v >= 0.0 { p.norm() / Gradient::constant(radius) } else { plus((p - towards.scale(along)).norm() / Gradient::constant(radius), -1.0) },
            Shadow::Cone { radius, sun: size } => {
                let behind = -along;
                let radius = if k == 0 { -radius } else { radius };
                let sine = sun.norm().inverse() * (size + radius);
                let edge = plus(behind * sine, radius) / plus(-sine.square(), 1.0).sqrt();
                let aside = (p.norm_sq() - behind.square()).sqrt();
                plus(if k == 0 { edge.abs() } else { edge } / aside, -1.0)
            }
            Shadow::Limbs(_) => return None,
        })
    }
}

impl Solar<'_> {
    pub(super) fn edge(&self, k: usize, s: &Satellite) -> Gradient<4> {
        let (sun, moving) = self.ephemeris.varied(Body::Sun, Moment::new(s.date));
        let shape = Ellipsoid { radius: self.radius, flattening: 0.0 };
        Sunlight::switch(k, &Sunlight::hidden(&shape, SUN_RADIUS, Triple::moving(s.p, AXES, s.v), Triple::moving(sun, [Vector3::ZERO; 3], moving)))
    }
}
