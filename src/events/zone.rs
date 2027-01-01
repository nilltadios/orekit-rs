//! Regions on the ground as events: a satellite above one, or a field of view that sees part of one.
use super::measures::Field;
use super::scene::{Frame, View};
use crate::ellipsoid::{Ellipsoid, Geodetic};
use crate::errors::Error;
use crate::math::fast::{self, sin_cos};
use crate::math::sphere::{Boundary, Point, Region};
use crate::math::Vector3;
use crate::tessellation::{on_sphere, Aiming, Size, Tessellator};
use std::f64::consts::PI;

/// The smallest cap around a region.
#[derive(Clone, Copy, Debug)]
pub struct Cap { pub centre: Point, pub radius: f64 }

/// A region of latitudes and longitudes with a margin around it (rad).
#[derive(Clone, Debug)]
pub struct Zone { boundary: Boundary, cap: Cap, margin: f64 }

impl Zone {
    pub fn new(region: &Region, cap: Cap, margin: f64) -> Result<Self, Error> { Ok(Self { boundary: region.boundary()?, cap, margin }) }

    /// Angle from the boundary to the point below the satellite, negative inside; far outside, the one from the cap.
    pub(super) fn offset(&self, s: &View) -> f64 {
        let p = on_sphere(&s.scene.ellipsoid.geodetic(s.position(Frame::Itrf))).vector;
        let crude = self.cap.centre.vector.angle(p) - self.cap.radius;
        if crude - self.margin > fast::max(self.margin.abs(), 0.01) { return crude - self.margin; }
        self.boundary.offset(p) - self.margin
    }
}

/// A region on the ground as points of its boundary and of its interior, each with its zenith, for a field of view.
#[derive(Clone, Debug)]
pub struct Footprint { points: Vec<(Vector3, Vector3)>, body: Ellipsoid, centre: Vector3, /// Of the angle from the centre to the edge of the cap.
    cos: f64, sin: f64, field: Field }

impl Footprint {
    /// With points about `step` metres from each other, which must be more than 0. An error if that makes millions of points.
    pub fn new(body: Ellipsoid, region: &Region, cap: Cap, step: f64, field: Field) -> Result<Self, Error> {
        if step.is_nan() || step <= 0.0 { return Err(Error::refused("points on the ground without a distance between them")); }
        let mut points = Vec::new();
        for edge in region.boundary()?.loops()?.iter().flatten() {
            let n = (edge.length * body.radius / step).ceil();
            if n > 4.0e6 { return Err(Error::refused("millions of points on the ground")); }
            for i in (0..).map(f64::from).take_while(|&i| i < n) {
                let p = Point::along(edge.at(i * edge.length / n));
                points.push(Geodetic::normalized(0.5 * PI - p.phi, p.theta, 0.0));
            }
        }
        let aiming = Aiming::diverted(cap.centre.opposite());
        points.extend(Tessellator { body, aiming: &aiming, quantization: 1 }.sample(region, Size { width: step, length: step })?.into_iter().flatten());
        let (sin, cos) = sin_cos(cap.radius);
        Ok(Self { points: points.iter().map(|g| (body.position(g), g.zenith())).collect(), body, centre: cap.centre.vector, cos, sin, field })
    }

    /// Angle from the field of view to the closest of the points that see the satellite, negative inside; pi if there are none.
    pub(super) fn offset(&self, s: &View) -> f64 {
        let from = s.position(Frame::Itrf);
        let p = on_sphere(&self.body.geodetic(from)).vector;
        let dot = p.dot(self.centre);
        if dot < self.cos {
            let aside = (p - self.centre.scale(dot)).normalize();
            if p.dot(Vector3::combine([self.cos, self.sin], [self.centre, aside])) < -0.01 { return PI; }
        }
        let turn = s.turn_from_ground();
        self.points.iter().fold(PI, |value, (point, zenith)| {
            let sight = *point - from;
            if sight.dot(*zenith) <= 0.0 { fast::min(value, self.field.offset(turn.apply(sight), 0.0)) } else { value }
        })
    }
}
