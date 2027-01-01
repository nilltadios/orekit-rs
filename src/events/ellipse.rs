//! Elliptical fields of view, and the ground that round and elliptical ones cover.
use super::Field;
use crate::ellipsoid::{Ellipsoid, Geodetic, Triaxial};
use crate::errors::{Error, Hipparchus, Orekit};
use crate::frames::{Chain, StaticTransform};
use crate::math::fast::{acos, atan2, cos, sin_cos, tan, TWO_PI};
use crate::math::line::Line;
use crate::math::third::Third;
use crate::math::Vector3;
use std::f64::consts::PI;

/// The directions whose angles from two foci add up to less than a constant. In the plane across the center it is an ellipse, too.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Ellipse {
    axes: [Vector3; 3], tangents: [f64; 2],
    /// Towards the end of the major axis, and half the angle that this axis takes.
    major: Vector3, half: f64,
    foci: [Vector3; 2], /// Across the plane of the foci.
    across: Vector3,
    /// Cosine of the angle between the foci, half this angle, and the inverse square of its sine.
    cosine: f64, apart: f64, scale: f64,
}

/// What a field of view shows of a body.
#[derive(Clone, Copy, Debug)]
pub enum Beyond {
    /// Directions that miss the body give the nearest point of its limb; there is no footprint if all miss it, unless the body is in the field of view.
    Limb,
    /// They give the point at this distance (m) instead.
    Space(f64),
}

/// Axes of a field of view, with x towards the primary meridian.
fn axes(center: Vector3, meridian: Vector3) -> [Vector3; 3] {
    let y = center.cross(meridian).normalize();
    [y.cross(center).normalize(), y, center.normalize()]
}

impl Ellipse {
    /// Around `center`, with half apertures towards `meridian` and across it (rad). An error if both are parallel.
    pub fn new(center: Vector3, meridian: Vector3, [along_x, along_y]: [f64; 2]) -> Result<Self, Error> {
        if center.cross(meridian).norm() == 0.0 { return Err(Hipparchus::CannotNormalizeAZeroNormVector.into()); }
        let axes = axes(center, meridian);
        let [x, y, z] = axes;
        let (u, v, half, minor) = if along_x >= along_y { (x, y, along_x, along_y) } else { (y, -x, along_y, along_x) };
        let c = cos(half) / cos(minor);
        let s = (1.0 - c * c).sqrt();
        let cosine = 2.0 * c * c - 1.0;
        Ok(Self {
            axes, tangents: [tan(along_x), tan(along_y)], major: u, half,
            foci: [s, -s].map(|s| Vector3::combine([s, c], [u, z])), across: v.scale(-2.0 * s * c),
            cosine, apart: acos(c), scale: 1.0 / (1.0 - cosine * cosine),
        })
    }
    pub fn foci(&self) -> [Vector3; 2] { self.foci }

    /// Angle from the boundary, negative inside; far outside, at least `far` more than the cone around the ellipse, from that cone.
    pub(super) fn offset(&self, sight: Vector3, far: f64) -> f64 {
        let crude = self.axes[2].angle(sight) - self.half;
        if crude > far { return crude; }
        let [d1, d2] = self.foci.map(|f| sight.angle(f));
        sight.angle(self.closest(sight, d1, d2)).copysign(d1 + d2 - 2.0 * self.half)
    }

    /// The closest direction on the boundary. On the major axis it is an end of the x axis, as in Orekit (F237 in
    /// docs/UPSTREAM-FINDINGS.md).
    pub fn project(&self, sight: Vector3) -> Vector3 {
        let [d1, d2] = self.foci.map(|f| sight.angle(f));
        self.closest(sight, d1, d2)
    }

    fn closest(&self, sight: Vector3, d1: f64, d2: f64) -> Vector3 {
        let (sight, a) = (sight.normalize(), self.half);
        let side = sight.dot(self.across);
        if side.abs() < 1.0e-12 { return self.at(if sight.dot(self.major) > 0.0 { 0.0 } else { PI }); }
        // half the difference of the angles from the foci, by Halley's method on the derivative of the angle
        let mut x = 0.5 * (d1 - d2);
        let (mut low, mut high) = (-self.apart, self.apart);
        for _ in 0..100 {
            let offset = Third::variable(x);
            let [angle, f0, f1, f2] = Third::angle(self.moving(offset.plus(a), -offset.plus(-a), side), sight).0;
            if angle < 1.0e-12 { break; }
            let mut dx = -2.0 * f0 * f1 / (2.0 * f1 * f1 - f0 * f2);
            // towards a maximum
            if dx * f0 > 0.0 { dx = -1.5 * f2 / f1; }
            if dx < 0.0 {
                high = x;
                if x + dx <= low { dx = 0.5 * (low - x); }
            } else {
                low = x;
                if x + dx >= high { dx = 0.5 * (high - x); }
            }
            x += dx;
            if dx.abs() < 1.0e-12 { break; }
        }
        let (c1, c2) = (cos(a + x), cos(a - x));
        let (a1, a2) = ((c1 - c2 * self.cosine) * self.scale, (c2 - c1 * self.cosine) * self.scale);
        let height = ((1.0 - (a1 * a1 + 2.0 * a1 * a2 * self.cosine + a2 * a2)) * self.scale).sqrt();
        Vector3::combine([a1, a2, height.copysign(side)], [self.foci[0], self.foci[1], self.across])
    }

    /// The direction at these angles from the foci.
    fn moving(&self, d1: Third, d2: Third, side: f64) -> [Third; 3] {
        let (c1, c2) = (d1.cos(), d2.cos());
        let (a1, a2) = ((c1 + -(c2 * self.cosine)) * self.scale, (c2 + -(c1 * self.cosine)) * self.scale);
        let height = ((-(a1 * (a1 + a2 * (2.0 * self.cosine)) + a2 * a2)).plus(1.0) * self.scale).sqrt();
        Third::vector([a1, a2, height.copysign(side)], [self.foci[0], self.foci[1], self.across])
    }

    /// The boundary by an angle from the x axis.
    fn at(&self, angle: f64) -> Vector3 {
        let (s, c) = sin_cos(angle);
        let d = Vector3::new(self.tangents[0] * c, self.tangents[1] * s, 1.0).normalize();
        Vector3::combine([d.x, d.y, d.z], self.axes)
    }
}

impl Field {
    /// A direction on the boundary close to another one, or `None` for regular polygons or an empty boundary: the closest one, except where [`Ellipse::project`] says otherwise.
    pub fn project(&self, sight: Vector3) -> Option<Vector3> {
        match self {
            Self::Circle { centre, .. } => {
                let [x, y, _] = axes(*centre, centre.orthogonal());
                Some(self.boundary()?(atan2(sight.dot(y), sight.dot(x))))
            }
            Self::Ellipse { shape, .. } => Some(shape.project(sight)),
            Self::Region(shape) => shape.project(sight),
            Self::Polygon { .. } => None,
        }
    }

    /// The boundary by an angle around the center, or `None` for polygons.
    fn boundary(&self) -> Option<Box<dyn Fn(f64) -> Vector3 + '_>> {
        match self {
            Self::Circle { centre, half, .. } => {
                let (s, c) = sin_cos(*half);
                let [x, y, z] = axes(*centre, centre.orthogonal());
                let scaled = [x.scale(s), y.scale(s), z.scale(c)];
                Some(Box::new(move |angle| { let (s, c) = sin_cos(angle); Vector3::combine([c, s, 1.0], scaled) }))
            }
            Self::Ellipse { shape, .. } => Some(Box::new(|angle| shape.at(angle))),
            Self::Polygon { .. } | Self::Region(_) => None,
        }
    }

    /// Points on a body around what is seen of it from the origin of the field of view, one for each `step` (rad) around its center. The margin does not
    /// count. `None` for polygons and from inside the body, an empty list if nothing is seen.
    pub fn footprint(&self, to_body: &StaticTransform, body: &Ellipsoid, step: f64, kind: Beyond) -> Result<Vec<Geodetic>, Error> {
        let boundary = self.boundary().ok_or_else(|| Error::refused("a field of view with corners here: FieldOfView has its lines"))?;
        let view = BodyView::new(to_body, body, kind)?;
        let n = (TWO_PI / step).ceil() as i32;
        let step = TWO_PI / f64::from(n);
        let mut met = false;
        let points = (0..n).map(|i| view.ground(boundary(f64::from(-i) * step), &mut met)).collect::<Result<Vec<_>, _>>()?;
        let seen = met || matches!(kind, Beyond::Space(_)) || self.offset(view.center(), 0.0) < 0.0;
        Ok(if seen { points } else { Vec::new() })
    }
}

/// A body as seen from the origin of a field of view.
pub(super) struct BodyView<'a> { to_body: &'a StaticTransform, body: &'a Ellipsoid, pub limb: Triaxial, /// In the axes of the body.
    pub from: Vector3, kind: Beyond }

impl<'a> BodyView<'a> {
    /// An error from inside the body.
    pub fn new(to_body: &'a StaticTransform, body: &'a Ellipsoid, kind: Beyond) -> Result<Self, Error> {
        let from = to_body.position(Vector3::ZERO);
        let limb = Triaxial::from(*body);
        if limb.is_inside(from) { Err(Orekit::PointInsideEllipsoid.into()) } else { Ok(Self { to_body, body, limb, from, kind }) }
    }

    /// The center of the body in the axes of the field of view.
    pub fn center(&self) -> Vector3 { self.to_body.inverse().position(Vector3::ZERO) }

    /// What is seen in a direction; `met` becomes true if that is the body itself.
    pub fn ground(&self, direction: Vector3, met: &mut bool) -> Result<Geodetic, Error> {
        let Self { to_body, body, from, .. } = *self;
        let away = direction.scale(from.norm());
        let towards = to_body.position(away);
        // Orekit normalizes the direction twice
        let line = Line::through(from, towards)?;
        let hit = body.crossing(line.origin, line.direction, from).map(|p| body.on_surface(p));
        let behind = |g: &Geodetic| (towards - from).dot(body.position(g) - from) < 0.0;
        if let Some(g) = hit.filter(|g| !behind(g)) { *met = true; return Ok(g); }
        Ok(body.geodetic(match self.kind {
            Beyond::Limb => self.limb.limb(from, towards)?,
            Beyond::Space(distance) => to_body.position(away.scale(1.0 / away.norm()).scale(distance)),
        }))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_closest_direction_is_on_the_ellipse() {
        let e = Ellipse::new(Vector3::PLUS_K, Vector3::PLUS_I, [0.4, 0.2]).unwrap();
        for sight in [Vector3::new(0.1, 0.2, 1.0), Vector3::new(-0.7, 0.1, 1.0), Vector3::new(0.05, -0.02, 1.0)] {
            let p = e.project(sight);
            assert!((e.foci().iter().map(|f| f.angle(p)).sum::<f64>() - 0.8).abs() < 1e-12);
            let nearest = (0..20_000).map(|i| e.at(f64::from(i) * PI / 1e4).angle(sight)).fold(9.0, f64::min);
            assert!((p.angle(sight) - nearest).abs() < 1e-7);
        }
    }

    #[test]
    fn a_footprint_surrounds_the_point_below() {
        let e = Field::Ellipse { shape: Ellipse::new(Vector3::PLUS_K, Vector3::PLUS_I, [0.2, 0.1]).unwrap(), margin: 0.0 };
        // 700 km above longitude 0, looking down
        let down = StaticTransform { translation: Vector3::new(0.0, 0.0, -7_078_137.0), rotation: crate::math::Rotation::aligning([Vector3::PLUS_K, Vector3::PLUS_I], [-Vector3::PLUS_I, Vector3::PLUS_K]) };
        let points = e.footprint(&down, &Ellipsoid::WGS84, 0.1, Beyond::Limb).unwrap();
        assert_eq!(points.len(), 63);
        let largest = |f: fn(&Geodetic) -> f64| points.iter().map(f).fold(0.0, f64::max) * 6_378_137.0;
        assert!((largest(|g| g.latitude) - 7e5 * 0.2f64.tan()).abs() < 5e3 && (largest(|g| g.longitude) - 7e5 * 0.1f64.tan()).abs() < 5e3);
    }
}
