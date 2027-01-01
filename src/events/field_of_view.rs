//! Fields of view of any shape bounded by great circles, with holes and separate parts (`PolygonalFieldOfView`, `DoubleDihedraFieldOfView`).
use super::ellipse::BodyView;
use super::polygon::Corners;
use super::Beyond;
use crate::ellipsoid::{Ellipsoid, Geodetic};
use crate::errors::{Error, Hipparchus, Part};
use crate::frames::StaticTransform;
use crate::math::fast::{acos, cos, sin_cos, TWO_PI};
use crate::math::sphere::{Boundary, Cap, Edge, Place, Point, Region, Unresolved, SMALLEST_TOLERANCE};
use crate::math::{Convention, Rotation, Vector3};
use std::f64::consts::FRAC_PI_2;

/// The directions in a region of the sphere, in the axes of a satellite, widened by a margin (rad).
#[derive(Clone, Debug)]
pub struct FieldOfView { boundary: Boundary, lines: Result<Vec<Vec<Edge>>, Unresolved>, cap: Cap, margin: f64 }

impl PartialEq for FieldOfView {
    fn eq(&self, other: &Self) -> bool {
        self.margin == other.margin && self.cap == other.cap && self.region().tolerance() == other.region().tolerance()
            && self.region().numbers() == other.region().numbers()
    }
}

/// What is up to an angle away from the plane through the center and an axis.
fn wedge(center: Vector3, axis: Vector3, half: f64, tolerance: f64) -> Result<Region, Error> {
    if half > FRAC_PI_2 { return Err(Error::new(Hipparchus::OutOfRangeSimple, [half, 0.0, FRAC_PI_2].map(Part::from))); }
    if axis.norm() == 0.0 { return Err(Hipparchus::ZeroNormForRotationAxis.into()); }
    let turn = Rotation::from_axis_angle(axis, half, Convention::VectorOperator);
    let normal = axis.cross(center);
    Ok(Region::hemisphere(turn.apply_inverse(normal), tolerance)?.intersection(&Region::hemisphere(turn.apply(-normal), tolerance)?)?)
}

/// Points on each edge of a closed line at equal distances of at most `step` (rad), from its start on.
fn points(line: &[Edge], step: f64) -> Vec<Vector3> {
    line.iter().flat_map(|e| {
        let n = (e.length / step).ceil() as i32;
        let delta = e.length / f64::from(n);
        (0..n).map(move |i| e.at(f64::from(i) * delta))
    }).collect()
}

impl FieldOfView {
    pub fn new(region: &Region, margin: f64) -> Result<Self, Error> { Self::with_cap(region, region.cap()?, margin) }

    pub(crate) fn with_cap(region: &Region, cap: Cap, margin: f64) -> Result<Self, Error> {
        let boundary = region.boundary()?;
        Ok(Self { lines: boundary.loops(), boundary, cap, margin })
    }

    /// A regular polygon as for [`super::Polygon::regular`], but of any size.
    pub fn regular(center: Vector3, meridian: Vector3, radius: f64, n: usize, inside: bool, margin: f64) -> Result<Self, Error> {
        if !(3..=1000).contains(&n) { return Err(Error::refused("a regular polygon with less than 3 or more than 1000 sides")); }
        if center.cross(meridian).norm() == 0.0 { return Err(Hipparchus::ZeroNormForRotationAxis.into()); }
        let Corners { vertices, vertex, cone } = Corners::regular(center, meridian, radius, n, inside);
        let tolerance = 1.0e-12 * cone;
        if !(tolerance >= SMALLEST_TOLERANCE) { return Err(Unresolved.into()); }
        let vertices: Vec<Point> = vertices.into_iter().map(|vector| Point { vector, ..Point::along(vector) }).collect();
        let region = Region::polygon(&vertices, tolerance)?;
        Self::with_cap(&region, Cap { center: Point::along(center), radius: center.angle(vertex), support: Vec::new() }, margin)
    }

    /// The directions up to an angle, at most 90 degrees, on both sides of the plane through `center` and the first axis, and up to another angle from that through the second one.
    pub fn double_dihedra(center: Vector3, [axis1, axis2]: [Vector3; 2], [half1, half2]: [f64; 2], margin: f64) -> Result<Self, Error> {
        let tolerance = SMALLEST_TOLERANCE.max(1.0e-12 * half1.max(half2));
        Self::new(&wedge(center, axis1, half1, tolerance)?.intersection(&wedge(center, axis2, half2, tolerance)?)?, margin)
    }

    pub fn region(&self) -> &Region { self.boundary.region() }

    /// Angle from the boundary, negative inside, of something with an angular radius, positive if all of it has to be in the field of view and negative if a part is enough.
    /// Far outside it is that from a cap around the field of view, and infinite without a boundary.
    pub fn offset(&self, sight: Vector3, radius: f64) -> f64 {
        let sight = sight.normalize();
        let crude = self.cap.center.vector.angle(sight) - self.cap.radius;
        if crude > self.margin + radius.abs() + 0.01 { return crude + radius - self.margin; }
        self.boundary.offset(sight) + radius - self.margin
    }

    /// The direction on the boundary that is closest to another one, if there is a boundary.
    pub fn project(&self, sight: Vector3) -> Option<Vector3> { self.boundary.closest(sight.normalize()) }

    /// Points on a body around what is seen of it from the origin of the field of view, one closed line for each part of the boundary, also those around holes: clockwise in the directions
    /// of the outside, at most `step` (rad) from each other. Lines of which no point meets the body are left out with [`Beyond::Limb`]; if none does and the center of the body is in the field
    /// of view, there is one line on the limb. As in Orekit (F254 in docs/UPSTREAM-FINDINGS.md), its points are spread evenly only if the axes are those of the body, and it is empty for
    /// steps larger than the body. The margin does not count.
    pub fn footprint(&self, to_body: &StaticTransform, body: &Ellipsoid, step: f64, kind: Beyond) -> Result<Vec<Vec<Geodetic>>, Error> {
        let view = BodyView::new(to_body, body, kind)?;
        let mut lines = Vec::new();
        for line in self.lines.as_ref().map_err(|e| *e)? {
            let mut met = false;
            let line = points(line, step).into_iter().rev().map(|d| view.ground(d, &mut met)).collect::<Result<Vec<_>, _>>()?;
            if met || matches!(kind, Beyond::Space(_)) { lines.push(line); }
        }
        let center = view.center();
        if matches!(kind, Beyond::Space(_)) || !lines.is_empty() || self.region().place(&Point::along(center))? == Place::Outside { return Ok(lines); }
        let x = center.orthogonal();
        let y = center.cross(x).normalize();
        let r = view.from.norm();
        let sin2 = { let s = body.radius / r; s * s };
        let n = (TWO_PI / acos((cos(step) + sin2 - 1.0) / sin2)).ceil() as i32;
        let delta = TWO_PI / f64::from(n);
        let line = (0..n).map(|i| {
            let (s, c) = sin_cos(f64::from(i) * delta);
            Ok::<_, Error>(body.geodetic(view.limb.limb(view.from, Vector3::combine([r * c, r * s], [x, y]))?))
        }).collect::<Result<_, _>>()?;
        Ok(vec![line])
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_field_with_a_hole_shows_two_lines_on_the_ground() {
        let square = |size| Region::polygon(&[1.0f64, 3.0, 5.0, 7.0].map(|a| Point::new(a * FRAC_PI_2 / 2.0, size)), 1e-10).unwrap();
        let ring = FieldOfView::new(&square(0.3).difference(&square(0.1)).unwrap(), 0.0).unwrap();
        assert!(ring.offset(Vector3::PLUS_K, 0.0) > 0.0 && ring.offset(Vector3::new(0.15, 0.0, 1.0), 0.0) < 0.0);
        let down = StaticTransform { translation: Vector3::new(0.0, 0.0, -7_078_137.0), rotation: Rotation::aligning([Vector3::PLUS_K, Vector3::PLUS_I], [-Vector3::PLUS_I, Vector3::PLUS_K]) };
        let lines = ring.footprint(&down, &Ellipsoid::WGS84, 0.05, Beyond::Limb).unwrap();
        let mut largest: Vec<f64> = lines.iter().map(|l| l.iter().map(|g| g.latitude).fold(0.0, f64::max) * 6_378_137.0).collect();
        largest.sort_by(f64::total_cmp);
        assert_eq!(largest.len(), 2);
        assert!((largest[0] / (7e5 * 0.1f64.tan()) - 0.5f64.sqrt()).abs() < 0.01 && (largest[1] / (7e5 * 0.3f64.tan()) - 0.5f64.sqrt()).abs() < 0.02);
    }

    #[test]
    fn two_wedges_make_a_rectangle() {
        let field = FieldOfView::double_dihedra(Vector3::PLUS_K, [Vector3::PLUS_I, Vector3::PLUS_J], [0.2, 0.1], 0.0).unwrap();
        // farther away the offset is that from the cap around it, as in Orekit
        for (sight, offset) in [(Vector3::new(0.0, 0.21f64.sin(), 0.21f64.cos()), 0.01), (Vector3::new(0.15f64.sin(), 0.0, 0.15f64.cos()), 0.05), (Vector3::PLUS_K, -0.1)] {
            assert!((field.offset(sight, 0.0) - offset).abs() < 1e-12);
        }
    }
}
