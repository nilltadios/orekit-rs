//! Fields of view of any shape bounded by great circles, with holes and separate parts (`PolygonalFieldOfView`, `DoubleDihedraFieldOfView`).
use super::ellipse::View;
use super::polygon::Corners;
use super::Footprint;
use crate::ellipsoid::{Ellipsoid, Geodetic};
use crate::frames::StaticTransform;
use crate::math::fast::{acos, cos, sin_cos, TWO_PI};
use crate::math::sphere::{Boundary, Cap, Line, Place, Point, Region, Unresolved, SMALLEST_TOLERANCE};
use crate::math::{Convention, Rotation, Vector3};
use std::f64::consts::FRAC_PI_2;

/// The directions in a region of the sphere, in the axes of a satellite, widened by a margin (rad).
#[derive(Clone, Debug)]
pub struct Zone { region: Region, boundary: Boundary, lines: Result<Vec<Line>, Unresolved>, cap: Cap, margin: f64 }

/// What is up to an angle away from the plane through the center and an axis.
fn wedge(center: Vector3, axis: Vector3, half: f64, tolerance: f64) -> Result<Region, Unresolved> {
    if half > FRAC_PI_2 || axis.norm() == 0.0 { return Err(Unresolved); }
    let turn = Rotation::from_axis_angle(axis, half, Convention::VectorOperator);
    let normal = axis.cross(center);
    Region::hemisphere(turn.apply_inverse(normal), tolerance)?.intersection(&Region::hemisphere(turn.apply(-normal), tolerance)?)
}

impl Zone {
    pub fn new(region: Region, margin: f64) -> Result<Self, Unresolved> { Ok(Self { boundary: region.boundary()?, lines: region.lines(), cap: region.cap()?, region, margin }) }

    /// A regular polygon as for [`super::Polygon::regular`], but of any size.
    pub fn regular(center: Vector3, meridian: Vector3, radius: f64, n: usize, inside: bool, margin: f64) -> Result<Self, Unresolved> {
        if !(3..=1000).contains(&n) || center.cross(meridian).norm() == 0.0 { return Err(Unresolved); }
        let Corners { vertices, vertex, cone } = Corners::regular(center, meridian, radius, n, inside);
        let tolerance = 1.0e-12 * cone;
        if !(tolerance >= SMALLEST_TOLERANCE) { return Err(Unresolved); }
        let vertices: Vec<Point> = vertices.into_iter().map(|vector| Point { vector, ..Point::along(vector) }).collect();
        let region = Region::polygon(&vertices, tolerance)?;
        Ok(Self { boundary: region.boundary()?, lines: region.lines(), cap: Cap { center: Point::along(center), radius: center.angle(vertex), support: Vec::new() }, region, margin })
    }

    /// The directions up to an angle, at most 90 degrees, on both sides of the plane through `center` and the first axis, and up to another angle from that through the second one.
    pub fn double_dihedra(center: Vector3, [axis1, axis2]: [Vector3; 2], [half1, half2]: [f64; 2], margin: f64) -> Result<Self, Unresolved> {
        let tolerance = SMALLEST_TOLERANCE.max(1.0e-12 * half1.max(half2));
        Self::new(wedge(center, axis1, half1, tolerance)?.intersection(&wedge(center, axis2, half2, tolerance)?)?, margin)
    }

    pub fn region(&self) -> &Region { &self.region }

    /// Angle from the boundary, negative inside, of something with an angular radius, positive if all of it has to be in the field of view and negative if a part is enough.
    /// Far outside it is that from a cap around the field of view, and infinite without a boundary.
    pub fn offset(&self, sight: Vector3, radius: f64) -> Result<f64, Unresolved> {
        let sight = Point::along(sight);
        let crude = self.cap.center.vector.angle(sight.vector) - self.cap.radius;
        if crude > self.margin + radius.abs() + 0.01 { return Ok(crude + radius - self.margin); }
        Ok(self.region.project(&self.boundary, &sight)?.offset + radius - self.margin)
    }

    /// The direction on the boundary that is closest to another one, if there is a boundary.
    pub fn project(&self, sight: Vector3) -> Result<Option<Vector3>, Unresolved> {
        Ok(self.region.project(&self.boundary, &Point::along(sight))?.point.map(|p| p.vector))
    }

    /// Points on a body around what is seen of it from the origin of the field of view, one closed line for each part of the boundary, also those around holes: clockwise in the directions
    /// of the outside, at most `step` (rad) from each other. Lines of which no point meets the body are left out with [`Footprint::Limb`]; if none does and the center of the body is in the field
    /// of view, there is one line on the limb. As in Orekit (NEW-26 in docs/UPSTREAM-FINDINGS.md), its points are spread evenly only if the axes are those of the body, and it is empty for
    /// steps larger than the body. The margin does not count. `None` from inside the body.
    pub fn footprint(&self, to_body: &StaticTransform, body: &Ellipsoid, step: f64, kind: Footprint) -> Result<Option<Vec<Vec<Geodetic>>>, Unresolved> {
        let Some(view) = View::new(to_body, body, kind) else { return Ok(None) };
        let mut lines = Vec::new();
        for line in self.lines.as_ref().map_err(|e| *e)? {
            let mut met = false;
            let line = line.points(step).into_iter().rev().map(|d| view.ground(d, &mut met)).collect::<Option<Vec<_>>>().ok_or(Unresolved)?;
            if met || matches!(kind, Footprint::Space(_)) { lines.push(line); }
        }
        let center = view.center();
        if matches!(kind, Footprint::Space(_)) || !lines.is_empty() || self.region.place(&Point::along(center))? == Place::Outside { return Ok(Some(lines)); }
        let x = center.orthogonal();
        let y = center.cross(x).normalize();
        let r = view.from.norm();
        let sin2 = { let s = body.radius / r; s * s };
        let n = (TWO_PI / acos((cos(step) + sin2 - 1.0) / sin2)).ceil() as i32;
        let delta = TWO_PI / f64::from(n);
        let line = (0..n).map(|i| {
            let (s, c) = sin_cos(f64::from(i) * delta);
            Some(body.geodetic(view.limb.limb(view.from, Vector3::combine([r * c, r * s], [x, y]))?))
        }).collect::<Option<_>>().ok_or(Unresolved)?;
        Ok(Some(vec![line]))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_field_with_a_hole_shows_two_lines_on_the_ground() {
        let square = |size| Region::polygon(&[1.0f64, 3.0, 5.0, 7.0].map(|a| Point::new(a * FRAC_PI_2 / 2.0, size)), 1e-10).unwrap();
        let ring = Zone::new(square(0.3).difference(&square(0.1)).unwrap(), 0.0).unwrap();
        assert!(ring.offset(Vector3::PLUS_K, 0.0).unwrap() > 0.0 && ring.offset(Vector3::new(0.15, 0.0, 1.0), 0.0).unwrap() < 0.0);
        let down = StaticTransform { translation: Vector3::new(0.0, 0.0, -7_078_137.0), rotation: Rotation::aligning([Vector3::PLUS_K, Vector3::PLUS_I], [-Vector3::PLUS_I, Vector3::PLUS_K]) };
        let lines = ring.footprint(&down, &Ellipsoid::WGS84, 0.05, Footprint::Limb).unwrap().unwrap();
        let mut largest: Vec<f64> = lines.iter().map(|l| l.iter().map(|g| g.latitude).fold(0.0, f64::max) * 6_378_137.0).collect();
        largest.sort_by(f64::total_cmp);
        assert_eq!(largest.len(), 2);
        assert!((largest[0] / (7e5 * 0.1f64.tan()) - 0.5f64.sqrt()).abs() < 0.01 && (largest[1] / (7e5 * 0.3f64.tan()) - 0.5f64.sqrt()).abs() < 0.02);
    }

    #[test]
    fn two_wedges_make_a_rectangle() {
        let field = Zone::double_dihedra(Vector3::PLUS_K, [Vector3::PLUS_I, Vector3::PLUS_J], [0.2, 0.1], 0.0).unwrap();
        // farther away the offset is that from the cap around it, as in Orekit
        for (sight, offset) in [(Vector3::new(0.0, 0.21f64.sin(), 0.21f64.cos()), 0.01), (Vector3::new(0.15f64.sin(), 0.0, 0.15f64.cos()), 0.05), (Vector3::PLUS_K, -0.1)] {
            assert!((field.offset(sight, 0.0).unwrap() - offset).abs() < 1e-12);
        }
    }
}
