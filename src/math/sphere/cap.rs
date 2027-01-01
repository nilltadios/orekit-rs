//! The smallest cap around a region, from the smallest ball around its corners, which Hipparchus finds with Welzl's method.
use super::{Point, Region, Unresolved};
use crate::math::exact::Exact;
use crate::math::fast::acos;
use crate::math::Vector3;
use std::f64::consts::{FRAC_PI_2, PI};

/// Everything within an angle (rad) of a point; the angle is infinite for the whole sphere and negative infinity for nothing.
/// The points in `support` are on the edge.
#[derive(Clone, Debug, PartialEq)]
pub struct Cap { pub center: Point, pub radius: f64, pub support: Vec<Point> }

struct Ball { center: Vector3, radius: f64, support: Vec<Vector3> }

type Row<const N: usize> = [Exact; N];

fn exact<const N: usize>(v: [f64; N]) -> Result<Row<N>, Unresolved> {
    if v.iter().all(|x| x.is_finite()) { Ok(v.map(|x| Exact::new(x).unwrap_or_default())) } else { Err(Unresolved) }
}
fn det2(a: &Exact, b: &Exact, c: &Exact, d: &Exact) -> Exact { a.times(d).minus(&b.times(c)) }
fn det3([a, b, c]: &[Row<3>; 3]) -> Exact {
    let minor = |i: usize, j: usize| det2(&b[i], &b[j], &c[i], &c[j]);
    a[0].times(&minor(1, 2)).minus(&a[1].times(&minor(0, 2))).plus(&a[2].times(&minor(0, 1)))
}
fn square<const N: usize>(row: &Row<N>) -> Exact { row[1..].iter().fold(row[0].times(&row[0]), |s, x| s.plus(&x.times(x))) }

/// Center of the circle through three points of a plane.
fn circle_center(points: [[f64; 2]; 3]) -> Result<[f64; 2], Unresolved> {
    let [a, b, c] = [exact(points[0])?, exact(points[1])?, exact(points[2])?].map(|[x, y]| { let s = square(&[x.clone(), y.clone()]); [s, x, y] });
    let [d, e] = [a, b].map(|r| { let [x, y, z] = [0, 1, 2].map(|i| r[i].minus(&c[i])); [x, y, z] });
    let minor = |i: usize, j: usize| det2(&d[i], &d[j], &e[i], &e[j]);
    let twice = minor(1, 2);
    let twice = twice.plus(&twice);
    Ok([minor(0, 2).over(&twice).ok_or(Unresolved)?, -minor(0, 1).over(&twice).ok_or(Unresolved)?])
}

/// Center of the ball with four points on its surface.
fn ball_center(points: [Vector3; 4]) -> Result<Vector3, Unresolved> {
    let rows = points.map(|p| exact([p.x, p.y, p.z]).map(|r| { let s = square(&r); let [x, y, z] = r; [s, x, y, z] }));
    let [a, b, c, d] = rows;
    let (a, b, c, last) = (a?, b?, c?, d?);
    let rows = [a, b, c].map(|r| [0, 1, 2, 3].map(|i| r[i].minus(&last[i])));
    let minor = |columns: [usize; 3]| det3(&rows.each_ref().map(|r| columns.map(|i| r[i].clone())));
    let twice = minor([1, 2, 3]);
    let twice = twice.plus(&twice);
    let [x, y, z] = [[0, 2, 3], [0, 1, 3], [0, 1, 2]].map(|columns| minor(columns).over(&twice).ok_or(Unresolved));
    Ok(Vector3::new(x?, -y?, z?))
}

impl Ball {
    /// The smallest one with these points on its surface.
    fn on(support: &[Vector3]) -> Result<Self, Unresolved> {
        let center = match *support {
            [] => return Ok(Self { center: Vector3::ZERO, radius: f64::NEG_INFINITY, support: Vec::new() }),
            [a] => return Ok(Self { center: a, radius: 0.0, support: vec![a] }),
            [a, b] => Vector3::combine([0.5, 0.5], [a, b]),
            [a, b, c] => {
                let normal = (b - a).cross(c - a);
                let norm = normal.norm();
                if norm < 1.0e-10 { return Err(Unresolved); }
                let w = normal.scale(1.0 / norm);
                let u = w.orthogonal();
                let v = w.cross(u);
                let [x, y] = circle_center([a, b, c].map(|p| [p.dot(u), p.dot(v)]))?;
                Vector3::combine([x, y, a.dot(w)], [u, v, w])
            }
            [a, b, c, d, ..] => ball_center([a, b, c, d])?,
        };
        Ok(Self { center, radius: support.iter().map(|p| p.distance(center)).fold(0.0, f64::max), support: support.to_vec() })
    }

    fn contains(&self, p: Vector3, tolerance: f64) -> bool { p.distance(self.center) <= self.radius + tolerance }

    /// Around the first points, with others on the surface. Points that change the ball go to the front.
    fn moving_to_front(points: &mut [Vector3], n: usize, support: &mut Vec<Vector3>, tolerance: f64) -> Result<Self, Unresolved> {
        let mut ball = Self::on(support)?;
        if ball.support.len() > 3 { return Ok(ball); }
        for i in 0..n {
            let p = points[i];
            if ball.contains(p, tolerance) { continue; }
            support.push(p);
            ball = Self::moving_to_front(points, i, support, tolerance)?;
            support.pop();
            points.copy_within(0..i, 1);
            points[0] = p;
        }
        Ok(ball)
    }

    /// The smallest one around some points.
    fn around(points: &[Vector3], tolerance: f64) -> Result<Self, Unresolved> {
        let mut extreme = vec![*points.first().ok_or(Unresolved)?];
        let mut ball = Self::moving_to_front(&mut extreme, 1, &mut Vec::new(), tolerance)?;
        loop {
            let farthest = points.iter().fold((Vector3::ZERO, -1.0), |best, p| { let d = p.distance(ball.center); if d > best.1 { (*p, d) } else { best } }).0;
            if ball.contains(farthest, tolerance) { return Ok(ball); }
            let n = extreme.len();
            let larger = Self::moving_to_front(&mut extreme, n, &mut vec![farthest], tolerance)?;
            if larger.radius < ball.radius { return Err(Unresolved); }
            ball = larger;
            extreme.insert(0, farthest);
            extreme.truncate(ball.support.len());
        }
    }
}

impl Region {
    /// The smallest cap around the region (`SphericalPolygonsSet.getEnclosingCap`); if it is larger than a hemisphere, some cap around it.
    pub fn cap(&self) -> Result<Cap, Unresolved> {
        let north = Point { theta: 0.0, phi: 0.0, vector: Vector3::PLUS_K };
        let bare = |center, radius| Ok(Cap { center, radius, support: Vec::new() });
        if self.is_empty()? { return bare(north, f64::NEG_INFINITY); }
        if self.is_full()? { return bare(north, f64::INFINITY); }
        let (tree, root) = (&self.tree, &self.tree.nodes[self.root]);
        let pole = Point::along(root.cut.as_ref().ok_or(Unresolved)?.circle.pole);
        if tree.all(root.minus, false)? && tree.all(root.plus, true)? { return bare(pole.opposite(), FRAC_PI_2); }
        if tree.all(root.minus, true)? && tree.all(root.plus, false)? { return bare(pole, FRAC_PI_2); }

        let mut points = self.centers()?;
        let boundary = self.boundary()?;
        points.extend(boundary.loops()?.iter().flatten().map(|e| e.start));
        let ball = Ball::around(&points, self.tolerance())?;
        let (r, h) = (ball.radius, ball.center.norm());
        if h < self.tolerance() {
            // points on all sides: around a cell outside
            let mut cap = Cap { center: north, radius: f64::INFINITY, support: Vec::new() };
            for p in self.complement().centers()?.into_iter().map(Point::along) {
                let near = boundary.project(p.vector);
                if PI - near.offset < cap.radius { cap = Cap { center: p.opposite(), radius: PI - near.offset, support: near.point.into_iter().map(Point::along).collect() }; }
            }
            return Ok(cap);
        }
        Ok(Cap { center: Point::along(ball.center), radius: acos((1.0 + h * h - r * r) / (2.0 * h)), support: ball.support.into_iter().map(Point::along).collect() })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::math::sphere::Place;

    fn polygon(angles: &[(f64, f64)]) -> Region { Region::polygon(&angles.iter().map(|a| Point::new(a.0, a.1)).collect::<Vec<_>>(), 1e-10).unwrap() }

    #[test]
    fn a_cap_touches_the_corners_of_a_region() {
        let square = polygon(&[(0.0, 0.3), (FRAC_PI_2, 0.3), (PI, 0.3), (-FRAC_PI_2, 0.3)]);
        let cap = square.cap().unwrap();
        assert!((cap.radius - 0.3).abs() < 1e-12 && cap.center.vector.angle(Vector3::PLUS_K) < 1e-12);
        assert!(cap.support.iter().all(|p| (p.vector.angle(cap.center.vector) - cap.radius).abs() < 1e-12));
        // most of the sphere: the cap leaves out what the region leaves out around its center
        let rest = square.complement();
        let cap = rest.cap().unwrap();
        assert!(cap.radius > PI - 0.3 && cap.radius < PI && rest.place(&cap.center.opposite()).unwrap() == Place::Outside);
        assert_eq!(Region::hemisphere(Vector3::PLUS_I, 1e-10).unwrap().cap().unwrap().radius, FRAC_PI_2);
    }

    #[test]
    fn several_parts_have_one_cap() {
        let [a, b] = [0.0, 0.5].map(|t| polygon(&[(t, 1.0), (t, 1.1), (t + 0.1, 1.1), (t + 0.1, 1.0)]));
        let both = a.union(&b).unwrap();
        let corners: Vec<Vector3> = both.boundary().unwrap().loops().unwrap().concat().iter().map(|e| e.start).collect();
        assert_eq!(corners.len(), 8);
        let cap = both.cap().unwrap();
        for p in corners { assert!(p.angle(cap.center.vector) < cap.radius + 1e-9); }
        assert!((cap.radius - 0.27).abs() < 0.02);
    }

    #[test]
    fn the_sign_of_three_rows() {
        let row = |v: [f64; 3]| v.map(|x| Exact::new(x).unwrap());
        let det = |rows: [[f64; 3]; 3]| det3(&rows.map(row)).over(&Exact::new(1.0).unwrap()).unwrap();
        assert_eq!(det([[0.0, 0.0, 2.0], [0.0, 3.0, 1.0], [5.0, 1.0, 1.0]]), -30.0);
        assert_eq!(det([[1.0, 2.0, 3.0], [4.0, 5.0, 6.0], [7.0, 8.0, 10.0]]), -3.0);
    }
}
