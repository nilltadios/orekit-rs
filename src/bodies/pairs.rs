//! Frames of two bodies, one of which circles the other: those at the Lagrange points L1 and L2, and the rotating frame of the
//! circular restricted three-body problem.
use super::{BodyAxes, BodyFrame, Center, Ephemeris, Moment};
use crate::ccsds::Motion;
use crate::frames::dual::Timed;
use crate::frames::{Chain, FullTransform, StaticTransform};
use crate::lof::{from_axes, keplerian_jerk, Axis, Number};
use crate::math::fast::cbrt;
use crate::math::roots::{solve_to, surround, Accuracy};
use crate::math::gradient::Real;
use crate::math::second::Second;
use crate::math::{Rotation, Vector3};

const STEPS: u32 = 1000;

/// Distance from the primary of the point where a small body keeps pace with the secondary, between the two or beyond the second.
/// `ratio` is the mass of the secondary in units of the primary.
fn balance(distance: f64, ratio: f64, beyond: bool) -> Option<f64> {
    let near = cbrt(ratio / 3.0);
    let square = 1.0 / (distance * distance);
    let solve = |f: &dyn Fn(f64) -> f64, start: f64, end: f64| {
        let [low, high] = surround(f, start, [0.0, end], 0.01 * distance, STEPS)?;
        solve_to(f, (low, high), Accuracy { absolute: 1e-3, relative: 1e-14, value: 0.0 }, STEPS)
    };
    if beyond {
        solve(&|r| {
            let d = r - distance;
            (1.0 / (r * r) + ratio / (d * d)) - (square + (1.0 + ratio) * d * square / distance)
        }, distance * (near + 1.0), 2.0 * distance)
    } else {
        solve(&|r| {
            let d = distance - r;
            1.0 / (r * r) - (ratio / (d * d) + square - (1.0 + ratio) * d * square / distance)
        }, distance * (1.0 - near), distance)
    }
}

/// The angles of a turn about x, then y, then z.
fn cardan([q0, q1, q2, q3]: [Second; 4]) -> [Second; 3] {
    let less = |a: Second, b: f64| Second { v: a.v - b, ..a };
    let back = -q0;
    // the axis z before the turn, and the axis x after it
    let row = [back * -q2 + q3 * q1, back * q1 + q3 * q2, back * back + q3 * q3].map(|c| c * 2.0);
    let column = [less((q0 * q0 + q1 * q1) * 2.0, 1.0), (q0 * -q3 + q1 * q2) * 2.0];
    let (s, c) = (row[1], less(row[2], 1.0));
    let steep = || (s.square() + c.square()).sqrt().acos();
    let middle = if row[0].v < -0.999 { -steep() } else if row[0].v > 0.999 { steep() } else { row[0].asin() };
    [(-s).atan2(c), middle, (-column[1]).atan2(column[0])]
}

impl Ephemeris {
    /// Mass of the second body in units of the mass of both.
    pub fn mass_ratio(&self, primary: Center, secondary: Center) -> f64 {
        let (m1, m2) = (self.gm_of(primary), self.gm_of(secondary));
        m2 / (m2 + m1)
    }

    /// Position, velocity and acceleration of the secondary as seen from the equator of the primary.
    fn orbit(&self, primary: Center, secondary: Center, at: Moment) -> [Vector3; 3] {
        self.state_in(secondary, BodyFrame::new(primary, BodyAxes::Equator), at)
    }

    /// Origin at L1 or L2, x away from the primary, y in the plane of the orbit. Not a number if there is no such point.
    pub(super) fn libration_step(&self, primary: Center, secondary: Center, beyond: bool, at: Moment) -> StaticTransform {
        let [p, v, _] = self.orbit(primary, secondary, at);
        let distance = p.norm();
        let r = balance(distance, self.gm_of(secondary) / self.gm_of(primary), beyond).unwrap_or(f64::NAN);
        let shift = StaticTransform { translation: -p.scale(r / distance), rotation: Rotation::IDENTITY };
        shift.then(&StaticTransform { translation: Vector3::ZERO, rotation: Rotation::aligning([p, v], [Vector3::PLUS_I, Vector3::PLUS_J]) })
    }

    /// Origin at the center of mass, x towards the secondary, z along the momentum of the orbit.
    pub(super) fn rotating_step(&self, primary: Center, secondary: Center, ratio: f64, at: Moment) -> StaticTransform {
        let [p, v, _] = self.orbit(primary, secondary, at);
        let turn = StaticTransform { translation: Vector3::ZERO, rotation: Rotation::aligning([p, p.cross(v)], [Vector3::PLUS_I, Vector3::PLUS_K]) };
        turn.then(&StaticTransform { translation: -Vector3::PLUS_I.scale(p.norm() * ratio), rotation: Rotation::IDENTITY })
    }

    /// The same with rates. As in Orekit, the rates of the angles about x, y and z stand for the angular velocity.
    pub(super) fn rotating_full_step(&self, primary: Center, secondary: Center, ratio: f64, at: Moment) -> FullTransform {
        let [p, v, a] = self.orbit(primary, secondary, at);
        let (position, velocity) = (Second::vector(p, v, a), Second::vector(v, a, keplerian_jerk(p, v, a)));
        let normal = Axis(position).cross(Axis(velocity));
        let third = Axis(position).cross(normal).normalize();
        let first = Axis(position).normalize();
        let q = from_axes([first.0, third.opposite().0, third.cross(Axis(position)).normalize().0]);
        let angles = cardan(q);
        let turn = Motion { rotation: Rotation::new(q[0].v, q[1].v, q[2].v, q[3].v),
            rate: Vector3::new(angles[0].d, angles[1].d, angles[2].d), acceleration: Vector3::new(angles[0].dd, angles[1].dd, angles[2].dd) };
        let [x, y, z] = position;
        let shift = (x.square() + y.square() + z.square()).sqrt() * ratio;
        let [x, y, z] = [Second::ONE, Second::ZERO, Second::ZERO].map(|c| -(c * shift));
        let vector = |f: fn(Second) -> f64| Vector3::new(f(x), f(y), f(z));
        FullTransform { turn, ..FullTransform::IDENTITY }
            .then(&FullTransform { translation: vector(|c| c.v), velocity: vector(|c| c.d), acceleration: vector(|c| c.dd), ..FullTransform::IDENTITY })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_points_of_the_moon_are_where_they_should_be() {
        let ratio = 0.0123000371;
        let at = |beyond| balance(384400e3, ratio, beyond).unwrap() / 384400e3;
        assert!((at(false) - 0.849065768).abs() < 1e-6 && (at(true) - 1.167832664).abs() < 1e-6);
        assert!(balance(384400e3, 100.0, false).is_none());
    }
}
