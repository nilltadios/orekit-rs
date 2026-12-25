//! Equinox-based frames with the acceleration of their turns, rounded as Orekit does when it differentiates twice.
use super::conventions::Conventions;
use super::equinox::centuries;
use super::series::NUTATION_1996;
use super::sidereal::polynomial;
use super::tables::{NUTATION_2003, NUTATION_2010};
use super::Eop;
use crate::ccsds::Motion;
use crate::frames::dual::Timed;
use crate::lof::Number;
use crate::math::second::Second;
use crate::math::{Convention, Rotation, Vector3};
use crate::time::Epoch;

/// Quaternion of a change of frame.
type Turn = [Second; 4];

/// Julian centuries since J2000.0.
fn time(date: Epoch) -> Second { let t = centuries(date, true); Second { v: t.v, d: t.d, dd: 0.0 } }

/// Frame rotation about axis 1, 2 or 3.
fn about(axis: usize, angle: Second) -> Turn {
    let (s, c) = (angle * 0.5).sin_cos();
    let mut q = [Second::ZERO; 4];
    (q[0], q[axis]) = (c, s);
    q
}

/// One change of frame after another.
fn then([r0, r1, r2, r3]: Turn, [q0, q1, q2, q3]: Turn) -> Turn {
    [r0 * q0 - (r1 * q1 + r2 * q2 + r3 * q3), r1 * q0 + r0 * q1 + (r2 * q3 - r3 * q2),
        r2 * q0 + r0 * q2 + (r3 * q1 - r1 * q3), r3 * q0 + r0 * q3 + (r1 * q2 - r2 * q1)]
}

/// To mean of date, from EME2000 or GCRF.
pub(super) fn precession(conventions: Conventions, date: Epoch) -> Motion {
    let (t, [psi, omega, chi, obliquity]) = (time(date), conventions.precession());
    let [psi, omega, chi] = [psi, omega, chi].map(|c| polynomial(c, t));
    let bias = Rotation::from_axis_angle(Vector3::PLUS_I, obliquity[0], Convention::FrameTransform);
    let bias = [bias.q0, bias.q1, bias.q2, bias.q3].map(<Second as Timed>::constant);
    Motion::of(then(bias, then(about(3, -psi), then(about(1, -omega), about(3, chi)))))
}

/// Mean of date to true of date.
pub(super) fn nutation(eop: &Eop, date: Epoch) -> Motion {
    let (t, conventions) = (time(date), eop.conventions);
    let a = conventions.arguments().map(|c| polynomial(c, t));
    let [psi, epsilon] = match conventions {
        Conventions::Iers1996 => NUTATION_1996.twice(t, &a),
        Conventions::Iers2003 => { let [psi, epsilon, psi_planets, epsilon_planets] = NUTATION_2003.twice(t, &a); [psi + psi_planets, epsilon + epsilon_planets] }
        Conventions::Iers2010 => NUTATION_2010.twice(t, &a),
    };
    let ([dd_psi, dd_epsilon], mean) = (eop.nutation_offsets_twice(date), polynomial(conventions.precession()[3], t));
    Motion::of(then(about(1, mean), then(about(3, -(psi + dd_psi)), about(1, -(mean + (epsilon + dd_epsilon))))))
}

/// Mean of date to the mean ecliptic of date.
pub(super) fn ecliptic(conventions: Conventions, date: Epoch) -> Motion { Motion::of(about(1, polynomial(conventions.precession()[3], time(date)))) }
