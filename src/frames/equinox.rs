//! Equinox-based frames down to TEME, the frame of two-line elements (IERS 1996, without corrections, as in Orekit).
use super::conventions::Conventions;
use super::dual::{Dual, DualRotation};
use super::Spin;
use crate::math::fast::{sin, TWO_PI};
use crate::math::{Convention, Rotation, Vector3};
use crate::time::{Epoch, JULIAN_CENTURY};

const ARCSEC: f64 = TWO_PI / 1296000.0;

/// GCRF to EME2000: the constant frame bias.
pub(super) fn gcrf_to_eme2000() -> Rotation {
    const D_PSI: f64 = -0.041775 * ARCSEC;
    const D_EPSILON: f64 = -0.0068192 * ARCSEC;
    const ALPHA: f64 = -0.0146 * ARCSEC;
    let c = Convention::VectorOperator;
    let turn = |axis, angle| Rotation::from_axis_angle(axis, angle, c);
    turn(Vector3::PLUS_I, D_EPSILON).compose(
        turn(Vector3::PLUS_J, -D_PSI * sin(84381.448 * ARCSEC)).compose(turn(Vector3::PLUS_K, -ALPHA), c), c)
}

/// EME2000 (or GCRF, see [`super::EarthFrame`]) to mean of date.
pub(super) fn precession(conventions: Conventions, tc: Dual) -> DualRotation {
    let [psi, omega, chi, obliquity] = conventions.precession();
    let [psi, omega, chi] = [psi, omega, chi].map(|c| Dual::polynomial(c, tc));
    let bias = Rotation::from_axis_angle(Vector3::PLUS_I, obliquity[0], Convention::FrameTransform);
    DualRotation::constant(bias).then(DualRotation::about(3, -psi).then(DualRotation::about(1, -omega).then(DualRotation::about(3, chi))))
}

/// Mean of date to true of date, for a nutation in longitude and obliquity.
pub(super) fn nutation(conventions: Conventions, tc: Dual, psi: Dual, epsilon: Dual) -> DualRotation {
    let mean = Dual::polynomial(conventions.precession()[3], tc);
    DualRotation::about(1, mean).then(DualRotation::about(3, -psi).then(DualRotation::about(1, -(mean + epsilon))))
}

/// TEME to GCRF.
pub fn teme_to_gcrf(date: Epoch) -> Spin {
    // Orekit multiplies by the inverse here, which can differ from a division in the last bit
    let inverse = 1.0 / JULIAN_CENTURY;
    from_teme(date, Dual { v: date.since(Epoch::J2000) * inverse, d: inverse })
}

/// TEME to GCRF for positions only (Orekit's static transform). Orekit divides here, so that the last bits can differ
/// from the rotation in [`teme_to_gcrf`].
pub fn teme_to_gcrf_static(date: Epoch) -> Rotation {
    from_teme(date, Dual::constant(date.since(Epoch::J2000) / JULIAN_CENTURY)).rotation
}

fn from_teme(date: Epoch, tc: Dual) -> Spin {
    const C: Conventions = Conventions::Iers1996;
    let c = Convention::FrameTransform;
    let n = C.nutation(date, tc, true);
    let teme = Rotation::from_axis_angle(Vector3::PLUS_K, C.equation_of_equinoxes(date, &n, 0.0), c);
    let (tod, mean) = (nutation(C, tc, n.psi, n.epsilon).spin(), precession(C, tc).spin());
    let from_mod = Spin { rotation: tod.rotation.compose(teme, c), rate: teme.apply(tod.rate) };
    mean.then(&from_mod).after(gcrf_to_eme2000()).inverse()
}
