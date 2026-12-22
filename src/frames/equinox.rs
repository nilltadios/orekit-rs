//! Equinox-based frames of the IERS 1996 conventions, down to TEME, the frame of two-line elements.
//! No Earth orientation corrections are applied, as in Orekit's TEME.
use super::dual::{Dual, DualRotation};
use super::poisson::polynomial;
use super::series::{ARGUMENTS_1996, NUTATION_1996};
use super::Spin;
use crate::math::fast::{cos, sin, TWO_PI};
use crate::math::{Convention, Rotation, Vector3};
use crate::time::{Epoch, JULIAN_CENTURY};

const ARCSEC: f64 = TWO_PI / 1296000.0;
/// Mean obliquity of the ecliptic, and precession angles; polynomials in Julian centuries.
const OBLIQUITY: [f64; 4] = [84381.448 * ARCSEC, -46.8150 * ARCSEC, -0.00059 * ARCSEC, 0.001813 * ARCSEC];
const PSI_A: [f64; 4] = [0.0, 5038.7784 * ARCSEC, -1.07259 * ARCSEC, -0.001147 * ARCSEC];
const OMEGA_A: [f64; 4] = [84381.448 * ARCSEC, 0.0, 0.05127 * ARCSEC, -0.007726 * ARCSEC];
const CHI_A: [f64; 4] = [0.0, 10.5526 * ARCSEC, -2.38064 * ARCSEC, -0.001125 * ARCSEC];

/// GCRF to EME2000: the constant frame bias.
pub fn gcrf_to_eme2000() -> Rotation {
    const D_PSI: f64 = -0.041775 * ARCSEC;
    const D_EPSILON: f64 = -0.0068192 * ARCSEC;
    const ALPHA: f64 = -0.0146 * ARCSEC;
    let c = Convention::VectorOperator;
    let turn = |axis, angle| Rotation::from_axis_angle(axis, angle, c);
    turn(Vector3::PLUS_I, D_EPSILON).compose(
        turn(Vector3::PLUS_J, -D_PSI * sin(84381.448 * ARCSEC)).compose(turn(Vector3::PLUS_K, -ALPHA), c), c)
}

/// EME2000 to mean of date.
fn precession(tc: Dual) -> DualRotation {
    let [psi, omega, chi] = [PSI_A, OMEGA_A, CHI_A].map(|c| Dual::polynomial(&c, tc));
    let bias = Rotation::from_axis_angle(Vector3::PLUS_I, OBLIQUITY[0], Convention::FrameTransform);
    DualRotation::constant(bias).then(DualRotation::about(3, -psi).then(DualRotation::about(1, -omega).then(DualRotation::about(3, chi))))
}

fn arguments(tc: Dual) -> [Dual; 14] {
    ARGUMENTS_1996.map(|c| c.iter().rev().fold(Dual::constant(0.0), |p, &a| tc * p + Dual::constant(a)))
}

/// Mean of date to true of date, from the nutation in longitude and obliquity.
fn nutation(tc: Dual, [psi, epsilon]: [Dual; 2]) -> DualRotation {
    let mean = Dual::polynomial(&OBLIQUITY, tc);
    DualRotation::about(1, mean).then(DualRotation::about(3, -psi).then(DualRotation::about(1, -(mean + epsilon))))
}

/// Equation of the equinoxes, the angle from true equator and equinox to TEME; and the nutation in longitude and
/// obliquity as Orekit computes it for differentiated numbers.
fn equation_of_equinoxes(date: Epoch) -> (f64, [f64; 2]) {
    let tc = date.since(Epoch::J2000) / JULIAN_CENTURY;
    let mut a = super::poisson::Arguments { tc, angle: [0.0; 15], rate: [0.0; 15] };
    for (o, c) in a.angle[1..].iter_mut().zip(&ARGUMENTS_1996) { *o = polynomial(c, tc); }
    let node = a.angle[5];
    let (nutation, plain) = NUTATION_1996.values(&a);
    // IAU 1994 resolution C7, in use since 1997-02-27
    let extra = if date >= START_C7 { 0.00264 * ARCSEC * sin(node) + 0.000063 * ARCSEC * sin(node + node) } else { 0.0 };
    (nutation[0] * cos(polynomial(&OBLIQUITY, tc)) + extra, plain)
}

/// 1997-02-27T00:00:30 TAI.
const START_C7: Epoch = Epoch(crate::time::TimeOffset { seconds: -89_726_370, attos: 0 });

/// TEME to GCRF.
pub fn teme_to_gcrf(date: Epoch) -> Spin {
    // Orekit multiplies by the inverse here, which can differ from a division in the last bit
    let inverse = 1.0 / JULIAN_CENTURY;
    let tc = Dual { v: date.since(Epoch::J2000) * inverse, d: inverse };
    from_teme(equation_of_equinoxes(date).0, tc, NUTATION_1996.dual(tc, &arguments(tc)))
}

/// TEME to GCRF for positions only (Orekit's static transform). Orekit divides here, so that the last bits can differ
/// from the rotation in [`teme_to_gcrf`].
pub fn teme_to_gcrf_static(date: Epoch) -> Rotation {
    let (equinoxes, angles) = equation_of_equinoxes(date);
    from_teme(equinoxes, Dual::constant(date.since(Epoch::J2000) / JULIAN_CENTURY), angles.map(Dual::constant)).rotation
}

fn from_teme(equinoxes: f64, tc: Dual, angles: [Dual; 2]) -> Spin {
    let c = Convention::FrameTransform;
    let teme = Rotation::from_axis_angle(Vector3::PLUS_K, equinoxes, c);
    let (tod, mean) = (nutation(tc, angles).spin(), precession(tc).spin());
    let from_mod = Spin { rotation: tod.rotation.compose(teme, c), rate: teme.apply(tod.rate) };
    mean.then(&from_mod).after(gcrf_to_eme2000()).inverse()
}
