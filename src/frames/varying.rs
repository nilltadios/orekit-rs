//! Rotations to the Earth-fixed frame with their time derivatives, rounded as Orekit does when it differentiates.
use super::conventions::{resolution_c7, Conventions};
use super::dual::{Dual, DualRotation};
use super::equinox::{centuries, gcrf_to_eme2000, nutation, precession};
use super::{Earth, ERA_1A, ERA_1B, TWO_PI};
use crate::time::Epoch;

const ONE: Dual = Dual::constant(1.0);

pub(crate) fn turning_to_teme(date: Epoch) -> DualRotation { teme_to_gcrf(date, centuries(date, true)).revert() }

/// TEME to GCRF.
fn teme_to_gcrf(date: Epoch, tc: Dual) -> DualRotation {
    const C: Conventions = Conventions::Iers1996;
    let n = C.nutation(date, tc, false);
    let node = Dual::polynomial(C.arguments()[4], tc);
    let (_, cos) = Dual::polynomial(C.precession()[3], tc).sin_cos();
    let equinoxes = n.psi * cos + resolution_c7(date, node);
    let from_tod = nutation(C, tc, n.psi, n.epsilon).then(DualRotation::about(3, equinoxes));
    DualRotation::constant(gcrf_to_eme2000()).then(precession(C, tc).then(from_tod)).revert()
}

impl Earth {
    /// GCRF, or TEME, to ITRF.
    pub(crate) fn turning_to_itrf(&self, teme: bool, date: Epoch) -> DualRotation {
        let tc = centuries(date, true);
        let e = self.eop.at(date);
        let [dx, dy, px, py] = self.eop.varying(date);
        let [x, y, s] = self.eop.conventions.varying_pole(tc);
        let (x, y) = (x + dx, y + dy);
        let s = s - x * y * 0.5;
        let r2 = x * x + y * y;
        let z = (-(r2 - ONE)).sqrt() + ONE;
        let r = r2.sqrt();
        let (sin, cos) = ((s + y.atan2(x)) * 0.5).sin_cos();
        let xr = x + r;
        let (xc, xs, yc, ys) = (xr * cos, xr * sin, y * cos, y * sin);
        let cirf = DualRotation::normalized([z * (xc + ys), -(r * (yc + xs)), r * (xc - ys), z * (yc - xs)]);
        let spin = DualRotation::about(3, era(date, self.ut1_tai(date, &e)));
        const S_PRIME_RATE: f64 = -47e-6 * (TWO_PI / 1296000.0);
        let polar = DualRotation::about(1, py).then(DualRotation::about(2, px).then(DualRotation::about(3, tc * -S_PRIME_RATE))).revert();
        let itrf = cirf.then(spin.then(polar));
        if teme { teme_to_gcrf(date, tc).then(itrf) } else { itrf }
    }
}

/// Earth rotation angle, with UT1-TAI taken as constant.
fn era(date: Epoch, ut1_tai: f64) -> Dual {
    let dt = date.0.to_f64();
    let whole = 86400.0 * (dt as i64 / 86400) as f64;
    let rest = (dt - whole) + ut1_tai;
    Dual { v: (rest + whole) * ERA_1B + rest * ERA_1A + TWO_PI * 0.7790572732640, d: ERA_1B + ERA_1A }
}
