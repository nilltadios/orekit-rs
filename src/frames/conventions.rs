//! What differs between the 1996, 2003 and 2010 editions of the IERS conventions: precession, nutation, pole
//! coordinates, sidereal time and ocean tides.
use std::cell::RefCell;

use super::dual::Dual;
use super::poisson::{polynomial, polynomial_rate, Arguments, Series};
use super::series::{ARGUMENTS, ARGUMENTS_1996, GMST_MINUS_ERA, NUTATION_1996, TIDES, XYS};
use super::tables::*;
use super::{era_from_ut1, ERA_RATE};
use crate::math::fast::{cos, rint, sin, sin_cos, TWO_PI};
use crate::math::vector::linear_combination;
use crate::time::{Epoch, JULIAN_CENTURY, JULIAN_DAY};

pub(super) const ARC_SECOND: f64 = TWO_PI / 1296000.0;

/// How many poles each thread keeps, a power of two.
const KEPT: usize = 512;

// The series has more than a thousand terms, and whoever follows many orbits past the same measurements asks for the same dates again and again.
thread_local! { static POLES: RefCell<Vec<Option<((Conventions, Epoch), [f64; 3])>>> = const { RefCell::new(Vec::new()) }; }

/// Edition of the IERS conventions.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Conventions { Iers1996, Iers2003, Iers2010 }

/// Nutation at one date, with the parts of sidereal time that share its arguments.
pub(super) struct Nutation {
    /// Nutation in longitude and in obliquity.
    pub psi: Dual, pub epsilon: Dual,
    /// Nutation in longitude for sidereal time, summed in another order.
    pub plain_psi: f64,
    /// What sidereal time has besides the mean one (1996) or the Earth rotation angle, and besides nutation.
    pub complement: f64,
}

impl Conventions {
    pub const ALL: [Self; 3] = [Self::Iers1996, Self::Iers2003, Self::Iers2010];
    pub fn year(self) -> i32 { [1996, 2003, 2010][self as usize] }

    pub fn from_year(year: i32) -> Option<Self> {
        Some(match year { 1996 => Self::Iers1996, 2003 => Self::Iers2003, 2010 => Self::Iers2010, _ => return None })
    }

    pub(super) fn arguments(self) -> &'static [&'static [f64]; 14] {
        match self { Self::Iers1996 => &ARGUMENTS_1996, Self::Iers2003 => &ARGUMENTS_2003, Self::Iers2010 => &ARGUMENTS }
    }

    /// Precession angles psi, omega and chi, and the mean obliquity: polynomials in Julian centuries.
    pub(super) fn precession(self) -> &'static [&'static [f64]; 4] {
        match self { Self::Iers1996 => &PRECESSION_1996, Self::Iers2003 => &PRECESSION_2003, Self::Iers2010 => &PRECESSION_2010 }
    }

    pub(super) fn ocean_tides(self) -> &'static Series<3> {
        match self { Self::Iers1996 => &TIDES_1996, Self::Iers2003 => &TIDES_2003, Self::Iers2010 => &TIDES }
    }

    /// Coordinates X and Y of the pole, and s + XY/2.
    pub(super) fn pole(self, date: Epoch) -> [f64; 3] {
        let place = ((date.0.seconds ^ date.0.attos.rotate_left(32)) as u64).wrapping_mul(0x9e37_79b9_7f4a_7c15) as usize >> (usize::BITS - KEPT.trailing_zeros());
        if let Some((_, pole)) = POLES.with_borrow(|kept| kept.get(place).copied().flatten().filter(|(of, _)| *of == (self, date))) { return pole; }
        let a = Arguments::of(self.arguments(), date);
        let pole = match self { Self::Iers1996 => pole_1996(&a), Self::Iers2003 => XYS_2003.value(&a), Self::Iers2010 => XYS.value(&a) };
        POLES.with_borrow_mut(|kept| {
            kept.resize(KEPT, None);
            kept[place] = Some(((self, date), pole));
        });
        pole
    }

    /// The same with time derivatives.
    pub(super) fn varying_pole(self, tc: Dual) -> [Dual; 3] {
        let a = self.arguments().map(|c| Dual::polynomial(c, tc));
        match self {
            Self::Iers1996 => varying_pole_1996(tc, &a),
            Self::Iers2003 => XYS_2003.mixed::<3, 0>(tc, &a, 0, None).0,
            Self::Iers2010 => XYS.mixed::<3, 0>(tc, &a, 0, None).0,
        }
    }

    /// Without `sidereal`, the parts of sidereal time are left at zero, which is faster.
    pub(super) fn nutation(self, date: Epoch, tc: Dual, sidereal: bool) -> Nutation {
        let plain = sidereal.then(|| Arguments::of(self.arguments(), date));
        let plain = plain.as_ref();
        // each argument is evaluated as t * p + a
        let duals = self.arguments().map(|c| Dual::polynomial(c, tc));
        match self {
            Self::Iers1996 => {
                let ([psi, epsilon], [plain_psi]) = NUTATION_1996.mixed(tc, &duals, 0, plain);
                Nutation { psi, epsilon, plain_psi, complement: plain.map_or(0.0, |a| resolution_c7(date, Dual::constant(a.angle[5])).v) }
            }
            Self::Iers2003 => {
                let ([psi, epsilon, psi_planets, epsilon_planets], [plain_psi, plain_planets, complement]) = NUTATION_2003.mixed(tc, &duals, 4, plain);
                Nutation { psi: psi + psi_planets, epsilon: epsilon + epsilon_planets, plain_psi: plain_psi + plain_planets, complement }
            }
            Self::Iers2010 => {
                let ([psi, epsilon], [plain_psi, complement]) = NUTATION_2010.mixed(tc, &duals, 2, plain);
                Nutation { psi, epsilon, plain_psi, complement }
            }
        }
    }

    /// Greenwich mean sidereal time given UT1-TAI in seconds, and its derivative.
    pub(super) fn mean_sidereal_time(self, date: Epoch, ut1_tai: f64) -> (f64, f64) {
        let minus_era = match self {
            Self::Iers1996 => return gmst_1982(date, ut1_tai),
            Self::Iers2003 => GMST_MINUS_ERA_2003,
            Self::Iers2010 => GMST_MINUS_ERA,
        };
        let tc = date.since(Epoch::J2000) / JULIAN_CENTURY;
        (era_from_ut1(date, ut1_tai) + polynomial(minus_era, tc), ERA_RATE + polynomial_rate(minus_era, tc))
    }

    /// Greenwich apparent sidereal time, given UT1-TAI in seconds and the correction of the nutation in longitude.
    pub(super) fn apparent_sidereal_time(self, date: Epoch, ut1_tai: f64, n: &Nutation, dd_psi: f64) -> f64 {
        if self == Self::Iers1996 { gmst_1982(date, ut1_tai).0 + self.equation_of_equinoxes(date, n, dd_psi) }
        else { era_from_ut1(date, ut1_tai) + self.projected_nutation(date, n, dd_psi) + n.complement }
    }

    /// Nutation in longitude projected on the equator.
    fn projected_nutation(self, date: Epoch, n: &Nutation, dd_psi: f64) -> f64 {
        (n.plain_psi + dd_psi) * cos(polynomial(self.precession()[3], date.since(Epoch::J2000) / JULIAN_CENTURY))
    }

    /// The angle from true equator and equinox to TEME, 1996 conventions.
    pub(super) fn equation_of_equinoxes(self, date: Epoch, n: &Nutation, dd_psi: f64) -> f64 {
        self.projected_nutation(date, n, dd_psi) + n.complement
    }

    /// Converts between corrections of nutation (longitude, obliquity) and of the pole coordinates (X, Y).
    fn correction_factors(self, date: Epoch) -> (f64, f64) {
        let [psi, _, chi, obliquity] = self.precession();
        let tc = date.since(Epoch::J2000) / JULIAN_CENTURY;
        (sin(polynomial(obliquity, tc)), polynomial(psi, tc) * cos(obliquity[0]) - polynomial(chi, tc))
    }
    pub(super) fn to_pole_offsets(self, date: Epoch, [dd_psi, dd_epsilon]: [f64; 2]) -> [f64; 2] {
        let (sine, c) = self.correction_factors(date);
        [sine * dd_psi + c * dd_epsilon, dd_epsilon - c * sine * dd_psi]
    }
    pub(super) fn to_nutation_offsets(self, date: Epoch, [dx, dy]: [f64; 2]) -> [f64; 2] {
        let (sine, c) = self.correction_factors(date);
        let opc2 = 1.0 + c * c;
        [(dx - c * dy) / (sine * opc2), (dy + c * dx) / opc2]
    }
}

/// Whether IAU 1994 resolution C7 is in use, which it is since 1997-02-27T00:00:30 TAI.
pub(super) fn resolution_c7_applies(date: Epoch) -> bool { date >= Epoch(crate::time::TimeOffset { seconds: -89_726_370, attos: 0 }) }

/// IAU 1994 resolution C7, in use since 1997-02-27: terms of the equation of the equinoxes that depend on the Moon's node.
pub(super) fn resolution_c7(date: Epoch, node: Dual) -> Dual {
    if !resolution_c7_applies(date) { return Dual::constant(0.0); }
    node.sin_cos().0 * (0.00264 * ARC_SECOND) + (node + node).sin_cos().0 * (0.000063 * ARC_SECOND)
}

/// IAU 1982 Greenwich mean sidereal time and its derivative.
fn gmst_1982(date: Epoch, ut1_tai: f64) -> (f64, f64) {
    const SCALE: f64 = TWO_PI / JULIAN_DAY;
    const G: [f64; 4] = [24110.54841, 8640184.812866, 0.093104, -6.2e-6];
    let ut1 = date.0.to_f64() + ut1_tai;
    let t = ut1 / JULIAN_CENTURY;
    // seconds in the day, from midnight
    let in_day = ut1 + JULIAN_DAY / 2.0;
    let in_day = in_day - JULIAN_DAY * rint(in_day / JULIAN_DAY);
    let seconds = ((t * G[3] + G[2]) * t + G[1]) * t + G[0] + in_day;
    let rate = ((t * 3.0 * G[3] + 2.0 * G[2]) * t + G[1]) / JULIAN_CENTURY + 1.0;
    (seconds * SCALE, rate * SCALE)
}

pub(super) const X_1996: [f64; 5] = [0.0, 2004.3109 * ARC_SECOND, -0.42665 * ARC_SECOND, -0.198656 * ARC_SECOND, 0.0000140 * ARC_SECOND];
pub(super) const Y_1996: [f64; 5] = [-0.00013 * ARC_SECOND, 0.0, -22.40992 * ARC_SECOND, 0.001836 * ARC_SECOND, 0.0011130 * ARC_SECOND];

fn pole_1996(a: &Arguments) -> [f64; 3] {
    let [x, y] = XY_1996.value(a);
    let (t, f, d, node) = (a.tc, a.angle[3], a.angle[4], a.angle[5]);
    let ((sin1, cos1), (sin_fd, cos_fd)) = (sin_cos(node), sin_cos(2.0 * (f - d + node)));
    let sin2 = linear_combination([sin1, cos1], [cos1, sin1]);
    let s = |v: f64| v * ARC_SECOND;
    [polynomial(&X_1996, t) + SIN_OBLIQUITY_1996 * x + t * t * (s(0.00006) * cos1 + s(0.00204) * sin1 + s(0.00016) * cos_fd),
     polynomial(&Y_1996, t) + y + t * t * (s(-0.00231) * cos1 + s(-0.00014) * cos_fd),
     s(-0.00264) * sin1 + s(-0.00006) * sin2 + t * (s(0.00385) + t * (s(0.00074) * sin1 + s(0.00006) * sin_fd + t * s(-0.07259)))]
}

fn varying_pole_1996(t: Dual, a: &[Dual; 14]) -> [Dual; 3] {
    let ([x, y], []) = XY_1996.mixed(t, a, 0, None);
    let (f, d, node) = (a[2], a[3], a[4]);
    let ((sin1, cos1), (sin_fd, cos_fd)) = (node.sin_cos(), ((f - d + node) * 2.0).sin_cos());
    let sum = |v: [f64; 4]| linear_combination(v, [cos1.v, cos1.d, sin1.v, sin1.d]);
    let sin2 = Dual { v: linear_combination([sin1.v, cos1.v], [cos1.v, sin1.v]), d: sum([sin1.d, sin1.v, cos1.d, cos1.v]) };
    let (t2, s) = (t.square(), |v: f64| v * ARC_SECOND);
    [Dual::polynomial(&X_1996, t) + x * SIN_OBLIQUITY_1996 + t2 * (cos1 * s(0.00006) + sin1 * s(0.00204) + cos_fd * s(0.00016)),
     Dual::polynomial(&Y_1996, t) + y + t2 * (cos1 * s(-0.00231) + cos_fd * s(-0.00014)),
     sin1 * s(-0.00264) + sin2 * s(-0.00006) + ((t * s(-0.07259) + sin1 * s(0.00074) + sin_fd * s(0.00006)) * t + Dual::constant(s(0.00385))) * t]
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_kept_pole_is_that_of_its_date_and_edition() {
        let dates: Vec<Epoch> = (0..1000).map(|i| Epoch::J2000.shifted(1234.5 * i as f64)).collect();
        for conventions in [Conventions::Iers1996, Conventions::Iers2003, Conventions::Iers2010] {
            // another thread has kept nothing
            let fresh: Vec<_> = dates.iter().map(|&date| std::thread::spawn(move || conventions.pole(date)).join().unwrap()).collect();
            for _ in 0..2 { for (&date, fresh) in dates.iter().zip(&fresh) { for _ in 0..2 { assert_eq!(conventions.pole(date), *fresh); } } }
        }
    }
}
