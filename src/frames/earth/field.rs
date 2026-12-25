//! The frames of the Earth at dates with derivatives. Orekit has these formulas a second time for such dates and adds them up in another order, so they are here a second
//! time too, for any kind of numbers. The rates of the frames that are turned by precession and nutation come from the same formulas for a date that moves.
use super::super::poisson::Series;
use super::super::series::{NUTATION_1996, XYS};
use super::super::sidereal::{centuries, earth_rotation_angle, polynomial};
use super::super::tables::{NUTATION_2003, NUTATION_2010, PZ90_11, SIN_OBLIQUITY_1996, XY_1996, XYS_2003};
use super::super::conventions::{resolution_c7_applies, Conventions, ARC_SECOND, X_1996, Y_1996};
use super::super::{Chain, Earth, FieldKinematicTransform, FieldStaticTransform, FieldTransform, Helmert};
use super::super::equinox::gcrf_to_eme2000;
use super::{EarthFrame, VEIS_START};
use crate::coordinates::{FieldPlace, FieldRotation, FieldTurn, Triple};
use crate::math::fast::TWO_PI;
use crate::math::scalar::{Derivative1, Derivative2, Scalar};
use crate::math::{Convention, Rotation, Vector3};
use crate::time::{FieldEpoch, JULIAN_DAY};
use std::cell::OnceCell;

/// Mean rate of the Earth (rad/s), and the turn of the Earth against the origin of its longitudes (rad per century).
const RATE: f64 = 7.292115146706979e-5;
const S_PRIME_RATE: f64 = -47e-6 * ARC_SECOND;

/// The first sums of a series, those from number `from` on, for the arguments of the Moon, the Sun and the planets.
fn sums<T: Scalar, const K: usize, const D: usize>(series: &Series<K>, from: usize, tc: T, a: &[T; 14], known: &Phases<T>) -> [T; D] {
    std::array::from_fn(|k| {
        let sum = &series.sums[from + k];
        let mut high = sum.high.iter().peekable();
        let total = sum.terms.iter().enumerate().fold(T::ZERO, |total, (i, &(j, s, c))| {
            let (sin, cos) = known.at(j as usize, || phase(series, j as usize, a));
            total + match high.next_if(|h| h.0 as usize == i) {
                Some(&(_, s, c)) => polynomial(s, tc) * sin + polynomial(c, tc) * cos,
                None => sin * s + cos * c,
            }
        });
        total + polynomial(sum.polynomial, tc)
    })
}

/// The phase of a term: the sum of the arguments, each some times.
fn phase<T: Scalar, const K: usize>(series: &Series<K>, term: usize, a: &[T; 14]) -> T {
    let (group, lane) = (&series.multipliers[term / 8], term % 8);
    let times = a.iter().zip(&group[1..]).filter(|(_, m)| m[lane] != 0).map(|(&a, m)| a * f64::from(m[lane]));
    times.reduce(|sum, x| sum + x).unwrap_or(T::ZERO)
}

/// Sines and cosines of the phases, which several sums need.
struct Phases<T>(Vec<OnceCell<(T, T)>>);

impl<T: Scalar> Phases<T> {
    fn new<const K: usize>(series: &Series<K>) -> Self { Self((0..series.multipliers.len() * 8).map(|_| OnceCell::new()).collect()) }
    fn at(&self, term: usize, phase: impl FnOnce() -> T) -> (T, T) { *self.0[term].get_or_init(|| phase().sin_cos()) }
}

/// Nutation at one date with derivatives, with the parts of sidereal time that share its arguments; see [`super::super::conventions::Nutation`].
struct FieldNutation<T> { psi: T, epsilon: T, sidereal: Option<[T; 2]> }

impl Conventions {
    /// Without `sidereal`, the parts of sidereal time are left out, which is faster.
    fn nutation_at<T: Scalar>(self, date: &FieldEpoch<T>, sidereal: bool) -> FieldNutation<T> {
        let tc = centuries(date);
        let a = self.arguments().map(|c| polynomial(c, tc));
        match self {
            Self::Iers1996 => {
                let [psi, epsilon] = sums(&NUTATION_1996, 0, tc, &a, &Phases::new(&NUTATION_1996));
                let node = a[4];
                let c7 = || if resolution_c7_applies(date.date) { node.sin() * (0.00264 * ARC_SECOND) + (node + node).sin() * (0.000063 * ARC_SECOND) } else { T::ZERO };
                FieldNutation { psi, epsilon, sidereal: sidereal.then(|| [psi, c7()]) }
            }
            Self::Iers2003 => {
                let known = Phases::new(&NUTATION_2003);
                let [psi, epsilon, psi_planets, epsilon_planets] = sums(&NUTATION_2003, 0, tc, &a, &known);
                FieldNutation { psi: psi + psi_planets, epsilon: epsilon + epsilon_planets, sidereal: sidereal.then(|| {
                    let [psi, planets, complement] = sums(&NUTATION_2003, 4, tc, &a, &known);
                    [psi + planets, complement]
                }) }
            }
            Self::Iers2010 => {
                let known = Phases::new(&NUTATION_2010);
                let [psi, epsilon] = sums(&NUTATION_2010, 0, tc, &a, &known);
                FieldNutation { psi, epsilon, sidereal: sidereal.then(|| sums(&NUTATION_2010, 2, tc, &a, &known)) }
            }
        }
    }

    fn obliquity_at<T: Scalar>(self, date: &FieldEpoch<T>) -> T { polynomial(self.precession()[3], centuries(date)) }

    /// Coordinates X and Y of the pole, and s + XY/2.
    fn pole_at<T: Scalar>(self, date: &FieldEpoch<T>) -> [T; 3] {
        let tc = centuries(date);
        let a = self.arguments().map(|c| polynomial(c, tc));
        match self {
            Self::Iers1996 => pole_1996(tc, &a),
            Self::Iers2003 => sums(&XYS_2003, 0, tc, &a, &Phases::new(&XYS_2003)),
            Self::Iers2010 => sums(&XYS, 0, tc, &a, &Phases::new(&XYS)),
        }
    }
}

fn pole_1996<T: Scalar>(t: T, a: &[T; 14]) -> [T; 3] {
    let [x, y] = sums(&XY_1996, 0, t, a, &Phases::new(&XY_1996));
    let (f, d, node, t2) = (a[2], a[3], a[4], t.square());
    let ((sin1, cos1), (sin_fd, cos_fd)) = (node.sin_cos(), ((f - d + node) * 2.0).sin_cos());
    let sin2 = T::combine([sin1, cos1], [cos1, sin1]);
    let s = |v: f64| v * ARC_SECOND;
    [polynomial(&X_1996, t) + x * SIN_OBLIQUITY_1996 + t2 * (cos1 * s(0.00006) + sin1 * s(0.00204) + cos_fd * s(0.00016)),
     polynomial(&Y_1996, t) + y + t2 * (cos1 * s(-0.00231) + cos_fd * s(-0.00014)),
     sin1 * s(-0.00264) + sin2 * s(-0.00006) + ((t * s(-0.07259) + sin1 * s(0.00074) + sin_fd * s(0.00006)) * t + s(0.00385)) * t]
}

/// A turn about an axis that is not zero.
fn about<T: Scalar>(axis: Vector3, angle: T, convention: Convention) -> FieldRotation<T> {
    FieldRotation::from_axis_angle(Triple::fixed(axis), angle, convention).expect("the axis is not zero")
}

/// Three turns, one after the other.
fn turns<T: Scalar>(turns: [(Vector3, T); 3]) -> FieldRotation<T> {
    let c = Convention::FrameTransform;
    let [a, b, d] = turns.map(|(axis, angle)| about(axis, angle, c));
    a.compose(b.compose(d, c), c)
}

/// What several frames need at one date with derivatives, computed at most once.
pub(in super::super) struct FieldInstant<'a, T> {
    pub earth: &'a Earth,
    pub date: FieldEpoch<T>,
    /// Whether sidereal time is needed.
    sidereal: bool,
    nutation: OnceCell<FieldNutation<T>>,
    /// UT1-TAI (s), which has no derivatives here, as in Orekit.
    ut1_tai: OnceCell<f64>,
}

impl<'a, T: Scalar> FieldInstant<'a, T> {
    pub fn new(earth: &'a Earth, date: FieldEpoch<T>, sidereal: bool) -> Self { Self { earth, date, sidereal, nutation: OnceCell::new(), ut1_tai: OnceCell::new() } }

    fn nutation(&self) -> &FieldNutation<T> { self.nutation.get_or_init(|| self.earth.eop.conventions.nutation_at(&self.date, self.sidereal)) }

    /// The parts of sidereal time that come with nutation, also if they were not expected to be needed.
    fn equinoxes(&self) -> [T; 2] { self.nutation().sidereal.or_else(|| self.earth.eop.conventions.nutation_at(&self.date, true).sidereal).expect("it was asked for") }

    fn ut1_tai(&self) -> f64 { *self.ut1_tai.get_or_init(|| self.earth.ut1_tai(self.date.date, &self.earth.eop.at(self.date.date))) }

    /// To mean of date, true of date or the ecliptic, from the frame above; None for other frames.
    fn precessing(&self, frame: EarthFrame) -> Option<FieldRotation<T>> {
        let (c, frame_transform) = (self.earth.eop.conventions, Convention::FrameTransform);
        Some(match frame {
            EarthFrame::Mod => {
                let [psi, omega, chi, obliquity] = c.precession();
                let tc = centuries(&self.date);
                let bias = Rotation::from_axis_angle(Vector3::PLUS_I, obliquity[0], frame_transform);
                FieldRotation::fixed(bias).compose(turns([(Vector3::PLUS_K, -polynomial(psi, tc)), (Vector3::PLUS_I, -polynomial(omega, tc)), (Vector3::PLUS_K, polynomial(chi, tc))]), frame_transform)
            }
            EarthFrame::Tod => {
                let (n, mean) = (self.nutation(), c.obliquity_at(&self.date));
                let [dd_psi, dd_epsilon] = self.earth.eop.equinox_corrections(&self.date);
                turns([(Vector3::PLUS_I, mean), (Vector3::PLUS_K, -(n.psi + dd_psi)), (Vector3::PLUS_I, -(mean + (n.epsilon + dd_epsilon)))])
            }
            EarthFrame::Ecliptic => about(Vector3::MINUS_I, c.obliquity_at(&self.date), Convention::VectorOperator),
            _ => return None,
        })
    }

    /// The equation of the equinoxes, or for the later conventions nutation projected on the equator alone.
    fn projected(&self) -> T {
        let [dd_psi, _] = self.earth.eop.equinox_corrections(&self.date);
        (self.equinoxes()[0] + dd_psi) * self.earth.eop.conventions.obliquity_at(&self.date).cos()
    }

    fn apparent_sidereal_time(&self) -> T {
        let (c, [_, complement]) = (self.earth.eop.conventions, self.equinoxes());
        if c == Conventions::Iers1996 { c.sidereal_time_at(&self.date, self.ut1_tai()) + (self.projected() + complement) }
        else { earth_rotation_angle(&self.date, self.ut1_tai()) + self.projected() + complement }
    }

    /// True of date to TEME.
    pub fn teme(&self) -> FieldRotation<T> { about(Vector3::PLUS_K, self.projected() + self.equinoxes()[1], Convention::FrameTransform) }

    fn cirf(&self) -> FieldRotation<T> {
        let ([x, y, s], [dx, dy]) = (self.earth.eop.conventions.pole_at(&self.date), self.earth.eop.celestial_pole_offsets(&self.date));
        let (x, y) = (x + dx, y + dy);
        let s = s - x * y * 0.5;
        let r2 = x * x + y * y;
        let z = (-(r2 - 1.0)).sqrt() + 1.0;
        let r = r2.sqrt();
        let (sin, cos) = ((s + y.atan2(x)) * 0.5).sin_cos();
        let xr = x + r;
        let (xc, xs, yc, ys) = (xr * cos, xr * sin, y * cos, y * sin);
        FieldRotation::normalized([z * (xc + ys), -(r * (yc + xs)), r * (xc - ys), z * (yc - xs)])
    }

    /// The steps with a rate that is known by itself or zero; None for the others.
    fn uniform(&self, frame: EarthFrame) -> Option<(FieldRotation<T>, Triple<T>)> {
        let (date, eop, c) = (&self.date, &self.earth.eop, Convention::FrameTransform);
        Some(match frame {
            EarthFrame::Gcrf => (FieldRotation::IDENTITY, Triple::ZERO),
            EarthFrame::Eme2000 => (FieldRotation::fixed(gcrf_to_eme2000()), Triple::ZERO),
            EarthFrame::Gtod => (about(Vector3::PLUS_K, self.apparent_sidereal_time(), c), Triple([T::ZERO, T::ZERO, T::ZERO + (eop.length_of_day(date) * (-1.0 / JULIAN_DAY) + 1.0) * RATE])),
            EarthFrame::Cirf => (self.cirf(), Triple::ZERO),
            EarthFrame::Tirf => (about(Vector3::PLUS_K, earth_rotation_angle(date, self.ut1_tai()), c), along_pole((eop.length_of_day(date) / JULIAN_DAY - 1.0) * -RATE)),
            EarthFrame::Itrf | EarthFrame::ItrfEquinox => {
                let ([x, y], tc) = (eop.pole(date), centuries(date));
                (turns([(Vector3::PLUS_I, y), (Vector3::PLUS_J, x), (Vector3::PLUS_K, tc * -S_PRIME_RATE)]).revert(), Triple::ZERO)
            }
            EarthFrame::Veis1950 => {
                let days = (date.since_epoch(VEIS_START) + (self.earth.utc.offset_from_tai(date.date).to_f64() + 0.0)) / JULIAN_DAY;
                let part = days - f64::from(days.value() as i32);
                let angle = (days * 0.17202179573714597e-1 + part * TWO_PI + 1.746647708617871).remainder_of(TWO_PI);
                (about(Vector3::PLUS_K, angle, Convention::VectorOperator), along_pole(T::from(-7.292115146705209e-5)))
            }
            _ => return None,
        })
    }

    /// The same date as one that moves or accelerates. As in Orekit it loses its own derivatives, see [`FieldEpoch::moving`], and so the rates have none.
    fn with<D: Scalar>(&self, shift: D) -> FieldInstant<'a, D> { FieldInstant::new(self.earth, FieldEpoch::from(self.date.date).shifted_by(shift), false) }

    /// From the frame above to this one, for a frame that is not brought from one realization to another.
    fn step<L: FieldDetail<T>>(&self, frame: EarthFrame) -> L {
        self.uniform(frame).map_or_else(|| L::precessing(self, frame), |(rotation, rate)| L::cut(FieldTurn::uniform(rotation, rate).into()))
    }

    /// From the frame above to this one.
    pub fn to<L: FieldDetail<T>>(&self, frame: EarthFrame) -> L {
        match frame {
            EarthFrame::Realization(version) => {
                let (raw, of_data): (L, _) = (self.step(EarthFrame::Itrf), self.earth.eop.itrf_version(self.date.date));
                if of_data == version { raw } else { raw.then(&of_data.through(version, |h| L::helmert(h, &self.date))) }
            }
            EarthFrame::Pz9011 => L::helmert(&PZ90_11, &self.date),
            _ => self.step(frame),
        }
    }
}

fn along_pole<T: Scalar>(rate: T) -> Triple<T> { Triple([rate * 0.0, rate * 0.0, rate * 1.0]) }

/// What differs between changes of frame with derivatives of more or less detail, for the frames of the Earth.
pub trait FieldDetail<T: Scalar>: Chain {
    /// The same change without what this kind does not have.
    #[doc(hidden)]
    fn cut(change: FieldTransform<T>) -> Self;
    #[doc(hidden)]
    fn helmert(h: &Helmert, date: &FieldEpoch<T>) -> Self;
    #[doc(hidden)]
    #[expect(private_interfaces)]
    fn precessing(at: &FieldInstant<'_, T>, frame: EarthFrame) -> Self;
}

const PRECESSING: &str = "all other frames are known by themselves";

#[expect(private_interfaces)]
impl<T: Scalar> FieldDetail<T> for FieldStaticTransform<T> {
    fn cut(change: FieldTransform<T>) -> Self { change.at_rest() }
    fn helmert(h: &Helmert, date: &FieldEpoch<T>) -> Self {
        let dt = date.since_epoch(h.epoch);
        Self { translation: h.moving(dt).position_shifted_by(dt), rotation: h.turned(dt) }
    }
    fn precessing(at: &FieldInstant<'_, T>, frame: EarthFrame) -> Self { Self { translation: Triple::ZERO, rotation: at.precessing(frame).expect(PRECESSING) } }
}

#[expect(private_interfaces)]
impl<T: Scalar> FieldDetail<T> for FieldKinematicTransform<T> {
    fn cut(change: FieldTransform<T>) -> Self { change.kinematic() }
    fn helmert(h: &Helmert, date: &FieldEpoch<T>) -> Self { FieldTransform::helmert(h, date).kinematic() }
    fn precessing(at: &FieldInstant<'_, T>, frame: EarthFrame) -> Self {
        let rotation = at.precessing(frame).expect(PRECESSING);
        let moving = FieldTurn::from(at.with(Derivative1::variable(at.date.shift.part())).precessing(frame).expect(PRECESSING));
        FieldTransform::from(FieldTurn::uniform(rotation, whole(moving.rate))).kinematic()
    }
}

#[expect(private_interfaces)]
impl<T: Scalar> FieldDetail<T> for FieldTransform<T> {
    fn cut(change: FieldTransform<T>) -> Self { change }
    fn helmert(h: &Helmert, date: &FieldEpoch<T>) -> Self {
        let dt = date.since_epoch(h.epoch);
        Self::from(h.moving(dt).shifted_by(dt)).then(&FieldTurn::uniform(h.turned(dt), Triple::fixed(h.rate)).into())
    }
    fn precessing(at: &FieldInstant<'_, T>, frame: EarthFrame) -> Self {
        let rotation = at.precessing(frame).expect(PRECESSING);
        let bent = FieldTurn::from(at.with(Derivative2::variable(at.date.shift.part())).precessing(frame).expect(PRECESSING));
        FieldTurn { rotation, rate: whole(bent.rate), acceleration: whole(bent.acceleration) }.into()
    }
}

/// Numbers of the kind that a date is made of, from the parts of what moves.
fn whole<T: Scalar>(Triple(v): Triple<T::Part>) -> Triple<T> { Triple(v.map(T::whole)) }

impl Helmert {
    fn moving<T: Scalar>(&self, _: T) -> FieldPlace<T> { FieldPlace::fixed([self.translation, self.velocity, Vector3::ZERO]) }

    fn turned<T: Scalar>(&self, dt: T) -> FieldRotation<T> {
        let turn = Triple::sum_fixed([T::ONE, dt], [self.angles, self.rate]);
        let angle = turn.norm();
        // the smallest normal number
        if angle.value() < f64::MIN_POSITIVE { return FieldRotation::IDENTITY; }
        FieldRotation::from_axis_angle(turn, angle, Convention::VectorOperator).expect("the angle is not zero")
    }
}
