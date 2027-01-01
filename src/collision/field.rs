//! Probability of collision with derivatives: the `Field` methods of Orekit's
//! `ssa.collision.shorttermencounter.probability.twod` and Hipparchus' `FieldUnivariateIntegrator`s.
pub mod encounter;
pub(crate) mod frames;
pub use encounter::{
    FieldCovarianceFrame, FieldEncounterLof, FieldShortTermEncounter2D, FieldStateCovariance,
    DEFAULT_TCA_TOLERANCE, DEFAULT_ZERO_THRESHOLD,
};

use super::{from_0_to_1, Method};
use crate::errors::{Error, Hipparchus};
use crate::math::fast;
use crate::math::field_lu::FieldLu;
use crate::math::gradient::Real;
use crate::math::scalar::Scalar;
use crate::math::special::field_erf;
use std::f64::consts::{E, PI, TAU};

/// Default absolute accuracy of `Laas2015`.
pub const LAAS_ACCURACY: f64 = 1e-30;
/// Default maximum number of terms of `Laas2015`.
pub const LAAS_MAX_TERMS: i32 = 37_000;
/// Default scaling threshold of `Laas2015`.
const LAAS_SCALING_THRESHOLD: f64 = 1e10;
/// Default maximum number of integrand evaluations of `Patera2005`.
pub const PATERA_MAX_EVAL: i32 = 50_000;
/// Threshold defining if miss distance and combined radius are considered equal in `Patera2005` (m).
const PATERA_EQUALITY_THRESHOLD: f64 = 1e-1;

/// Probability of collision and its bounds, as Orekit's `FieldProbabilityOfCollision`.
/// The bounds are zero for methods that give none.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FieldProbability<T> { pub value: T, pub lower: T, pub upper: T }

impl<T: Scalar> FieldProbability<T> {
    fn checked(value: T, lower: T, upper: T) -> Result<Self, Error> {
        for v in [value, lower, upper] { from_0_to_1(v.value())?; }
        Ok(Self { value, lower, upper })
    }
}

/// An encounter in the collision plane along the principal axes of the combined covariance, with derivatives:
/// position of the other object as seen from the reference (m), standard deviations (m), and combined radius (m).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FieldEncounter<T> { pub x: T, pub y: T, pub sigma_x: T, pub sigma_y: T, pub radius: T }

/// Hipparchus stops its search after so many steps.
fn erf<T: Scalar>(x: T) -> Result<T, Error> { field_erf(x).ok_or_else(|| Error::new(Hipparchus::MaxCountExceeded, [10_000.into()])) }

/// Which quadrature rule a [`FieldIntegrator`] uses, matching Hipparchus' `Field*Integrator` classes.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum IntegratorKind {
    Trapezoid,
    Simpson,
    MidPoint,
    Romberg,
}

impl IntegratorKind {
    pub const fn max_iterations(self) -> i32 {
        match self {
            Self::Trapezoid | Self::Simpson | Self::MidPoint => 64,
            Self::Romberg => 32,
        }
    }
}

/// 1D numerical integrator over numbers with derivatives, matching Hipparchus' `BaseAbstractFieldUnivariateIntegrator`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FieldIntegrator {
    pub kind: IntegratorKind,
    pub relative_accuracy: f64,
    pub absolute_accuracy: f64,
    pub min_iterations: i32,
    pub max_iterations: i32,
}

impl FieldIntegrator {
    pub const DEFAULT_RELATIVE_ACCURACY: f64 = 1.0e-6;
    pub const DEFAULT_ABSOLUTE_ACCURACY: f64 = 1.0e-15;
    pub const DEFAULT_MIN_ITERATIONS: i32 = 3;

    /// An error if the iteration bounds are invalid for `kind`.
    pub fn new(kind: IntegratorKind, relative_accuracy: f64, absolute_accuracy: f64, min_iterations: i32, max_iterations: i32) -> Result<Self, Error> {
        let new = Self { kind, relative_accuracy, absolute_accuracy, min_iterations, max_iterations };
        new.check()?;
        Ok(new)
    }

    fn check(&self) -> Result<(), Error> {
        let (min, max, most) = (self.min_iterations, self.max_iterations, self.kind.max_iterations());
        if min <= 0 { return Err(Error::new(Hipparchus::NumberTooSmallBoundExcluded, [min.into(), 0.into()])); }
        if max <= min { return Err(Error::new(Hipparchus::NumberTooSmallBoundExcluded, [max.into(), min.into()])); }
        if max > most { return Err(Error::new(Hipparchus::NumberTooLargeBoundExcluded, [max.into(), most.into()])); }
        Ok(())
    }

    pub const fn trapezoid() -> Self {
        Self { kind: IntegratorKind::Trapezoid, relative_accuracy: Self::DEFAULT_RELATIVE_ACCURACY, absolute_accuracy: Self::DEFAULT_ABSOLUTE_ACCURACY, min_iterations: Self::DEFAULT_MIN_ITERATIONS, max_iterations: 64 }
    }

    pub const fn simpson() -> Self {
        Self { kind: IntegratorKind::Simpson, relative_accuracy: Self::DEFAULT_RELATIVE_ACCURACY, absolute_accuracy: Self::DEFAULT_ABSOLUTE_ACCURACY, min_iterations: Self::DEFAULT_MIN_ITERATIONS, max_iterations: 64 }
    }

    pub const fn midpoint() -> Self {
        Self { kind: IntegratorKind::MidPoint, relative_accuracy: Self::DEFAULT_RELATIVE_ACCURACY, absolute_accuracy: Self::DEFAULT_ABSOLUTE_ACCURACY, min_iterations: Self::DEFAULT_MIN_ITERATIONS, max_iterations: 64 }
    }

    pub const fn romberg() -> Self {
        Self { kind: IntegratorKind::Romberg, relative_accuracy: Self::DEFAULT_RELATIVE_ACCURACY, absolute_accuracy: Self::DEFAULT_ABSOLUTE_ACCURACY, min_iterations: Self::DEFAULT_MIN_ITERATIONS, max_iterations: 32 }
    }

    /// Integrates `f` from `lower` to `upper` using at most `max_eval` evaluations.
    /// An error if the bounds or iteration counts are not possible, or more evaluations or iterations are needed.
    pub fn integrate<T: Scalar>(&self, max_eval: i32, f: impl Fn(T) -> T, lower: T, upper: T) -> Result<T, Error> {
        self.check()?;
        if lower.value() >= upper.value() { return Err(Error::new(Hipparchus::EndpointsNotAnInterval, [lower.value().into(), upper.value().into(), "false".into()])); }
        if max_eval < 0 { return Err(Error::new(Hipparchus::NumberTooSmall, [max_eval.into(), 0.into()])); }
        let mut evals = Counter::new(max_eval);
        let mut iters = Counter::new(self.max_iterations);
        let mut eval = |x: T| -> Result<T, Error> {
            evals.increment()?;
            Ok(f(x))
        };
        let converged = |old: T, cur: T| -> bool {
            let delta = Real::abs(cur - old).value();
            let rlimit = ((Real::abs(old) + Real::abs(cur)) * (0.5 * self.relative_accuracy)).value();
            delta <= rlimit || delta <= self.absolute_accuracy
        };
        match self.kind {
            IntegratorKind::Trapezoid => {
                let mut s = T::ZERO;
                let mut oldt = trapezoid_stage(&mut s, &mut eval, lower, upper, 0)?;
                iters.increment()?;
                loop {
                    let i = iters.count;
                    let t = trapezoid_stage(&mut s, &mut eval, lower, upper, i)?;
                    if i >= self.min_iterations && converged(oldt, t) {
                        return Ok(t);
                    }
                    oldt = t;
                    iters.increment()?;
                }
            }
            IntegratorKind::Simpson => {
                // In Hipparchus' FieldSimpsonIntegrator, minimalIterationCount == 1 calls stage(1) before stage(0),
                // hitting a NullPointerException on uninitialized s.
                if self.min_iterations == 1 {
                    eval(lower + (upper - lower) * 0.5)?;
                    return Err(Error::unchecked("Simpson's rule after one iteration"));
                }
                let mut trap_s = T::ZERO;
                let mut olds = T::ZERO;
                let mut oldt = trapezoid_stage(&mut trap_s, &mut eval, lower, upper, 0)?;
                loop {
                    let t = trapezoid_stage(&mut trap_s, &mut eval, lower, upper, iters.count)?;
                    iters.increment()?;
                    let s = (t * 4.0 - oldt) / 3.0;
                    if iters.count >= self.min_iterations && converged(olds, s) {
                        return Ok(s);
                    }
                    olds = s;
                    oldt = t;
                }
            }
            IntegratorKind::MidPoint => {
                let diff = upper - lower;
                let mid = lower + diff * 0.5;
                let mut oldt = diff * eval(mid)?;
                loop {
                    iters.increment()?;
                    let i = iters.count;
                    let np = 1i64 << (i - 1);
                    let mut sum = T::ZERO;
                    let spacing = diff / (np as f64);
                    let mut x = lower + spacing * 0.5;
                    for _ in 0..np {
                        sum = sum + eval(x)?;
                        x = x + spacing;
                    }
                    let t = (oldt + sum * spacing) * 0.5;
                    if i >= self.min_iterations && converged(oldt, t) {
                        return Ok(t);
                    }
                    oldt = t;
                }
            }
            IntegratorKind::Romberg => {
                let mut previous_row = [T::ZERO; 33];
                let mut current_row = [T::ZERO; 33];
                let mut trap_s = T::ZERO;
                current_row[0] = trapezoid_stage(&mut trap_s, &mut eval, lower, upper, 0)?;
                iters.increment()?;
                let mut olds = current_row[0];
                loop {
                    let i = iters.count;
                    std::mem::swap(&mut previous_row, &mut current_row);
                    current_row[0] = trapezoid_stage(&mut trap_s, &mut eval, lower, upper, i)?;
                    iters.increment()?;
                    for j in 1..=(i as usize) {
                        let r = ((1i64 << (2 * j)) - 1) as f64;
                        let t_ijm1 = current_row[j - 1];
                        current_row[j] = t_ijm1 + (t_ijm1 - previous_row[j - 1]) / r;
                    }
                    let s = current_row[i as usize];
                    if i >= self.min_iterations && converged(olds, s) {
                        return Ok(s);
                    }
                    olds = s;
                }
            }
        }
    }
}

struct Counter { count: i32, max: i32 }

impl Counter {
    fn new(max: i32) -> Self { Self { count: 0, max } }
    fn increment(&mut self) -> Result<(), Error> {
        if self.count > self.max - 1 { return Err(Error::new(Hipparchus::MaxCountExceeded, [self.max.into()])); }
        self.count += 1;
        Ok(())
    }
}

fn trapezoid_stage<T: Scalar>(s: &mut T, eval: &mut impl FnMut(T) -> Result<T, Error>, min: T, max: T, n: i32) -> Result<T, Error> {
    if n == 0 {
        let f_min = eval(min)?;
        let f_max = eval(max)?;
        *s = (max - min) * 0.5 * (f_min + f_max);
        Ok(*s)
    } else {
        let np = 1i64 << (n - 1);
        let mut sum = T::ZERO;
        let spacing = (max - min) / (np as f64);
        let mut x = min + spacing * 0.5;
        for _ in 0..np {
            sum = sum + eval(x)?;
            x = x + spacing;
        }
        *s = (*s + sum * spacing) * 0.5;
        Ok(*s)
    }
}

impl<T: Scalar> FieldEncounter<T> {
    /// Probability of collision by `method` with Orekit's default settings.
    /// An error for a singular covariance, if the integration fails, or if value or bounds are outside [0, 1].
    pub fn probability(&self, method: Method) -> Result<FieldProbability<T>, Error> {
        match method {
            Method::Alfano2005 => self.alfano(),
            Method::Alfriend1999 => self.alfriend(),
            Method::Alfriend1999Max => self.alfriend_max(),
            Method::Chan1997 => self.chan(),
            Method::Laas2015 => self.laas(LAAS_ACCURACY, LAAS_MAX_TERMS),
            Method::Patera2005 => self.patera_with(FieldIntegrator::trapezoid(), PATERA_MAX_EVAL),
        }
    }

    /// Squared Mahalanobis distance `FieldShortTermEncounter2DDefinition.computeSquaredMahalanobisDistance(xm, ym, sigmaX, sigmaY)`.
    /// An error if the diagonal covariance matrix is singular in `FieldLUDecomposition`.
    pub fn squared_distance(&self) -> Result<T, Error> {
        let lu = self.covariance_lu()?;
        Ok(self.mahalanobis_from_lu(&lu))
    }

    fn covariance_lu(&self) -> Result<FieldLu<T, 2>, Error> {
        Ok(FieldLu::new([[self.sigma_x * self.sigma_x, T::ZERO], [T::ZERO, self.sigma_y * self.sigma_y]]).ok_or(Hipparchus::SingularMatrix)?)
    }

    fn mahalanobis_from_lu(&self, lu: &FieldLu<T, 2>) -> T {
        let inv = lu.inverse();
        let prod = [
            T::ZERO + inv[0][0] * self.x + inv[0][1] * self.y,
            T::ZERO + inv[1][0] * self.x + inv[1][1] * self.y,
        ];
        T::ZERO + self.x * prod[0] + self.y * prod[1]
    }

    /// `Chan1997.compute(T, T, T, T, T)`.
    pub fn chan(&self) -> Result<FieldProbability<T>, Error> {
        let Self { x: xm, y: ym, sigma_x, sigma_y, radius } = *self;
        let u = radius.powi(2) / (sigma_x * sigma_y);
        let v = (xm / sigma_x).powi(2) + (ym / sigma_y).powi(2);

        let (ur, vr) = (u.value(), v.value());
        let m = if ur <= 0.01 || vr <= 1.0 {
            3
        } else if ur > 0.01 && ur <= 1.0 || vr > 1.0 && vr <= 9.0 {
            10
        } else if ur > 1.0 && ur <= 25.0 || vr > 9.0 && vr <= 25.0 {
            20
        } else {
            60
        };

        let exp_v = (v * -0.5).exp();
        let exp_uv = ((u + v) * -0.5).exp();
        let mut t = T::ONE;
        let mut s = T::ONE;
        let mut sum = T::ONE;

        let mut value = exp_v * t - exp_uv * t * sum;
        for i in 1..m {
            t = (v * 0.5) / f64::from(i) * t;
            s = (u * 0.5) / f64::from(i) * s;
            sum = sum + s;
            value = value + (exp_v * t - exp_uv * t * sum);
        }
        FieldProbability::checked(value, T::ZERO, T::ZERO)
    }

    /// `Alfriend1999.compute(T, T, T, T, T)`.
    pub fn alfriend(&self) -> Result<FieldProbability<T>, Error> {
        let lu = self.covariance_lu()?;
        let d2 = self.mahalanobis_from_lu(&lu);
        let det = lu.determinant();
        let value = (d2 * -0.5).exp() * self.radius.square() / (det.sqrt() * 2.0);
        FieldProbability::checked(value, T::ZERO, T::ZERO)
    }

    /// `Alfriend1999Max.compute(T, T, T, T, T)`.
    pub fn alfriend_max(&self) -> Result<FieldProbability<T>, Error> {
        let lu = self.covariance_lu()?;
        let d2 = self.mahalanobis_from_lu(&lu);
        let det = lu.determinant();
        let value = (self.radius * self.radius) / (d2 * det.sqrt() * E);
        FieldProbability::checked(value, T::ZERO, T::ZERO)
    }

    /// `Laas2015(accuracy, max_terms).compute(T, T, T, T, T)`.
    pub fn laas(&self, accuracy: f64, max_terms: i32) -> Result<FieldProbability<T>, Error> {
        let Self { x: xm, y: ym, sigma_x, sigma_y, radius } = *self;

        let xm_sq = xm.square();
        let ym_sq = ym.square();
        let sx_sq = sigma_x.square();
        let sy_sq = sigma_y.square();
        let two_sigma_xy = sigma_x * sigma_y * 2.0;
        let r_sq = radius.square();
        let r_fourth = r_sq.square();
        let r_sixth = r_fourth * r_sq;

        let p = sigma_x.square().inverse() * 0.5;
        let p_r_sq = p * r_sq;
        let phi_y = -(sx_sq / sy_sq) + 1.0;
        let omega_x = (xm / (sx_sq * 2.0)).pow(2.0);
        let omega_y = (ym / (sy_sq * 2.0)).pow(2.0);
        let omega_sum = omega_x + omega_y;
        let big_omega = phi_y * 0.5 + (omega_x + omega_y) / p;

        let minus_p = -p;
        let p_sq = p.square();
        let p_cubed = p * p_sq;
        let p_phi_y = p * phi_y;
        let phi_y_sq = phi_y.square();
        let p_r_sq_big_omega = p * r_sq * big_omega;
        let big_omega_plus_one = big_omega + 1.0;
        let p_sq_times_half_phi_y_sq_plus_one = p_sq * (phi_y_sq * 0.5 + 1.0);

        let alpha0 = ((xm_sq / sx_sq + ym_sq / sy_sq) * -0.5).exp() / two_sigma_xy;

        let l0 = alpha0 * (-(r_sq * minus_p).exp() + 1.0) / p;

        let u0_temp = alpha0 * (p_r_sq_big_omega.exp() - (r_sq * minus_p).exp()) / (p * big_omega_plus_one);
        let u0 = if u0_temp.value() > 1.0 { T::ONE } else { u0_temp };

        if u0.value() - l0.value() <= accuracy {
            // Orekit passes (u0, l0) as (lowerLimit, upperLimit) here.
            return FieldProbability::checked((u0 + l0) * 0.5, u0, l0);
        }

        let n1 = (2.0 * (E * (p * r_sq * big_omega_plus_one).value()).ceil()) as i32;
        let n2_inter = alpha0.value() * fast::exp(p_r_sq_big_omega.value())
            / (accuracy * p.value() * (TAU * f64::from(n1)).sqrt() * (1.0 + big_omega.value()));
        let n2 = (fast::log(n2_inter) / fast::log(2.0)).ceil() as i32;

        let n_max = n1.max(n2).wrapping_sub(1).min(max_terms);

        let rec0 = phi_y * 0.5 + 1.0;
        let rec1 = p * rec0 + omega_sum;
        let rec2 = p_sq_times_half_phi_y_sq_plus_one + p_phi_y * omega_y * 2.0;
        let rec3 = rec1 * rec1;

        let aux0 = r_sixth * p_cubed * phi_y_sq * omega_x;
        let aux1 = r_fourth * p_sq * phi_y;
        let aux2 = omega_x * rec0 * 2.0;
        let aux3 = phi_y * (omega_x * 2.0 + p * 1.5) + omega_sum;
        let aux4 = p_phi_y * rec0 * 2.0;
        let aux5 = p * (phi_y * 2.0 + 1.0);

        let mut k_plus_2 = T::from(2.0);
        let mut k_plus_3 = T::from(3.0);
        let mut k_plus_4 = T::from(4.0);
        let mut k_plus_5 = T::from(5.0);
        let mut half_y = T::from(2.5);

        let mut c0 = alpha0 * r_sq;
        let mut c1 = c0 * r_sq * 0.5 * rec1;
        let mut c2 = c0 * (r_fourth / 12.0) * (rec3 + rec2);
        let mut c3 = c0 * (r_sixth / 144.0) * (
            rec1 * (rec2 * 3.0 + rec3)
                + (p_cubed * 2.0) * (phi_y_sq * phi_y * 0.5 + 1.0)
                + p_sq * phi_y_sq * omega_y * 6.0
        );
        let initial = [c0, c1, c2, c3];

        let log10_threshold = fast::log10(LAAS_SCALING_THRESHOLD);
        let mut sum = T::ZERO;
        let mut rescaling_counter = T::ZERO;
        let init_limit = n_max.clamp(0, 4) as usize;
        for &term in &initial[..init_limit] {
            sum = sum + term;
            if sum.value() > LAAS_SCALING_THRESHOLD {
                rescaling_counter = rescaling_counter + log10_threshold;
                c0 = c0 / LAAS_SCALING_THRESHOLD;
                c1 = c1 / LAAS_SCALING_THRESHOLD;
                c2 = c2 / LAAS_SCALING_THRESHOLD;
                c3 = c3 / LAAS_SCALING_THRESHOLD;
                sum = sum / LAAS_SCALING_THRESHOLD;
            }
        }

        for _ in 0..n_max - 4 {
            if sum.value() > LAAS_SCALING_THRESHOLD {
                rescaling_counter = rescaling_counter + log10_threshold;
                c0 = c0 / LAAS_SCALING_THRESHOLD;
                c1 = c1 / LAAS_SCALING_THRESHOLD;
                c2 = c2 / LAAS_SCALING_THRESHOLD;
                c3 = c3 / LAAS_SCALING_THRESHOLD;
                sum = sum / LAAS_SCALING_THRESHOLD;
            }

            let denominator = k_plus_4 * k_plus_3;

            let mut temp = c3 * (rec1 + aux5 * k_plus_3);
            temp = temp - c2 * p_r_sq * (aux4 * half_y + aux3) / k_plus_4;
            temp = temp + c1 * aux1 * (p_phi_y * half_y + aux2) / denominator;
            temp = temp - c0 * aux0 / (denominator * k_plus_2);
            temp = temp * (r_sq / (k_plus_4 * k_plus_5));

            c0 = c1;
            c1 = c2;
            c2 = c3;
            c3 = temp;

            k_plus_2 = k_plus_3;
            k_plus_3 = k_plus_4;
            k_plus_4 = k_plus_5;
            k_plus_5 = k_plus_5 + 1.0;
            half_y = half_y + 1.0;

            sum = sum + c3;
        }

        let value = sum * (rescaling_counter * fast::log(10.0) - p_r_sq).exp();
        FieldProbability::checked(value, l0, u0)
    }

    /// `Alfano2005.compute(T, T, T, T, T)`.
    pub fn alfano(&self) -> Result<FieldProbability<T>, Error> {
        let Self { x: xm, y: ym, sigma_x, sigma_y, radius } = *self;

        let m = alfano_order_m(xm.value(), ym.value(), sigma_x.value(), sigma_y.value(), radius.value());
        let x_step = radius * (0.5 / f64::from(m));
        let x0 = x_step * 0.015 - radius;
        let minus_two_sx_sq = sigma_x.square() * -2.0;
        let root_two_sy = sigma_y * 2.0f64.sqrt();
        let r_sq = radius.square();

        let recurrent = |x: T| -> Result<T, Error> {
            let r2_minus_x2_sqrt = (r_sq - x.square()).sqrt();
            let x_minus_xm = x - xm;
            let x_plus_xm = x + xm;
            let e1 = erf((r2_minus_x2_sqrt - ym) / root_two_sy)?;
            let e2 = erf((-(r2_minus_x2_sqrt + ym)) / root_two_sy)?;
            Ok((e1 - e2) * ((x_minus_xm.square() / minus_two_sx_sq).exp() + (x_plus_xm.square() / minus_two_sx_sq).exp()))
        };

        let m0 = recurrent(x0)? * 2.0;

        let mut m_even_sum = T::ZERO;
        for i in 1..m {
            let x2i = x_step * (2.0 * f64::from(i)) - radius;
            m_even_sum = m_even_sum + recurrent(x2i)?;
        }

        let other_term = (xm.square() / (sigma_x * sigma_x * -2.0)).exp()
            * (erf((radius - ym) / root_two_sy)? - erf((-(radius + ym)) / root_two_sy)?);
        let m_even = (m_even_sum + other_term) * 2.0;

        let mut m_odd_sum = T::ZERO;
        for i in 1..=m {
            let x2i_1 = x_step * (2.0 * f64::from(i) - 1.0) - radius;
            m_odd_sum = m_odd_sum + recurrent(x2i_1)?;
        }
        let m_odd = m_odd_sum * 4.0;

        let factor = x_step / (sigma_x * (3.0 * (8.0 * PI).sqrt()));
        let value = factor * (m0 + m_even + m_odd);
        FieldProbability::checked(value, T::ZERO, T::ZERO)
    }

    /// `Patera2005.compute(T, T, T, T, T, customIntegrator, customMaxNbOfEval)` with a [`FieldIntegrator`].
    pub fn patera_with(&self, integrator: FieldIntegrator, max_eval: i32) -> Result<FieldProbability<T>, Error> {
        self.patera(|f, lo, hi| integrator.integrate(max_eval, f, lo, hi))
    }

    /// `Patera2005` with an arbitrary integrator from `0` to `2*pi`.
    pub fn patera(&self, integrate: impl Fn(&dyn Fn(T) -> T, T, T) -> Result<T, Error>) -> Result<FieldProbability<T>, Error> {
        let Self { x: xm, y: ym, sigma_x, sigma_y, radius } = *self;
        let two_pi = T::from(TAU);
        let miss_distance = (xm.square() + ym.square()).sqrt().value();
        let radius_real = radius.value();
        let scale = sigma_y / sigma_x;
        let sigma = sigma_y;

        let value = if miss_distance > radius_real + PATERA_EQUALITY_THRESHOLD {
            let integral = integrate(&|theta| patera_common(xm, ym, scale, sigma, radius, theta), T::ZERO, two_pi)?;
            -(integral / two_pi)
        } else if miss_distance < radius_real - PATERA_EQUALITY_THRESHOLD {
            let integral = integrate(&|theta| patera_common(xm, ym, scale, sigma, radius, theta), T::ZERO, two_pi)?;
            T::ONE - integral / two_pi
        } else {
            let integral = integrate(&|theta| patera_special(xm, ym, scale, sigma, radius, theta), T::ZERO, two_pi)?;
            integral / two_pi
        };

        FieldProbability::checked(value, T::ZERO, T::ZERO)
    }
}

fn alfano_order_m(xm: f64, ym: f64, sigma_x: f64, sigma_y: f64, radius: f64) -> i32 {
    let m = (radius * 5.0 / fast::min(fast::min(sigma_x, sigma_y), fast::min(sigma_x, (xm * xm + ym * ym).sqrt()))) as i32;
    const LOWER_LIMIT: i32 = 10;
    const UPPER_LIMIT: i32 = 10_000;
    m.clamp(LOWER_LIMIT, UPPER_LIMIT)
}

fn patera_common<T: Scalar>(xm: T, ym: T, scale: T, sigma: T, radius: T, theta: T) -> T {
    let (sin_theta, cos_theta) = theta.sin_cos();
    let x_prime = scale * xm + scale * radius * cos_theta;
    let y_prime = ym + radius * sin_theta;
    let r_sq = x_prime * x_prime + y_prime * y_prime;
    ((r_sq / sigma.square()) * -0.5).exp()
        * (radius * scale * (xm * cos_theta + ym * sin_theta) + scale * radius.square())
        / r_sq
}

fn patera_special<T: Scalar>(xm: T, ym: T, scale: T, sigma: T, radius: T, theta: T) -> T {
    let (sin_theta, cos_theta) = theta.sin_cos();
    let x_prime = scale * xm + scale * radius * cos_theta;
    let y_prime = ym + radius * sin_theta;
    let r_sq = x_prime.square() + y_prime.square();
    let sigma_sq = sigma * sigma;
    let one_over_two_sigma_sq = (sigma_sq * 2.0).inverse();
    let r_sq_over_two_sigma_sq = r_sq * one_over_two_sigma_sq;
    radius * scale * (xm * cos_theta + ym * sin_theta + radius)
        * ((-one_over_two_sigma_sq)
            * (r_sq_over_two_sigma_sq
                * (r_sq_over_two_sigma_sq
                    * (r_sq_over_two_sigma_sq
                        * (r_sq_over_two_sigma_sq * (-1.0 / 720.0) + 1.0 / 24.0)
                        - 1.0 / 6.0)
                    + 0.5)
                - 1.0))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::math::gradient::Gradient;
    use crate::math::scalar::{Derivative1, Derivative2};

    const ACCURATE: [Method; 4] = [Method::Alfano2005, Method::Chan1997, Method::Laas2015, Method::Patera2005];

    #[test]
    fn methods_and_derivatives_match_finite_differences() {
        let base = [12.0, -7.0, 45.0, 80.0, 6.0];
        let e = FieldEncounter {
            x: Gradient::<5>::variable(0, base[0]),
            y: Gradient::<5>::variable(1, base[1]),
            sigma_x: Gradient::<5>::variable(2, base[2]),
            sigma_y: Gradient::<5>::variable(3, base[3]),
            radius: Gradient::<5>::variable(4, base[4]),
        };
        let plain = |b: [f64; 5], m: Method| FieldEncounter { x: b[0], y: b[1], sigma_x: b[2], sigma_y: b[3], radius: b[4] }.probability(m).unwrap().value;
        for method in [Method::Alfano2005, Method::Alfriend1999, Method::Alfriend1999Max, Method::Chan1997, Method::Laas2015, Method::Patera2005] {
            let p = e.probability(method).unwrap();
            assert!((p.value.v - plain(base, method)).abs() < 1e-13, "{method:?}");
            let h = 1e-5;
            for k in 0..5 {
                let (mut hi, mut lo) = (base, base);
                hi[k] += h;
                lo[k] -= h;
                let fd = (plain(hi, method) - plain(lo, method)) / (2.0 * h);
                assert!((p.value.d[k] - fd).abs() < 1e-7 * (1.0 + fd.abs()), "{method:?} var {k}: {} vs {fd}", p.value.d[k]);
            }
        }
        let first = plain(base, ACCURATE[0]);
        for m in &ACCURATE[1..] {
            assert!((plain(base, *m) / first - 1.0).abs() < 0.03, "{m:?}");
        }
    }

    #[test]
    fn univariate_derivatives_and_integrators() {
        let make1 = |v: f64, d: f64| Derivative1 { v, d };
        let make2 = |v: f64, d: f64| Derivative2 { v, d, dd: 0.0 };
        let e1 = FieldEncounter { x: make1(1.0, 0.3), y: make1(0.5, -0.2), sigma_x: make1(40.0, 0.1), sigma_y: make1(45.0, 0.2), radius: make1(15.0, 0.05) };
        let e2 = FieldEncounter { x: make2(1.0, 0.3), y: make2(0.5, -0.2), sigma_x: make2(40.0, 0.1), sigma_y: make2(45.0, 0.2), radius: make2(15.0, 0.05) };
        let ref_p = e1.patera_with(FieldIntegrator::trapezoid(), PATERA_MAX_EVAL).unwrap().value;
        for integrator in [
            FieldIntegrator::trapezoid(),
            FieldIntegrator::simpson(),
            FieldIntegrator::new(IntegratorKind::MidPoint, 1e-4, 1e-15, 3, 64).unwrap(),
            FieldIntegrator::romberg(),
        ] {
            let p1 = e1.patera_with(integrator, PATERA_MAX_EVAL).unwrap_or_else(|e| panic!("{integrator:?}: {e}")).value;
            let p2 = e2.patera_with(integrator, PATERA_MAX_EVAL).unwrap_or_else(|e| panic!("{integrator:?}: {e}")).value;
            assert!((p1.v - ref_p.v).abs() < 1e-4 && (p1.d - ref_p.d).abs() < 1e-4, "{integrator:?}");
            assert!((p2.v - p1.v).abs() < 1e-12 && (p2.d - p1.d).abs() < 1e-12, "{integrator:?}");
        }
        // Simpson with min_iterations == 1 fails just like Hipparchus FieldSimpsonIntegrator.
        let s1 = FieldIntegrator::new(IntegratorKind::Simpson, 1e-6, 1e-15, 1, 64).unwrap();
        assert!(e1.patera_with(s1, PATERA_MAX_EVAL).is_err());
    }
}
