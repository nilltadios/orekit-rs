//! Attitude without torque at dates with derivatives. The attitude at the start and the moments have none.
use super::{Inertia, TorqueFree};
use crate::attitude::Motion;
use crate::coordinates::{FieldRotation, FieldTurn, Triple};
use crate::math::field_elliptic::{complete, FieldElliptic};
use crate::math::gradient::Real;
use crate::math::scalar::Scalar;
use crate::math::{Convention, Vector3};
use crate::propagation::field::ode::{integrate, Control, Method, Problem, Stretch};
use crate::errors::{Error, Hipparchus};
use crate::time::{Epoch, FieldEpoch};

/// The counterpart of [`TorqueFree`] for one kind of numbers. The angle about the angular momentum is integrated anew for each of these.
pub struct FieldTorqueFree<T> {
    start: Epoch, reference: FieldEpoch<T>, moments: [T; 3], amplitudes: [T; 3],
    jacobi: FieldElliptic<T>, time_scale: T, period: T, slope: T,
    to_aligned: FieldRotation<T>, to_body: FieldRotation<T>,
    steps: Vec<Stretch<T>>, per_period: T,
}

/// The part of the angle that is not linear in time.
struct Quadrature<'a, T> { jacobi: &'a FieldElliptic<T>, time_scale: T, reference: T, b: T, c: T, d: T, steps: Vec<Stretch<T>> }

impl<T: Scalar> Problem<T> for Quadrature<'_, T> {
    fn slope(&mut self, t: T, _: &[T]) -> Result<Vec<T>, Error> {
        let sn = self.jacobi.values((t - self.reference) * self.time_scale).sn;
        Ok(vec![self.b / (self.c + self.d * sn.square())])
    }
    fn step(&mut self, part: &Stretch<T>, _: bool, _: bool) -> Result<(), Error> { self.steps.push(part.clone()); Ok(()) }
}

fn zxz<T: Scalar>(phi: T, theta: T, psi: T) -> Result<FieldRotation<T>, Hipparchus> {
    let turn = |axis, angle| FieldRotation::from_axis_angle(Triple::fixed(axis), angle, Convention::FrameTransform);
    let last = turn(Vector3::PLUS_I, theta)?.compose(turn(Vector3::PLUS_K, psi)?, Convention::FrameTransform);
    Ok(turn(Vector3::PLUS_K, phi)?.compose(last, Convention::FrameTransform))
}

impl TorqueFree {
    /// Whether two of them are the same one.
    pub(crate) fn is(&self, other: &Self) -> bool { std::sync::Arc::ptr_eq(&self.given, &other.given) }

    /// The same motion for dates with derivatives. An error where Orekit fails too.
    pub fn with_derivatives<T: Scalar>(&self) -> Result<FieldTorqueFree<T>, Error> { FieldTorqueFree::new(self.start, &self.given.0, self.given.1) }
}

impl<T: Scalar> FieldTorqueFree<T> {
    fn new(start: Epoch, motion: &Motion, inertia: [Inertia; 3]) -> Result<Self, Error> {
        let [(_, a1), (_, a2), (_, a3)] = inertia;
        let [i1, i2, i3] = inertia.map(|i| T::from(i.0));
        let [n1, n2, n3] = [a1, a2, a3].map(|a| Triple::<T>::fixed(a).unit());
        let (n1, n2, n3) = (n1?, n2?, n3?);
        let n3 = if a1.cross(a2).dot(a3) > 0.0 { n3 } else { -n3 };
        let rate = Triple::<T>::fixed(motion.rate);
        let (o1, o2, o3) = (rate.dot(n1), rate.dot(n2), rate.dot(n3));
        let momentum = Triple::sum([i1 * o1, i2 * o2, i3 * o3], [n1, n2, n3]);
        // the axes stay right-handed
        let above = |a: T, b: T| (a - b).value() > 0.0;
        let mut sorted = [(i1, n1), (i2, n2), (i3, n3)];
        let swap12 = |[a, b, c]: [(T, Triple<T>); 3]| [b, a, (c.0, -c.1)];
        if above(sorted[0].0, sorted[1].0) { sorted = swap12(sorted); }
        if above(sorted[1].0, sorted[2].0) { let [a, b, c] = sorted; sorted = [(a.0, -a.1), c, b]; }
        if above(sorted[0].0, sorted[1].0) { sorted = swap12(sorted); }
        let (o12, o22, o32) = (o1.square(), o2.square(), o3.square());
        let energy = i1 * o12 + i2 * o22 + i3 * o32;
        let m2 = i1.square() * o12 + i2.square() * o22 + i3.square() * o32;
        let separatrix = if energy.is_zero() { T::ZERO } else { m2 / energy };
        let clockwise = (separatrix - sorted[1].0).value() < 0.0;
        if clockwise {
            let [a, b, c] = sorted;
            sorted = [c, (b.0, -b.1), a];
        }
        let moments = sorted.map(|s| s.0);
        let [i1, i2, i3] = moments;
        let (i32, i31, i21) = (i3 - i2, i3 - i1, i2 - i1);
        let to_body = FieldRotation::aligning([Triple::fixed(Vector3::PLUS_I), Triple::fixed(Vector3::PLUS_J)], [sorted[0].1, sorted[1].1])?;
        let ([x, y, z], [mx, my, mz]) = (to_body.apply_inverse(rate).0, to_body.apply_inverse(momentum).0);
        let first = zxz(T::ZERO, (mz / Triple([mx, my, mz]).norm()).acos(), mx.atan2(my))?;
        let to_aligned = first.compose_inverse(to_body.compose_inverse(FieldRotation::fixed(motion.rotation), Convention::VectorOperator), Convention::VectorOperator);

        let (low, high) = (m2 - energy * i1, energy * i3 - m2);
        let time_scale = Real::copysign((i32 * low / (i1 * i2 * i3)).sqrt(), if clockwise { -z } else { z });
        let amplitudes = [(high / (i1 * i31)).sqrt(), (high / (i2 * i32)).sqrt(), Real::copysign((low / (i3 * i31)).sqrt(), z)];
        let k2 = if energy.is_zero() { T::ZERO } else { i21 * high / (i32 * low) };
        let jacobi = FieldElliptic::new(k2);
        let period = complete(k2) * 4.0 / time_scale;
        let reference = if amplitudes[0].is_zero() { T::ZERO } else if (x.abs() - y.abs()).value() >= 0.0 {
            let t = jacobi.arcsn(y / amplitudes[1]) / time_scale;
            if x.value() >= 0.0 { -t } else { t - period * 0.5 }
        } else {
            let t = jacobi.arccn(x / amplitudes[0]) / time_scale;
            if y.value() >= 0.0 { -t } else { t }
        };
        if !period.value().is_finite() || !reference.value().is_finite() { return Err(Error::refused("the motion of this body has no period")); }
        let slope = m2.sqrt() / i3;
        let mut problem = Quadrature { jacobi: &jacobi, time_scale, reference, b: slope * i32 * i31, c: i1 * i32, d: i3 * i21, steps: Vec::new() };
        let size = period.value();
        // as in Orekit, the absolute tolerance is negative for a negative period
        let control = Control { min: (1.0e-6 * size).abs(), max: (1.0e-2 * size).abs(), absolute: vec![slope.value() * size * 1.0e-13], relative: vec![1.0e-13], first: None };
        integrate(&mut problem, &Method::DormandPrince853(control), None, T::ZERO, vec![T::ZERO], period)?;
        let steps = problem.steps;
        let end = steps.last().expect("the integration has steps").to.t;
        let per_period = steps.last().expect("the integration has steps").at(end).y[0];
        Ok(Self { start, reference: FieldEpoch::from(start).shifted_by(reference), moments, amplitudes, jacobi, time_scale, period, slope, to_aligned, to_body, steps, per_period })
    }

    /// The integral some seconds after the start, in the first period.
    fn integral(&self, t: T) -> T {
        let forward = self.period.value() > 0.0;
        let after = |s: &Stretch<T>| { let over = (t - s.to.t).value(); if forward { over > 0.0 } else { over < 0.0 } };
        self.steps[self.steps.partition_point(after).min(self.steps.len() - 1)].at(t).y[0]
    }

    pub fn at(&self, date: &FieldEpoch<T>) -> Result<FieldTurn<T>, Error> {
        let v = self.jacobi.values(date.since(&self.reference) * self.time_scale);
        let ([s1, s2, s3], [i1, i2, _], t) = (self.amplitudes, self.moments, self.time_scale);
        let rate = Triple([v.cn * s1, v.sn * s2, v.dn * s3]);
        // the signs of the first two are those of Orekit
        let acceleration = Triple([s1 * t * v.cn * v.dn, s2 * t * -v.sn * v.dn, s3 * t * -self.jacobi.m * v.sn * v.cn]);
        let dt = date.since_epoch(self.start);
        let psi = (i1 * rate.0[0]).atan2(i2 * rate.0[1]);
        let theta = (rate.0[2] / self.slope).acos();
        let periods = (dt / self.period).value().floor() as i32 as f64;
        let phi = dt * self.slope + (self.per_period * periods + self.integral(dt - self.period * periods));
        let turned = zxz(phi, theta, psi)?.compose(self.to_aligned, Convention::VectorOperator);
        Ok(FieldTurn { rotation: self.to_body.compose(turned, Convention::VectorOperator), rate: self.to_body.apply(rate), acceleration: self.to_body.apply(acceleration) })
    }
}
