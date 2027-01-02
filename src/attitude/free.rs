//! Attitude without torque (`TorqueFree`).
mod field;
pub use field::FieldTorqueFree;

use super::Motion;
use crate::errors::{Error, Hipparchus};
use crate::math::elliptic::{complete, Elliptic};
use crate::math::fast::{acos, atan2};
use crate::math::{Convention, Rotation, Vector3};
use crate::propagation::{integrate, Failure, Problem, Step, Steps};
use crate::time::Epoch;
use std::sync::Arc;

/// A moment of inertia (kg m^2, or in any unit) about an axis of the body.
pub type Inertia = (f64, Vector3);

/// How a rigid body turns, by Euler's equations. The angle about the angular momentum is integrated once over a period.
#[derive(Clone)]
pub struct TorqueFree {
    start: Epoch,
    /// What it was made from.
    given: Arc<(Motion, [Inertia; 3])>,
    /// When the body is on the major axis of its polhode.
    reference: Epoch,
    /// Moments in order, so that the body circles about the third axis.
    moments: [f64; 3],
    /// The amplitudes of the rates about these axes.
    amplitudes: [f64; 3],
    jacobi: Elliptic, time_scale: f64, period: f64, slope: f64,
    to_aligned: Rotation, to_body: Rotation,
    steps: Vec<Step<1>>, per_period: f64,
}

/// The part of the angle that is not linear in time.
struct Quadrature<'a> { jacobi: &'a Elliptic, time_scale: f64, reference: f64, b: f64, c: f64, d: f64, steps: Vec<Step<1>> }

impl Problem<1> for Quadrature<'_> {
    fn slope(&mut self, t: f64, _: &[f64; 1]) -> [f64; 1] {
        let sn = self.jacobi.values((t - self.reference) * self.time_scale).sn;
        [self.b / (self.c + self.d * sn * sn)]
    }
    fn accepted(&mut self, step: &mut Step<1>) {
        step.prepare(self);
        self.steps.push(step.clone());
    }
}

fn zxz(phi: f64, theta: f64, psi: f64) -> Rotation {
    let turn = |axis, angle| Rotation::from_axis_angle(axis, angle, Convention::FrameTransform);
    let last = turn(Vector3::PLUS_I, theta).compose(turn(Vector3::PLUS_K, psi), Convention::FrameTransform);
    turn(Vector3::PLUS_K, phi).compose(last, Convention::FrameTransform)
}

impl TorqueFree {
    /// From an attitude, whose rate counts, and the moments about the principal axes. An error where Orekit fails too.
    pub fn new(start: Epoch, motion: Motion, inertia: [Inertia; 3]) -> Result<Self, Error> {
        let [(i1, a1), (i2, a2), (i3, a3)] = inertia;
        let (n1, n2, n3) = (a1.normalize(), a2.normalize(), a3.normalize());
        let n3 = if a1.cross(a2).dot(a3) > 0.0 { n3 } else { -n3 };
        let rate = motion.rate;
        let (o1, o2, o3) = (rate.dot(n1), rate.dot(n2), rate.dot(n3));
        let momentum = Vector3::combine([i1 * o1, i2 * o2, i3 * o3], [n1, n2, n3]);
        // the axes stay right-handed
        let swap12 = |[a, b, c]: [Inertia; 3]| [b, a, (c.0, -c.1)];
        let swap23 = |[a, b, c]: [Inertia; 3]| [(a.0, -a.1), c, b];
        let mut sorted = [(i1, n1), (i2, n2), (i3, n3)];
        if sorted[0].0 > sorted[1].0 { sorted = swap12(sorted); }
        if sorted[1].0 > sorted[2].0 { sorted = swap23(sorted); }
        if sorted[0].0 > sorted[1].0 { sorted = swap12(sorted); }
        let (o12, o22, o32) = (o1 * o1, o2 * o2, o3 * o3);
        let energy = i1 * o12 + i2 * o22 + i3 * o32;
        let m2 = i1 * i1 * o12 + i2 * i2 * o22 + i3 * i3 * o32;
        let separatrix = if energy == 0.0 { 0.0 } else { m2 / energy };
        let clockwise = separatrix < sorted[1].0;
        if clockwise {
            let [a, b, c] = sorted;
            sorted = [c, (b.0, -b.1), a];
        }
        let moments = sorted.map(|s| s.0);
        let [i1, i2, i3] = moments;
        let (i32, i31, i21) = (i3 - i2, i3 - i1, i2 - i1);
        let to_body = Rotation::aligning([Vector3::PLUS_I, Vector3::PLUS_J], [sorted[0].1, sorted[1].1]);
        let (rate, momentum) = (to_body.apply_inverse(rate), to_body.apply_inverse(momentum));
        let first = zxz(0.0, acos(momentum.z / momentum.norm()), atan2(momentum.x, momentum.y));
        let to_aligned = first.compose_inverse(to_body.compose_inverse(motion.rotation, Convention::VectorOperator), Convention::VectorOperator);

        let time_scale = (i32 * (m2 - energy * i1) / (i1 * i2 * i3)).sqrt().copysign(if clockwise { -rate.z } else { rate.z });
        let amplitudes = [((energy * i3 - m2) / (i1 * i31)).sqrt(), ((energy * i3 - m2) / (i2 * i32)).sqrt(), ((m2 - energy * i1) / (i3 * i31)).sqrt().copysign(rate.z)];
        let k2 = if energy == 0.0 { 0.0 } else { i21 * (energy * i3 - m2) / (i32 * (m2 - energy * i1)) };
        let jacobi = Elliptic::new(k2);
        let period = 4.0 * complete(k2) / time_scale;
        let reference = if amplitudes[0] == 0.0 { 0.0 } else if rate.x.abs() >= rate.y.abs() {
            let t = jacobi.arcsn(rate.y / amplitudes[1]);
            if rate.x >= 0.0 { -t / time_scale } else { t / time_scale - 0.5 * period }
        } else {
            let t = jacobi.arccn(rate.x / amplitudes[0]);
            if rate.y >= 0.0 { -t / time_scale } else { t / time_scale }
        };
        // Orekit integrates over a period
        if period.is_nan() { return Err(Error::new(Hipparchus::NanAppearingDuringIntegration, [f64::NAN.into()])); }
        if !period.is_finite() || !reference.is_finite() { return Err(Error::refused("the satellite turns in no period that is a number")); }
        let slope = m2.sqrt() / i3;
        let mut problem = Quadrature { jacobi: &jacobi, time_scale, reference, b: slope * i32 * i31, c: i1 * i32, d: i3 * i21, steps: Vec::new() };
        // as in Orekit, the absolute tolerance is negative for a negative period
        let limits = Steps { min: (1.0e-6 * period).abs(), max: (1.0e-2 * period).abs(), absolute: [slope * period * 1.0e-13], relative: [1.0e-13] };
        // without a number at the start, the first step of Orekit has no length that is one
        integrate(&mut problem, &[0.0], period, &limits, &[], |_, _, _| ()).map_err(|why| if why == Failure::NotANumber(0.0) { Failure::NotANumber(f64::NAN) } else { why })?;
        let steps = problem.steps;
        let per_period = steps.last().ok_or_else(|| Error::unchecked("there is no step"))?.y1[0];
        Ok(Self { start, given: Arc::new((motion, inertia)), reference: start.shifted(reference), moments, amplitudes, jacobi, time_scale, period, slope, to_aligned, to_body, steps, per_period })
    }

    /// The integral some seconds after the start, in the first period.
    fn integral(&self, t: f64) -> f64 {
        let after = |s: &Step<1>| if self.period > 0.0 { t > s.t1 } else { t < s.t1 };
        let k = self.steps.partition_point(after).min(self.steps.len() - 1);
        self.steps[k].inside(t).1[0]
    }

    pub fn at(&self, date: Epoch) -> Motion {
        let v = self.jacobi.values(date.since(self.reference) * self.time_scale);
        let ([s1, s2, s3], [i1, i2, _], t) = (self.amplitudes, self.moments, self.time_scale);
        let rate = Vector3::new(s1 * v.cn, s2 * v.sn, s3 * v.dn);
        // the signs of the first two are those of Orekit
        let acceleration = Vector3::new(s1 * t * v.cn * v.dn, s2 * t * -v.sn * v.dn, s3 * t * -self.jacobi.m * v.sn * v.cn);
        let dt = date.since(self.start);
        let psi = atan2(i1 * rate.x, i2 * rate.y);
        let theta = acos(rate.z / self.slope);
        let periods = (dt / self.period).floor() as i32 as f64;
        let phi = self.slope * dt + (periods * self.per_period + self.integral(dt - periods * self.period));
        let turned = zxz(phi, theta, psi).compose(self.to_aligned, Convention::VectorOperator);
        Motion {
            rotation: self.to_body.compose(turned, Convention::VectorOperator), rate: self.to_body.apply(rate), acceleration: self.to_body.apply(acceleration),
        }
    }
}
