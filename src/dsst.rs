//! Semi-analytical propagation as by Orekit's `DSSTPropagator`: mean equinoctial elements change slowly, so their rates, averaged over an
//! orbit, can be integrated in steps of many hours.
mod coefficients;
mod hansen;
mod osculating;
mod quadrature;
mod surface;
mod term;
mod tesseral;
mod third_body;
mod zonal;
pub use osculating::{mean_elements, osculating_elements, ShortPeriods};
pub(crate) use osculating::mean_orbit;
use tesseral::Tesseral;
use third_body::ThirdBody;
use zonal::Zonal;

use crate::atmosphere::Drag;
use crate::bodies::{Body, Ephemeris, Moment};
use crate::frames::Earth;
use crate::math::fast::normalize_angle;
use crate::math::gradient::Triple;
use crate::math::Vector3;
use crate::propagation::{self, integrate, Failure, Problem, Step, Steps, Sunlight};
use crate::time::Epoch;
pub(crate) use osculating::Orbit;
use std::cell::RefCell;
use std::f64::consts::PI;
use surface::Surface;
use term::Term;

/// Mean equinoctial elements: semi-major axis (m), eccentricity vector (k along ex, h along ey), inclination vector (q along hx, p along
/// hy) and mean longitude argument (rad), in this order.
pub type Elements = [f64; 6];

/// Spherical harmonics of the gravity field without normalization, by degree and order.
#[derive(Clone, Debug)]
pub struct Harmonics { pub mu: f64, pub radius: f64, pub degree: usize, pub order: usize, pub c: Vec<Vec<f64>>, pub s: Vec<Vec<f64>> }

/// Forces on a satellite in GCRF. Of the Earth's gravity, besides the attraction of its centre, those parts that a field is given for.
#[derive(Clone, Copy)]
pub struct Forces<'a> {
    pub mu: f64,
    pub zonal: Option<&'a Harmonics>,
    /// With the turning rate of the Earth (rad/s), which decides what is in resonance.
    pub tesseral: Option<(&'a Harmonics, f64)>,
    /// Effect of the square of J2 of this field.
    pub j2_squared: Option<&'a Harmonics>,
    /// Without it, the axis of the gravity field is that of the orbit's frame.
    pub earth: Option<&'a Earth>,
    /// Attraction of other bodies, with the gravitational coefficient of each.
    pub bodies: Option<(&'a Ephemeris, &'a [(Body, f64)])>,
    /// Pressure of sunlight, with an ephemeris that has the Sun.
    pub sunlight: Option<(Sunlight, &'a Ephemeris)>,
    pub drag: Option<Drag<'a>>,
}

/// The averaged equations for orbits near one of them, which decides how many terms count.
pub struct Averaged<'a> { forces: Forces<'a>, zonal: Option<Zonal<'a>>, tesseral: Option<Tesseral<'a>>, bodies: Vec<(Body, ThirdBody)>, surface: Vec<Surface<'a>> }

impl<'a> Averaged<'a> {
    /// `short` if osculating elements are wanted too. `None` if the orbit is not an ellipse.
    pub fn new(forces: Forces<'a>, date: Epoch, first: &State, short: bool) -> Option<Self> {
        let x = Auxiliary::of(first);
        let new = Self { forces, zonal: None, tesseral: None,
            bodies: forces.bodies.map_or(Vec::new(), |(e, bodies)| bodies.iter().map(|&(b, gm)| (b, ThirdBody::new(gm, &x, e.position(b, Moment::new(date))))).collect()),
            surface: [forces.sunlight.zip(forces.earth).map(|((light, e), earth)| propagation::Forces { mu: forces.mu, sunlight: Some((light, e, earth)), ..Default::default() }),
                forces.drag.map(|drag| propagation::Forces { mu: forces.mu, drag: Some(drag), ..Default::default() })].into_iter().flatten().map(Surface::new).collect() };
        new.again(date, first, short)
    }

    /// The same for another orbit. As in Orekit, what was decided about other bodies stays.
    fn again(mut self, date: Epoch, first: &State, short: bool) -> Option<Self> { self.restart(date, first, short).then_some(self) }

    fn restart(&mut self, date: Epoch, first: &State, short: bool) -> bool {
        let x = Auxiliary::of(first);
        let Forces { zonal, tesseral, earth, .. } = self.forces;
        if !x.is_elliptic() { return false; }
        self.zonal = zonal.map(|f| Zonal::new(f, &x, f.mu, to_inertial(earth, date).apply(Vector3::PLUS_K), short));
        self.tesseral = tesseral.map(|(f, rate)| Tesseral::new(f, rate, &x, f.mu, short));
        true
    }

    /// How the mean elements change in a second. Not numbers if the orbit is not an ellipse.
    pub fn rates(&mut self, date: Epoch, state: &State) -> Elements {
        let mut rates = self.perturbations(date, state);
        for (r, n) in rates.iter_mut().zip(newtonian(&Auxiliary::of(state), self.forces.mu)) { *r += n; }
        rates
    }

    /// The same by all but the central attraction.
    pub fn perturbations(&mut self, date: Epoch, state: &State) -> Elements {
        let x = Auxiliary::of(state);
        if !x.is_elliptic() { return [f64::NAN; 6]; }
        let Forces { mu, zonal, tesseral, .. } = self.forces;
        let mut sum = [0.0; 6];
        let mut add = |rates: Elements| for (s, r) in sum.iter_mut().zip(rates) { *s += r; };
        if self.zonal.is_some() || self.tesseral.is_some() {
            let axes = to_inertial(self.forces.earth, date);
            if let (Some(z), Some(f)) = (&self.zonal, zonal) { add(z.rates(&x, f.mu, axes.apply(Vector3::PLUS_K))); }
            if let (Some(t), Some((f, _))) = (&mut self.tesseral, tesseral) { add(t.rates(&x, f.mu, axes)); }
        }
        if let Some(f) = self.forces.j2_squared { add(j2_squared(&x, f.mu, f)); }
        if let Some((e, _)) = self.forces.bodies {
            let moment = Moment::new(date);
            for (b, t) in &self.bodies { add(t.rates(&x, mu, e.position(*b, moment))); }
        }
        for s in &mut self.surface { add(s.rates(&x, date, state)); }
        sum
    }
}

fn to_inertial(earth: Option<&Earth>, date: Epoch) -> crate::math::Rotation { earth.map_or(crate::math::Rotation::IDENTITY, |e| e.gcrf_to_itrf(date, None).rotation.revert()) }

/// Mean elements and mass after propagation.
pub type State = [f64; 7];

/// Whether elements are averaged.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Kind { Mean, Osculating }

struct Motion<'a, 's> { averaged: Averaged<'a>, start: Epoch, short: Option<&'s RefCell<ShortPeriods<'a>>> }

impl Problem<7> for Motion<'_, '_> {
    fn slope(&mut self, t: f64, y: &State) -> State {
        let [a, k, h, q, p, l] = self.averaged.rates(self.start.shifted(t), y);
        [a, k, h, q, p, l, 0.0]
    }
    /// The quadrature depends on where a force acts for the first time.
    fn every_point(&self) -> bool { self.averaged.surface.iter().any(Surface::undecided) }
    fn accepted(&mut self, step: &mut Step<7>) {
        let Some(short) = self.short else { return };
        let half = (step.t1 - step.t0) / 2.0;
        let points = [0.0, 1.0, 2.0].map(|i| {
            let t = half * i + step.t0;
            (self.start.shifted(t), step.at(t, self).1)
        });
        short.replace(self.averaged.short_periods(&points.map(|(date, y)| (date, Orbit::mean(&y), y[6]))));
    }
}

/// Gives that date after rounding, and the mean elements then with their slope.
pub(crate) type Interpolate<'s> = dyn FnMut(Epoch) -> (Epoch, State, State) + 's;

/// A mean orbit that can be followed step by step.
pub(crate) struct Mean<'a> { motion: Motion<'a, 'a>, state: State }

struct Walk<'a, F> { motion: Motion<'a, 'a>, see: F, begun: bool, stopped: bool }

impl<F: FnMut(Epoch, &ShortPeriods, &mut Interpolate) -> bool> Problem<7> for Walk<'_, F> {
    fn slope(&mut self, t: f64, y: &State) -> State {
        if self.stopped { return [f64::NAN; 7]; }
        let slope = self.motion.slope(t, y);
        // Orekit's filters ask for the short-period terms only after the first slope, which changes the Hansen coefficients
        if !self.begun { (self.begun, self.stopped) = (true, !self.motion.averaged.restart(self.motion.start, y, true)); }
        slope
    }
    fn every_point(&self) -> bool { self.motion.every_point() }
    fn accepted(&mut self, step: &mut Step<7>) {
        let Self { motion, see, stopped, .. } = self;
        if *stopped { return; }
        let start = motion.start;
        let end = start.shifted(step.t1);
        let short = motion.averaged.short_periods(&[(end, Orbit::mean(&step.y1), step.y1[6])]);
        *stopped = !see(end, &short, &mut |date| {
            let t = date.since(start);
            let y = step.at(t, motion).1;
            (start.shifted(t), y, step.rates(t))
        });
    }
}

impl<'a> Mean<'a> {
    pub fn new(forces: Forces<'a>, given: Kind, date: Epoch, state: &State) -> Result<Self, Failure> {
        let (first, averaged) = begin(forces, given, date, state, false)?;
        Ok(Self { motion: Motion { averaged, start: date, short: None }, state: first.state(state[6]) })
    }

    pub fn state(&self) -> &State { &self.state }

    /// Goes to another date.
    pub fn advance(&mut self, date: Epoch, steps: &Steps<7>) -> Result<(), Failure> {
        let duration = date.since(self.motion.start);
        self.state = integrate(&mut self.motion, &self.state, duration, steps, &[], |_, _, _| ())?.y;
        self.motion.start = date;
        Ok(())
    }

    /// Shows each step up to `end`: the date at which it ends, the short-period terms there, and the elements inside. Stops when `see` returns false.
    pub fn walk(self, end: Epoch, steps: &Steps<7>, see: impl FnMut(Epoch, &ShortPeriods, &mut Interpolate) -> bool) -> Result<(), Failure> {
        let Motion { averaged, start, .. } = self.motion;
        let averaged = averaged.again(start, &self.state, false).ok_or(Failure::Singular)?;
        let mut walk = Walk { motion: Motion { averaged, start, short: None }, see, begun: false, stopped: false };
        match integrate(&mut walk, &self.state, end.since(start), steps, &[], |_, _, _| ()) { Err(e) if !walk.stopped => Err(e), _ => Ok(()) }
    }
}

/// The mean orbit at the start and the averaged equations, with short-period terms if they are wanted.
fn begin<'a>(forces: Forces<'a>, given: Kind, start: Epoch, state: &State, short: bool) -> Result<(Orbit, Averaged<'a>), Failure> {
    let (first, averaged) = if given == Kind::Osculating {
        let (orbit, averaged) = osculating::converted(forces, start, Orbit::mean(state), state[6], osculating::SEARCH).ok_or(Failure::Singular)?;
        let averaged = averaged.again(start, &orbit.state(state[6]), short);
        (orbit, averaged)
    } else { (Orbit::mean(state), Averaged::new(forces, start, state, short)) };
    Ok((first, averaged.ok_or(Failure::Singular)?))
}

/// Integrates mean elements (Dormand-Prince 8(5,3)). The state holds elements of the first kind; the result, and those `output` gets at the dates `wanted`, which go from the
/// start towards the end, are of the second.
#[allow(clippy::too_many_arguments)]
pub fn propagate(forces: Forces, [given, kind]: [Kind; 2], start: Epoch, state: &State, end: Epoch, steps: &Steps<7>, wanted: &[Epoch], mut output: impl FnMut(usize, &State)) -> Result<State, Failure> {
    let short = kind == Kind::Osculating;
    let (first, mut averaged) = begin(forces, given, start, state, short)?;
    let at_start = if short { averaged.short_periods(&[(start, first, state[6])]) } else { ShortPeriods::none(forces.earth) };
    let near = RefCell::new(at_start.clone());
    let times: Vec<f64> = wanted.iter().map(|d| d.since(start)).collect();
    let duration = end.since(start);
    let done = integrate(&mut Motion { averaged, start, short: short.then_some(&near) }, &first.state(state[6]), duration, steps, &times, |i, y, _| {
        if !short { return output(i, y); }
        // the terms of the first step are not used at the start if time goes backwards
        let terms = near.borrow();
        output(i, &if times[i] == 0.0 && duration < 0.0 { &at_start } else { &terms }.add_to(wanted[i], &Orbit::mean(y), y[6]));
    })?;
    Ok(if short { near.borrow().add_to(end, &Orbit::mean(&done.y), done.y[6]) } else { done.y })
}

/// Numbers that depend on the elements only.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Auxiliary<T = f64> {
    pub a: T, pub k: T, pub h: T, pub q: T, pub p: T, pub longitude: T,
    pub e: T,
    /// sqrt(1 - e^2) and 1 + p^2 + q^2.
    pub b: T, pub c: T,
    /// Equinoctial frame.
    pub f: Triple<T>, pub g: Triple<T>, pub w: Triple<T>,
}

impl<T: Term> Auxiliary<T> {
    pub(crate) fn new([a, k, h, q, p, longitude]: [T; 6]) -> Self {
        let (k2, h2, q2, p2) = (k * k, h * h, q * q, p * p);
        let one = T::ONE;
        let c = T::either(|| one + q2 + p2, || q2 + p2 + one);
        let (px2, qx2) = (p * 2.0, q * 2.0);
        let pq2 = px2 * q;
        let axis = |x, y, z| Triple([x, y, z]).scale(c.inverse());
        Self { a, k, h, q, p, longitude: longitude.moved_to(normalize_angle(longitude.value(), PI)), e: (k2 + h2).sqrt(), b: T::either(|| one - k2 - h2, || -(k2 + h2) + one).sqrt(), c,
            f: axis(one - p2 + q2, pq2, -px2), g: axis(pq2, one + p2 - q2, qx2), w: axis(px2, -qx2, T::either(|| one - p2 - q2, || -(p2 + q2) + one)) }
    }

    /// sqrt(mu / a^3)
    fn mean_motion(&self, mu: f64) -> T {
        let a = self.a.abs();
        (T::constant(mu) / a).sqrt() / a
    }
}

impl Auxiliary {
    fn of(state: &State) -> Self { Self::new(std::array::from_fn(|i| state[i])) }

    /// Orekit lets a be negative, as it may become for a while in the search for mean elements.
    fn is_elliptic(&self) -> bool { self.k * self.k + self.h * self.h < 1.0 }
}

/// What the models of the Earth's gravity need besides.
#[derive(Clone, Copy, Debug)]
struct Context<T> {
    chi: T, chi2: T,
    ax2_a: T, b_a: T, o_ab: T, c_2ab: T, b_ab1: T, mu_a: T, r_a: T,
    /// Direction of the Earth's axis in the equinoctial frame.
    alpha: T, beta: T, gamma: T,
}

impl<T: Term> Context<T> {
    fn new(x: &Auxiliary<T>, mu: f64, radius: f64, pole: Vector3) -> Self {
        let (big_a, chi) = ((x.a.abs() * mu).sqrt(), x.b.inverse());
        let (b_a, o_ab) = (x.b / big_a, (big_a * x.b).inverse());
        let pole = Triple::from(pole);
        Self { chi, chi2: chi * chi, ax2_a: x.a * 2.0 / big_a, b_a, o_ab, c_2ab: x.c * o_ab / 2.0,
            b_ab1: b_a / (x.b + T::ONE), mu_a: T::constant(mu) / x.a, r_a: T::either(|| T::constant(radius) / x.a, || (x.a / radius).inverse()),
            alpha: pole.dot(x.f), beta: pole.dot(x.g), gamma: pole.dot(x.w) }
    }
}

/// Rates by the central attraction alone.
pub(crate) fn newtonian<T: Term>(x: &Auxiliary<T>, mu: f64) -> [T; 6] { [T::ZERO, T::ZERO, T::ZERO, T::ZERO, T::ZERO, x.mean_motion(mu)] }

/// Rates by the square of J2, by Zeis' model.
pub(crate) fn j2_squared<T: Term>(x: &Auxiliary<T>, mu: f64, field: &Harmonics) -> [T; 6] {
    let (s, c) = ((x.q * x.q + x.p * x.p).sqrt().atan() * 2.0).sin_cos();
    let (s2, a2, one) = (s * s, x.a * x.a, T::ONE);
    let r2 = field.radius * field.radius;
    let eta = T::either(|| one - x.e * x.e, || -(x.e * x.e) + one).sqrt();
    let size = T::either(|| x.mean_motion(mu) * (0.75 * (r2 * r2)), || (x.a.abs().inverse() * mu).sqrt() / x.a.abs() * (r2 * r2) * 0.75) / (a2 * a2 * eta);
    let (m, i) = (s2 * 19.0 - T::constant(15.0), s2 + c - one);
    let last = T::either(|| s2 * 19.0 * s2, || s2 * s2 * 19.0) - s2 * 30.0 + T::constant(12.0);
    let j2 = -field.c[2][0];
    let half = 0.5 * j2 * j2;
    [T::ZERO, -(size * x.h * m * i) * half, size * x.k * m * i * half, -(size * c * x.p * m) * half, size * c * x.q * m * half,
        size * 0.5 * (m * i * 2.0 + T::either(|| last * 5.0 * eta, || last * eta * 5.0)) * half]
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::frames::{Conventions, Eop};
    use crate::time::Utc;

    #[test]
    fn j2_turns_the_node_and_the_perigee_as_textbooks_say() {
        let (mu, radius, j2) = (3.986e14, 6378e3, 1.0826e-3);
        let mut c = vec![vec![0.0; 3]; 3];
        c[2][0] = -j2;
        let field = Harmonics { mu, radius, degree: 2, order: 0, s: vec![vec![0.0; 3]; 3], c };
        let (a, e, i, perigee, node): (f64, f64, f64, f64, f64) = (7.8e6, 0.1, 1.1, 0.7, 2.0);
        let t = (i / 2.0).tan();
        let x = Auxiliary::new([a, e * (perigee + node).cos(), e * (perigee + node).sin(), t * node.cos(), t * node.sin(), 0.3]);
        let [da, dk, dh, dq, dp, _] = Zonal::new(&field, &x, mu, Vector3::PLUS_K, false).rates(&x, mu, Vector3::PLUS_K);
        let size = 1.5 * (mu / a).sqrt() / a * j2 * (radius / (a * (1.0 - e * e))).powi(2);
        let (node_rate, perigee_rate) = ((x.q * dp - x.p * dq) / (t * t), (x.k * dh - x.h * dk) / (e * e));
        assert_eq!(da, 0.0);
        assert!((node_rate / (-size * i.cos()) - 1.0).abs() < 1e-12);
        assert!((perigee_rate / (size * (2.0 - 2.5 * i.sin().powi(2)) - size * i.cos()) - 1.0).abs() < 1e-12);
    }

    #[test]
    fn osculating_elements_come_back_from_mean_ones() {
        let utc = Utc::parse_tai_utc_dat(" 2017 JAN  1 =JD 2457754.5  TAI-UTC=  37.0       S + (MJD - 41317.) X 0.0      S").unwrap();
        let earth = Earth { utc, eop: Eop::uncorrected(Conventions::Iers2010) };
        let mut c: Vec<Vec<f64>> = (0..5).map(|n| vec![0.0; n + 1]).collect();
        let mut s = c.clone();
        (c[2][0], c[2][2], s[3][1], c[4][0]) = (-1.08e-3, 1.6e-6, 2.7e-7, 1.6e-6);
        let field = Harmonics { mu: 3.986e14, radius: 6378e3, degree: 4, order: 4, c, s };
        let forces = Forces { mu: 3.986e14, zonal: Some(&field), tesseral: Some((&field, 7.292e-5)), j2_squared: None, earth: Some(&earth), bodies: None, sunlight: None, drag: None };
        let osculating = [7.8e6, 0.01, -0.02, 0.3, 0.4, 5.0, 500.0];
        let mean = mean_elements(forces, Epoch::J2000, &osculating).unwrap();
        assert!((1e3..2e4).contains(&(mean[0] - osculating[0]).abs()));
        let again = osculating_elements(forces, Epoch::J2000, &mean).unwrap();
        for (a, b) in again.iter().zip(osculating) { assert!((a - b).abs() < 1e-12 * b.abs().max(1.0)); }
    }

    #[test]
    fn unusable_orbits_give_no_numbers() {
        assert!(!Auxiliary::new([7e6, 0.8, 0.7, 0.0, 0.0, 0.0]).is_elliptic());
        assert!(coefficients::jacobi(200, 3, 4).is_none());
    }
}
