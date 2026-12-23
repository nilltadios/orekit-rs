//! Orbit determination, as by Orekit with a numerical propagator in Cartesian coordinates: the orbit that fits measurements best
//! ([`fit`]), or one that each measurement corrects ([`Filter`]), from which better ones follow for the past ([`Filter::smoothed`]). First guesses come from [`initial`].
mod batch;
mod filter;
pub mod initial;
mod smoother;
mod unscented;
pub use batch::{fit, Fit, Limits, Method};
pub use filter::{Filter, Filtered};
pub use smoother::Smoothed;
pub use unscented::Spread;

use crate::atmosphere::Drag;
use crate::forces::{More, COEFFICIENT};
use crate::frames::Earth;
use crate::math::levenberg_marquardt::Stopped;
use crate::math::Vector3;
use crate::measurements::{emission, estimate, measure, Correction, Kind, Observer, Satellite};
use crate::propagation::{Failure, Forces, Maneuvers, Parameter, Snapshot, State, Steps, Sunlight};
use crate::time::Epoch;

/// What was measured. [`Self::width`] tells how many numbers that takes.
#[derive(Clone, Copy, Debug)]
pub enum Quantity {
    FromStation(Kind, Observer),
    /// In GCRF, as from a navigation receiver.
    Position,
    PositionVelocity,
}

impl Observation {
    /// Whether to leave the measurement out, given its estimate, how many iterations or measurements there have been, and the expected standard deviations over those of the measurement.
    fn is_outlier(&self, estimate: &[f64; 6], count: usize, expected: Option<&[f64]>) -> bool {
        self.outlier.is_some_and(|f| f.expected == expected.is_some() && count > f.after && (0..self.quantity.width()).any(|j| {
            let sigma = expected.map_or(self.sigma[j], |e| e[j] * self.sigma[j]);
            (self.value[j] - estimate[j]).abs() > f.deviations * sigma
        }))
    }
}

impl From<Stopped> for Unfit {
    fn from(s: Stopped) -> Self { match s { Stopped::TooManyIterations | Stopped::TooManyEvaluations => Self::TooManyIterations, _ => Self::Stuck } }
}

impl Quantity {
    pub fn width(&self) -> usize {
        match self {
            Self::FromStation(Kind::Range { .. } | Kind::RangeRate { .. }, _) => 1,
            Self::FromStation(..) => 2,
            Self::Position => 3,
            Self::PositionVelocity => 6,
        }
    }

    /// What should be measured and its derivatives, with the seconds from the date of the satellite's state to when it matters.
    fn estimate(&self, earth: &Earth, satellite: &Satellite, date: Epoch) -> Option<([[f64; 7]; 6], f64)> {
        let mut rows = [[0.0; 7]; 6];
        if let Self::FromStation(kind, observer) = self {
            let (values, dt) = estimate(*kind, earth, observer, satellite, date)?;
            rows[..2].copy_from_slice(&values);
            return Some((rows, dt));
        }
        let (p, v) = (satellite.position, satellite.velocity);
        for (i, (row, value)) in rows.iter_mut().zip([p.x, p.y, p.z, v.x, v.y, v.z]).enumerate() {
            row[0] = value;
            row[1 + i] = 1.0;
        }
        Some((rows, 0.0))
    }
}

/// A measurement that was made. Of each array, only as many numbers count as the quantity has.
#[derive(Clone, Copy, Debug)]
pub struct Observation {
    pub quantity: Quantity, pub date: Epoch, pub value: [f64; 6], pub sigma: [f64; 6],
    /// Only for [`fit`].
    pub weight: [f64; 6],
    /// Number of the bias in each value, if one is to be found.
    pub bias: [Option<usize>; 6],
    pub correction: Option<Correction>,
    pub outlier: Option<Outlier>,
}

/// When a measurement is left out: if it is further from its estimate than so many standard deviations, after so many iterations of a fit or measurements of a filter.
#[derive(Clone, Copy, Debug)]
pub struct Outlier {
    pub deviations: f64, pub after: usize,
    /// For a filter: with the standard deviations that it expects of the difference, not those of the measurement. A fit then ignores this.
    pub expected: bool,
}

/// A first guess of a parameter, the size of a small change of it, and between which limits it stays. Changes are counted from `value`, so the first one is `start` of them away.
#[derive(Clone, Copy, Debug)]
pub struct Guess { pub value: f64, pub scale: f64, pub limits: [f64; 2], pub start: f64 }

impl Guess {
    /// Of a parameter that can have any value.
    pub fn new(value: f64, scale: f64) -> Self { Self { value, scale, limits: [f64::NEG_INFINITY, f64::INFINITY], start: 0.0 } }

    /// The real value for a scaled one, or the nearest that is possible; what is not a number stays so.
    fn at(&self, scaled: f64) -> f64 {
        let (value, [least, most]) = (self.value + self.scale * scaled, self.limits);
        if value < least { least } else if value > most { most } else { value }
    }
}

/// The forces, how to integrate, and what to look for besides the orbit.
#[derive(Clone, Copy)]
pub struct Model<'a> {
    pub forces: &'a Forces<'a>, pub earth: &'a Earth,
    /// Limits of the integration step (s), and the error of the position allowed in one (m).
    pub min_step: f64, pub max_step: f64, pub tolerance: f64,
    /// Size of a small change of the position (m), by which the coordinates are scaled.
    pub scale: f64,
    /// Find these parameters of the forces too, starting from their values, at most 8 and not those of the attraction. Orekit takes them in the order of their
    /// names. The thrust of a burn changes for the same change of the mass.
    pub parameters: &'a [Parameter],
    /// What observations show too much.
    pub biases: &'a [Guess],
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Unfit {
    Propagation(Failure),
    /// The signal of the measurement with this number cannot be followed: the orbit is far off.
    Measurement(usize),
    /// The measurements do not determine the orbit.
    Singular,
    /// The largest number of iterations or evaluations was reached.
    TooManyIterations,
    /// The method cannot go on: something is not a number, or does not allow the accuracy.
    Stuck,
    /// The covariance of a filter is negative.
    Negative,
    NoMeasurements,
}

/// Small change of a thrust (N).
const THRUST: f64 = 0.03125;

/// Sizes of small changes of the coordinates.
fn scales(state: &State, mu: f64, position: f64) -> [f64; 6] {
    let (p, v) = (Vector3::new(state[0], state[1], state[2]), Vector3::new(state[3], state[4], state[5]));
    let speed = mu * position / (v.norm() * p.norm_sq());
    [position, position, position, speed, speed, speed]
}

/// Values of the parameters, and the manoeuvres and less common forces with them, if they change.
struct Changed<'a> { values: Vec<(Parameter, f64)>, maneuvers: Option<Maneuvers<'a>>, more: Option<More<'a>> }

impl Model<'_> {
    /// How many unknowns there are besides position and velocity.
    pub fn unknown_parameters(&self) -> usize { self.parameters.len() + self.biases.len() }

    /// The first guess of a parameter of the forces; `None` if they do not have it, or it cannot be found here.
    pub fn guess(&self, parameter: Parameter) -> Option<Guess> {
        let positive = |value, scale| Guess { limits: [0.0, f64::INFINITY], ..Guess::new(value, scale) };
        let usual = match parameter {
            Parameter::DragCoefficient => self.forces.drag.map(|d| Guess::new(d.coefficient, COEFFICIENT)),
            Parameter::ReflectionCoefficient => self.forces.sunlight.map(|s| positive(s.0.reflection, COEFFICIENT)),
            Parameter::Thrust(i) => return Some(positive(self.forces.maneuvers?.burns.get(i)?.thrust(), THRUST)),
            Parameter::CentralAttraction | Parameter::Attraction(_) | Parameter::Epoch => return None,
            // the usual forces have no factors, and all factors have one value
            Parameter::DragFactor if self.forces.drag.is_some() => return None,
            Parameter::LightFactor if self.forces.sunlight.is_some() => return None,
            _ => None,
        };
        usual.or_else(|| self.forces.more?.adjustable(parameter).map(|a| Guess { value: a.reference, scale: a.scale, limits: a.limits, start: (a.value - a.reference) / a.scale }))
    }

    /// Position, velocity, parameters of the forces, biases.
    fn unknowns(&self, state: &State) -> Vec<Guess> {
        let orbit = state.iter().zip(scales(state, self.forces.mu, self.scale)).map(|(&value, scale)| Guess::new(value, scale));
        let forces = self.parameters.iter().map(|&p| self.guess(p).unwrap_or(Guess::new(0.0, 1.0)));
        orbit.chain(forces).chain(self.biases.iter().copied()).collect()
    }

    /// What it takes to have [`Self::forces`] with other values of the parameters.
    fn changed(&self, values: &[f64]) -> Changed<'_> {
        let values: Vec<_> = self.parameters.iter().copied().zip(values.iter().copied()).collect();
        let mut maneuvers = None;
        for &(p, thrust) in &values {
            if let (Parameter::Thrust(i), Some(m)) = (p, self.forces.maneuvers) {
                let all: &mut Maneuvers = maneuvers.get_or_insert_with(|| m.clone());
                all.burns[i] = all.burns[i].with_thrust(thrust);
            }
        }
        let more = self.forces.more.filter(|_| values.iter().any(|v| !matches!(v.0, Parameter::Thrust(_)))).map(|m| {
            let mut more = m.clone();
            for &(p, value) in &values { more.adjust(p, value); }
            more
        });
        Changed { values, maneuvers, more }
    }

    fn forces<'b>(&'b self, changed: &'b Changed<'b>) -> Forces<'b> {
        let value = |wanted: Parameter, before: f64| changed.values.iter().find(|v| v.0 == wanted).map_or(before, |v| v.1);
        Forces {
            drag: self.forces.drag.map(|d| Drag { coefficient: value(Parameter::DragCoefficient, d.coefficient), ..d }),
            sunlight: self.forces.sunlight.map(|(s, e, earth)| (Sunlight { reflection: value(Parameter::ReflectionCoefficient, s.reflection), ..s }, e, earth)),
            maneuvers: changed.maneuvers.as_ref().or(self.forces.maneuvers),
            more: changed.more.as_ref().or(self.forces.more),
            ..*self.forces
        }
    }

    fn steps(&self, state: &State) -> Steps<7> {
        let [_, _, _, speed, ..] = scales(state, self.forces.mu, self.tolerance);
        let relative = self.tolerance / Vector3::new(state[0], state[1], state[2]).norm();
        Steps { min: self.min_step, max: self.max_step, relative: [relative; 7],
            absolute: std::array::from_fn(|i| match i { 0..3 => self.tolerance, 3..6 => speed, _ => 1e-6 }) }
    }

    /// Estimates an observation from the state of the satellite at `date`. `None` if its signal cannot be followed.
    fn estimate(&self, o: &Observation, date: Epoch, state: &State, slope: &State, biases: &[f64]) -> Option<Estimate> {
        let satellite = self.satellite(date, state, slope);
        let (mut rows, dt) = o.quantity.estimate(self.earth, &satellite, o.date)?;
        if let (Some(correction), Quantity::FromStation(kind, observer)) = (&o.correction, &o.quantity) {
            for (slope, change) in rows[0][1..].iter_mut().zip(correction.slopes(*kind, self.earth, observer, &satellite, dt)?) { *slope += change; }
            let [first, second, ..] = &mut rows;
            correction.apply(*kind, self.earth, observer, &satellite, dt, [&mut first[0], &mut second[0]])?;
        }
        let mut value = [f64::NAN; 6];
        for ((value, row), bias) in value.iter_mut().zip(&rows).zip(&o.bias).take(o.quantity.width()) { *value = bias.map_or(row[0], |b| row[0] + biases[b]); }
        Some(Estimate { value, slopes: rows.map(|[_, slopes @ ..]| slopes), dt })
    }

    /// Only the values, from a state at the date of the observation. They differ in the last digits, as in Orekit.
    fn value(&self, o: &Observation, state: &State, biases: &[f64]) -> Option<[f64; 6]> {
        let mut value = [f64::NAN; 6];
        match o.quantity {
            Quantity::FromStation(kind, observer) => {
                let satellite = self.satellite(o.date, state, &[0.0; 7]);
                let [mut first, mut second] = measure(kind, self.earth, &observer, &satellite, o.date)?;
                if let Some(correction) = &o.correction {
                    let dt = emission(kind, self.earth, &observer, &satellite, o.date)?;
                    correction.apply(kind, self.earth, &observer, &satellite, dt, [&mut first, &mut second])?;
                }
                value[..2].copy_from_slice(&[first, second]);
            }
            _ => value.copy_from_slice(&state[..6]),
        }
        for (j, (value, bias)) in value.iter_mut().zip(&o.bias).enumerate() {
            if j >= o.quantity.width() { *value = f64::NAN } else if let Some(b) = bias { *value += biases[*b]; }
        }
        Some(value)
    }

    fn satellite(&self, date: Epoch, state: &State, slope: &State) -> Satellite {
        let part = |y: &State, j: usize| Vector3::new(y[j], y[j + 1], y[j + 2]);
        Satellite { date, position: part(state, 0), velocity: part(state, 3), acceleration: part(slope, 3), mu: self.forces.mu }
    }
}

/// What an observation should be (not a number beyond its width), the derivatives with respect to the state of the satellite, and how many seconds after the date of
/// that state the signal was there.
struct Estimate { value: [f64; 6], slopes: [[f64; 6]; 6], dt: f64 }

impl Estimate {
    /// Derivative of number `j` with respect to something that changes the state by `column`, which itself changes at some rate.
    fn along(&self, j: usize, column: [f64; 6], rate: [f64; 6]) -> f64 { (0..6).fold(0.0, |sum, r| sum + self.slopes[j][r] * (column[r] + self.dt * rate[r])) }

    /// Derivative of number `j` of `o` with respect to parameter `k`, of which the first `coefficients` are of the forces.
    fn by_parameter(&self, o: &Observation, j: usize, k: usize, coefficients: usize, at: &Snapshot) -> f64 {
        if k < coefficients { return self.along(j, at.tangent.column(k), at.tangent_slope.column(k)); }
        // if only the second angle has a bias, Orekit takes it for the first (F88 in docs/UPSTREAM-FINDINGS.md)
        if o.bias[..o.quantity.width()].iter().flatten().nth(j) == Some(&(k - coefficients)) { 1.0 } else { 0.0 }
    }
}

/// Turns a scaled value into a real one and back, to one that stands for the same.
fn rounded(scaled: f64, u: &Guess) -> f64 { (u.at(scaled) - u.value) / u.scale }
