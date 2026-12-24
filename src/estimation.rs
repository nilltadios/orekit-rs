//! Orbit determination, as by Orekit with a numerical propagator in Cartesian coordinates: the orbit that fits measurements best
//! ([`fit`]), or one that each measurement corrects ([`Filter`]), from which better ones follow for the past ([`Filter::smoothed`]). First guesses come from [`initial`].
mod batch;
mod filter;
pub mod initial;
mod mean;
mod mean_batch;
mod noise;
mod smoother;
mod timings;
mod unscented;
pub use batch::{fit, Fit, Limits, Method};
pub use filter::{Filter, Filtered};
pub use mean::{MeanFiltered, MeanModel};
pub use mean_batch::{fit_mean, MeanOrbits};
pub use noise::Noise;
pub use smoother::Smoothed;
pub use unscented::Spread;

use crate::atmosphere::Drag;
use crate::ellipsoid::Ellipsoid;
use crate::forces::{Force, More, COEFFICIENT};
use crate::frames::Earth;
use crate::math::gradient::Gradient;
use crate::math::levenberg_marquardt::Stopped;
use crate::math::Vector3;
use crate::measurements::{changed, estimate_chosen, estimate_corrected, measure_corrected, measure_from_corrected, measure_from_corrected_with_derivatives, ByNumber, Clock, Corrections, Kind, Observer, OneWay, Satellite, PARAMETERS};
use crate::propagation::{Burner, Failure, Forces, Maneuvers, Parameter, Snapshot, State, Steps, Sunlight};
use crate::time::Epoch;
use timings::Timings;

/// What was measured. [`Self::width`] tells how many numbers that takes.
#[derive(Clone, Copy, Debug)]
pub enum Quantity<'a> {
    FromStation(Kind<'a>, Observer<'a>),
    /// Of a signal from a satellite whose orbit and clock are known. The shape of the Earth matters for a correction by the ionosphere.
    FromSatellite(OneWay, Satellite, Ellipsoid),
    /// In GCRF, as from a navigation receiver.
    Position,
    PositionVelocity,
}

impl Observation<'_> {
    /// With the current values of what is to be found, except the biases.
    fn with<'a>(&'a self, others: &'a [f64]) -> Observation<'a> {
        let corrections = Corrections { others, ..self.corrections };
        if self.found.iter().all(Option::is_none) { return Observation { corrections, ..*self }; }
        let now = |i: usize, known: f64| self.found[i].map_or(known, |k| others[k]);
        let quantity = match self.quantity {
            Quantity::FromStation(kind, observer) => { let (kind, observer) = changed(kind, observer, &now); Quantity::FromStation(kind, observer) }
            Quantity::FromSatellite(kind, sender, earth) => Quantity::FromSatellite(kind.changed(&now), Satellite { clock: sender.clock.changed(3, &now), ..sender }, earth),
            direct => direct,
        };
        Observation { quantity, clock: self.clock.changed(0, &now), corrections, ..*self }
    }

    /// What should be observed of a satellite, which gets the clock that it has now.
    fn value(&self, earth: &Earth, others: &[f64], satellite: impl FnOnce(Clock) -> Satellite) -> Option<[f64; 6]> {
        let o = self.with(others);
        Some(o.biased(o.quantity.value(earth, &satellite(o.clock), o.date, o.corrections)?, others))
    }

    /// Which of the parameters are to be found, as bits.
    fn chosen(&self) -> u32 { self.found.iter().enumerate().fold(0, |bits, (i, f)| bits | u32::from(f.is_some()) << i) }

    /// Adds the biases, and leaves only the numbers that there are.
    fn biased(&self, value: [f64; 6], others: &[f64]) -> [f64; 6] {
        std::array::from_fn(|j| if j >= self.quantity.width() { f64::NAN } else { self.bias[j].map_or(value[j], |b| value[j] + others[b]) })
    }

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

impl Quantity<'_> {
    pub fn width(&self) -> usize {
        match self {
            Self::FromStation(Kind::AzimuthElevation { .. } | Kind::RaDec { .. }, _) => 2,
            Self::FromStation(..) | Self::FromSatellite(..) => 1,
            Self::Position => 3,
            Self::PositionVelocity => 6,
        }
    }

    /// What should be measured, with derivatives for the parameters that are `chosen`.
    fn estimate(&self, earth: &Earth, satellite: &Satellite, date: Epoch, corrections: Corrections, chosen: u32) -> Option<Estimate> {
        Some(match self {
            Self::FromStation(kind, observer) if chosen == 0 => Estimate::of(estimate_corrected::<6>(*kind, earth, observer, satellite, date, corrections, 0)?),
            Self::FromStation(kind, observer) => Estimate::of(estimate_chosen(*kind, earth, observer, satellite, date, corrections, chosen)?),
            Self::FromSatellite(kind, sender, ellipsoid) => {
                // there, the ambiguity comes right after the clocks
                let chosen = chosen & 0x3f | (chosen >> 15 & 1) << 6;
                let path = |d: Epoch| sender.after(d.since(sender.date));
                let ([value, d @ ..], numbers) = measure_from_corrected_with_derivatives(earth, ellipsoid, *kind, &sender.clock, path, satellite, date, corrections, chosen)?;
                let d = std::array::from_fn::<_, { 6 + PARAMETERS }, _>(|i| match i { 0..12 => d[i], 21 => d[12], _ => 0.0 });
                Estimate::of(([Gradient { v: value, d }, Gradient::constant(0.0)], [0.0; 2], numbers))
            }
            _ => {
                let (p, v) = (satellite.position, satellite.velocity);
                Estimate { value: [p.x, p.y, p.z, v.x, v.y, v.z], slopes: std::array::from_fn(|i| std::array::from_fn(|k| if i == k { 1.0 } else { 0.0 })), parameters: [[0.0; PARAMETERS]; 2], steps: [0.0; 2], numbers: ByNumber::new() }
            }
        })
    }

    /// Only the value.
    pub(crate) fn value(&self, earth: &Earth, satellite: &Satellite, date: Epoch, corrections: Corrections) -> Option<[f64; 6]> {
        let mut value = [0.0; 6];
        match self {
            Self::FromStation(kind, observer) => value[..2].copy_from_slice(&measure_corrected(*kind, earth, observer, satellite, date, corrections)?),
            Self::FromSatellite(kind, sender, ellipsoid) =>
                value[0] = measure_from_corrected(earth, ellipsoid, *kind, &sender.clock, |d| sender.after(d.since(sender.date)), satellite, date, corrections)?,
            _ => { let (p, v) = (satellite.position, satellite.velocity); value = [p.x, p.y, p.z, v.x, v.y, v.z]; }
        }
        Some(value)
    }
}

/// A measurement that was made. Of each array, only as many numbers count as the quantity has.
#[derive(Clone, Copy, Debug)]
pub struct Observation<'a> {
    pub quantity: Quantity<'a>, pub date: Epoch, pub value: [f64; 6], pub sigma: [f64; 6],
    /// Only for [`fit`].
    pub weight: [f64; 6],
    /// Clock of the satellite that is looked for.
    pub clock: Clock,
    /// Which of [`Model::others`] is the bias in each value, if one is to be found.
    pub bias: [Option<usize>; 6],
    /// Which of [`Model::others`] each of the [`PARAMETERS`] is, if it is to be found.
    pub found: [Option<usize>; PARAMETERS],
    /// Made before the bias. Their numbers are among [`Model::others`], whose current values they get here.
    pub corrections: Corrections<'a>,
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
    /// names. The thrust of a burn changes for the same change of the mass. With [`Parameter::Timing`] there can be up to 64; then dates are found as seconds after the first ones,
    /// and a filter with a spread of orbits is not possible.
    pub parameters: &'a [Parameter],
    /// Find these numbers of the observations too: what they show too much, terms of clocks, offsets of stations, ambiguities, delays at zenith and contents of layers of the ionosphere.
    pub others: &'a [Guess],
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
    pub fn unknown_parameters(&self) -> usize { self.parameters.len() + self.others.len() }

    /// The first guess of a parameter of the forces; `None` if they do not have it, or it cannot be found here.
    pub fn guess(&self, parameter: Parameter) -> Option<Guess> {
        let usual = match parameter {
            Parameter::DragCoefficient => self.forces.drag.map(|d| Guess::new(d.coefficient, COEFFICIENT)),
            Parameter::ReflectionCoefficient => self.forces.sunlight.map(|s| Guess::new(s.0.reflection, COEFFICIENT)),
            Parameter::Thrust(i) => return Some(Guess { limits: [0.0, f64::INFINITY], ..Guess::new(self.forces.maneuvers?.burns.get(i)?.thrust(), THRUST) }),
            Parameter::Timing(burner, limit) => return timings::guess(self.forces, burner, limit),
            Parameter::CentralAttraction | Parameter::Attraction(_) | Parameter::Pull(_) | Parameter::Epoch | Parameter::Mass => return None,
            // the usual forces have no factors, and all factors have one value
            Parameter::DragFactor if self.forces.drag.is_some() => return None,
            Parameter::LightFactor if self.forces.sunlight.is_some() => return None,
            _ => None,
        };
        usual.or_else(|| self.forces.more?.adjustable(parameter).map(|a| Guess { value: a.reference, scale: a.scale, limits: a.limits, start: (a.value - a.reference) / a.scale }))
    }

    /// Position, velocity, parameters of the forces, numbers of the observations.
    fn unknowns(&self, state: &State) -> Vec<Guess> {
        let orbit = state.iter().zip(scales(state, self.forces.mu, self.scale)).map(|(&value, scale)| Guess::new(value, scale));
        let forces = self.parameters.iter().map(|&p| self.guess(p).unwrap_or(Guess::new(0.0, 1.0)));
        orbit.chain(forces).chain(self.others.iter().copied()).collect()
    }

    /// What it takes to have [`Self::forces`] with other values of the parameters.
    fn changed(&self, values: &[f64], timings: &Timings) -> Changed<'_> {
        let values: Vec<_> = self.parameters.iter().copied().zip(values.iter().copied()).collect();
        let mut maneuvers = None;
        for &(p, thrust) in &values {
            if let (Parameter::Thrust(i), Some(m)) = (p, self.forces.maneuvers) {
                let all: &mut Maneuvers = maneuvers.get_or_insert_with(|| m.clone());
                all.burns[i] = all.burns[i].with_thrust(thrust);
            }
        }
        for &(burner, driven) in timings.iter() {
            if let (Burner::Burn(i), Some(m)) = (burner, self.forces.maneuvers) {
                let all: &mut Maneuvers = maneuvers.get_or_insert_with(|| m.clone());
                all.burns[i] = all.burns[i].between(driven.dates());
            }
        }
        let more = self.forces.more.filter(|_| values.iter().any(|v| !matches!(v.0, Parameter::Thrust(_)))).map(|m| {
            let mut more = m.clone();
            for &(p, value) in &values { more.adjust(p, value); }
            for &(burner, driven) in timings.iter() {
                if let Burner::Engine(i) = burner && let Force::Engine(e) = &mut more.forces[i] { e.burn_between(driven.dates()); }
            }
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
    fn estimate(&self, o: &Observation, date: Epoch, state: &State, slope: &State, others: &[f64]) -> Option<Estimate> {
        let o = o.with(others);
        let mut e = o.quantity.estimate(self.earth, &self.satellite(date, state, slope, o.clock), o.date, o.corrections, o.chosen())?;
        e.value = o.biased(e.value, others);
        Some(e)
    }

    /// Only the values, from a state at the date of the observation. They differ in the last digits, as in Orekit.
    fn value(&self, o: &Observation, state: &State, others: &[f64]) -> Option<[f64; 6]> {
        o.value(self.earth, others, |clock| self.satellite(o.date, state, &[0.0; 7], clock))
    }

    fn satellite(&self, date: Epoch, state: &State, slope: &State, clock: Clock) -> Satellite {
        let part = |y: &State, j: usize| Vector3::new(y[j], y[j + 1], y[j + 2]);
        Satellite { date, position: part(state, 0), velocity: part(state, 3), acceleration: part(slope, 3), mu: self.forces.mu, clock, elements: None }
    }
}

/// What an observation should be (not a number beyond its width), the derivatives with respect to the state of the satellite, to the [`PARAMETERS`] and to numbers of its corrections, and how
/// many seconds after the date of that state the signal was there, in two steps as in Orekit.
struct Estimate { value: [f64; 6], slopes: [[f64; 6]; 6], parameters: [[f64; PARAMETERS]; 2], steps: [f64; 2], numbers: ByNumber }

impl Estimate {
    fn of<const N: usize>((rows, steps, numbers): ([Gradient<N>; 2], [f64; 2], ByNumber)) -> Self {
        let mut e = Self { value: [0.0; 6], slopes: [[0.0; 6]; 6], parameters: [[0.0; PARAMETERS]; 2], steps, numbers };
        for (j, row) in rows.iter().enumerate() {
            let (slopes, parameters) = row.d.split_at(6);
            e.value[j] = row.v;
            e.slopes[j].copy_from_slice(slopes);
            e.parameters[j][..parameters.len()].copy_from_slice(parameters);
        }
        e
    }

    /// Derivative of number `j` with respect to something that changes the state by `column`, which itself changes at some rate.
    fn along(&self, j: usize, column: [f64; 6], rate: [f64; 6]) -> f64 {
        let [first, second] = self.steps;
        (0..6).fold(0.0, |sum, r| sum + self.slopes[j][r] * (column[r] + first * rate[r] + second * rate[r]))
    }

    /// When the signal was at the satellite, given the date of its state.
    fn when(&self, date: Epoch) -> Epoch { self.steps.iter().fold(date, |d, s| d.shifted(*s)) }

    /// Derivative of number `j` of `o` with respect to parameter `k`, of which the first `coefficients` are of the forces.
    fn by_parameter(&self, o: &Observation, j: usize, k: usize, coefficients: usize, at: &Snapshot) -> f64 {
        if k < coefficients { self.along(j, at.tangent.column(k), at.tangent_slope.column(k)) } else { self.by_other(o, j, k - coefficients) }
    }

    /// The same for one of the numbers of the observations.
    fn by_other(&self, o: &Observation, j: usize, other: usize) -> f64 {
        // if only the second angle has a bias, Orekit takes it for the first (F88 in docs/UPSTREAM-FINDINGS.md)
        if o.bias[..o.quantity.width()].iter().flatten().nth(j) == Some(&other) { return 1.0; }
        // the shift of the Earth is one for all stations, but may be different for two of them after corrections, and Orekit then takes the last one
        if let Some(p) = o.found.iter().rposition(|f| *f == Some(other)) { return self.parameters[j][p]; }
        // only what has one value depends on numbers of its corrections, as angles do not in Orekit
        self.numbers.iter().find(|n| n.0 == other).map_or(0.0, |n| n.1)
    }
}

/// Turns a scaled value into a real one and back, to one that stands for the same.
fn rounded(scaled: f64, u: &Guess) -> f64 { (u.at(scaled) - u.value) / u.scale }
