//! Orbit determination, as by Orekit with a numerical propagator in Cartesian coordinates: the orbit that fits measurements best
//! ([`fit`]), or one that each measurement corrects ([`Filter`]), from which better ones follow for the past ([`Filter::smoothed`]). First guesses come from [`initial`].
//!
//! The orbits of several satellites can be found together ([`Sought`]), also by what they measure of each other. What is looked for besides are numbers ([`Model::others`]); [`Numbers`] gives them for parameters with names.
mod batch;
mod filter;
pub mod initial;
mod mean;
mod mean_batch;
mod noise;
mod numbers;
mod several;
mod smoother;
mod timings;
mod unscented;
pub use batch::{fit, Fit, Limits, Method};
pub use filter::{Errors, Filter, Filtered};
pub use mean::{MeanFiltered, MeanModel};
pub use mean_batch::{fit_mean, MeanOrbits};
pub use noise::Noise;
pub use numbers::Numbers;
pub use several::{Measurement, Sought};
pub use smoother::Smoothed;
pub use unscented::Spread;

use crate::atmosphere::Drag;
use crate::ellipsoid::Ellipsoid;
use crate::forces::{Force, More, COEFFICIENT};
use crate::frames::Earth;
use crate::math::gradient::Gradient;
use crate::math::levenberg_marquardt::Stopped;
use crate::math::Vector3;
use crate::measurements::{changed, estimate_found, estimate_from_found, estimate_link_found, measure_corrected, measure_from_corrected, measure_link_corrected, ByNumber, Clock, Corrections, Current, Found, Kind, Link, Observer, OneWay, Satellite, PARAMETERS};
use crate::parameters::Driver;
use crate::propagation::{Burner, Failure, Forces, Maneuvers, Parameter, State, Steps, Sunlight};
use crate::time::Epoch;
use timings::Timings;

/// What was measured. [`Self::width`] tells how many numbers that takes.
#[derive(Clone, Copy, Debug)]
pub enum Quantity<'a> {
    FromStation(Kind<'a>, Observer<'a>),
    /// Of a signal from a satellite whose orbit and clock are known. The shape of the Earth matters for a correction by the ionosphere.
    FromSatellite(OneWay, Satellite<'a>, Ellipsoid),
    /// By one satellite that is looked for of another one, which has this clock.
    Between(Link, Clock<'a>),
    /// In GCRF, as from a navigation receiver.
    Position,
    PositionVelocity,
}

impl Observation<'_> {
    /// With the current values of what is to be found, except the biases.
    fn with<'a>(&'a self, others: &'a [f64]) -> Observation<'a> {
        let corrections = Corrections { others, ..self.corrections };
        let now = &Current { found: &self.found, others };
        let quantity = match self.quantity {
            Quantity::FromStation(kind, observer) => { let (kind, observer) = changed(kind, observer, now); Quantity::FromStation(kind, observer) }
            Quantity::FromSatellite(kind, sender, earth) => Quantity::FromSatellite(kind.changed(now), Satellite { clock: sender.clock.changed(3, now), ..sender }, earth),
            Quantity::Between(kind, clock) => Quantity::Between(if let Link::OneWay(kind) = kind { Link::OneWay(kind.changed(now)) } else { kind }, clock.changed(3, now)),
            direct => direct,
        };
        Observation { quantity, clock: self.clock.changed(0, now), corrections, ..*self }
    }

    /// What should be observed of the only satellite, which gets the clock that it has now.
    fn value(&self, earth: &Earth, others: &[f64], satellite: impl for<'c> Fn(Clock<'c>) -> Satellite<'c>) -> Option<[f64; 6]> { self.value_between(earth, others, |_, clock| satellite(clock)) }

    /// The same if there may be two satellites.
    fn value_between(&self, earth: &Earth, others: &[f64], satellite: impl for<'c> Fn(usize, Clock<'c>) -> Satellite<'c>) -> Option<[f64; 6]> {
        let o = self.with(others);
        let local = satellite(0, o.clock);
        let value = if let Quantity::Between(kind, clock) = o.quantity {
            [measure_link_corrected(kind, [&local, &satellite(1, clock)], o.date, o.corrections.all)?, 0.0, 0.0, 0.0, 0.0, 0.0]
        } else { o.quantity.value(earth, &local, o.date, o.corrections)? };
        Some(o.biased(value, others))
    }

    /// The same with derivatives. Those with respect to the state of the second satellite, if there is one, come with its own steps.
    fn estimate(&self, earth: &Earth, others: &[f64], satellite: impl for<'c> Fn(usize, Clock<'c>) -> Satellite<'c>) -> Option<Estimates> {
        let o = self.with(others);
        let local = satellite(0, o.clock);
        let mut e = if let Quantity::Between(kind, clock) = o.quantity { Estimate::between(kind, [&local, &satellite(1, clock)], o.date, o.corrections, &o.found)? }
            else { (o.quantity.estimate(earth, &local, o.date, o.corrections, &o.found)?, None) };
        e.0.value = o.biased(e.0.value, others);
        Some(e)
    }

    /// What should be observed of one satellite, or of two for something between them, and its derivatives. Of the satellites, the clocks do not count, but those given here. `others` are the values of [`Model::others`].
    pub fn measure(&self, earth: &Earth, others: &[f64], satellites: [&Satellite; 2]) -> Option<Measured> {
        let (one, two) = self.estimate(earth, others, |i, clock| satellites[i].with_clock(clock))?;
        let by_number = (0..others.len()).map(|k| std::array::from_fn(|j| if j < self.quantity.width() { one.by_number(self, j, k) } else { 0.0 })).collect();
        Some(Measured { value: one.value, by_state: [one.slopes, two.map_or([[0.0; 6]; 6], |e| e.slopes)], by_number })
    }

    /// The value alone.
    pub fn measure_value(&self, earth: &Earth, others: &[f64], satellites: [&Satellite; 2]) -> Option<[f64; 6]> {
        self.value_between(earth, others, |i, clock| satellites[i].with_clock(clock))
    }

    /// Those whose orbits matter, by their numbers.
    pub fn satellites(&self) -> &[usize] { if let Quantity::Between(..) = self.quantity { &self.of } else { &self.of[..1] } }

    /// Adds the biases, and leaves only the numbers that there are.
    fn biased(&self, value: [f64; 6], others: &[f64]) -> [f64; 6] {
        std::array::from_fn(|j| if j >= self.quantity.width() { f64::NAN } else { self.bias[j].map_or(value[j], |b| value[j] + others[b]) })
    }

    /// See [`Outlier::finds`].
    fn is_outlier(&self, estimate: &[f64; 6], count: usize, expected: Option<&[f64]>) -> bool {
        self.outlier.is_some_and(|f| f.finds((0..self.quantity.width()).map(|j| (self.value[j] - estimate[j], self.sigma[j])), count, expected))
    }
}

impl Outlier {
    /// Whether to leave a measurement out, given how far each number is from its estimate and its standard deviation, how many iterations or measurements there have been, and the expected standard deviations over those of the measurement.
    fn finds(&self, mut numbers: impl Iterator<Item = (f64, f64)>, count: usize, expected: Option<&[f64]>) -> bool {
        let mut expected = expected.map(|e| e.iter());
        self.expected == expected.is_some() && count > self.after
            && numbers.any(|(away, sigma)| away.abs() > self.deviations * expected.as_mut().and_then(Iterator::next).map_or(sigma, |e| e * sigma))
    }
}

impl From<Stopped> for Unfit {
    fn from(s: Stopped) -> Self { match s { Stopped::TooManyIterations | Stopped::TooManyEvaluations => Self::TooManyIterations, _ => Self::Stuck } }
}

impl Quantity<'_> {
    pub fn width(&self) -> usize {
        match self {
            Self::FromStation(Kind::AzimuthElevation { .. } | Kind::RaDec { .. }, _) => 2,
            Self::FromStation(..) | Self::FromSatellite(..) | Self::Between(..) => 1,
            Self::Position => 3,
            Self::PositionVelocity => 6,
        }
    }

    /// What should be measured of one satellite, with derivatives for the parameters that are to be `found`. `None` for something between two.
    fn estimate(&self, earth: &Earth, satellite: &Satellite, date: Epoch, corrections: Corrections, found: &Found) -> Option<Estimate> {
        Some(match self {
            Self::FromStation(kind, observer) => Estimate::of(estimate_found(*kind, earth, observer, satellite, date, corrections, found)?),
            Self::FromSatellite(kind, sender, ellipsoid) => {
                let path = |d: Epoch| sender.after(d.since(sender.date));
                let (row, numbers) = estimate_from_found(earth, ellipsoid, *kind, &sender.clock, path, satellite, date, corrections, found)?;
                Estimate::of(([row, Gradient::constant(0.0)], [0.0; 2], numbers))
            }
            Self::Between(..) => return None,
            Self::Position | Self::PositionVelocity => {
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
            Self::Between(..) => return None,
            Self::Position | Self::PositionVelocity => { let (p, v) = (satellite.position, satellite.velocity); value = [p.x, p.y, p.z, v.x, v.y, v.z]; }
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
    /// Which of the satellites that are looked for has measured or was measured, and the other one if it is something between them.
    pub of: [usize; 2],
    /// Clock of the first of these.
    pub clock: Clock<'a>,
    /// Which of [`Model::others`] is the bias in each value, if one is to be found.
    pub bias: [Option<usize>; 6],
    /// Which of [`Model::others`] each of the [`PARAMETERS`] is, if it is to be found. The terms of clock models have their numbers themselves.
    pub found: Found,
    /// Made before the bias. Their numbers are among [`Model::others`], whose current values they get here.
    pub corrections: Corrections<'a>,
    pub outlier: Option<Outlier>,
}

/// What [`Observation::measure`] gives: values, their derivatives by the position and velocity of each satellite, and by each of the numbers that are to be found.
#[derive(Clone, Debug)]
pub struct Measured { pub value: [f64; 6], pub by_state: [[[f64; 6]; 6]; 2], pub by_number: Vec<[f64; 6]> }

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

/// What an estimation needs of a parameter: the reference, from which changes are counted, and how far away its value is. A value outside the limits, which only a reference can be that nobody has set, starts at the nearest one.
impl From<&Driver> for Guess {
    fn from(d: &Driver) -> Self {
        let mut d = d.clone();
        d.set(d.value());
        Self { value: d.reference, scale: d.scale, limits: d.limits(), start: d.normalized() }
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
    /// names, which is that of [`More::columns`]; it gives all forces the same value for a name, see [`More::join`]. The thrust of a burn changes for the same change of the mass. With [`Parameter::Timing`] there can be up to 64; then dates are found as seconds after the first ones,
    /// and a filter with a spread of orbits is not possible.
    pub parameters: &'a [Parameter],
    /// Of several satellites, those of the first one count. Find these numbers of the observations too: what they show too much, terms of clocks, offsets of stations, ambiguities, delays at zenith and contents of layers of the ionosphere.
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
        usual.or_else(|| self.forces.more?.adjustable(parameter).map(|a| Guess::from(&a.driver)))
    }

    /// What it takes to have [`Self::forces`] with other values of the parameters. Which of the satellites it is, is for the `timings`.
    fn changed(&self, values: &[f64], satellite: usize, timings: &Timings) -> Changed<'_> {
        let values: Vec<_> = self.parameters.iter().copied().zip(values.iter().copied()).collect();
        let mut maneuvers = None;
        for &(p, thrust) in &values {
            if let (Parameter::Thrust(i), Some(m)) = (p, self.forces.maneuvers) {
                let all: &mut Maneuvers = maneuvers.get_or_insert_with(|| m.clone());
                all.burns[i] = all.burns[i].with_thrust(thrust);
            }
        }
        for (burner, driven) in timings.of(satellite) {
            if let (Burner::Burn(i), Some(m)) = (burner, self.forces.maneuvers) {
                let all: &mut Maneuvers = maneuvers.get_or_insert_with(|| m.clone());
                all.burns[i] = all.burns[i].between(driven.dates());
            }
        }
        let more = self.forces.more.filter(|_| values.iter().any(|v| !matches!(v.0, Parameter::Thrust(_)))).map(|m| {
            let mut more = m.clone();
            for &(p, value) in &values { more.adjust(p, value); }
            for (burner, driven) in timings.of(satellite) {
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

    fn satellite<'c>(&self, date: Epoch, state: &State, slope: &State, clock: Clock<'c>) -> Satellite<'c> {
        let part = |y: &State, j: usize| Vector3::new(y[j], y[j + 1], y[j + 2]);
        Satellite { date, position: part(state, 0), velocity: part(state, 3), acceleration: part(slope, 3), mu: self.forces.mu, clock, elements: None }
    }
}

/// What an observation should be (not a number beyond its width), the derivatives with respect to the state of the satellite, to the [`PARAMETERS`] and to numbers of its corrections, and how
/// many seconds after the date of that state the signal was there, in two steps as in Orekit.
///
/// Between satellites there is one for each; that of the second has only the slopes and steps.
struct Estimate { value: [f64; 6], slopes: [[f64; 6]; 6], parameters: [[f64; PARAMETERS]; 2], steps: [f64; 2], numbers: ByNumber }

type Estimates = (Estimate, Option<Estimate>);

impl Estimate {
    fn between(kind: Link, satellites: [&Satellite; 2], date: Epoch, corrections: Corrections, found: &Found) -> Option<Estimates> {
        let (value, numbers, turn) = estimate_link_found(kind, satellites, date, corrections.all, found)?;
        let [mut local, remote] = [0, 1].map(|i| {
            let mut e = Self { value: [f64::NAN; 6], slopes: [[0.0; 6]; 6], parameters: [[0.0; PARAMETERS]; 2], steps: [0.0; 2], numbers: ByNumber::new() };
            e.slopes[0].copy_from_slice(&value.d[6 * i..6 * i + 6]);
            // Orekit takes both satellites when the signal was at the other one, but only for a range
            if let Link::Range { .. } = kind { e.steps[0] = turn.since(satellites[i].date); }
            e
        });
        local.value[0] = value.v;
        local.parameters[0].copy_from_slice(&value.d[12..]);
        local.numbers = numbers;
        Some((local, Some(remote)))
    }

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

    /// Derivative of number `j` of `o` with respect to number `other` of the observations.
    fn by_number(&self, o: &Observation, j: usize, other: usize) -> f64 {
        // if only the second angle has a bias, Orekit takes it for the first (F88 in docs/UPSTREAM-FINDINGS.md)
        if o.bias[..o.quantity.width()].iter().flatten().nth(j) == Some(&other) { return 1.0; }
        // the shift of the Earth is one for all stations, but may be different for two of them after corrections, and Orekit then takes the last one
        if let Some(p) = o.found.iter().rposition(|f| *f == Some(other)) { return self.parameters[j][p]; }
        self.numbers.iter().find(|n| n.0 == other).map_or(0.0, |n| n.1[j])
    }
}

/// Turns a scaled value into a real one and back, to one that stands for the same.
fn rounded(scaled: f64, u: &Guess) -> f64 { (u.at(scaled) - u.value) / u.scale }
