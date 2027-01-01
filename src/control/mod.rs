//! Optimal low thrust by Pontryagin's principle in Cartesian coordinates in any frame. The orbit and the mass are integrated along with their
//! adjoint variables, which say at any time what thrust minimizes a cost; [`Shooting`] looks for the adjoint variables that lead to a
//! wanted state.
//!
//! [`Correction`] improves Lambert's solution along every kind of motion: with any forces, burns and impulses, without a central body, and on analytical models.
//! [`Aim`] tells how large an impulse is, also from the state when it happens.
//!
//! As in Orekit, a few costs are not what their names promise: see `docs/UPSTREAM-FINDINGS.md`.
mod aim;
mod corrector;
mod equations;
pub mod field;
pub use equations::{Equations, Term};
mod jet;
mod integration;
pub use integration::Method;
mod shooting;
pub use aim::{field::{FieldAim, FieldImpulse}, Aim, Mean, Theory};
pub(crate) use aim::Site;
pub use corrector::{Corrected, Correction, Lost};
pub(crate) use shooting::Lu;
pub use shooting::{Shooting, Shot};

use crate::bodies::{Body, Ephemeris, Moment};
use crate::frames::Earth;
use crate::math::gradient::{Gradient, Triple};
use crate::math::{fast, Vector3};
use crate::errors::{Error, Hipparchus, Orekit};
use crate::propagation::{integrate, no_mass, Action, Event, Failure, Occurrence, Problem, Step, Steps};
use crate::time::Epoch;
use jet::{turn, Jet, Partial, Value};
use std::array::from_fn;

/// Position (m), velocity (m/s), mass (kg), and the adjoint variables of each in the same order.
pub type State<T = f64> = [T; 14];

/// What to minimize. A thrust (N) is the largest one allowed.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Cost<T = f64> {
    /// The time of flight. The thrust is taken for an acceleration (m/s²), as in Orekit.
    Duration { thrust: T },
    /// Half the integral of the square of the acceleration; the mass does not count.
    EnergyWithoutMass,
    /// Half the integral of the square of the thrust.
    Energy,
    BoundedEnergy { thrust: T },
    /// The integral of the thrust.
    Fuel { thrust: T },
    /// The same with a quadratic term, whose weight goes from 0 to 1.
    QuadraticFuel { thrust: T, weight: T },
    /// The same with logarithmic terms, as in Orekit: they make the thrust small where that of `Fuel` is full.
    BarrierFuel { thrust: T, weight: T },
}

impl<T: Into<f64> + Copy> Cost<T> {
    /// Refuses a weight that Orekit does not take.
    pub fn check(&self) -> Result<(), Error> {
        let (Self::QuadraticFuel { weight, .. } | Self::BarrierFuel { weight, .. }) = *self else { return Ok(()) };
        let weight: f64 = weight.into();
        if weight < 0.0 || weight > 1.0 { Err(Error::new(Orekit::InvalidParameterRange, ["epsilon".into(), weight.into(), 0.into(), 1.into()])) } else { Ok(()) }
    }
}

/// Second zonal harmonic of the central body.
#[derive(Clone, Copy)]
pub struct Oblateness<'a> {
    pub j2: f64,
    /// Equatorial radius (m).
    pub radius: f64,
    /// Orientation of the axis; `None` for the z axis of GCRF.
    pub earth: Option<&'a Earth>,
}

/// Forces and cost. Their terms are added in the order of the fields, with the central attraction last.
pub struct Dynamics<'a> {
    pub mu: f64,
    /// Attraction of other bodies, with the gravitational coefficient to use for each.
    pub bodies: Option<(&'a Ephemeris, &'a [(Body, f64)])>,
    pub oblateness: Option<Oblateness<'a>>,
    pub cost: Cost,
    /// Mass lost for each second and newton of thrust (kg/N/s). If it is 0, the mass has no adjoint variable.
    pub flow: f64,
    /// Longest interval between checks for a change of the control (s), accuracy of its time (s), and number of evaluations for each.
    pub detection: (f64, f64, u32),
}

#[cold]
fn no_direction() -> Error { Hipparchus::CannotNormalizeAZeroNormVector.into() }

enum Push<T> { Off, Full, Part(T) }

fn vector<T: Copy>(y: &State<T>, first: usize) -> Triple<T> { Triple([y[first], y[first + 1], y[first + 2]]) }

impl Dynamics<'_> {
    fn flow(&self) -> f64 { if self.cost == Cost::EnergyWithoutMass { 0.0 } else { self.flow.abs() } }
    /// Whether the mass has an adjoint variable.
    pub fn with_mass(&self) -> bool { self.flow() != 0.0 }
    /// Largest thrust.
    fn thrust(&self) -> f64 {
        match self.cost {
            Cost::BoundedEnergy { thrust } => thrust.abs(),
            Cost::Duration { thrust } | Cost::Fuel { thrust } | Cost::QuadraticFuel { thrust, .. } | Cost::BarrierFuel { thrust, .. } => thrust,
            Cost::EnergyWithoutMass | Cost::Energy => f64::INFINITY,
        }
    }

    /// How much the Hamiltonian would gain from each newton of thrust.
    fn gain<T: Value>(&self, y: &State<T>) -> T {
        let gain = vector(y, 10).norm() / y[6];
        let gain = if matches!(self.cost, Cost::EnergyWithoutMass | Cost::Energy | Cost::BoundedEnergy { .. }) { gain } else { gain - T::constant(1.0) };
        if self.with_mass() { gain - y[13] * T::constant(self.flow()) } else { gain }
    }

    /// Number of functions whose sign changes when the control does.
    pub fn switches(&self) -> usize {
        match self.cost {
            Cost::Duration { .. } | Cost::EnergyWithoutMass | Cost::BarrierFuel { .. } => 0,
            Cost::Energy | Cost::Fuel { .. } => 1,
            Cost::BoundedEnergy { .. } | Cost::QuadraticFuel { .. } => 2,
        }
    }
    fn switch<T: Value>(&self, i: usize, y: &State<T>) -> T {
        let gain = self.gain(y);
        let gain = if let Cost::QuadraticFuel { weight, .. } = self.cost { gain / T::constant(weight) + T::constant(1.0) } else { gain };
        if let Cost::Fuel { .. } = self.cost { gain } else { gain - T::constant(if i == 0 { 0.0 } else { self.thrust() }) }
    }

    /// Whether the thrust has no direction though the cost asks for one, as the fuel costs do only while the engine is on.
    fn lacks_direction(&self, y: &State) -> bool {
        vector(y, 10).norm() == 0.0 && match self.cost {
            Cost::EnergyWithoutMass => false,
            Cost::Fuel { .. } | Cost::QuadraticFuel { .. } => self.switch_function(0, y) > 0.0,
            _ => true,
        }
    }

    /// One of the functions whose sign changes when the control does.
    pub fn switch_function(&self, i: usize, y: &State) -> f64 { self.switch(i, y) }

    /// Acceleration by the engine, and the rates of change of the mass and of its adjoint variable.
    fn push<T: Value>(&self, y: &State<T>) -> (Triple<T>, T, T) {
        let (m, along, most) = (y[6], vector(y, 10), self.thrust());
        let limited = |f: T| if f.value() < most { f } else { T::constant(most) };
        let push = match self.cost {
            Cost::EnergyWithoutMass => return (along, T::ZERO, T::ZERO),
            Cost::Duration { .. } => Push::Full,
            Cost::Energy | Cost::BoundedEnergy { .. } => {
                let f = self.gain(y);
                Push::Part(if f.value() > most { T::constant(most) } else if f.value() < 0.0 { T::ZERO } else { f })
            }
            Cost::Fuel { .. } => if self.gain(y).value() > 0.0 { Push::Full } else { Push::Off },
            Cost::QuadraticFuel { .. } => { let f = self.switch(0, y); if f.value() > 0.0 { Push::Part(limited(f)) } else { Push::Off } }
            Cost::BarrierFuel { weight, .. } => {
                let (twice, gain) = (T::constant(weight * 2.0), self.gain(y));
                Push::Part(twice * T::constant(most) / (twice + gain + (gain.square() + twice.square()).sqrt()))
            }
        };
        let (a, f) = match push {
            Push::Off => return (Triple([T::ZERO; 3]), T::ZERO, T::ZERO),
            Push::Full if matches!(self.cost, Cost::Duration { .. }) => (T::constant(most), T::constant(most)),
            Push::Full => (m.under(most), T::constant(most)),
            Push::Part(f) => (f / m, f),
        };
        let a = along.normalize().scale(a);
        // a barrier without weight gives no thrust where the engine should be off, and so no rate of flow either
        if !self.with_mass() { return (a, if a.0[0].value().is_nan() { a.0[0] } else { T::ZERO }, T::ZERO); }
        let size = a.norm();
        let lost = if size.value() == 0.0 { T::ZERO } else { size * m * -self.flow() };
        (a, lost, along.norm() * f / m.square())
    }

    /// Rates of change of all variables.
    fn slope<T: Value>(&self, date: Epoch, y: &State<T>) -> State<T> {
        let (p, along) = (vector(y, 0), vector(y, 10));
        let (mut a, mut pull) = (Triple([T::ZERO; 3]), Triple([T::ZERO; 3]));
        if let Some((ephemeris, bodies)) = self.bodies {
            let moment = Moment::new(date);
            for &(body, gm) in bodies {
                let body = Triple::from(ephemeris.position(body, moment));
                a = a + third_body(p, body, gm);
                pull = pull + newtonian(p - body, along, gm);
            }
        }
        if let Some(o) = &self.oblateness {
            let axes = o.axes(date);
            a = a + Triple(o.acceleration(self.mu, axes, p.0, T::PLAIN));
            pull = pull + o.adjoint(self.mu, axes, p, along);
        }
        let r2 = p.norm_sq();
        a = a + p.scale(-(r2 * r2.sqrt()).under(self.mu));
        pull = pull + newtonian(p, along, self.mu);
        let (push, lost, mass) = self.push(y);
        let (Triple([ax, ay, az]), Triple([lx, ly, lz])) = (a + push, pull);
        [y[3], y[4], y[5], ax, ay, az, lost, lx, ly, lz, T::ZERO - y[7], T::ZERO - y[8], T::ZERO - y[9], mass]
    }

    /// Rates of change of a state, in the order of its elements.
    pub fn rates(&self, date: Epoch, y: &State) -> State { self.slope(date, y) }

    /// What the cost grows by in a second.
    pub fn running_cost(&self, y: &State) -> f64 {
        let (Triple([x, y, z]), m) = (self.push(y).0, y[6]);
        let force = Vector3::new(m * x, m * y, m * z);
        let penalized = |thrust: f64, weight: f64, penalty: fn(f64, f64) -> f64| {
            let share = force.norm() / thrust;
            (share + weight * penalty(share, thrust)) * thrust
        };
        match self.cost {
            Cost::Duration { .. } => 1.0,
            Cost::EnergyWithoutMass => Vector3::new(x, y, z).norm_sq() / 2.0,
            Cost::Energy | Cost::BoundedEnergy { .. } => force.norm_sq() / 2.0,
            Cost::Fuel { .. } => force.norm(),
            Cost::QuadraticFuel { thrust, weight } => penalized(thrust, weight, |c, thrust| c * (c * thrust / 2.0 - 1.0)),
            Cost::BarrierFuel { thrust, weight } => penalized(thrust, weight, |c, _| fast::log(c) + fast::log(1.0 - c)),
        }
    }

    /// The Hamiltonian as in Orekit, without the term of the thrust: its acceleration times the adjoint variables of the velocity. With this, it stays constant
    /// along an optimal path unless the forces depend on time.
    pub fn hamiltonian(&self, date: Epoch, y: &State) -> f64 {
        let Triple([lx, ly, lz]) = vector(y, 10);
        let part = |a: Vector3| a.x * lx + a.y * ly + a.z * lz;
        let attraction = |p: Vector3, gm: f64| { let r2 = p.norm_sq(); p.scale(-gm / (r2 * r2.sqrt())) };
        let p = Vector3::new(y[0], y[1], y[2]);
        let mut h = y[7] * y[3] + y[8] * y[4] + y[9] * y[5];
        if let Some((ephemeris, bodies)) = self.bodies {
            let moment = Moment::new(date);
            for &(body, gm) in bodies {
                let body = ephemeris.position(body, moment);
                h += part(attraction(p - body, gm) + attraction(body, gm));
            }
        }
        if let Some(o) = &self.oblateness {
            let [x, y, z] = o.acceleration(self.mu, o.axes(date), [y[0], y[1], y[2]], true);
            h += part(Vector3::new(x, y, z));
        }
        h += part(attraction(p, self.mu));
        if self.with_mass() { h -= y[13] * self.flow() * self.push(y).0.norm() * y[6]; }
        h - self.running_cost(y)
    }

    /// Integrates from `start` to `end`. `output` receives the index and state for each date in `wanted`, which must go from `start`
    /// towards `end`. The tolerances apply to position, velocity and mass.
    pub fn propagate(&self, start: Epoch, state: &State, end: Epoch, steps: &Steps<7>, wanted: &[Epoch], mut output: impl FnMut(usize, &State)) -> Result<State, Failure> {
        let wanted: Vec<f64> = wanted.iter().map(|d| d.since(start)).collect();
        self.path(start, state, end, steps, &wanted, |i, y| output(i, y)).map(|p| p.last)
    }

}

/// The original GCRF equations and those in a frame share integration, event handling and Newton's method.
trait Model: Sized {
    fn engine(&self) -> &Dynamics<'_>;
    fn method(&self) -> Method;
    fn nominal(&self, date: Epoch, y: &State) -> Result<State, Error>;
    fn varied<const N: usize>(&self, date: Epoch, y: &State<Gradient<N>>) -> State<Gradient<N>>;
    fn check_frame(&self) -> Result<(), Failure> { Ok(()) }

    fn path(&self, start: Epoch, state: &State, end: Epoch, steps: &Steps<7>, wanted: &[f64], mut output: impl FnMut(usize, &State)) -> Result<Path, Failure> {
        self.engine().cost.check()?;
        self.check_frame()?;
        let widened = |v: &[f64; 7]| from_fn(|i| v.get(i).copied().unwrap_or(0.0));
        let steps = Steps { min: steps.min, max: steps.max, absolute: widened(&steps.absolute), relative: widened(&steps.relative) };
        let mut flight = Flight { dynamics: self, start, begun: Vec::new(), fault: None };
        if self.method() != Method::DormandPrince853 {
            return integration::follow(&mut flight, state, end.since(start), &steps, wanted, output);
        }
        let outcome = integrate(&mut flight, state, end.since(start), &steps, wanted, |i, y, _| output(i, y));
        if let Some(why) = flight.fault { return Err(why.into()); }
        let outcome = outcome?;
        // each step ends where the next one begins
        let mut ends = flight.begun;
        ends.push(outcome.t);
        ends.remove(0);
        Ok(Path { last: outcome.y, ends, switches: outcome.events })
    }
}

impl Model for Dynamics<'_> {
    fn engine(&self) -> &Dynamics<'_> { self }
    fn method(&self) -> Method { Method::DormandPrince853 }
    fn nominal(&self, date: Epoch, y: &State) -> Result<State, Error> {
        let rates = self.rates(date, y);
        if rates[3].is_nan() && self.lacks_direction(y) { Err(no_direction()) } else { Ok(rates) }
    }
    fn varied<const N: usize>(&self, date: Epoch, y: &State<Gradient<N>>) -> State<Gradient<N>> { self.slope(date, y) }
}

/// Where a path leads, with the times at which its steps end and those at which the control changes.
struct Path { last: State, ends: Vec<f64>, switches: Vec<Occurrence> }

struct Flight<'a, D> { dynamics: &'a D, start: Epoch, begun: Vec<f64>,
    /// Why there was no slope, first.
    fault: Option<Error> }

impl<D: Model> Problem<14> for Flight<'_, D> {
    const CONTROLLED: usize = 7;
    const BESIDE: bool = true;
    fn slope(&mut self, t: f64, y: &State) -> State {
        let rates = if y[6] <= 0.0 { Err(no_mass(y[6])) } else { self.dynamics.nominal(self.start.shifted(t), y) };
        rates.unwrap_or_else(|why| { self.fault.get_or_insert(why); [f64::NAN; 14] })
    }
    fn events(&self) -> Vec<Event> {
        let (max_check, threshold, max_calls) = self.dynamics.engine().detection;
        vec![Event { max_check, threshold, max_calls, action: Action::ResetDerivatives }; self.dynamics.engine().switches()]
    }
    fn switch(&mut self, event: usize, _t: f64, y: &State) -> f64 { self.dynamics.engine().switch(event, y) }
    fn accepted(&mut self, step: &mut Step<14>) { self.begun.push(step.t0); }
}

/// Attraction of a body at `body`, less its attraction on the Earth.
fn third_body<T: Value>(p: Triple<T>, body: Triple<T>, gm: f64) -> Triple<T> {
    let to_body = body - p;
    let (r2_earth, r2) = (body.norm_sq(), to_body.norm_sq());
    Triple::combine([(r2 * r2.sqrt()).under(gm), -(r2_earth * r2_earth.sqrt()).under(gm)], [to_body, body])
}

/// Rate of change of the adjoint variables of the position by the attraction of a point, from which the position is counted.
fn newtonian<T: Value>(Triple([x, y, z]): Triple<T>, Triple([lx, ly, lz]): Triple<T>, gm: f64) -> Triple<T> {
    let (x2, y2, z2) = (x * x, y * y, z * z);
    let r2 = x2 + y2 + z2;
    let factor = (r2 * r2 * r2.sqrt()).under(gm);
    let (xy, xz, yz) = (x * y * -3.0, x * z * -3.0, y * z * -3.0);
    let own = |c2: T| c2 * -3.0 + r2;
    // the last sum has another order with derivatives
    let last = if T::PLAIN { own(z2) * lz + yz * ly + xz * lx } else { xz * lx + yz * ly + own(z2) * lz };
    Triple([own(x2) * lx + xy * ly + xz * lz, own(y2) * ly + xy * lx + yz * lz, last].map(|l| l * factor))
}

impl Oblateness<'_> {
    /// Quaternion that leads to the axes of the body, unless they are those of GCRF.
    fn axes(&self, date: Epoch) -> Option<[f64; 4]> {
        let earth = self.earth?;
        let q = earth.gcrf_to_itrf_with(date, &earth.eop.at(date), None).rotation;
        Some([q.q0, q.q1, q.q2, q.q3])
    }

    fn acceleration<S: Jet>(&self, mu: f64, axes: Option<[f64; 4]>, p: [S; 3], plain: bool) -> [S; 3] {
        let [x, y, z] = axes.map_or(p, |q| turn(q, p));
        let r2 = x.square() + y.square() + z.square();
        let ratio = z.square() * 5.0 / r2;
        let side = ratio - S::constant(1.0);
        let weight = if plain { 3.0 * self.j2 * mu } else { self.j2 * mu * 3.0 };
        let factor = r2.under(self.radius * self.radius) * weight / (r2 * r2.sqrt() * 2.0);
        let a = [x * side, y * side, z * (ratio - S::constant(3.0))].map(|c| c * factor);
        axes.map_or(a, |[q0, q1, q2, q3]| turn([-q0, q1, q2, q3], a))
    }

    /// Rate of change of the adjoint variables of the position.
    fn adjoint<T: Value>(&self, mu: f64, axes: Option<[f64; 4]>, Triple(p): Triple<T>, Triple([lx, ly, lz]): Triple<T>) -> Triple<T> {
        let [x, y, z] = self.acceleration(mu, axes, from_fn(|i| Partial::variable(i, p[i])), false);
        Triple(from_fn(|i| -(x.d[i] * lx + y.d[i] * ly + z.d[i] * lz)))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::time::TimeOffset;

    const MU: f64 = 3.986004415e14;
    const STEPS: Steps<7> = Steps { min: 0.001, max: 300.0, absolute: [1e-4, 1e-4, 1e-4, 1e-7, 1e-7, 1e-7, 1e-6], relative: [1e-12; 7] };

    #[test]
    fn hamiltonian_with_the_thrust_is_constant() {
        let start = Epoch(TimeOffset::from_f64(0.0));
        for (cost, size) in [(Cost::EnergyWithoutMass, 1e-3), (Cost::Energy, 1000.0), (Cost::Fuel { thrust: 1.0 }, 2000.0), (Cost::QuadraticFuel { thrust: 1.0, weight: 0.5 }, 2000.0)] {
            let dynamics = Dynamics { mu: MU, bodies: None, oblateness: None, cost, flow: 1e-4, detection: (60.0, 1e-9, 100) };
            let mut y = [1e7, 0.0, 0.0, 0.0, 5000.0, 4000.0, 1000.0, 1e-3 * size, 0.0, -1e-3 * size, 0.0, size, 0.5 * size, 1.0];
            if !dynamics.with_mass() { y[13] = 0.0; }
            let whole = |date, y: &State| { let a = dynamics.push(y).0.0; dynamics.hamiltonian(date, y) + a[0] * y[10] + a[1] * y[11] + a[2] * y[12] };
            let end = start.shifted(5000.0);
            let (before, after) = (whole(start, &y), whole(end, &dynamics.propagate(start, &y, end, &STEPS, &[], |_, _| {}).unwrap()));
            assert!((after / before - 1.0).abs() < 1e-6, "{cost:?}: {before} {after}");
        }
    }

    #[test]
    fn shooting_reaches_its_target() {
        let (start, end) = (Epoch(TimeOffset::from_f64(0.0)), Epoch(TimeOffset::from_f64(3000.0)));
        let dynamics = Dynamics { mu: MU, bodies: None, oblateness: None, cost: Cost::EnergyWithoutMass, flow: 0.0, detection: (600.0, 1e-6, 100) };
        let mut y = [1e7, 0.0, 0.0, 0.0, 5000.0, 4000.0, 1000.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0];
        let coast = dynamics.propagate(start, &y, end, &STEPS, &[], |_, _| {}).unwrap();
        y[11] = 1e-9;
        let shooting = Shooting { date: end, position: Vector3::new(coast[0] + 1000.0, coast[1], coast[2]), velocity: Vector3::new(coast[3], coast[4], coast[5]), tolerances: [0.01, 1e-5, 1e-10],
            max_iterations: 8, scales: [1.0; 7], miss_scales: [1.0; 2], factor: 1.0, singular: 1e-11 };
        let shot = shooting.solve(&dynamics, start, &y, &STEPS).unwrap();
        assert!(shot.converged && shot.iterations > 1 && (shot.end[0] - coast[0] - 1000.0).abs() < 0.01);
    }
}
