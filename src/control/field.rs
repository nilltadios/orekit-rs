//! The adjoint equations at one date for any numbers with derivatives, in any frame of a tree (`FieldCartesianAdjointDerivativesProvider`).
use super::jet::Jet;
use super::own::Own;
use super::Cost;
use crate::coordinates::{FieldTurn, Triple};
use crate::frames::{FieldStaticTransform, FieldTransform, FieldTree, Frame};
use crate::math::field_gradient::FieldGradient;
use crate::math::scalar::Scalar;
use crate::propagation::field::{Error, Whereabouts};
use crate::time::FieldEpoch;
use std::array::from_fn;

/// An acceleration and its part in the adjoint equations, as [`super::Term`]. A body is given by where it is.
#[derive(Clone, Copy)]
pub enum FieldTerm<'a, T: Scalar> {
    Kepler(f64),
    Single { body: &'a dyn Whereabouts<T>, gm: f64 },
    Third { body: &'a dyn Whereabouts<T>, gm: f64 },
    J2 { axes: Frame, gm: f64, radius: f64, j2: f64 },
    Inertial(Frame),
    Own(&'a dyn Own<T>),
}

/// Terms are added in the order given.
pub struct FieldEquations<'a, T: Scalar> {
    pub tree: &'a FieldTree<'a, T>, pub frame: Frame, pub terms: &'a [FieldTerm<'a, T>], pub cost: Cost<T>,
    /// Mass lost for each second and newton of thrust; its sign does not count.
    pub flow: T,
}

/// What the control does at some date.
#[derive(Clone, Debug)]
pub struct FieldControl<T> {
    /// Acceleration by the engine, and the rate of the mass.
    pub thrust: Triple<T>, pub mass: T,
    /// Rates of the adjoint variables of position, velocity and mass; that of the mass stays 0 if there is no flow.
    pub rates: [T; 7],
    pub hamiltonian: T,
    /// What the cost grows by in a second.
    pub cost: T,
    /// Functions whose sign changes when the control does.
    pub switches: Vec<T>,
}

type Pair<T> = (Triple<T>, Triple<T>);

fn attraction<T: Scalar>(p: Triple<T>, gm: f64) -> Triple<T> {
    let r2 = p.norm_sq();
    p.scale((r2 * r2.sqrt()).inverse() * -gm)
}

/// Rate of change of the adjoint variables of the position by the attraction of a point, from which the position is counted.
fn newtonian<T: Scalar>(Triple([x, y, z]): Triple<T>, Triple([lx, ly, lz]): Triple<T>, gm: f64) -> Triple<T> {
    let (x2, y2, z2) = (x * x, y * y, z * z);
    let r2 = x2 + y2 + z2;
    let factor = (r2 * r2 * r2.sqrt()).inverse() * gm;
    let (xy, xz, yz) = (x * y * -3.0, x * z * -3.0, y * z * -3.0);
    let own = |c2: T| c2 * -3.0 + r2;
    Triple([own(x2) * lx + xy * ly + xz * lz, xy * lx + own(y2) * ly + yz * lz, xz * lx + yz * ly + own(z2) * lz].map(|l| l * factor))
}

/// Attraction of the second zonal harmonic alone, at a position in the axes of the body.
fn flattening<S: Jet>([x, y, z]: [S; 3], gm: f64, radius: f64, j2: f64) -> [S; 3] {
    let r2 = x.square() + y.square() + z.square();
    let five = z.square() * 5.0 / r2;
    let side = five - S::constant(1.0);
    let factor = S::constant(j2) * gm * 3.0 * (r2.inverse() * (radius * radius)) / (r2 * r2.sqrt() * 2.0);
    [x * side, y * side, z * (five - S::constant(3.0))].map(|c| c * factor)
}

/// What the turning and the motion of a frame seem to pull with.
fn inertial<T: Scalar>(change: &FieldTransform<T>, p: Triple<T>, v: Triple<T>) -> Triple<T> {
    let (rate, faster) = (change.turn.rate, change.turn.acceleration);
    change.turn.rotation.apply(change.place.acceleration) - Triple::sum_of([2.0, 1.0, 1.0], [rate.cross(v), rate.cross(rate.cross(p)), faster.cross(p)])
}

impl<T: Scalar> FieldEquations<'_, T> {
    /// The control for a position, velocity, mass and their adjoint variables. An error if a frame is not defined, or there is no direction for a thrust.
    pub fn control(&self, date: &FieldEpoch<T>, [p, v]: [Triple<T>; 2], mass: T, [by_position, along]: [Triple<T>; 2], by_mass: T) -> Result<FieldControl<T>, Error> {
        let engine = Engine { cost: self.cost, flow: self.flow(), mass, along, by_mass };
        let thrust = engine.thrust()?;
        let size = thrust.norm();
        let lost = if size.value() == 0.0 { T::ZERO } else { size * mass * -engine.flow };
        let mut position = Triple([T::ZERO; 3]);
        let mut velocity = -by_position;
        let mut hamiltonian = by_position.0[0] * v.0[0] + by_position.0[1] * v.0[1] + by_position.0[2] * v.0[2];
        for term in self.terms {
            let (acceleration, pulls) = self.term(term, date, [p, v], along)?;
            position = position + pulls.0;
            velocity = velocity + pulls.1;
            hamiltonian = hamiltonian + acceleration.dot(along);
        }
        if engine.with_mass() { hamiltonian = hamiltonian - by_mass * engine.flow * (size * mass); }
        let cost = engine.cost(thrust);
        let ([a, b, c], [d, e, f]) = (position.0, velocity.0);
        Ok(FieldControl { thrust, mass: lost, rates: [a, b, c, d, e, f, T::ZERO + engine.rate()], hamiltonian: hamiltonian + cost, cost: -cost, switches: engine.switches() })
    }

    fn flow(&self) -> T { if let Cost::EnergyWithoutMass = self.cost { T::ZERO } else { self.flow.abs() } }

    /// The acceleration, and how it changes the adjoint variables of position and velocity.
    fn term(&self, term: &FieldTerm<'_, T>, date: &FieldEpoch<T>, [p, v]: [Triple<T>; 2], along: Triple<T>) -> Result<(Triple<T>, Pair<T>), Error> {
        let still = |pull| (pull, Triple([T::ZERO; 3]));
        Ok(match *term {
            FieldTerm::Kepler(gm) => (attraction(p, gm), still(newtonian(p, along, gm))),
            FieldTerm::Single { body, gm } => {
                let relative = p - body.position_at(self.tree, date, self.frame)?;
                (attraction(relative, gm), still(newtonian(relative, along, gm)))
            }
            FieldTerm::Third { body, gm } => {
                let at = body.position_at(self.tree, date, self.frame)?;
                let (relative, r2) = (p - at, at.norm_sq());
                (attraction(relative, gm) - at.scale((r2 * r2.sqrt()).inverse() * gm), still(newtonian(relative, along, gm)))
            }
            FieldTerm::J2 { axes, gm, radius, j2 } => {
                let change: FieldStaticTransform<T> = self.tree.transform(self.frame, axes, date)?;
                let acceleration = change.static_inverse().vector(Triple(flattening(change.position(p).0, gm, radius, j2)));
                // Orekit finds the change a second time with the derivatives by the position, which rounds in another way and loses those of the date
                let tree = FieldTree::<FieldGradient<T, 3>>::new(self.tree.plain());
                let change: FieldStaticTransform<FieldGradient<T, 3>> = tree.transform(self.frame, axes, &FieldEpoch::from(date.date))?;
                let local = change.position(Triple(from_fn(|i| FieldGradient::variable(i, p.0[i]))));
                let Triple([x, y, z]) = change.static_inverse().vector(Triple(flattening(local.0, gm, radius, j2)));
                let [lx, ly, lz] = along.0;
                (acceleration, (Triple(from_fn(|i| -(x.d[i] * lx + y.d[i] * ly + z.d[i] * lz))), Triple([T::ZERO; 3])))
            }
            FieldTerm::Inertial(from) => {
                let change: FieldTransform<T> = self.tree.transform(from, self.frame, date)?;
                // what the adjoint variables get has no derivatives by the date in Orekit
                let still = FieldTransform::from(FieldTurn::fixed(&change.plain().turn));
                let of = |first: usize, x: Triple<T>| Triple(from_fn(|i| FieldGradient::<T, 6>::variable(first + i, x.0[i])));
                let Triple([x, y, z]) = inertial(&still, of(0, p), of(3, v));
                let [lx, ly, lz] = along.0;
                let pull = |i: usize| -(x.d[i] * lx + y.d[i] * ly + z.d[i] * lz);
                (inertial(&change, p, v), (Triple(from_fn(pull)), Triple(from_fn(|i| pull(i + 3)))))
            }
            FieldTerm::Own(force) => { let [by_position, by_velocity] = force.rates(date, [p, v], along); (force.acceleration(date, [p, v]), (by_position, by_velocity)) }
        })
    }
}

struct Engine<T> { cost: Cost<T>, flow: T, mass: T, along: Triple<T>, by_mass: T }

impl<T: Scalar> Engine<T> {
    fn with_mass(&self) -> bool { !self.flow.is_zero() }

    /// How much the Hamiltonian would gain from each newton of thrust, which costs `price`.
    fn gain(&self, price: f64) -> T {
        let gain = self.along.norm() / self.mass;
        let gain = if price == 0.0 { gain } else { gain - price };
        if self.with_mass() { gain - self.by_mass * self.flow } else { gain }
    }

    /// The force (N), or none if the engine is off; an acceleration if that is what the cost is about.
    fn force(&self) -> Option<T> {
        Some(match self.cost {
            Cost::EnergyWithoutMass => return None,
            Cost::Duration { thrust } => thrust,
            Cost::Energy => { let f = self.gain(0.0); if f.value() < 0.0 { T::ZERO } else { f } }
            Cost::BoundedEnergy { thrust } => {
                let (f, most) = (self.gain(0.0), thrust.abs());
                if f.value() > most.value() { most } else if f.value() < 0.0 { T::ZERO } else { f }
            }
            Cost::Fuel { thrust } => if self.gain(1.0).value() > 0.0 { thrust } else { return None },
            Cost::QuadraticFuel { thrust, weight } => {
                let f = self.gain(1.0) / weight + 1.0;
                if f.value() > 0.0 { if f.value() <= thrust.value() { f } else { thrust } } else { return None }
            }
            Cost::BarrierFuel { thrust, weight } => {
                let (twice, gain) = (weight * 2.0, self.gain(1.0));
                twice * thrust / (twice + gain + (gain.square() + twice.square()).sqrt())
            }
        })
    }

    /// The acceleration by the engine.
    fn thrust(&self) -> Result<Triple<T>, Error> {
        if let Cost::EnergyWithoutMass = self.cost { return Ok(self.along); }
        let Some(force) = self.force() else { return Ok(Triple([T::ZERO; 3])) };
        let direction = self.along.unit().ok_or(Error::Attitude)?;
        Ok(direction.scale(match self.cost { Cost::Duration { .. } => force, Cost::Fuel { .. } => self.mass.inverse() * force, _ => force / self.mass }))
    }

    /// Rate of change of the adjoint variable of the mass.
    fn rate(&self) -> T { self.force().filter(|_| self.with_mass()).map_or(T::ZERO, |f| f * self.along.norm() / self.mass.square()) }

    /// What the cost adds to the Hamiltonian.
    fn cost(&self, thrust: Triple<T>) -> T {
        let force = thrust.scale(self.mass);
        let penalized = |most: T, weight: T, penalty: &dyn Fn(T) -> T| { let share = force.norm() / most; (share + weight * penalty(share)) * -most };
        match self.cost {
            Cost::Duration { .. } => T::from(-1.0),
            Cost::EnergyWithoutMass => thrust.norm_sq() * -0.5,
            Cost::Energy | Cost::BoundedEnergy { .. } => force.norm_sq() * -0.5,
            Cost::Fuel { .. } => -force.norm(),
            Cost::QuadraticFuel { thrust, weight } => penalized(thrust, weight, &|c| c * (c * thrust / 2.0 - 1.0)),
            Cost::BarrierFuel { thrust, weight } => penalized(thrust, weight, &|c| c.log() + (-c + 1.0).log()),
        }
    }

    fn switches(&self) -> Vec<T> {
        match self.cost {
            Cost::Duration { .. } | Cost::EnergyWithoutMass | Cost::BarrierFuel { .. } => Vec::new(),
            Cost::Energy => vec![self.gain(0.0) - T::ZERO],
            Cost::BoundedEnergy { thrust } => [T::ZERO, thrust.abs()].map(|x| self.gain(0.0) - x).into(),
            Cost::Fuel { .. } => vec![self.gain(1.0)],
            Cost::QuadraticFuel { thrust, weight } => [T::ZERO, thrust].map(|x| self.gain(1.0) / weight + 1.0 - x).into(),
        }
    }
}
