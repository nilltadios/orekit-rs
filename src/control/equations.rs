//! Equations at one date, for an orbit or absolute coordinates in a frame of a tree.
use super::{newtonian, third_body, vector, Cost, Dynamics, Oblateness, State};
use crate::frames::{Frame, FullTransform, Level, StaticTransform, Tree};
use crate::math::gradient::Triple;
use crate::math::Vector3;
use crate::propagation::{inertial, inertial_partials};
use crate::time::Epoch;

/// One acceleration and its term in the adjoint equations. For a celestial body give its ICRF-aligned frame.
#[derive(Clone, Copy)]
pub enum Term {
    Kepler(f64),
    /// Attraction of the body alone.
    Single { body: Frame, gm: f64 },
    /// Attraction of the body less its attraction on the origin.
    Third { body: Frame, gm: f64 },
    J2 { axes: Frame, gm: f64, radius: f64, j2: f64 },
    /// The frame of the state moves and turns relative to this inertial frame.
    Inertial(Frame),
}

/// Terms are added in the order given. There is no implicit central attraction.
pub struct Equations<'a> {
    tree: &'a Tree<'a>,
    frame: Frame,
    terms: &'a [Term],
    engine: Dynamics<'a>,
}

fn attraction(p: Vector3, gm: f64) -> Vector3 {
    let r2 = p.norm_sq();
    p.scale(-gm / (r2 * r2.sqrt()))
}

impl<'a> Equations<'a> {
    /// As in CartesianAdjointInertialTerm, refuse a reference frame which is not pseudo-inertial.
    pub fn new(tree: &'a Tree<'a>, frame: Frame, terms: &'a [Term], cost: Cost, flow: f64) -> Option<Self> {
        if terms.iter().any(|term| matches!(term, Term::Inertial(from) if !tree.is_inertial(*from))) { return None; }
        let engine = Dynamics { mu: 0.0, bodies: None, oblateness: None, cost, flow, detection: (600.0, 1e-6, 100) };
        Some(Self { tree, frame, terms, engine })
    }

    // CelestialBody.getPosition transforms the raw position from the parent. Transforming zero from the body differs in the last bits.
    fn position(&self, body: Frame, date: Epoch) -> Option<Vector3> {
        let (parent, p) = match self.tree.parent(body) {
            Some(parent) => (parent, -self.tree.step::<StaticTransform>(body, date).translation),
            None => (body, Vector3::ZERO),
        };
        let at = self.tree.position(parent, self.frame, date, p);
        (!at.x.is_nan()).then_some(at)
    }

    // Normalizing zero throws in Hipparchus. Fuel costs ask for a direction only while thrusting.
    fn needs_direction(&self, y: &State) -> bool {
        match self.engine.cost {
            Cost::EnergyWithoutMass => false,
            Cost::Fuel { .. } | Cost::QuadraticFuel { .. } => self.engine.switch_function(0, y) > 0.0,
            _ => true,
        }
    }

    /// State, mass and adjoint rates. None for an undefined frame change or thrust direction.
    pub fn rates(&self, date: Epoch, y: &State) -> Option<State> {
        let (p, v, along) = (Vector3::from(vector(y, 0)), Vector3::from(vector(y, 3)), vector(y, 10));
        if along.norm() == 0.0 && self.needs_direction(y) { return None; }
        let mut a = Vector3::ZERO;
        let mut position = Triple([0.0; 3]);
        let mut velocity = [-y[7], -y[8], -y[9]];
        for &term in self.terms {
            let (acceleration, pull) = match term {
                Term::Kepler(gm) => (attraction(p, gm), newtonian(p.into(), along, gm)),
                Term::Single { body, gm } | Term::Third { body, gm } => {
                    let at = self.position(body, date)?;
                    let relative = p - at;
                    let a = if matches!(term, Term::Single { .. }) {
                        let to_body = at - p;
                        let r2 = to_body.norm_sq();
                        to_body.scale(gm / (r2 * r2.sqrt()))
                    } else { third_body::<f64>(p.into(), at.into(), gm).into() };
                    (a, newtonian(relative.into(), along, gm))
                }
                Term::J2 { axes, gm, radius, j2 } => {
                    let change = self.tree.transform::<StaticTransform>(self.frame, axes, date);
                    if change.is_undefined() { return None; }
                    let q = change.rotation;
                    let rotation = Some([q.q0, q.q1, q.q2, q.q3]);
                    let shifted = Triple::from(change.translation + p);
                    let field = Oblateness { j2, radius, earth: None };
                    (Triple(field.acceleration(gm, rotation, shifted.0, true)).into(), field.adjoint(gm, rotation, shifted, along))
                }
                Term::Inertial(from) => {
                    let change = self.tree.transform::<FullTransform>(from, self.frame, date);
                    if change.is_undefined() { return None; }
                    let Triple([x, y, z]) = inertial_partials(&change, p, v);
                    let [lx, ly, lz] = along.0;
                    let pull = |i: usize| -(x.d[i] * lx + y.d[i] * ly + z.d[i] * lz);
                    for i in 0..3 { velocity[i] += pull(i + 3); }
                    (inertial(&change, p, v), Triple(std::array::from_fn(pull)))
                }
            };
            // The gravity terms add three positive zeros, which matter for a negative zero.
            if !matches!(term, Term::Inertial(_)) { for component in &mut velocity { *component += 0.0; } }
            a = a + acceleration;
            position = position + pull;
        }
        let (push, lost, mass) = self.engine.push(y);
        let a = a + Vector3::from(push);
        let [px, py, pz] = position.0;
        let [vx, vy, vz] = velocity;
        Some([v.x, v.y, v.z, a.x, a.y, a.z, 0.0 + lost, px, py, pz, vx, vy, vz, mass])
    }

    /// As in Dynamics::hamiltonian, use the state in the force terms.
    pub fn hamiltonian(&self, date: Epoch, y: &State) -> Option<f64> { self.sum(date, y, 0) }

    /// CartesianAdjointDerivativesProvider.evaluateHamiltonian takes the adjoint variables for the state in every force term (F155).
    pub fn provider_hamiltonian(&self, date: Epoch, y: &State) -> Option<f64> { self.sum(date, y, 7) }

    fn sum(&self, date: Epoch, y: &State, first: usize) -> Option<f64> {
        let (p, v) = (Vector3::from(vector(y, first)), Vector3::from(vector(y, first + 3)));
        if vector(y, 10).norm() == 0.0 && self.needs_direction(y) { return None; }
        let mut h = y[7] * y[3] + y[8] * y[4] + y[9] * y[5];
        for &term in self.terms {
            let a = match term {
                Term::Kepler(gm) => attraction(p, gm),
                Term::Single { body, gm } => attraction(p - self.position(body, date)?, gm),
                Term::Third { body, gm } => {
                    let at = self.position(body, date)?;
                    attraction(p - at, gm) + attraction(at, gm)
                }
                Term::J2 { axes, gm, radius, j2 } => {
                    let change = self.tree.transform::<StaticTransform>(self.frame, axes, date);
                    if change.is_undefined() { return None; }
                    let field = Oblateness { j2, radius, earth: None };
                    let local: Triple<f64> = change.position(p).into();
                    change.rotation.apply_inverse(Triple(field.acceleration(gm, None, local.0, true)).into())
                }
                Term::Inertial(from) => {
                    let change = self.tree.transform::<FullTransform>(from, self.frame, date);
                    if change.is_undefined() { return None; }
                    inertial(&change, p, v)
                }
            };
            h += a.x * y[10] + a.y * y[11] + a.z * y[12];
        }
        if self.engine.with_mass() { h -= y[13] * self.engine.flow() * self.engine.push(y).0.norm() * y[6]; }
        Some(h - self.engine.running_cost(y))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::time::Utc;

    fn tree() -> Tree<'static> {
        let utc = Utc::parse_tai_utc_dat(" 1972 JAN  1 =JD 2441317.5  TAI-UTC=  10.0       S + (MJD - 41317.) X 0.0      S\n").unwrap();
        Tree::new(&utc)
    }

    const STATE: State = [1., 2., 3., 4., 5., 6., 100., 1., 2., 3., 2., 3., 4., 0.];

    #[test]
    fn a_turn_changes_both_sets_of_adjoint_variables() {
        let mut tree = tree();
        let mut change = FullTransform::IDENTITY;
        change.turn.rate = Vector3::new(0., 0., 2.);
        let frame = tree.fixed(Tree::GCRF, change, "turning", false);
        let cost = Cost::EnergyWithoutMass;
        assert!(Equations::new(&tree, Tree::GCRF, &[Term::Inertial(frame)], cost, 0.).is_none());
        let equations = Equations::new(&tree, frame, &[Term::Inertial(Tree::GCRF)], cost, 0.).unwrap();
        let rates = equations.rates(Epoch::J2000, &STATE).unwrap();
        assert_eq!(rates, [4., 5., 6., 26., -5., 4., 0., -8., -12., 0., 11., -10., -3., 0.]);
        assert_eq!(equations.hamiltonian(Epoch::J2000, &STATE), Some(41.5));
        assert_eq!(equations.provider_hamiltonian(Epoch::J2000, &STATE), Some(49.5));
    }

    #[test]
    fn without_a_central_body_only_the_given_forces_act() {
        let tree = tree();
        let free = Equations::new(&tree, Tree::GCRF, &[], Cost::EnergyWithoutMass, 0.).unwrap();
        assert_eq!(free.rates(Epoch::J2000, &STATE).unwrap(), [4., 5., 6., 2., 3., 4., 0., 0., 0., 0., -1., -2., -3., 0.]);
        let mut zero = STATE;
        zero[10..13].fill(0.);
        let fuel = Equations::new(&tree, Tree::GCRF, &[], Cost::Fuel { thrust: 1. }, 0.).unwrap();
        assert!(fuel.rates(Epoch::J2000, &zero).is_some());
        let time = Equations::new(&tree, Tree::GCRF, &[], Cost::Duration { thrust: 1. }, 0.).unwrap();
        assert!(time.rates(Epoch::J2000, &zero).is_none());
    }
}
