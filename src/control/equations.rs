//! Equations at one date, for an orbit or absolute coordinates in a frame of a tree.
use super::{newtonian, no_direction, third_body, vector, Cost, Dynamics, Method, Model, Oblateness, State};
use crate::frames::{Frame, FullTransform, Level, StaticTransform, Tree};
use crate::lof::Number;
use crate::math::gradient::{Gradient, Real, Triple};
use crate::math::Vector3;
use crate::errors::{Error, Orekit};
use crate::propagation::{inertial, inertial_partials, Failure, Steps};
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
    method: Method,
}

fn attraction(p: Vector3, gm: f64) -> Vector3 {
    let r2 = p.norm_sq();
    p.scale(-gm / (r2 * r2.sqrt()))
}

impl<'a> Equations<'a> {
    /// Like Orekit's constructors, refuse a reference frame which is not pseudo-inertial, and a bad weight of the cost.
    pub fn new(tree: &'a Tree<'a>, frame: Frame, terms: &'a [Term], cost: Cost, flow: f64) -> Result<Self, Error> {
        for term in terms {
            let Term::Inertial(from) = *term else { continue };
            if !tree.is_inertial(from) { return Err(Error::new(Orekit::NonPseudoInertialFrameNotSuitableAsReferenceForInertialForces, [tree.name(from).into()])); }
        }
        cost.check()?;
        let engine = Dynamics { mu: 0.0, bodies: None, oblateness: None, cost, flow, detection: (600.0, 1e-6, 100) };
        Ok(Self { tree, frame, terms, engine, method: Method::DormandPrince853 })
    }

    /// The fixed methods take their step from Steps::max. The default is Dormand-Prince 8(5,3).
    pub fn with_method(mut self, method: Method) -> Self { self.method = method; self }

    /// Maximum checking interval, time tolerance and number of evaluations for a control switch.
    pub fn with_detection(mut self, detection: (f64, f64, u32)) -> Self { self.engine.detection = detection; self }

    /// Express a boundary in the propagation frame at its own date.
    pub fn boundary(&self, from: Frame, date: Epoch, p: Vector3, v: Vector3) -> [Vector3; 2] {
        let [p, v, _] = self.tree.state(from, self.frame, date, [p, v, Vector3::ZERO]);
        [p, v]
    }

    /// Integrate state and adjoint together, sampling at dates ordered from start to end.
    pub fn propagate(&self, start: Epoch, state: &State, end: Epoch, steps: &Steps<7>, wanted: &[Epoch], output: impl FnMut(usize, &State)) -> Result<State, Failure> {
        let wanted: Vec<_> = wanted.iter().map(|date| date.since(start)).collect();
        self.path(start, state, end, steps, &wanted, output).map(|p| p.last)
    }

    // CelestialBody.getPosition transforms the raw position from the parent. Transforming zero from the body differs in the last bits.
    fn position(&self, body: Frame, date: Epoch) -> Result<Vector3, Error> {
        let (parent, p) = match self.tree.parent(body) {
            Some(parent) => (parent, -self.tree.step::<StaticTransform>(body, date).translation),
            None => (body, Vector3::ZERO),
        };
        let at = self.tree.position(parent, self.frame, date, p);
        if at.x.is_nan() { Err(self.tree.fault(body, self.frame, date)) } else { Ok(at) }
    }

    /// State, mass and adjoint rates. An error for an undefined frame change or thrust direction.
    pub fn rates(&self, date: Epoch, y: &State) -> Result<State, Error> {
        self.evaluate(date, y, false)
    }

    fn evaluate(&self, date: Epoch, y: &State, propagating: bool) -> Result<State, Error> {
        let (p, v, along) = (Vector3::from(vector(y, 0)), Vector3::from(vector(y, 3)), vector(y, 10));
        if self.engine.lacks_direction(y) { return Err(no_direction()); }
        let mut a = Vector3::ZERO;
        let mut central = None;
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
                    if change.is_undefined() { return Err(self.tree.fault(self.frame, axes, date)); }
                    let q = change.rotation;
                    let rotation = Some([q.q0, q.q1, q.q2, q.q3]);
                    let shifted = Triple::from(change.translation + p);
                    let field = Oblateness { j2, radius, earth: None };
                    (Triple(field.acceleration(gm, rotation, shifted.0, true)).into(), field.adjoint(gm, rotation, shifted, along))
                }
                Term::Inertial(from) => {
                    let change = self.tree.transform::<FullTransform>(from, self.frame, date);
                    if change.is_undefined() { return Err(self.tree.fault(from, self.frame, date)); }
                    let Triple([x, y, z]) = inertial_partials(&change, p, v);
                    let [lx, ly, lz] = along.0;
                    let pull = |i: usize| -(x.d[i] * lx + y.d[i] * ly + z.d[i] * lz);
                    for i in 0..3 { velocity[i] += pull(i + 3); }
                    (inertial(&change, p, v), Triple(std::array::from_fn(pull)))
                }
            };
            // The gravity terms add three positive zeros, which matter for a negative zero.
            if !matches!(term, Term::Inertial(_)) { for component in &mut velocity { *component += 0.0; } }
            // NumericalPropagator puts the central force last. The adjoint provider keeps the supplied order.
            if propagating && matches!(term, Term::Kepler(_)) { central = Some(acceleration); } else { a = a + acceleration; }
            position = position + pull;
        }
        if let Some(kepler) = central { a = a + kepler; }
        let (push, lost, mass) = self.engine.push(y);
        let a = a + Vector3::from(push);
        let [px, py, pz] = position.0;
        let [vx, vy, vz] = velocity;
        Ok([v.x, v.y, v.z, a.x, a.y, a.z, 0.0 + lost, px, py, pz, vx, vy, vz, mass])
    }

    /// As in Dynamics::hamiltonian, use the state in the force terms.
    pub fn hamiltonian(&self, date: Epoch, y: &State) -> Result<f64, Error> { self.sum(date, y, 0) }

    /// CartesianAdjointDerivativesProvider.evaluateHamiltonian takes the adjoint variables for the state in every force term (F155).
    pub fn provider_hamiltonian(&self, date: Epoch, y: &State) -> Result<f64, Error> { self.sum(date, y, 7) }

    fn sum(&self, date: Epoch, y: &State, first: usize) -> Result<f64, Error> {
        let (p, v) = (Vector3::from(vector(y, first)), Vector3::from(vector(y, first + 3)));
        if self.engine.lacks_direction(y) { return Err(no_direction()); }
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
                    if change.is_undefined() { return Err(self.tree.fault(self.frame, axes, date)); }
                    let field = Oblateness { j2, radius, earth: None };
                    let local: Triple<f64> = change.position(p).into();
                    change.rotation.apply_inverse(Triple(field.acceleration(gm, None, local.0, true)).into())
                }
                Term::Inertial(from) => {
                    let change = self.tree.transform::<FullTransform>(from, self.frame, date);
                    if change.is_undefined() { return Err(self.tree.fault(from, self.frame, date)); }
                    inertial(&change, p, v)
                }
            };
            h += a.x * y[10] + a.y * y[11] + a.z * y[12];
        }
        if self.engine.with_mass() { h -= y[13] * self.engine.flow() * self.engine.push(y).0.norm() * y[6]; }
        Ok(h - self.engine.running_cost(y))
    }
}

impl Model for Equations<'_> {
    fn engine(&self) -> &Dynamics<'_> { &self.engine }
    fn method(&self) -> Method { self.method }
    fn check_frame(&self) -> Result<(), Failure> {
        if self.tree.is_inertial(self.frame) { return Ok(()); }
        // The fixed step builders construct a CartesianOrbit even from absolute coordinates (F411).
        if matches!(self.method, Method::Midpoint | Method::ClassicalRungeKutta | Method::Luther) {
            return Err(self.tree.turning(self.frame).into());
        }
        if !self.terms.iter().any(|t| matches!(t, Term::Inertial(_))) {
            return Err(Error::new(Orekit::InertialForceModelMissing, [self.tree.name(self.frame).into()]).into());
        }
        Ok(())
    }
    fn nominal(&self, date: Epoch, y: &State) -> Result<State, Error> { self.evaluate(date, y, true) }

    // Replay for Newton's method. Dates and frames are fixed when varying the initial adjoint variables.
    fn varied<const N: usize>(&self, date: Epoch, y: &State<Gradient<N>>) -> State<Gradient<N>> {
        let (p, v, along) = (vector(y, 0), vector(y, 3), vector(y, 10));
        let zero = Gradient::ZERO;
        let mut total = Triple([zero; 3]);
        let mut position = total;
        let mut velocity = [-y[7], -y[8], -y[9]];
        for &term in self.terms {
            let (acceleration, pull) = match term {
                Term::Kepler(gm) => {
                    let r2 = p.norm_sq();
                    (p.scale(-(r2 * r2.sqrt()).under(gm)), newtonian(p, along, gm))
                }
                Term::Single { body, gm } | Term::Third { body, gm } => {
                    let Ok(at) = self.position(body, date) else { return [Gradient::constant(f64::NAN); 14] };
                    let body = Triple::from(at);
                    let a = if matches!(term, Term::Single { .. }) {
                        let to_body = body - p;
                        let r2 = to_body.norm_sq();
                        to_body.scale(Gradient::constant(gm) / (r2 * r2.sqrt()))
                    } else { third_body(p, body, gm) };
                    (a, newtonian(p - body, along, gm))
                }
                Term::J2 { axes, gm, radius, j2 } => {
                    let change = self.tree.transform::<StaticTransform>(self.frame, axes, date);
                    let q = change.rotation;
                    let rotation = Some([q.q0, q.q1, q.q2, q.q3]);
                    let local = Triple::from(change.translation) + p;
                    let field = Oblateness { j2, radius, earth: None };
                    (Triple(field.acceleration(gm, rotation, local.0, false)), field.adjoint(gm, rotation, local, along))
                }
                Term::Inertial(from) => {
                    let change = self.tree.transform::<FullTransform>(from, self.frame, date);
                    let rate = Triple::from(change.turn.rate);
                    let turn = Triple::from(change.turn.acceleration);
                    let parts = [rate.cross(v), rate.cross(rate.cross(p)), turn.cross(p)];
                    let base = Triple::from(change.turn.rotation.apply(change.acceleration));
                    let a = base - Triple::weighted([2.0, 1.0, 1.0], parts);
                    // This acceleration is affine in the state, hence its partials are constant.
                    let Triple([dx, dy, dz]) = inertial_partials(&change, p.plain(), v.plain());
                    let [lx, ly, lz] = along.0;
                    let component = |i: usize| -(lx * dx.d[i] + ly * dy.d[i] + lz * dz.d[i]);
                    for i in 0..3 { velocity[i] = velocity[i] + component(i + 3); }
                    (a, Triple(std::array::from_fn(component)))
                }
            };
            total = total + acceleration;
            position = position + pull;
        }
        let (push, lost, mass) = self.engine.push(y);
        let [ax, ay, az] = (total + push).0;
        let [px, py, pz] = position.0;
        let [vx, vy, vz] = velocity;
        [zero + y[3], zero + y[4], zero + y[5], ax, ay, az, zero + lost, px, py, pz, vx, vy, vz, mass]
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::time::Utc;
    use crate::control::Shooting;

    fn tree() -> Tree<'static> {
        let utc = Utc::parse_tai_utc_dat(" 1972 JAN  1 =JD 2441317.5  TAI-UTC=  10.0       S + (MJD - 41317.) X 0.0      S\n").unwrap();
        Tree::new(&utc)
    }

    const STATE: State = [1., 2., 3., 4., 5., 6., 100., 1., 2., 3., 2., 3., 4., 0.];

    const STEPS: Steps<7> = Steps { min: 1e-5, max: 1., absolute: [1e-8; 7], relative: [1e-10; 7] };

    fn target(date: Epoch) -> Shooting {
        Shooting { date, position: Vector3::new(11., 14., 17.), velocity: Vector3::new(6., 7., 8.),
            tolerances: [1e-9, 1e-9, 1e-9], max_iterations: 6, scales: [1.; 7], miss_scales: [1.; 2], factor: 1., singular: 1e-12 }
    }

    #[test]
    fn shooting_in_empty_space_with_each_method() {
        let tree = tree();
        let start = Epoch::J2000;
        let mut initial = STATE;
        initial[7..].fill(0.);
        let mut target = target(start.shifted(2.));
        for method in [Method::Midpoint, Method::ClassicalRungeKutta, Method::Luther, Method::DormandPrince54, Method::DormandPrince853] {
            let motion = Equations::new(&tree, Tree::GCRF, &[], Cost::EnergyWithoutMass, 0.).unwrap().with_method(method);
            target.max_iterations = 2;
            let shot = target.solve_in(&motion, start, &initial, &STEPS).unwrap();
            assert!(!shot.converged && shot.iterations == 1);
            assert_eq!(shot.start, initial);
            target.max_iterations = 3;
            let shot = target.solve_in(&motion, start, &initial, &STEPS).unwrap();
            assert!(shot.converged && shot.iterations == 2, "{method:?} {shot:?}");
            for x in &shot.start[10..13] { assert!((x - 1.).abs() < 1e-10); }
            let accepted = target.solve_checking(&motion, start, &initial, &STEPS, |p, _| p.x < 10.).unwrap();
            assert!(accepted.converged && accepted.iterations == 0);
        }
    }

    #[test]
    fn boundary_and_mass_tests_are_strict() {
        let tree = tree();
        let start = Epoch::J2000;
        let motion = Equations::new(&tree, Tree::GCRF, &[], Cost::Energy, 0.01).unwrap();
        let mut target = target(start);
        target.max_iterations = 0;
        target.tolerances = [-1., -1., -1.];
        target.position = Vector3::new(1., 2., 3.);
        target.velocity = Vector3::new(4., 5., 6.);
        let reached = |target: &Shooting, y: State| target.solve_in(&motion, start, &y, &STEPS).unwrap().converged;
        assert!(reached(&target, STATE));
        for i in [0, 4, 13] {
            let mut y = STATE;
            y[i] -= 1.;
            assert!(!reached(&target, y));
        }
    }

    #[test]
    fn a_turning_frame_needs_inertial_forces_and_an_adaptive_builder() {
        let mut tree = tree();
        let frame = tree.fixed(Tree::GCRF, FullTransform::IDENTITY, "turning", false);
        let start = Epoch::J2000;
        let run = |method, terms: &[Term]| Equations::new(&tree, frame, terms, Cost::EnergyWithoutMass, 0.).unwrap()
            .with_method(method).propagate(start, &STATE, start.shifted(-1.), &STEPS, &[], |_, _| {});
        assert!(matches!(run(Method::DormandPrince54, &[]), Err(Failure::Because(why)) if why.is(Orekit::InertialForceModelMissing)));
        let forces = [Term::Inertial(Tree::GCRF)];
        assert!(matches!(run(Method::Luther, &forces), Err(Failure::Because(why)) if why.is(Orekit::NonPseudoInertialFrame)));
        assert!(run(Method::DormandPrince54, &forces).is_ok());
    }

    #[test]
    fn a_turn_changes_both_sets_of_adjoint_variables() {
        let mut tree = tree();
        let mut change = FullTransform::IDENTITY;
        change.turn.rate = Vector3::new(0., 0., 2.);
        let frame = tree.fixed(Tree::GCRF, change, "turning", false);
        let cost = Cost::EnergyWithoutMass;
        assert!(Equations::new(&tree, Tree::GCRF, &[Term::Inertial(frame)], cost, 0.).is_err());
        let equations = Equations::new(&tree, frame, &[Term::Inertial(Tree::GCRF)], cost, 0.).unwrap();
        let rates = equations.rates(Epoch::J2000, &STATE).unwrap();
        assert_eq!(rates, [4., 5., 6., 26., -5., 4., 0., -8., -12., 0., 11., -10., -3., 0.]);
        assert_eq!(equations.hamiltonian(Epoch::J2000, &STATE), Ok(41.5));
        assert_eq!(equations.provider_hamiltonian(Epoch::J2000, &STATE), Ok(49.5));
    }

    #[test]
    fn without_a_central_body_only_the_given_forces_act() {
        let tree = tree();
        let free = Equations::new(&tree, Tree::GCRF, &[], Cost::EnergyWithoutMass, 0.).unwrap();
        assert_eq!(free.rates(Epoch::J2000, &STATE).unwrap(), [4., 5., 6., 2., 3., 4., 0., 0., 0., 0., -1., -2., -3., 0.]);
        let mut zero = STATE;
        zero[10..13].fill(0.);
        let fuel = Equations::new(&tree, Tree::GCRF, &[], Cost::Fuel { thrust: 1. }, 0.).unwrap();
        assert!(fuel.rates(Epoch::J2000, &zero).is_ok());
        let time = Equations::new(&tree, Tree::GCRF, &[], Cost::Duration { thrust: 1. }, 0.).unwrap();
        assert!(time.rates(Epoch::J2000, &zero).is_err());
    }
}
