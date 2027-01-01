//! Correction of a Lambert transfer for motion that differs from that of two bodies: with any forces, burns and impulses on the way, without a central body, or on an analytical model.
use crate::errors::{Error, Hipparchus};
use super::shooting::Lu;
use crate::analytical::flight::{Flight, State as Place, Theory};
use crate::events::{fly, Halt, Scene, Watch, Watching};
use crate::math::matrix::{inverse, multiply, Matrix6, IDENTITY};
use crate::math::Vector3;
use crate::orbits::Orbit;
use crate::propagation::{propagate_free_watching_with_partials, propagate_watching_with_partials, Failure, Forces, Free, State, Steps, Variables};
use crate::time::Epoch;
use crate::tle::ResonanceCursor;

/// Two positions to join in a fixed time, and how to look for the velocity at the first one.
pub struct Correction {
    pub dates: [Epoch; 2],
    pub positions: [Vector3; 2],
    pub mass: f64,
    /// Largest miss in each coordinate that counts as reached (m).
    pub tolerance: f64,
    pub max_iterations: u32,
    /// Smallest element to divide by when solving the equations.
    pub singular: f64,
}

/// Velocities at both ends, after a number of corrections; none if these do not lead to the second position, or an event stops the motion before.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Corrected { pub velocities: Option<[Vector3; 2]>, pub iterations: u32 }

/// Why a satellite on an analytical model cannot be corrected.
#[derive(Clone, Debug, PartialEq)]
pub enum Lost {
    /// The model has no elements for a state, or no derivatives, or the equations have no solution.
    Refused(Error),
    /// The propagation fails.
    At(Halt),
}

impl From<Lost> for Error {
    #[cold]
    fn from(why: Lost) -> Self { match why { Lost::Refused(why) => why, Lost::At(halt) => halt.into() } }
}

impl From<Error> for Lost { fn from(why: Error) -> Self { Self::Refused(why) } }

#[cold]
fn singular() -> Error { Hipparchus::SingularMatrix.into() }

/// A motion from the first position.
trait Way {
    type Lost: From<Error>;
    /// Position and velocity at the second date; `None` if the motion ends before.
    fn arrive(&mut self, velocity: Vector3) -> Result<Option<[Vector3; 2]>, Self::Lost>;
    /// Derivatives of the state where the motion has ended by the one at the start, in Cartesian coordinates.
    fn matrix(&self) -> Result<Matrix6, Self::Lost>;
    /// Takes a new velocity at the start.
    fn turn(&mut self, _velocity: Vector3) -> Result<(), Self::Lost> { Ok(()) }
}

struct Forced<'c, 'w, 'a> { correction: &'c Correction, forces: &'a Forces<'a>, variables: Variables, steps: &'c Steps<7>, watching: Option<&'w mut Watching<'a>>, end: State, matrix: Matrix6, jacobian: Matrix6 }

/// Orekit inverts what leads from the elements to Cartesian coordinates.
fn inverted(jacobian: &Matrix6) -> Result<Matrix6, Error> { inverse(jacobian, f64::MIN_POSITIVE).ok_or_else(singular) }

impl Way for Forced<'_, '_, '_> {
    type Lost = Failure;

    fn arrive(&mut self, velocity: Vector3) -> Result<Option<[Vector3; 2]>, Failure> {
        let (forces, variables, [start, end]) = (self.forces, self.variables, self.correction.dates);
        let y = variables.from_cartesian(&self.correction.state(velocity), forces.mu)?;
        let first = if variables == Variables::Cartesian { IDENTITY } else {
            self.jacobian = variables.jacobian_from_cartesian(self.correction.positions[0], velocity, forces.mu)?;
            inverted(&self.jacobian)?
        };
        if start == end {
            // where nothing has to be propagated Orekit gives back the state as it is, not in the variables of the propagation
            self.matrix = first;
            return Ok(Some([self.correction.positions[0], velocity]));
        }
        let last = |y: &State, t: crate::propagation::Tangent| (self.end, self.matrix) = (*y, t.matrix());
        let outcome = propagate_watching_with_partials(forces, variables, start, &y, &first, &[], end, self.steps, &[], |_, _, _| {}, last, self.watching.as_deref_mut())?;
        if outcome.t != end.since(start) { return Ok(None); }
        Ok(Some(motion(&variables.to_cartesian(&self.end, forces.mu)?)))
    }

    fn matrix(&self) -> Result<Matrix6, Failure> {
        if self.variables == Variables::Cartesian { return Ok(self.matrix); }
        let [start, end] = self.correction.dates;
        let last = if start == end { IDENTITY } else { inverted(&self.variables.jacobian(&self.end, self.forces.mu)?)? };
        Ok(multiply(&multiply(&last, &self.matrix), &self.jacobian))
    }
}

struct Unbound<'c, 'w, 'a> { correction: &'c Correction, free: &'a Free<'a>, steps: &'c Steps<7>, watching: Option<&'w mut Watching<'a>>, matrix: Matrix6 }

impl Way for Unbound<'_, '_, '_> {
    type Lost = Failure;

    fn arrive(&mut self, velocity: Vector3) -> Result<Option<[Vector3; 2]>, Failure> {
        let [start, end] = self.correction.dates;
        let mut there = [Vector3::ZERO; 2];
        let outcome = propagate_free_watching_with_partials(self.free, start, &self.correction.state(velocity), &[], end, self.steps, &[], |_, _, _| {},
            |y, t| (there, self.matrix) = (motion(y), t.matrix()), self.watching.as_deref_mut())?;
        Ok((outcome.t == end.since(start)).then_some(there))
    }

    fn matrix(&self) -> Result<Matrix6, Failure> { Ok(self.matrix) }
}

struct Modelled<'c, 'a> { correction: &'c Correction, flight: &'c mut Flight, mu: f64, scene: &'c Scene<'a>, rough: Option<&'c Scene<'a>>, watches: &'c [Watch], matrix: Matrix6 }

impl Modelled<'_, '_> {
    /// Orekit goes on correcting where it finds no elements for a navigation satellite, with states that are not numbers. With events it would look for these for ever, which fails here.
    fn nowhere(&self) -> bool { self.watches.is_empty() && self.without_elements() }
    fn without_elements(&self) -> bool { matches!(self.flight.theory(), Theory::Navigation(satellite, _) if satellite.message.elements[0].is_nan()) }
}

impl Way for Modelled<'_, '_> {
    type Lost = Lost;

    fn arrive(&mut self, _: Vector3) -> Result<Option<[Vector3; 2]>, Lost> {
        if self.nowhere() {
            self.matrix = [[f64::NAN; 6]; 6];
            return Ok(Some([Vector3::new(f64::NAN, f64::NAN, f64::NAN); 2]));
        }
        let (start, target) = (self.flight.start, self.correction.dates[1]);
        let mut rows = [Default::default(); 2];
        let end = match fly(self.flight, self.scene, self.rough, self.watches, None, target, 0) {
            Ok(run) => run.end,
            // Orekit needs the derivatives at the second date before it looks for events
            Err(why) => { self.flight.matrices(self.scene.earth, &[start, target], &mut rows).map_err(Lost::Refused)?; return Err(Lost::At(why)) }
        };
        // and at the end wherever that is
        self.flight.matrices(self.scene.earth, &[start, end.date], &mut rows).map_err(Lost::Refused)?;
        self.matrix = rows[1];
        // which Orekit computes from the elements of a navigation satellite
        Ok((end.date == target).then(|| [end.orbit.position_alone(), end.orbit.velocity]))
    }

    fn matrix(&self) -> Result<Matrix6, Lost> { Ok(self.matrix) }

    fn turn(&mut self, velocity: Vector3) -> Result<(), Lost> {
        if self.nowhere() { return Ok(()); }
        let ([date, _], [position, _]) = (self.correction.dates, self.correction.positions);
        let orbit = Orbit::from_motion(Variables::Cartesian, position, velocity, Vector3::ZERO, self.mu)?;
        self.flight.reset_initial(&Place { date, orbit, mass: self.correction.mass }, Some(self.scene.earth)).map_err(Lost::Refused)
    }
}

fn motion(&[x, y, z, vx, vy, vz, _]: &State) -> [Vector3; 2] { [Vector3::new(x, y, z), Vector3::new(vx, vy, vz)] }

impl Correction {
    /// Starts with a guess of the velocity. Detectors that are `watching` may stop the motion, and then there is no solution; they also tell when impulses are due that depend on them.
    pub fn solve<'a>(&self, forces: &'a Forces<'a>, variables: Variables, velocity: Vector3, steps: &Steps<7>, watching: Option<&mut Watching<'a>>) -> Result<Corrected, Failure> {
        self.search(Forced { correction: self, forces, variables, steps, watching, end: [f64::NAN; 7], matrix: IDENTITY, jacobian: IDENTITY }, velocity)
    }

    /// The same without a central body, in the frame of the motion.
    pub fn solve_free<'a>(&self, free: &'a Free<'a>, velocity: Vector3, steps: &Steps<7>, watching: Option<&mut Watching<'a>>) -> Result<Corrected, Failure> {
        self.search(Unbound { correction: self, free, steps, watching, matrix: IDENTITY }, velocity)
    }

    /// The same for a satellite on an analytical model, in the frame of its states and about a body with the attraction `mu`. It stays on the last orbit that was tried.
    ///
    /// As in Orekit, the derivatives ignore impulses on the way (finding F267), which can need more corrections; the state of two-line elements never changes (F265); and a navigation
    /// satellite starts at the reference date of its message instead of the first date (F266).
    pub fn solve_flight(&self, flight: &mut Flight, mu: f64, scene: &Scene, rough: Option<&Scene>, watches: &[Watch], velocity: Vector3) -> Result<Corrected, Lost> {
        let mut way = Modelled { correction: self, flight, mu, scene, rough, watches, matrix: IDENTITY };
        way.turn(velocity)?;
        let velocity = if way.without_elements() { velocity } else if let Theory::Navigation(..) = way.flight.theory() {
            let start = way.flight.start;
            way.flight.at(start, &mut ResonanceCursor::default(), &|frame| frame.from_earth(scene.earth, start)).map_err(|why| Lost::At(Halt { date: start, why }))?.orbit.velocity
        } else { velocity };
        self.search(way, velocity)
    }

    fn state(&self, v: Vector3) -> State { let p = self.positions[0]; [p.x, p.y, p.z, v.x, v.y, v.z, self.mass] }

    fn search<W: Way>(&self, mut way: W, mut velocity: Vector3) -> Result<Corrected, W::Lost> {
        for iterations in 0..self.max_iterations {
            let Some([position, end]) = way.arrive(velocity)? else { return Ok(Corrected { velocities: None, iterations }) };
            let miss = position - self.positions[1];
            if [miss.x, miss.y, miss.z].iter().all(|c| c.abs() <= self.tolerance) { return Ok(Corrected { velocities: Some([velocity, end]), iterations }); }
            let matrix = way.matrix()?;
            let block = [0, 1, 2].map(|i| [matrix[i][3], matrix[i][4], matrix[i][5]]);
            let [[x], [y], [z]] = Lu::new(block, self.singular).ok_or_else(singular)?.solve([[-miss.x], [-miss.y], [-miss.z]]);
            velocity = Vector3::new(x, y, z) + velocity;
            way.turn(velocity)?;
        }
        Ok(Corrected { velocities: None, iterations: self.max_iterations })
    }
}
