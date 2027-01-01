//! Integrators from settings and the orbit or motion that they are to follow.
use crate::errors::{Error, Orekit};
use crate::frames::{Frame, Tree};
use crate::math::fast::min;
use crate::math::Vector3;
use crate::orbits::{Anomaly, Orbit};
use crate::propagation::{Adaptive, Even, Failure, Scheme, Steps, Variables, MOST_REMEMBERED};
use std::array::from_fn;

/// Error of the mass that is allowed in a step (kg), where none is given.
const MASS: f64 = 1.0e-6;

/// Which errors a step may have: absolute ones, and ones relative to the numbers, of six coordinates or elements and the mass.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Tolerances { pub absolute: [f64; 7], pub relative: [f64; 7] }

/// What the errors come from: the counterpart of Orekit's `ToleranceProvider`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Errors {
    /// An error of the position (m), and one of the velocity for the same energy of an orbit (`getDefaultToleranceProvider`). Those of elements are always for the true anomaly or longitude.
    Position(f64),
    /// An error of the position (m), and one of the velocity in proportion (`CartesianToleranceProvider.of` with one number).
    Proportional(f64),
    /// Errors of position (m), velocity (m/s) and mass (kg).
    Each { position: f64, velocity: f64, mass: f64 },
}

impl Errors {
    /// For a motion that is integrated by its coordinates.
    pub fn of_motion(&self, p: Vector3, v: Vector3) -> Tolerances {
        let (dp, near) = match *self { Self::Position(dp) | Self::Proportional(dp) => (dp, dp / p.norm()), Self::Each { position, .. } => (position, position / p.norm()) };
        let (dv, mass, fast, both) = match *self {
            Self::Each { velocity, mass, .. } => { let fast = velocity / v.norm(); (velocity, mass, fast, min(near, fast)) }
            _ => (near * v.norm(), MASS, near, near),
        };
        Tolerances { absolute: [dp, dp, dp, dv, dv, dv, mass], relative: [near, near, near, fast, fast, fast, both] }
    }

    /// For an orbit that is integrated in these variables.
    pub fn of_orbit(&self, orbit: &Orbit, variables: Variables) -> Result<Tolerances, Error> {
        // Orekit asks for the position alone here, which is that of the elements
        let mut cartesian = self.of_motion(orbit.position_alone(), orbit.velocity);
        let mut angle = variables;
        if let Self::Position(dp) = self {
            let dv = orbit.mu * dp / (orbit.velocity.norm() * orbit.position.norm_sq());
            cartesian.absolute[3..6].fill(dv);
            angle = variables.with_angle(Anomaly::True);
        }
        if variables == Variables::Cartesian { return Ok(cartesian); }
        let Tolerances { absolute, relative } = cartesian;
        let rows = orbit.convert(angle).and_then(|o| o.jacobian(angle))?;
        let carried: [f64; 7] = from_fn(|i| rows.get(i).map_or(absolute[6], |row| (1..6).fold(row[0].abs() * absolute[0], |sum, j| sum + row[j].abs() * absolute[j])));
        if carried[..6].iter().any(|x| x.is_nan()) { return Err(Error::new(Orekit::SingularJacobianForOrbitType, [variables.name().into()])); }
        let least = relative[..6].iter().fold(relative[6], |a, &b| min(a, b));
        Ok(Tolerances { absolute: carried, relative: [least, least, least, least, least, least, relative[6]] })
    }
}

/// Makes integrators: the counterpart of `ODEIntegratorBuilder` and all its versions with numbers.
///
/// ```
/// use orekit_rs::builders::{Errors, IntegratorBuilder};
/// use orekit_rs::orbits::{Anomaly, Orbit};
/// use orekit_rs::propagation::{Adaptive, Variables};
///
/// let variables = Variables::Equinoctial(Anomaly::Mean);
/// let orbit = Orbit::new(variables, [7.0e6, 0.0, 0.001, 0.1, 0.2, 0.5], 3.986004415e14).unwrap();
/// // steps between 1 ms and 300 s, with an error of 1 cm in each
/// let builder = IntegratorBuilder::Adaptive { method: Adaptive::DormandPrince54, min: 0.001, max: 300.0, errors: Errors::Position(0.01) };
/// // what an integrating propagator takes
/// let scheme = builder.for_orbit(&orbit, variables)?;
/// # Ok::<(), orekit_rs::errors::Error>(())
/// ```
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum IntegratorBuilder {
    /// With the length of the steps (s).
    Even(Even, f64),
    /// With the shortest and the longest step (s).
    Adaptive { method: Adaptive, min: f64, max: f64, errors: Errors },
}

impl IntegratorBuilder {
    /// For propagations near an orbit, integrated in these variables. As in Orekit the kind of the angle does not count: tolerances that depend on it are those for the mean one.
    pub fn for_orbit(&self, orbit: &Orbit, variables: Variables) -> Result<Scheme<7>, Error> {
        self.with(|errors| errors.of_orbit(orbit, variables.with_angle(Anomaly::Mean)))
    }

    /// For motions near this position and velocity in a frame. As in Orekit steps of the same length need a frame that is inertial.
    pub fn for_motion(&self, frame: Frame, tree: &Tree, p: Vector3, v: Vector3) -> Result<Scheme<7>, Error> {
        if matches!(self, Self::Even(..)) && !tree.is_inertial(frame) { return Err(tree.turning(frame)); }
        self.with(|errors| Ok(errors.of_motion(p, v)))
    }

    fn with(&self, tolerances: impl FnOnce(&Errors) -> Result<Tolerances, Error>) -> Result<Scheme<7>, Error> {
        match self {
            Self::Even(method, length) => Ok(Scheme::Even(*method, *length)),
            Self::Adaptive { method, min, max, errors } => {
                let Tolerances { absolute, relative } = tolerances(errors)?;
                if let Adaptive::AdamsBashforth(n) | Adaptive::AdamsMoulton(n) = method && !(2..=MOST_REMEMBERED).contains(n) { return Err(Failure::Remembered(*n).into()); }
                Ok(Scheme::Adaptive(*method, Steps { min: min.abs(), max: max.abs(), absolute, relative }))
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn steps_of_the_same_length_need_an_inertial_frame() {
        let utc = crate::time::Utc::parse_tai_utc_dat(" 1972 JAN  1 =JD 2441317.5  TAI-UTC=  10.0       S + (MJD - 41317.) X 0.0      S\n").unwrap();
        let mut tree = Tree::new(&utc);
        let turning = tree.fixed(Tree::GCRF, crate::frames::FullTransform::IDENTITY, "turning", false);
        let (p, v) = (Vector3::new(7.0e6, 0.0, 0.0), Vector3::new(0.0, 7.5e3, 0.0));
        let even = IntegratorBuilder::Even(Even::Luther, 60.0);
        assert!(even.for_motion(Tree::GCRF, &tree, p, v).is_ok());
        assert!(even.for_motion(turning, &tree, p, v).unwrap_err().is(Orekit::NonPseudoInertialFrame));
        let adaptive = |method| IntegratorBuilder::Adaptive { method, min: 1.0, max: 100.0, errors: Errors::Proportional(1.0) };
        assert!(adaptive(Adaptive::HighamHall54).for_motion(turning, &tree, p, v).is_ok());
        assert!(adaptive(Adaptive::AdamsMoulton(1)).for_motion(turning, &tree, p, v).unwrap_err().is(crate::errors::Hipparchus::IntegrationMethodNeedsAtLeastTwoPreviousPoints));
    }
}
