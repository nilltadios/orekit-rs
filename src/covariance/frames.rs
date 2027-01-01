//! Covariances that are given in one frame of a tree, or in one that goes with the satellite, and wanted in another, in other variables or at another date:
//! what `StateCovariance` does.
use super::{convert_at, existing, local, Representation};
use crate::collision::field::encounter::encounter_transform;
use crate::collision::Plane;
use crate::errors::{Error, Orekit};
use crate::frames::{Frame, Transform, Tree};
use crate::lof::Lof;
use crate::magnetic::{Field, FieldWork};
use crate::math::matrix::{transform_covariance, Matrix6};
use crate::math::Vector3;
use crate::orbits::{not_closed, Orbit};
use crate::propagation::Variables;
use crate::time::Epoch;

/// What a covariance refers to.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Reference<L = Lof> {
    /// Cartesian coordinates or elements in a frame of the tree; only coordinates in one that is not inertial.
    Frame(Frame, Variables),
    /// Position and velocity in a local orbital frame: a [`Lof`], or [`AnyLocal`] for others too.
    Local(L),
}

/// A frame that goes with a satellite: the counterpart of the interface `LOF`.
pub trait LocalFrame {
    /// The change from an inertial frame to this one at a date, given position, velocity and acceleration there. An error where this one is not defined.
    fn change(&self, tree: &Tree<'_>, date: Epoch, state: [Vector3; 3]) -> Result<Transform, Error>;
}

impl LocalFrame for Lof {
    fn change(&self, _: &Tree<'_>, _: Epoch, state: [Vector3; 3]) -> Result<Transform, Error> { local(*self, state) }
}

/// A local orbital frame of any kind. As in Orekit two of the others are the same only if they are one object.
#[derive(Clone, Copy)]
pub enum AnyLocal<'a> { Type(Lof), Other(&'a dyn LocalFrame) }

impl From<Lof> for AnyLocal<'_> { fn from(axes: Lof) -> Self { Self::Type(axes) } }

impl PartialEq for AnyLocal<'_> {
    fn eq(&self, other: &Self) -> bool {
        match (self, other) {
            (Self::Type(a), Self::Type(b)) => a == b,
            (Self::Other(a), Self::Other(b)) => std::ptr::addr_eq(*a, *b),
            _ => false,
        }
    }
}

impl LocalFrame for AnyLocal<'_> {
    fn change(&self, tree: &Tree<'_>, date: Epoch, state: [Vector3; 3]) -> Result<Transform, Error> {
        match self { Self::Type(axes) => local(*axes, state), Self::Other(frame) => frame.change(tree, date, state) }
    }
}

/// The frame of the plane in which a satellite meets another object, whose position and velocity are given in the frame of the orbit: the counterpart of
/// `DefaultEncounterLOF` and `ValsecchiEncounterFrame`.
#[derive(Clone, Copy, Debug)]
pub struct Encounter { pub plane: Plane, pub other: [Vector3; 2] }

impl LocalFrame for Encounter {
    fn change(&self, _: &Tree<'_>, _: Epoch, [p, v, _]: [Vector3; 3]) -> Result<Transform, Error> { encounter_transform(self.plane, self.other, [p, v]) }
}

/// The frame along the magnetic field of the Earth, see [`Field::frame`]: the counterpart of `LocalMagneticFieldFrame`.
#[derive(Clone, Copy, Debug)]
pub struct AlongField<'a> {
    pub field: &'a Field,
    pub side: Side,
    /// The frame in which it takes the positions of satellites to be, whatever they are given in.
    pub inertial: Frame,
    /// The one that turns with the Earth.
    pub ground: Frame,
}

/// Where the second axis of [`AlongField`] comes from: position, velocity or momentum of the satellite, or their opposites.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Side { Position, Velocity, Momentum, Center, Backward, Down }

impl Side {
    fn of(self, p: Vector3, v: Vector3) -> Vector3 {
        match self {
            Self::Position => p, Self::Velocity => v, Self::Momentum => p.cross(v),
            Self::Center => -p, Self::Backward => -v, Self::Down => -p.cross(v),
        }
    }
}

impl LocalFrame for AlongField<'_> {
    fn change(&self, tree: &Tree<'_>, date: Epoch, state: [Vector3; 3]) -> Result<Transform, Error> {
        let to_ground = tree.transform(self.inertial, self.ground, date);
        existing(self.field.frame(state, self.side.of(state[0], state[1]), &to_ground, &mut FieldWork::default()).into(), state[0], state[1])
    }
}

/// Elements are only known in frames that do not turn.
#[cold]
pub(crate) fn no_elements(variables: Variables) -> Error { Error::new(Orekit::WrongOrbitParametersType, [variables.name().into(), Variables::Cartesian.name().into()]) }

/// The covariance in another frame, and what it is about there: the counterpart of `StateCovariance.changeCovarianceFrame`. `orbit` is given in the inertial frame
/// `home` at the date. The result has the variables of `from` if both frames are inertial, and is about position and velocity otherwise; those of `to` do not
/// matter. As Orekit does, this takes the derivatives of elements from the orbit in `home`, whatever frame the elements are given in. An error if
/// the variables or the local orbital frame cannot describe the orbit, for elements in a frame that turns, and if `home` does.
pub fn change_frame<L: LocalFrame + Copy + PartialEq>(tree: &Tree<'_>, covariance: &Matrix6, date: Epoch, orbit: &Orbit, home: Frame, from: Reference<L>, to: Reference<L>) -> Result<(Matrix6, Reference<L>), Error> {
    change_frame_dated(tree, covariance, date, (date, orbit), home, from, to)
}

/// The same with an orbit whose date may differ from that of the covariance by a rounding error. Other frames see the orbit at its own date.
pub(super) fn change_frame_dated<L: LocalFrame + Copy + PartialEq>(tree: &Tree<'_>, covariance: &Matrix6, date: Epoch, (seen, orbit): (Epoch, &Orbit), home: Frame, from: Reference<L>, to: Reference<L>) -> Result<(Matrix6, Reference<L>), Error> {
    use Reference::{Frame as At, Local};
    use Variables::Cartesian;
    let states = |c: &Matrix6, from, to| convert_at(c, orbit, Representation::Inertial(from), Representation::Inertial(to));
    let between = |c: &Matrix6, from, to| transform_covariance(&tree.transform::<Transform>(from, to, date).jacobian(), c);
    let into = |axes: L, frame| axes.change(tree, date, tree.state(home, frame, seen, [orbit.position, orbit.velocity, orbit.acceleration()?]));
    let inertial = |frame| tree.is_inertial(frame);
    if !inertial(home) { return Err(tree.turning(home)); }
    Ok(match (from, to) {
        (At(a, variables), _) if !inertial(a) && variables != Cartesian => return Err(no_elements(variables)),
        (At(a, _), At(b, _)) if a == b => (*covariance, from),
        (At(a, variables), At(b, _)) => {
            let moved = between(&states(covariance, variables, Cartesian)?, a, b);
            let variables = if inertial(b) { variables } else { Cartesian };
            (states(&moved, Cartesian, variables)?, At(b, variables))
        }
        (At(a, variables), Local(axes)) => {
            let (c, at) = if inertial(a) { (states(covariance, variables, Cartesian)?, a) } else { (between(covariance, a, home), home) };
            (transform_covariance(&into(axes, at)?.jacobian(), &c), to)
        }
        (Local(axes), At(b, _)) => {
            let at = if inertial(b) { b } else { home };
            let c = transform_covariance(&into(axes, at)?.inverse().jacobian(), covariance);
            (if at == b { c } else { between(&c, home, b) }, At(b, Cartesian))
        }
        (Local(a), Local(b)) if a == b => (*covariance, to),
        (Local(a), Local(b)) => (transform_covariance(&into(a, home)?.inverse().then(&into(b, home)?).jacobian(), covariance), to),
    })
}

/// The covariance in other variables, in the same frame: the counterpart of `StateCovariance.changeCovarianceType`. The derivatives are those of `orbit`, whatever
/// frame it is given in. An error if the variables cannot describe the orbit, and for elements in a local orbital frame or one that turns.
pub fn change_type<L>(tree: &Tree<'_>, covariance: &Matrix6, orbit: &Orbit, about: Reference<L>, variables: Variables) -> Result<Matrix6, Error> {
    let from = match about { Reference::Frame(_, from) => from, Reference::Local(_) => Variables::Cartesian };
    let turns = matches!(about, Reference::Frame(frame, _) if !tree.is_inertial(frame));
    if turns && from != Variables::Cartesian { return Err(no_elements(from)); }
    if from == variables { return Ok(*covariance); }
    if turns { return Err(Orekit::CannotChangeCovarianceTypeIfDefinedInNonInertialFrame.into()); }
    if matches!(about, Reference::Local(_)) { return Err(Orekit::CannotChangeCovarianceTypeIfDefinedInLof.into()); }
    convert_at(covariance, orbit, Representation::Inertial(from), Representation::Inertial(variables))
}

/// The covariance after a time (s) of two-body motion, about the same as before: the counterpart of `StateCovariance.shiftedBy`. `orbit` is given in the inertial
/// frame `home` at the date. Other forces on it only matter for frames that turn and local orbital ones. Errors are those of [`change_frame`], and if there is no orbit then.
pub fn shifted<L: LocalFrame + Copy + PartialEq>(tree: &Tree<'_>, covariance: &Matrix6, date: Epoch, orbit: &Orbit, home: Frame, about: Reference<L>, dt: f64) -> Result<Matrix6, Error> {
    // Orekit has no such covariance at all
    if let Reference::Frame(frame, variables) = about && variables != Variables::Cartesian && !tree.is_inertial(frame) { return Err(no_elements(variables)); }
    let later = orbit.shifted(dt)?;
    let ahead = |c: &Matrix6, variables| Ok(transform_covariance(&transition(orbit, variables, dt)?, c));
    if let Reference::Frame(frame, variables) = about && tree.is_inertial(frame) { return ahead(covariance, variables); }
    let there = Reference::Frame(home, Variables::Cartesian);
    let (at_home, _) = change_frame(tree, covariance, date, orbit, home, about, there)?;
    Ok(change_frame(tree, &ahead(&at_home, Variables::Cartesian)?, date.shifted(dt), &later, home, there, about)?.0)
}

/// How these variables at another date depend on those now, in two-body motion.
fn transition(orbit: &Orbit, variables: Variables, dt: f64) -> Result<Matrix6, Error> {
    // the elements of a hyperbola become an orbit with derivatives in Orekit, which names the class of that
    let open = |why: Error| match variables {
        Variables::Circular(_) if why.is(Orekit::HyperbolicOrbitNotHandledAs) => not_closed("FieldCircularOrbit"),
        Variables::Equinoctial(_) if why.is(Orekit::HyperbolicOrbitNotHandledAs) => not_closed("FieldEquinoctialOrbit"),
        _ => why,
    };
    let same = orbit.convert(variables).map_err(open)?;
    let mut values = same.values;
    if let Some(kind) = variables.angle() { values[5] = same.angle_alone(kind)?; }
    Orbit::new(variables, values, orbit.mu).map_err(open)?.transition(dt)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::frames::FullTransform;
    use crate::lof::Axes;
    use crate::orbits::Anomaly;
    use crate::time::Utc;
    use std::array::from_fn;

    const ELEMENTS: Variables = Variables::Keplerian(Anomaly::Mean);
    const PLACE: Variables = Variables::Cartesian;
    const DATE: Epoch = Epoch::J2000;

    /// Along the axes of the frame of the orbit.
    struct Still;
    impl LocalFrame for Still {
        fn change(&self, _: &Tree<'_>, _: Epoch, [p, v, _]: [Vector3; 3]) -> Result<Transform, Error> { Ok(FullTransform { translation: -p, velocity: -v, ..FullTransform::IDENTITY }.into()) }
    }

    #[test]
    fn there_are_no_elements_in_a_frame_that_turns_or_goes_with_the_satellite() {
        let mut tree = Tree::new(&Utc::parse_tai_utc_dat(" 1972 JAN  1 =JD 2441317.5  TAI-UTC=  10.0       S + (MJD - 41317.) X 0.0      S\n").unwrap());
        let turning = tree.fixed(Tree::GCRF, FullTransform::IDENTITY, "turning", false);
        let (home, orbit) = (Tree::GCRF, Orbit::new(ELEMENTS, [7e6, 0.01, 1.0, 0.5, 2.0, 0.3], 3.986004418e14).unwrap());
        let c: Matrix6 = from_fn(|i| from_fn(|j| if i != j { 0.0 } else if i < 3 { 100.0 } else { 1e-4 }));
        let change = |home, from, to| change_frame(&tree, &c, DATE, &orbit, home, from, to);
        let (at_home, there) = (Reference::Frame(home, PLACE), Reference::Frame(turning, PLACE));
        assert_eq!(change(home, at_home, Reference::Frame(turning, ELEMENTS)).unwrap(), (c, there));
        assert!(change(turning, there, at_home).unwrap_err().is(Orekit::NonPseudoInertialFrame));
        assert!(change(home, Reference::Frame(turning, ELEMENTS), at_home).unwrap_err().is(Orekit::WrongOrbitParametersType));
        let with = |about, variables| change_type::<Lof>(&tree, &c, &orbit, about, variables);
        assert!(with(at_home, ELEMENTS).is_ok() && with(there, PLACE).unwrap() == c);
        assert!(with(there, ELEMENTS).unwrap_err().is(Orekit::CannotChangeCovarianceTypeIfDefinedInNonInertialFrame));
        assert!(with(Reference::Frame(turning, ELEMENTS), ELEMENTS).unwrap_err().is(Orekit::WrongOrbitParametersType));
        assert!(with(Reference::Local(Lof { axes: Axes::Qsw, inertial: true }), ELEMENTS).unwrap_err().is(Orekit::CannotChangeCovarianceTypeIfDefinedInLof));
    }

    #[test]
    fn a_frame_of_ones_own_goes_with_the_satellite() {
        let tree = Tree::new(&Utc::parse_tai_utc_dat(" 1972 JAN  1 =JD 2441317.5  TAI-UTC=  10.0       S + (MJD - 41317.) X 0.0      S\n").unwrap());
        let orbit = Orbit::new(PLACE, [7e6, 0.0, 0.0, 0.0, 7.5e3, 0.0], 3.986004418e14).unwrap();
        let c: Matrix6 = from_fn(|i| from_fn(|j| (i * j + 1) as f64));
        let (own, home) = (Reference::Local(AnyLocal::Other(&Still)), Reference::Frame(Tree::GCRF, PLACE));
        let (found, about) = change_frame(&tree, &c, DATE, &orbit, Tree::GCRF, home, own).unwrap();
        assert!(found == c && about == own && own != Reference::Local(Lof { axes: Axes::Qsw, inertial: false }.into()));
    }
}
