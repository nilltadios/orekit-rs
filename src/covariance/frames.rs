//! Covariances that are given in one frame of a tree, or in one that goes with the satellite, and wanted in another.
use super::{convert_at, local, Representation};
use crate::frames::{Frame, Transform, Tree};
use crate::lof::Lof;
use crate::math::matrix::{transform_covariance, Matrix6};
use crate::orbits::Orbit;
use crate::propagation::Variables;
use crate::time::Epoch;

/// What a covariance refers to.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Reference {
    /// Cartesian coordinates or elements in a frame of the tree; only coordinates in one that is not inertial.
    Frame(Frame, Variables),
    /// Position and velocity in a local orbital frame.
    Local(Lof),
}

/// The covariance in another frame, and what it is about there: the counterpart of `StateCovariance.changeCovarianceFrame`. `orbit` is given in the frame
/// `home` at the date. The result has the variables of `from` if both frames are inertial, and is about position and velocity otherwise; those of `to` do not
/// matter. As Orekit does, this takes the derivatives of elements from the orbit in `home`, whatever frame the elements are given in. `None` if
/// the variables or the local orbital frame cannot describe the orbit.
pub fn change_frame(tree: &Tree<'_>, covariance: &Matrix6, date: Epoch, orbit: &Orbit, home: Frame, from: Reference, to: Reference) -> Option<(Matrix6, Reference)> {
    use Reference::{Frame as At, Local};
    use Variables::Cartesian;
    let states = |c: &Matrix6, from, to| convert_at(c, orbit, Representation::Inertial(from), Representation::Inertial(to));
    let between = |c: &Matrix6, from, to| transform_covariance(&tree.transform::<Transform>(from, to, date).jacobian(), c);
    let into = |axes, frame| local(axes, tree.state(home, frame, date, [orbit.position, orbit.velocity, orbit.acceleration()?]));
    let inertial = |frame| tree.is_inertial(frame);
    Some(match (from, to) {
        (At(a, variables), _) if !inertial(a) && variables != Cartesian => return None,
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
        (Local(a), Local(b)) => (convert_at(covariance, orbit, Representation::Local(a), Representation::Local(b))?, to),
    })
}
