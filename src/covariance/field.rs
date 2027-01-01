//! Covariances with derivatives between any frames of a tree, and at another date by two-body motion: the parts of `FieldStateCovariance` that go beyond the frame of the orbit.
use super::frames::no_elements;
use super::Reference;
use crate::collision::field::encounter::{transform_covariance, FieldStateCovariance};
use crate::errors::Error;
use crate::frames::heap::boxed_ok;
use crate::frames::{Chain, FieldKinematicTransform, FieldTree, Frame};
use crate::lof::Lof;
use crate::math::field_gradient::FieldGradient;
use crate::math::scalar::Scalar;
use crate::orbits::field::{FieldElements, FieldOrbit};
use crate::propagation::Variables;
use crate::time::FieldEpoch;
use std::array::from_fn;

type Matrix<T> = [[T; 6]; 6];

/// The covariance at the date of an orbit in another frame, and what it is about there, like [`super::change_frame`]. `orbit` is given in the frame `home`. An error if the variables or the local
/// orbital frame cannot describe the orbit, or if there is no change between the frames.
pub fn field_change_frame<T: Scalar>(tree: &FieldTree<'_, T>, covariance: &Matrix<T>, orbit: &FieldOrbit<T>, home: Frame, from: Reference, to: Reference) -> Result<(Matrix<T>, Reference), Error> {
    use Reference::{Frame as At, Local};
    use Variables::Cartesian;
    let states = |c: &Matrix<T>, from, to| Ok::<_, Error>(FieldStateCovariance::in_inertial(*c, orbit.at, from).change_type(orbit, to)?.matrix);
    let between = |c: &Matrix<T>, from, to| Ok::<_, Error>(transform_covariance(&tree.transform::<FieldKinematicTransform<T>>(from, to, &orbit.at)?.jacobian(), c));
    let into = |axes: Lof, frame| Ok::<_, Error>(axes.field_transform(&tree.orbit_place(orbit, home, frame)?.place)?);
    let inertial = |frame| tree.plain().is_inertial(frame);
    Ok(match (from, to) {
        (At(a, variables), _) if !inertial(a) && variables != Cartesian => return Err(no_elements(variables)),
        (At(a, _), At(b, _)) if a == b => (*covariance, from),
        (At(a, variables), At(b, _)) => {
            let moved = between(&states(covariance, variables, Cartesian)?, a, b)?;
            let variables = if inertial(b) { variables } else { Cartesian };
            (states(&moved, Cartesian, variables)?, At(b, variables))
        }
        (At(a, variables), Local(axes)) => {
            let (c, at) = if inertial(a) { (states(covariance, variables, Cartesian)?, a) } else { (between(covariance, a, home)?, home) };
            (transform_covariance(&into(axes, at)?.kinematic().jacobian(), &c), to)
        }
        (Local(axes), At(b, _)) => {
            let at = if inertial(b) { b } else { home };
            let c = transform_covariance(&into(axes, at)?.inverse().kinematic().jacobian(), covariance);
            (if at == b { c } else { between(&c, home, b)? }, At(b, Cartesian))
        }
        (Local(a), Local(b)) if a == b => (*covariance, to),
        (Local(a), Local(b)) => (transform_covariance(&a.field_transform_to(b, &orbit.place()?)?.kinematic().jacobian(), covariance), to),
    })
}

/// The covariance after a time (s) of two-body motion, in the same frame and variables.
pub fn field_shifted<T: Scalar>(tree: &FieldTree<'_, T>, covariance: &Matrix<T>, orbit: &FieldOrbit<T>, home: Frame, about: Reference, dt: T) -> Result<Matrix<T>, Error> {
    // first as in Orekit, which also needs an orbit at the other date where it does not use one
    let later = orbit.shifted_by(dt)?;
    if let Reference::Frame(frame, variables) = about && tree.plain().is_inertial(frame) { return Ok(transform_covariance(&transition(orbit, variables, dt)?, covariance)); }
    let (at_home, there) = field_change_frame(tree, covariance, orbit, home, about, Reference::Frame(home, Variables::Cartesian))?;
    let moved = transform_covariance(&transition(orbit, Variables::Cartesian, dt)?, &at_home);
    Ok(field_change_frame(tree, &moved, &later, home, there, about)?.0)
}

/// How these variables at another date depend on those now.
fn transition<T: Scalar>(orbit: &FieldOrbit<T>, variables: Variables, dt: T) -> Result<Matrix<T>, Error> {
    let known = FieldGradient::<T::Part, 6>::fixed;
    let values = array(orbit, variables)?;
    let varied = || FieldElements { variables, values: from_fn(|i| FieldGradient::variable(i, values[i].part())) };
    let varied = boxed_ok(|| FieldOrbit::new(varied(), FieldEpoch::from(orbit.at.date), known(orbit.mu.part())))?;
    let later = boxed_ok(|| varied.shifted_by(known(dt.part())))?;
    let later = boxed_ok(|| array(&later, variables))?;
    Ok(later.map(|x| x.d.map(T::whole)))
}

/// An orbit as six numbers.
fn array<T: Scalar>(orbit: &FieldOrbit<T>, variables: Variables) -> Result<[T; 6], Error> {
    let orbit = orbit.convert(variables)?;
    let mut values = orbit.elements().values;
    if let Some(kind) = variables.angle() { values[5] = orbit.angle(kind)?; }
    Ok(values)
}
