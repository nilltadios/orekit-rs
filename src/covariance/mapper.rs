//! Covariances along a trajectory, moved from one orbit to the next with two-body motion:
//! `LinearKeplerianCovarianceMapper` and `LinearKeplerianCovarianceHandler`.
use super::frames::change_frame_dated;
use super::{change_frame, change_type, convert_at, LocalFrame, Reference, Representation};
use crate::errors::Error;
use crate::frames::{Frame, Tree};
use crate::lof::{Axes, Lof};
use crate::math::matrix::{transform_covariance, Matrix6};
use crate::orbits::Orbit;
use crate::propagation::Variables;
use crate::time::Epoch;

/// The local orbital frame that carries a covariance which has none itself from one orbit to the next.
const BETWEEN: Lof = Lof { axes: Axes::Qsw, inertial: false };

/// A Cartesian orbit has no kind of angle, without which Orekit does not convert to or from elements.
#[cold]
fn no_kind() -> Error { Error::unchecked("no kind of angle") }

/// The covariance at a later or earlier orbit of the satellite, and what it is about: the same as before, except that
/// elements get the kind of angle of the first orbit. An error where Orekit throws.
///
/// Orekit reads the moved covariance in the variables of the second orbit, which should therefore be of the same type.
pub fn map(covariance: &Matrix6, about: Representation, (start, from): (Epoch, &Orbit), (end, to): (Epoch, &Orbit)) -> Result<(Matrix6, Representation), Error> {
    use Representation::{Inertial, Local};
    let cartesian = Inertial(Variables::Cartesian);
    let kind = from.variables.angle();
    let with_kind = |v: Variables| match kind { Some(kind) => Ok(v.with_angle(kind)), None if v == Variables::Cartesian => Ok(v), None => Err(no_kind()) };
    if let Inertial(v) = about && kind.is_none() && v != Variables::Cartesian { return Err(no_kind()); }
    let dt = end.since(start);
    let first = convert_at(covariance, from, about, Inertial(from.variables))?;
    let moved = transform_covariance(&from.transition(dt)?, &first);
    let ahead = from.shifted(dt)?;
    let axes = if let Local(axes) = about { axes } else { BETWEEN };
    let there = convert_at(&moved, &ahead, Inertial(with_kind(to.variables)?), cartesian)?;
    let local = convert_at(&there, &ahead, cartesian, Local(axes))?;
    let Inertial(variables) = about else { return Ok((local, about)) };
    let found = convert_at(&local, to, Local(axes), cartesian)?;
    if variables == Variables::Cartesian { return Ok((found, about)); }
    let about = Inertial(with_kind(variables)?);
    Ok((convert_at(&found, &ahead, cartesian, about)?, about))
}

/// Maps a covariance at the first orbit to all others, one after the other. `each` receives it at every orbit but the
/// first, with what it is about, until one cannot be found, whose error this gives.
pub fn follow(first: &Matrix6, about: Representation, dates: &[Epoch], orbits: &[Orbit], mut each: impl FnMut(Matrix6, Representation)) -> Result<(), Error> {
    let mut last = (*first, about);
    for (d, o) in dates.windows(2).zip(orbits.windows(2)) {
        let next = map(&last.0, last.1, (d[0], &o[0]), (d[1], &o[1]))?;
        each(next.0, next.1);
        last = next;
    }
    Ok(())
}

/// An orbit in an inertial frame of a tree at a date.
#[derive(Clone, Copy, Debug)]
pub struct Dated<'a> { pub date: Epoch, pub frame: Frame, pub orbit: &'a Orbit }

/// As [`map`], for orbits and covariances in any frames of a tree. What is not about a local orbital frame is about the frame of the second orbit afterwards. Orekit also reads the moved covariance in that frame, which should therefore
/// be the one of the first orbit.
pub fn map_in<L: LocalFrame + Copy + PartialEq + From<Lof>>(tree: &Tree<'_>, covariance: &Matrix6, about: Reference<L>, from: Dated<'_>, to: Dated<'_>) -> Result<(Matrix6, Reference<L>), Error> {
    use Reference::{Frame as At, Local};
    use Variables::Cartesian;
    let kind = from.orbit.variables.angle();
    let with_kind = |v: Variables| match kind { Some(kind) => Ok(v.with_angle(kind)), None if v == Cartesian => Ok(v), None => Err(no_kind()) };
    let dt = to.date.since(from.date);
    let (first, now) = change_frame(tree, covariance, from.date, from.orbit, from.frame, about, At(from.frame, Cartesian))?;
    if let At(_, v) = now && kind.is_none() && v != Cartesian { return Err(no_kind()); }
    let first = change_type(tree, &first, from.orbit, now, from.orbit.variables)?;
    let moved = transform_covariance(&from.orbit.transition(dt)?, &first);
    let ahead = from.orbit.shifted(dt)?;
    let (there, axes) = (At(to.frame, Cartesian), if let Local(axes) = about { axes } else { BETWEEN.into() });
    let moved = change_type::<L>(tree, &moved, &ahead, At(to.frame, with_kind(to.orbit.variables)?), Cartesian)?;
    let (local, _) = change_frame_dated(tree, &moved, to.date, (from.date.shifted(dt), &ahead), from.frame, there, Local(axes))?;
    let At(_, variables) = about else { return Ok((local, about)) };
    let (found, _) = change_frame(tree, &local, to.date, to.orbit, to.frame, Local(axes), there)?;
    if variables == Cartesian { return Ok((found, there)); }
    let variables = with_kind(variables)?;
    Ok((change_type(tree, &found, &ahead, there, variables)?, At(to.frame, variables)))
}

/// As [`follow`], for orbits and covariances in any frames of a tree.
pub fn follow_in<L: LocalFrame + Copy + PartialEq + From<Lof>>(tree: &Tree<'_>, first: &Matrix6, about: Reference<L>, orbits: &[Dated<'_>], mut each: impl FnMut(Matrix6, Reference<L>)) -> Result<(), Error> {
    let mut last = (*first, about);
    for o in orbits.windows(2) {
        let next = map_in(tree, &last.0, last.1, o[0], o[1])?;
        each(next.0, next.1);
        last = next;
    }
    Ok(())
}
