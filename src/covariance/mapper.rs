//! Covariances along a trajectory, moved from one orbit to the next with two-body motion:
//! `LinearKeplerianCovarianceMapper` and `LinearKeplerianCovarianceHandler`.
use super::{convert_at, Representation};
use crate::lof::Lof;
use crate::math::matrix::{transform_covariance, Matrix6};
use crate::orbits::Orbit;
use crate::propagation::Variables;
use crate::time::Epoch;

/// The covariance at a later or earlier orbit of the satellite, and what it is about: the same as before, except that
/// elements get the kind of angle of the first orbit. `None` where Orekit throws, or if other forces act on an orbit given
/// by elements.
///
/// Orekit reads the moved covariance in the variables of the second orbit, which should therefore be of the same type.
pub fn map(covariance: &Matrix6, about: Representation, (start, from): (Epoch, &Orbit), (end, to): (Epoch, &Orbit)) -> Option<(Matrix6, Representation)> {
    use Representation::{Inertial, Local};
    let cartesian = Inertial(Variables::Cartesian);
    let kind = from.variables.angle();
    // without a kind of angle Orekit cannot convert to or from elements
    let with_kind = |v: Variables| match kind { Some(kind) => Some(v.with_angle(kind)), None => (v == Variables::Cartesian).then_some(v) };
    let dt = end.since(start);
    let first = convert_at(covariance, from, about, Inertial(from.variables))?;
    let moved = transform_covariance(&from.transition(dt)?, &first);
    let ahead = from.shifted(dt)?;
    let axes = if let Local(axes) = about { axes } else { Lof::from_name("QSW")? };
    let there = convert_at(&moved, &ahead, Inertial(with_kind(to.variables)?), cartesian)?;
    let local = convert_at(&there, &ahead, cartesian, Local(axes))?;
    let Inertial(variables) = about else { return Some((local, about)) };
    let found = convert_at(&local, to, Local(axes), cartesian)?;
    if variables == Variables::Cartesian { return Some((found, about)); }
    let about = Inertial(with_kind(variables)?);
    Some((convert_at(&found, &ahead, cartesian, about)?, about))
}

/// Maps a covariance at the first orbit to all others, one after the other. `each` receives it at every orbit but the
/// first, with what it is about, until one cannot be found.
pub fn follow(first: &Matrix6, about: Representation, dates: &[Epoch], orbits: &[Orbit], mut each: impl FnMut(Matrix6, Representation)) {
    let mut last = (*first, about);
    for (d, o) in dates.windows(2).zip(orbits.windows(2)) {
        let Some(next) = map(&last.0, last.1, (d[0], &o[0]), (d[1], &o[1])) else { return };
        each(next.0, next.1);
        last = next;
    }
}
