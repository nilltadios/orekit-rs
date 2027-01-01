//! The covariance of a satellite along a propagation, by the state transition matrices of the propagator: `StateCovarianceMatrixProvider`.
use super::{change_frame, change_type, propagate, LocalFrame, Reference};
use crate::errors::Error;
use crate::frames::{Frame, Tree};
use crate::lof::Lof;
use crate::math::matrix::Matrix6;
use crate::orbits::Orbit;
use crate::propagation::Variables;
use crate::time::Epoch;

/// A covariance at the start of a propagation, for any propagator that has state transition matrices.
#[derive(Clone, Copy, Debug)]
pub struct Propagated<L = Lof> {
    /// At the start, in the variables of the matrices.
    first: Matrix6,
    variables: Variables,
    frame: Frame,
    about: Reference<L>,
}

impl<L: LocalFrame + Copy + PartialEq> Propagated<L> {
    /// From a covariance at the date of the first orbit. The orbits of the propagation are given in the inertial frame `frame`, and its matrices are about `variables` there: those that are integrated,
    /// or position and velocity for the analytical models. An error where Orekit throws, see [`change_frame`] and [`change_type`].
    pub fn new(tree: &Tree<'_>, covariance: &Matrix6, about: Reference<L>, date: Epoch, orbit: &Orbit, frame: Frame, variables: Variables) -> Result<Self, Error> {
        // the variables of the wanted frame do not matter
        let (there, now) = change_frame(tree, covariance, date, orbit, frame, about, Reference::Frame(frame, Variables::Cartesian))?;
        Ok(Self { first: change_type(tree, &there, orbit, now, variables)?, variables, frame, about })
    }

    /// The covariance at another date, and what it is about there, given the matrix from the start to it and the orbit then: about the same local orbital frame or variables as the one at the start. As in Orekit these are
    /// the variables in the frame of the orbits, even if the covariance was given in another one; [`change_frame`] leads back to that.
    pub fn at(&self, tree: &Tree<'_>, transition: &Matrix6, date: Epoch, orbit: &Orbit) -> Result<(Matrix6, Reference<L>), Error> {
        let now = Reference::Frame(self.frame, self.variables);
        let variables = match self.about { Reference::Frame(_, variables) => variables, Reference::Local(_) => Variables::Cartesian };
        let there = change_type::<L>(tree, &propagate(&self.first, transition), orbit, now, variables)?;
        let now = Reference::Frame(self.frame, variables);
        let Reference::Local(_) = self.about else { return Ok((there, now)) };
        change_frame(tree, &there, date, orbit, self.frame, now, self.about)
    }
}
