//! Orbits, integrators and propagators from settings and numbers: the counterpart of the builders and factories of Orekit's packages `orbits` and `propagation.conversion`.
//!
//! What an estimation or a search changes are [`Driver`](crate::parameters::Driver)s, numbers with a name, a scale and limits.
mod integrator;
mod orbit;
pub use integrator::{Errors, IntegratorBuilder, Tolerances};
pub use orbit::OrbitFactory;

use crate::frames::FrameError;
use crate::parameters;

/// Why something cannot be made.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum Error {
    /// There is no such orbit, or it has no elements of the wanted kind.
    NoOrbit,
    /// The derivatives of the elements, from which their scales come, do not exist for this orbit.
    Singular,
    /// A method of Adams cannot remember this number of steps.
    Remembered(usize),
    Parameter(parameters::Error),
    Frame(FrameError),
}

impl From<parameters::Error> for Error { fn from(why: parameters::Error) -> Self { Self::Parameter(why) } }
impl From<FrameError> for Error { fn from(why: FrameError) -> Self { Self::Frame(why) } }

impl std::fmt::Display for Error {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::NoOrbit => f.write_str("there is no such orbit"),
            Self::Singular => f.write_str("the derivatives of the elements do not exist for this orbit"),
            Self::Remembered(n) => write!(f, "a method cannot remember {n} steps"),
            Self::Parameter(why) => write!(f, "a parameter is refused: {why:?}"),
            Self::Frame(why) => why.fmt(f),
        }
    }
}

impl std::error::Error for Error {}
