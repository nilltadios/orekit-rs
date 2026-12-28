//! Orbits, integrators and propagators from settings and numbers: the counterpart of the builders and factories of Orekit's packages `orbits` and `propagation.conversion`.
//!
//! What an estimation or a search changes are [`Driver`](crate::parameters::Driver)s, numbers with a name, a scale and limits.
mod integrator;
mod message;
mod named;
mod orbit;
mod propagating;
mod tle;
pub use integrator::{Errors, IntegratorBuilder, Tolerances};
pub use message::{GlonassBuilder, IntegratedGlonassBuilder, SbasBuilder};
pub use named::Names;
pub use orbit::OrbitFactory;
pub use propagating::PropagatorBuilder;
pub use tle::TleFactory;

use crate::frames::FrameError;
use crate::{parameters, propagator};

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
    /// No parameter has this name.
    Unknown(String),
    /// There are not as many numbers as selected parameters.
    Count { given: usize, selected: usize },
    /// A frame in which these propagators have no states.
    Elsewhere,
    /// The start or the stop of a burn cannot be selected together with its middle or its duration.
    Both,
    /// A force whose parameters change on the way.
    Changing,
    /// The propagator cannot start.
    Propagator(propagator::Error),
}

impl From<parameters::Error> for Error { fn from(why: parameters::Error) -> Self { Self::Parameter(why) } }
impl From<FrameError> for Error { fn from(why: FrameError) -> Self { Self::Frame(why) } }

impl From<propagator::Error> for Error { fn from(why: propagator::Error) -> Self { Self::Propagator(why) } }

impl std::fmt::Display for Error {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::NoOrbit => f.write_str("there is no such orbit"),
            Self::Singular => f.write_str("the derivatives of the elements do not exist for this orbit"),
            Self::Remembered(n) => write!(f, "a method cannot remember {n} steps"),
            Self::Parameter(why) => write!(f, "a parameter is refused: {why:?}"),
            Self::Frame(why) => why.fmt(f),
            Self::Unknown(name) => write!(f, "there is no parameter {name}"),
            Self::Count { given, selected } => write!(f, "{given} numbers for {selected} selected parameters"),
            Self::Elsewhere => f.write_str("propagators of this kind have no states in that frame"),
            Self::Both => f.write_str("the start or the stop of a burn cannot be selected together with its middle or its duration"),
            Self::Changing => f.write_str("a force whose parameters change on the way has no place in a builder"),
            Self::Propagator(why) => why.fmt(f),
        }
    }
}

impl std::error::Error for Error {}
