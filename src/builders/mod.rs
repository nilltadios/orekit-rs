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

use crate::errors::Error;

/// Where a propagator has no states in the frame of the orbit.
#[cold]
fn elsewhere() -> Error { Error::refused("propagators of this kind have no states in that frame") }

/// What no builder of this kind is made of.
#[cold]
fn no_builder() -> Error { Error::unchecked("there is no such builder") }

