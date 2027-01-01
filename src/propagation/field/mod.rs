//! Propagation with derivatives by whatever the numbers depend on: the counterpart of Orekit's classes with `Field` in their names in `org.orekit.propagation`.
//! The numbers are any [`Scalar`](crate::math::scalar::Scalar), frames are asked of a [`FieldTree`](crate::frames::FieldTree).
mod brouwer_lyddane;
mod common;
mod eckstein_hechler;
mod dp853;
mod dsst;
mod events;
mod forces;
mod formula;
mod gnss;
mod integrated;
mod intelsat;
mod interpolation;
mod kepler;
mod laws;
pub(crate) mod measures;
mod numerical;
pub(crate) mod ode;
mod state;
mod steps;
mod stored;
mod tle;
mod zonal;
pub use brouwer_lyddane::BrouwerLyddane;
pub use dsst::{mean_state, osculating_state, MeanForce};
pub use eckstein_hechler::EcksteinHechler;
pub use gnss::{ClockCorrections, FieldBroadcast, FieldMessage, Navigation};
pub use intelsat::{FieldEleven, Intelsat};
pub use tle::Elements;
pub(crate) use tle::osculating;
pub use zonal::Averaged;
pub use common::{Change, Provided, Provider};
pub use events::{Along, Answer, Detector, Event, EventHandler, Events, EventsLogger, Function, Logged};
pub use formula::{Analytical, Between, Formula};
pub use interpolation::{Interpolator, Part};
pub use kepler::Kepler;
pub use laws::{place_by_date, velocity_by_date, AlongFrame, AlongPath, AtRest, FieldLaw, Whereabouts};
pub use measures::{AtOrigin, Celestial, Checks, FieldDates, Ground, Interval, Measure, Occultation, Predicate, Rates, ShortSeries};
pub(crate) use measures::Live;
pub use forces::{Air, Assumed, Attraction, Carried, Cast, Dragging, Engine, Flattening, Glow, Harmonics, Impulse, Inertia, Looks, Radiation, Raised, Schwarzschild, Seen, Sunshine};
pub use integrated::Integrated;
pub use numerical::{Equations, Force, Numerical, Push};
pub use ode::{Control, Method};
pub use state::{Extra, FieldAttitude, FieldPath, FieldState, Named, PlainPath, PlainState};
pub use steps::{Every, FixedStepHandler, Handlers, Recorder, Step, StepHandler};
pub use stored::Stored;

use crate::errors::{Error, Hipparchus, Orekit};

fn unknown(name: &str) -> Error { Error::new(Orekit::UnknownAdditionalData, [name.into()]) }

/// Orekit would copy beyond the end of an array.
fn lengths(name: &str) -> Error { Error::unchecked(format!("another number of values is needed for \"{name}\"")) }

#[cfg(test)]
mod tests;
