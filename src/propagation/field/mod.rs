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
#[doc(hidden)]
pub use measures::Live;
pub use forces::{Air, Assumed, Attraction, Carried, Cast, Dragging, Engine, Flattening, Glow, Harmonics, Impulse, Inertia, Looks, Radiation, Raised, Schwarzschild, Seen, Sunshine};
pub use integrated::Integrated;
pub use numerical::{Equations, Force, Numerical, Push};
pub use ode::{Control, Method};
pub use state::{Extra, FieldAttitude, FieldPath, FieldState, Named, PlainPath, PlainState};
pub use steps::{Every, FixedStepHandler, Handlers, Recorder, Step, StepHandler};
pub use stored::Stored;

use crate::analytical::Rejected;
use crate::frames::FrameError;
use crate::time::Epoch;
use std::fmt;

/// Why there is no state.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum Error {
    /// Path and attitude are not at the same date.
    Dates,
    /// Names of the frames of path and attitude, or of two samples, which are not the same.
    Frames(String, String),
    /// A name that only one of two states has, or that none has.
    Unknown(String),
    /// Under this name are not as many numbers as there should be.
    Length(String),
    /// What has this name is not made of numbers, or not of the same type.
    Kind(String),
    /// An orbit where there should be a free motion, or the other way round.
    Path,
    /// No orbit has these elements.
    Orbit,
    /// Too few samples, two at the same date, none near enough, or none later for a thing that cannot be interpolated.
    Samples,
    Frame(FrameError),
    /// The attitude law gives nothing here.
    Attitude,
    /// The satellite is inside the body that is in the way of the light.
    Inside,
    /// The model does not allow this orbit.
    Model(Rejected),
    /// This propagator cannot start from another state.
    Fixed,
    /// Something is computed under this name already.
    Name(String),
    /// Nothing is known at this date.
    Outside(Epoch),
    /// An event near this date was not found.
    Event(Epoch),
    /// This date is never reached, since the state there has another one or changes too often.
    Endless(Epoch),
    /// No steps have been stored.
    Steps,
    /// The mass (kg) is not above zero.
    Mass(f64),
    /// A force lets the mass grow this fast (kg/s).
    Flow(f64),
    /// The integration would need a step this short (s).
    Step(f64),
    /// The integration has no numbers any more so many seconds after its start.
    Lost(f64),
    /// The slopes were computed as often as allowed.
    Evaluations(u32),
    /// An event so many seconds after the start of the integration was not found.
    Search(f64),
    /// What a handler, a law or something else from outside said.
    Told(String),
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Dates => write!(f, "orbit and attitude are at different dates"),
            Self::Frames(a, b) => write!(f, "frames {a} and {b} do not match"),
            Self::Unknown(name) => write!(f, "unknown additional data \"{name}\""),
            Self::Length(name) => write!(f, "another number of values is needed for \"{name}\""),
            Self::Kind(name) => write!(f, "additional data \"{name}\" is of another type"),
            Self::Path => write!(f, "an orbit is needed where there is a free motion, or the other way round"),
            Self::Orbit => write!(f, "no orbit has these elements"),
            Self::Samples => write!(f, "the samples do not allow an interpolation at this date"),
            Self::Frame(why) => why.fmt(f),
            Self::Attitude => write!(f, "the attitude law gives nothing here"),
            Self::Inside => write!(f, "inside the body that is in the way of the light"),
            Self::Model(why) => write!(f, "no model for this orbit: {why:?}"),
            Self::Fixed => write!(f, "this propagator cannot start from another state"),
            Self::Name(name) => write!(f, "\"{name}\" is computed already"),
            Self::Outside(at) => write!(f, "nothing is known at {at:?}"),
            Self::Event(at) => write!(f, "no event was found near {at:?}"),
            Self::Endless(at) => write!(f, "the propagation never ends at {at:?}"),
            Self::Steps => write!(f, "no steps have been stored"),
            Self::Mass(mass) => write!(f, "a mass of {mass} kg is not possible"),
            Self::Flow(flow) => write!(f, "a force must not add mass, {flow} kg/s"),
            Self::Step(h) => write!(f, "a step of {h} s is too short"),
            Self::Evaluations(most) => write!(f, "more than {most} evaluations are needed"),
            Self::Lost(t) => write!(f, "nothing is known {t} s after the start"),
            Self::Search(t) => write!(f, "no event was found near {t} s after the start"),
            Self::Told(why) => why.fmt(f),
        }
    }
}

impl std::error::Error for Error {}

impl From<Rejected> for Error { fn from(why: Rejected) -> Self { Self::Model(why) } }
impl From<FrameError> for Error { fn from(why: FrameError) -> Self { if why == FrameError::NoOrbit { Self::Orbit } else { Self::Frame(why) } } }

#[cfg(test)]
mod tests;
