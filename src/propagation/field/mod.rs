//! Propagation with derivatives by whatever the numbers depend on: the counterpart of Orekit's classes with `Field` in their names in `org.orekit.propagation`.
//! The numbers are any [`Scalar`](crate::math::scalar::Scalar), frames are asked of a [`FieldTree`](crate::frames::FieldTree).
mod interpolation;
mod state;
pub use interpolation::{Interpolator, Part};
pub use state::{Extra, FieldAttitude, FieldPath, FieldState, Named, PlainPath, PlainState};

use crate::frames::FrameError;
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
        }
    }
}

impl std::error::Error for Error {}

impl From<FrameError> for Error { fn from(why: FrameError) -> Self { if why == FrameError::NoOrbit { Self::Orbit } else { Self::Frame(why) } } }

#[cfg(test)]
mod tests;
