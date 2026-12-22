//! CCSDS messages other than ephemerides, as `KEY = value` text or XML, with the contents that Orekit reads.
pub(crate) mod names;
pub(crate) mod token;
pub(crate) mod units;
pub(crate) mod write;
mod block;
mod cdm;
mod dump;
mod odm;
mod xml;
pub use block::{Block, Value};
pub use cdm::{Cdm, Object};
pub use dump::{Dump, Message};
pub use names::{Center, FrameKind, FrameName};
pub use odm::{Defaults, Omm, Opm, Segment, User};

use crate::time::Epoch;

/// Header of any CCSDS message.
#[derive(Clone, Debug, Default)]
pub struct Header {
    pub version: f64,
    pub comments: Vec<String>,
    pub classification: Option<String>,
    pub creation_date: Option<Epoch>,
    pub originator: Option<String>,
    /// Only in conjunction data messages.
    pub message_for: Option<String>,
    pub message_id: Option<String>,
}
