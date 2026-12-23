//! CCSDS messages other than ephemerides, as `KEY = value` text or XML, with the contents that Orekit reads.
pub(crate) mod names;
pub(crate) mod token;
pub(crate) mod units;
pub(crate) mod write;
mod aem;
mod apm;
mod block;
mod cdm;
mod dump;
mod ocm;
mod odm;
mod tdm;
mod turn;
#[cfg(test)]
mod tests;
mod xml;
pub use aem::{Aem, Attitudes};
pub use apm::{Apm, Pose};
pub use block::{Block, Value};
pub use cdm::{Cdm, Object};
pub use dump::{Columns, Dump, Message};
pub use names::{Center, FrameKind, FrameName};
pub use ocm::{History, Ocm};
pub use odm::{Defaults, Omm, Opm, Segment, User};
pub use tdm::{Tdm, Track, KINDS};
pub use turn::Motion;
pub(crate) use turn::{Sample, MOST_CONDITIONS};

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
