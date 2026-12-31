//! CCSDS messages other than ephemerides, as `KEY = value` text or XML, with the contents that Orekit reads.
pub(crate) mod names;
pub(crate) mod token;
pub(crate) mod write;
mod acm;
mod aem;
mod apm;
mod block;
mod cdm;
mod dump;
mod frames;
mod ndm;
mod ocm;
mod ocm_states;
mod odm;
mod stream;
mod tdm;
pub(crate) mod times;
mod turn;
#[cfg(test)]
mod tests;
mod xml;
pub(crate) use xml::{Event, Reader};
pub use acm::Acm;
pub use aem::{Aem, Attitudes};
pub use apm::{Apm, Pose};
pub use block::{Block, Value};
pub use cdm::{Cdm, Object};
pub use dump::{Columns, Dump, Message};
pub use frames::{NameError, Names};
pub(crate) use frames::inertial_above;
pub use names::{Center, FrameKind, FrameName};
pub use ndm::{File, Ndm, ROOTS};
pub use ocm::{History, Ocm};
pub use odm::{Defaults, Omm, Opm, Segment, User};
#[doc(hidden)]
pub use token::{frame_text, uppercase};
pub use stream::{mapped_frame, Source, Span, Stream};
pub use tdm::{Tdm, Track, KINDS};
pub use times::{Filter, Times, Units};
pub use token::{Kind as TokenKind, Token};
pub use turn::{Motion, Series};
pub use turn::Order;
pub(crate) use turn::{angles_of, Sample, MOST_CONDITIONS};
pub use write::Style;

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
