//! What went wrong, in the words of Orekit.
//!
//! An [`Error`] says which message of Orekit it is, and keeps the numbers, names and dates that belong to it. The text is only made when it is asked for, as Java makes it, in one of
//! eleven languages. Where this library refuses something that Orekit does, or where Java fails without a message of Orekit, the message is one of [`Own`].
//!
//! ```
//! use orekit_rs::errors::{Error, Language, Orekit};
//! let error = Error::new(Orekit::NotEnoughGnssForDop, [3.into(), 4.into()]);
//! assert_eq!(error.to_string(), "only 3 GNSS orbits are provided while 4 are needed to compute the DOP");
//! assert_eq!(error.text(Language::French, None), "seulement 3 orbites GNSS fournies alors qu'il en faut au moins 4 pour calculer le DOP");
//! assert!(error.is(Orekit::NotEnoughGnssForDop));
//! ```
pub(crate) mod format;
mod hipparchus;
mod language;
mod orekit;
pub use hipparchus::Hipparchus;
pub use language::Language;
pub use orekit::Orekit;

use crate::time::{Epoch, Utc};
use std::borrow::Cow;
use std::fmt;

/// As large as a pointer, so that a result with it is not larger than one with any other error.
#[derive(Clone, PartialEq)]
pub struct Error(Box<Report>);

#[derive(Clone, PartialEq)]
struct Report { message: Message, parts: Vec<Part> }

/// Which error it is.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Message { Orekit(Orekit), Hipparchus(Hipparchus), Own(Own) }

/// Errors that are none of Orekit's. Their last part is a text that says what it is about.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Own {
    /// This library refuses it, Orekit does not.
    Refused,
    /// Java ends here with an exception that says nothing about the reason, such as `NullPointerException`.
    Unchecked,
    /// Orekit reads a damaged file, but loses or makes up data.
    Damaged,
    /// Orekit would go on for ever.
    Endless,
    /// What a function of the user said.
    Told,
}

/// What belongs to a message.
#[derive(Clone, Debug, PartialEq)]
pub enum Part {
    Whole(i64),
    Number(f64),
    Text(Cow<'static, str>),
    Date(Epoch),
    /// The name of the file, which readers do not know: see [`Error::in_file`].
    File,
}

/// Where Hipparchus asks for a report of an internal error.
pub(crate) const HIPPARCHUS: &str = "https://github.com/Hipparchus-Math/hipparchus/issues";

impl Error {
    #[cold]
    pub fn new<const N: usize>(message: impl Into<Message>, parts: [Part; N]) -> Self { Self::with(message, parts.into()) }

    /// The same with any number of parts.
    #[cold]
    pub fn with(message: impl Into<Message>, parts: Vec<Part>) -> Self { Self(Box::new(Report { message: message.into(), parts })) }

    /// For something that Orekit does, and this library does not.
    #[cold]
    pub fn refused(what: impl Into<Cow<'static, str>>) -> Self { Self::new(Own::Refused, [Part::Text(what.into())]) }

    /// What Orekit takes for a mistake of its own (`OrekitInternalError`).
    #[cold]
    pub(crate) fn internal() -> Self { Self::new(Orekit::InternalError, ["https://forum.orekit.org".into()]) }

    /// For something where Java fails without a message of Orekit.
    #[cold]
    pub fn unchecked(what: impl Into<Cow<'static, str>>) -> Self { Self::new(Own::Unchecked, [Part::Text(what.into())]) }

    /// For a file that Orekit reads with a loss, with what was lost or made up.
    #[cold]
    pub fn damaged(what: impl Into<Cow<'static, str>>) -> Self { Self::new(Own::Damaged, [Part::File, Part::Text(what.into())]) }

    /// For a loop of Orekit that never ends.
    #[cold]
    pub fn endless(why: impl Into<Cow<'static, str>>) -> Self { Self::new(Own::Endless, [Part::Text(why.into())]) }

    /// For what a function of the user said.
    #[cold]
    pub fn told(what: impl Into<Cow<'static, str>>) -> Self { Self::new(Own::Told, [Part::Text(what.into())]) }

    pub fn message(&self) -> Message { self.0.message }
    /// In the order of Java, which is not always that of the text.
    pub fn parts(&self) -> &[Part] { &self.0.parts }
    pub fn is(&self, message: impl Into<Message>) -> bool { self.0.message == message.into() }
    /// Whether Orekit, or Hipparchus through it, has this error too.
    pub fn is_orekit(&self) -> bool { !matches!(self.0.message, Message::Own(_)) }

    /// With the name of the file where the text has a place for it and it is not known yet.
    pub fn in_file(mut self, name: &str) -> Self {
        for part in &mut self.0.parts { if *part == Part::File { *part = name.to_string().into(); } }
        self
    }

    /// The same, also for an error that has no place for a file: it gets the name before its text if it is none of Orekit's and does not have it already.
    pub(crate) fn of_file(mut self, name: &str) -> Self {
        if !self.is_orekit() && !self.0.parts.contains(&Part::File) && let Some(Part::Text(what)) = self.0.parts.last_mut() && !what.contains(name) { *what = format!("{name}: {what}").into(); }
        self.in_file(name)
    }

    /// The text that Orekit has in this language. Dates are in UTC, or with None in TAI, as in Orekit without data. Messages that are not translated are in English.
    pub fn text(&self, language: Language, utc: Option<&Utc>) -> String {
        let pattern = self.0.message.pattern(language);
        format::message(&pattern, &self.0.parts, language, utc).unwrap_or_else(|| self.0.message.source().into())
    }
}

/// The text in English, with dates in TAI.
impl fmt::Display for Error { fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result { f.write_str(&self.text(Language::English, None)) } }

impl fmt::Debug for Error { fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result { write!(f, "{}: {self}", self.0.message.name()) } }

impl std::error::Error for Error {}

impl<M: Into<Message>> From<M> for Error { #[cold] fn from(message: M) -> Self { Self::new(message, []) } }

impl Message {
    /// The name that Orekit gives it, such as `NOT_A_DIRECTORY`.
    pub fn name(self) -> &'static str {
        match self {
            Self::Orekit(m) => orekit::ALL[m as usize].1,
            Self::Hipparchus(m) => hipparchus::ALL[m as usize].1,
            Self::Own(Own::Refused) => "REFUSED",
            Self::Own(Own::Unchecked) => "UNCHECKED",
            Self::Own(Own::Damaged) => "DAMAGED",
            Self::Own(Own::Endless) => "ENDLESS",
            Self::Own(Own::Told) => "TOLD",
        }
    }

    /// The English text with places for the parts, as Java's `MessageFormat` has them.
    pub fn source(self) -> &'static str {
        match self {
            Self::Orekit(m) => orekit::ALL[m as usize].2,
            Self::Hipparchus(m) => hipparchus::ALL[m as usize].2,
            Self::Own(Own::Refused) => "not possible with orekit-rs, unlike Orekit: {0}",
            Self::Own(Own::Unchecked) => "not possible, and Orekit has no message for it: {0}",
            Self::Own(Own::Damaged) => "file {0} is damaged, which Orekit does not say: {1}",
            Self::Own(Own::Endless) => "not possible, and Orekit would never end: {0}",
            Self::Own(Own::Told) => "{0}",
        }
    }

    /// The same in another language, where Orekit has it.
    pub fn pattern(self, language: Language) -> Cow<'static, str> { language.translation(self).map_or(Cow::Borrowed(self.source()), Cow::Owned) }
}

impl Orekit { pub fn all() -> impl Iterator<Item = Self> { orekit::ALL.iter().map(|m| m.0) } }
impl Hipparchus { pub fn all() -> impl Iterator<Item = Self> { hipparchus::ALL.iter().map(|m| m.0) } }

impl From<Orekit> for Message { fn from(m: Orekit) -> Self { Self::Orekit(m) } }
impl From<Hipparchus> for Message { fn from(m: Hipparchus) -> Self { Self::Hipparchus(m) } }
impl From<Own> for Message { fn from(m: Own) -> Self { Self::Own(m) } }

impl From<i32> for Part { fn from(n: i32) -> Self { Self::Whole(n.into()) } }
impl From<u32> for Part { fn from(n: u32) -> Self { Self::Whole(n.into()) } }
impl From<i64> for Part { fn from(n: i64) -> Self { Self::Whole(n) } }
impl From<usize> for Part { fn from(n: usize) -> Self { Self::Whole(n as i64) } }
impl From<f64> for Part { fn from(x: f64) -> Self { Self::Number(x) } }
impl From<char> for Part { fn from(c: char) -> Self { Self::Text(c.to_string().into()) } }
impl From<&str> for Part { fn from(text: &str) -> Self { Self::Text(text.to_string().into()) } }
impl From<String> for Part { fn from(text: String) -> Self { Self::Text(text.into()) } }
impl From<Epoch> for Part { fn from(date: Epoch) -> Self { Self::Date(date) } }

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn lists_are_in_order() {
        assert!(Orekit::all().enumerate().all(|(i, m)| m as usize == i) && Hipparchus::all().enumerate().all(|(i, m)| m as usize == i));
        assert_eq!((Message::from(Orekit::StateJacobianNot6x6).name(), Message::from(Hipparchus::SimpleMessage).name()), ("STATE_JACOBIAN_NOT_6X6", "SIMPLE_MESSAGE"));
    }

    #[test]
    fn texts() {
        let error = Error::new(Orekit::UnexpectedDataAfterLineInFile, [1234.into(), Part::File, "x".into()]);
        assert_eq!(error.to_string(), "unexpected data after line 1,234 in file <unnamed>: x");
        assert_eq!(error.clone().in_file("a {0}.txt").text(Language::Norwegian, None), "uventet data etter linje 1\u{a0}234 i filen a {0}.txt: x");
        assert_eq!(Error::from(Orekit::NotADirectory).to_string(), "{0} is not a directory");
        assert_eq!(Error::refused("x").text(Language::German, None), "not possible with orekit-rs, unlike Orekit: x");
        // a text where a number should be: Java gives the English text without the parts
        assert!(Error::new(Orekit::EventDateTooClose, ["a", "b", "c", "d", "e", "f"].map(Part::from)).text(Language::French, None).starts_with("target event date must be before {1} by {3,number"));
        assert_eq!(size_of::<Result<(), Error>>(), size_of::<usize>());
    }
}
