//! The two ways of reading a file: strictly, or like Orekit.
//!
//! Orekit reads many damaged and unfinished files without a message, but loses or makes up data. Each reader that knows such cases has two functions: `parse` refuses these files,
//! and `read` does what the [`Reading`] says, which is also where it notes them. Both are the same reader. What Orekit refuses is an error either way.
//!
//! ```
//! use orekit_rs::{gnss::antenna::AntennaFile, reading::Reading};
//! let text = format!("{:60}START OF ANTENNA\n", "");
//! assert!(AntennaFile::parse(&text).is_err());
//! let mut reading = Reading::like_orekit();
//! assert!(AntennaFile::read(&text, &mut reading).unwrap().antennas.is_empty());
//! assert_eq!(reading.problems()[0].to_string(), "line 1: the file ends within an antenna");
//! ```
use std::borrow::Cow;

/// Something that was lost, skipped or made up.
#[derive(Clone, Debug, PartialEq)]
pub struct Problem {
    /// Counted from 1; for several files read as one, from the start of each. 0 if it is not about a line.
    pub line: u32,
    pub what: Cow<'static, str>,
}

impl std::fmt::Display for Problem {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result { if self.line > 0 { write!(f, "line {}: ", self.line)?; } f.write_str(&self.what) }
}

/// How to read a file, and what was wrong with it.
#[derive(Clone, Debug, Default)]
pub struct Reading {
    lenient: bool,
    problems: Vec<Problem>,
    /// The line being read, for readers that count here.
    line: u32,
    /// Whether the last problem is an error either way.
    refused: bool,
}

impl Reading {
    /// Refuses what Orekit reads with a loss.
    pub fn strict() -> Self { Self::default() }

    /// Gives what Orekit gives, and notes what is wrong.
    pub fn like_orekit() -> Self { Self { lenient: true, ..Self::default() } }

    pub fn is_strict(&self) -> bool { !self.lenient }

    /// In the order in which they were found.
    pub fn problems(&self) -> &[Problem] { &self.problems }

    /// Forgets the problems, for another file.
    pub fn clear(&mut self) { *self = Self { lenient: self.lenient, ..Self::default() }; }

    /// Notes a problem; an error if the reading is strict.
    pub(crate) fn note(&mut self, line: u32, what: impl Into<Cow<'static, str>>) -> Result<(), Noted> {
        self.problems.push(Problem { line, what: what.into() });
        if self.lenient { Ok(()) } else { Err(Noted) }
    }

    /// Goes to a line, for [`Self::here`].
    pub(crate) fn at(&mut self, line: usize) { self.line = line as u32; }

    pub(crate) fn line(&self) -> u32 { self.line }

    /// Notes a problem in the line being read.
    pub(crate) fn here(&mut self, what: impl Into<Cow<'static, str>>) -> Result<(), Noted> { self.note(self.line, what) }

    /// The reason for an error either way.
    pub(crate) fn refuse(&mut self, line: u32, what: impl Into<Cow<'static, str>>) -> Noted {
        self.refused = true;
        self.problems.push(Problem { line, what: what.into() });
        Noted
    }

    /// The problem that ended the reading, in brackets after a blank; empty if it is not one of those that are noted.
    pub(crate) fn why(&self) -> String { self.problems.last().filter(|_| !self.lenient || self.refused).map_or(String::new(), |p| format!(" ({})", p.what)) }
}

/// The reading ends: at the last problem of the [`Reading`], or because Orekit refuses the file too.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Noted;
