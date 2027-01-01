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
use crate::errors::{Error, Orekit, Part};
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
    /// The error that a line has, for the one who knows the line.
    error: Option<Error>,
    /// The line being read, for readers that count here.
    line: u32,
    /// Lines of the file before the part that is read.
    before: usize,
    /// Whether the last problem is an error either way.
    refused: bool,
    /// Whether the last error is one of Java, and not of Orekit: a search for files ends there, and does not go on with the next file.
    ends: bool,
    /// Whether the rest of the file is not looked at, so that it does not matter if it is damaged.
    enough: bool,
    /// Whether the last error is about a line, and not about the end of the file.
    in_line: bool,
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
    #[cold]
    pub(crate) fn note(&mut self, line: u32, what: impl Into<Cow<'static, str>>) -> Result<(), Noted> {
        self.problems.push(Problem { line, what: what.into() });
        if self.lenient { Ok(()) } else { Err(Noted) }
    }

    /// Notes something that is no error for a strict reading either.
    pub(crate) fn remark(&mut self, line: usize, what: impl Into<Cow<'static, str>>) { if self.lenient { self.problems.push(Problem { line: line as u32, what: what.into() }); } }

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

    /// Ends the reading with an error, which [`Self::error`] gives.
    #[cold]
    pub(crate) fn fail<T>(&mut self, error: impl Into<Error>) -> Option<T> {
        self.error = Some(error.into());
        None
    }

    /// Ends the reading where Java does so without a message of Orekit.
    #[cold]
    pub(crate) fn fail_unchecked<T>(&mut self, what: impl Into<Cow<'static, str>>) -> Option<T> { self.fail(Error::unchecked(what)) }

    /// Ends the reading with an error that in Java is not an `OrekitException`, which also ends a search for files.
    #[cold]
    pub(crate) fn break_off<T>(&mut self, error: impl Into<Error>) -> Option<T> {
        self.ends = true;
        self.fail(error)
    }

    /// What a part of a line gives, or the end of the reading.
    pub(crate) fn part<T>(&mut self, part: Result<T, Error>) -> Option<T> { part.map_or_else(|e| self.fail(e), Some) }

    /// The error of a line that could not be read: the one that was left here, the damage for which it is refused, or else Orekit's for a line that is not as it should be.
    #[cold]
    pub(crate) fn error(&mut self, line: usize, text: &str) -> Error {
        self.in_line = true;
        self.left().unwrap_or_else(|| Error::new(Orekit::UnableToParseLineInFile, [line.into(), Part::File, text.into()]))
    }

    /// The error that was left here, or the damage for which the file is refused.
    #[cold]
    pub(crate) fn left(&mut self) -> Option<Error> {
        let damage = || self.problems.last().filter(|_| !self.lenient).map(|p| Error::damaged(p.to_string()));
        self.error.take().or_else(damage)
    }

    /// Like [`Self::note`], with the error.
    pub(crate) fn lost(&mut self, line: usize, what: impl Into<Cow<'static, str>>) -> Result<(), Error> {
        self.note(line as u32, what).map_err(|_| { self.in_line = line > 0; Error::damaged(self.problems.last().map_or(String::new(), Problem::to_string)) })
    }

    /// An error that in Java is not an `OrekitException`, which ends a search for files.
    pub(crate) fn stop(&mut self, error: impl Into<Error>) -> Error {
        self.ends = true;
        self.in_line = true;
        error.into()
    }

    /// An error about a line, and not about the end of the file.
    pub(crate) fn wrong(&mut self, error: impl Into<Error>) -> Error {
        self.in_line = true;
        error.into()
    }

    /// Like [`Self::note`], for readers whose errors are texts.
    pub(crate) fn must(&mut self, line: usize, what: impl Into<Cow<'static, str>>) -> Result<(), String> {
        self.note(line as u32, what).map_err(|_| self.problems.last().map_or(String::new(), Problem::to_string))
    }

    /// Like [`Self::note`], for readers whose errors are the numbers of lines.
    pub(crate) fn at_line(&mut self, line: usize, what: impl Into<Cow<'static, str>>) -> Result<(), usize> { self.note(line as u32, what).map_err(|_| line) }

    /// A number of a line; `None` if there is none, or if it is not finite and the reading is strict.
    pub(crate) fn finite(&mut self, line: usize, number: Option<f64>) -> Option<f64> {
        let number = number?;
        if !number.is_finite() { self.note(line as u32, "a number that is not finite").ok()?; }
        Some(number)
    }

    /// An error of Java and not of Orekit, which ends a search for files.
    pub(crate) fn end(&mut self, line: usize, why: impl Into<Cow<'static, str>>) -> String {
        self.ends = true;
        Problem { line: line as u32, what: why.into() }.to_string()
    }

    pub(crate) fn ends(&self) -> bool { self.ends }

    pub(crate) fn enough(&mut self) { self.enough = true; }

    /// Whether the reader was done, or found an error, before the end of the file.
    pub(crate) fn before_end<T>(&self, read: &Result<T, Error>) -> bool { self.enough || read.is_err() && self.in_line }

    /// One of the same way for another file.
    pub(crate) fn another(&self) -> Self { Self { lenient: self.lenient, ..Self::default() } }

    /// One of the same way for a part of the file that starts at a line.
    pub(crate) fn part_from(&self, line: usize) -> Self { Self { before: self.before + line - 1, ..self.another() } }

    pub(crate) fn before(&self) -> usize { self.before }

    pub(crate) fn append(&mut self, other: Self) { self.ends |= other.ends; self.problems.extend(other.problems); }

    /// Takes the problems of a part of the file that starts at a line.
    pub(crate) fn within(&mut self, part: Self, line: usize) { self.problems.extend(part.problems.into_iter().map(|p| Problem { line: p.line + line as u32 - 1, ..p })); }

    /// Takes the problems of a file, with its name before them.
    pub(crate) fn take(&mut self, other: Self, name: &str) {
        self.ends |= other.ends;
        self.problems.extend(other.problems.into_iter().map(|p| Problem { what: format!("{name}: {}", p.what).into(), ..p }));
    }

    /// The problem that ended the reading, in brackets after a blank; empty if it is not one of those that are noted.
    pub(crate) fn why(&self) -> String { self.problems.last().filter(|_| !self.lenient || self.refused).map_or(String::new(), |p| format!(" ({})", p.what)) }
}

/// The reading ends: at the last problem of the [`Reading`], or because Orekit refuses the file too.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Noted;
