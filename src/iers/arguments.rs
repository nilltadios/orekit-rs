//! The fundamental arguments of the nutation.
use super::polynomial::{blanks, Polynomial, PolynomialUnit};
use crate::frames::Conventions;
use crate::frames::poisson::{polynomial_rate, Arguments};
use crate::frames::sidereal;
use crate::math::scalar::Scalar;
use crate::time::{Epoch, FieldEpoch};
use std::f64::consts::PI;

/// Names of the arguments: those of the Moon and the Sun, then those of the planets.
const NAMES: [&str; 14] = ["l", "l'", "F", "D", "Ω", "LMe", "LVe", "LE", "LMa", "LJ", "LSa", "LU", "LNe", "pA"];

/// Polynomials in Julian centuries of TT since J2000 for the mean anomalies of the Moon and the Sun, `F`, `D`, the node of the Moon, the longitudes of the planets and the
/// general precession.
#[derive(Clone, Debug, PartialEq)]
pub struct NutationArguments { pub coefficients: [Vec<f64>; 14] }

/// Fundamental arguments (rad) and their rates (rad/s) at a date with derivatives, in the order of [`Arguments`], and the Julian centuries since J2000.
#[derive(Clone, Debug, PartialEq)]
pub struct FieldArguments<T> { pub tc: T, pub angle: [T; 15], pub rate: [T; 15] }

impl NutationArguments {
    /// Reads a file with lines such as `F5 ≡ Ω = 125.04455501° − 6962890.5431″t + 7.4722″t²`; other lines are skipped, and the last of several lines for an argument counts.
    /// The planets may all be left out, as in the conventions of 1996: then their arguments are zero.
    pub fn read(text: &str) -> Result<Self, String> {
        let mut found: [Option<Vec<f64>>; 14] = Default::default();
        for (i, line) in lines(text).enumerate() {
            let Some((name, definition)) = definition(line) else { continue };
            let polynomial = Polynomial { variable: 't', unit: PolynomialUnit::None }.read(definition).and_then(|p| p.ok_or_else(|| "there is no polynomial".into())).map_err(|e| format!("line {}: {e}", i + 1))?;
            // several names one after the other mean nothing
            if let Some(k) = NAMES.iter().position(|&n| n == name) { found[k] = Some(polynomial); }
        }
        if found[5].is_none() { found[5..].fill(Some(vec![0.0])); }
        if let Some(k) = found.iter().position(Option::is_none) { return Err(format!("there is no polynomial for the argument {}", NAMES[k])); }
        Ok(Self { coefficients: found.map(Option::unwrap_or_default) })
    }

    /// The arguments and their rates, without sidereal time: for that there is NaN.
    pub fn at(&self, date: Epoch) -> Arguments {
        let coefficients = self.coefficients.each_ref().map(Vec::as_slice);
        let mut all = Arguments::of(&coefficients, date);
        for (rate, c) in all.rate[1..].iter_mut().zip(coefficients) { *rate = polynomial_rate(c, all.tc); }
        (all.angle[0], all.rate[0]) = (f64::NAN, f64::NAN);
        all
    }

    /// The same with the mean sidereal time of the conventions, given UT1-TAI in seconds.
    pub fn with_sidereal_time(&self, conventions: Conventions, date: Epoch, ut1_tai: f64) -> Arguments {
        let sidereal = Arguments::sidereal(conventions, date, ut1_tai);
        let mut all = self.at(date);
        (all.angle[0], all.rate[0]) = (sidereal.angle[0], sidereal.rate[0]);
        all
    }

    /// The arguments at a date with derivatives. The mean sidereal time needs conventions and UT1-TAI in seconds, which has no derivatives here, as in Orekit; without them it is NaN.
    pub fn at_date<T: Scalar>(&self, date: &FieldEpoch<T>, sidereal: Option<(Conventions, f64)>) -> FieldArguments<T> {
        let tc = sidereal::centuries(date);
        let first = sidereal.map_or([T::ZERO + f64::NAN; 2], |(c, ut1_tai)| [c.sidereal_time_at(date, ut1_tai) + T::from(PI), c.sidereal_rate_at(date, ut1_tai)]);
        let all = |first: T, f: fn(&[f64], T) -> T| std::array::from_fn(|k| if k == 0 { first } else { f(&self.coefficients[k - 1], tc) });
        FieldArguments { tc, angle: all(first[0], sidereal::polynomial), rate: all(first[1], sidereal::polynomial_rate) }
    }
}

/// The names before and the text after the sign of equality, in a line that defines an argument.
fn definition(line: &str) -> Option<(&str, &str)> {
    let number = blanks(line).strip_prefix('F')?;
    let after = number.trim_start_matches(|c: char| c.is_ascii_digit());
    if after.len() == number.len() { return None; }
    let names = blanks(blanks(after).strip_prefix('≡')?);
    let mut rest = names;
    // the longest first, so that a name that begins another one does not hide it
    while let Some(after) = ["l'", "l", "F", "D", "Ω", "LMe", "LMa", "LVe", "LE", "LJ", "LSa", "LU", "LNe", "pA"].iter().find_map(|&n| rest.strip_prefix(n)) { rest = after; }
    let name = &names[..names.len() - rest.len()];
    if name.is_empty() { return None; }
    Some((name, blanks(blanks(rest).strip_prefix('=')?)))
}

/// Lines as Java reads them, which may also end with a carriage return alone.
pub(super) fn lines(text: &str) -> impl Iterator<Item = &str> {
    let mut rest = Some(text).filter(|t| !t.is_empty());
    std::iter::from_fn(move || {
        let text = rest?;
        let Some(end) = text.find(['\n', '\r']) else { rest = None; return Some(text) };
        let after = &text[end..];
        rest = Some(after.strip_prefix("\r\n").unwrap_or(&after[1..])).filter(|t| !t.is_empty());
        Some(&text[..end])
    })
}
