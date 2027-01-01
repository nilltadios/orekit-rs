//! Polynomials as they are printed in the IERS conventions.
use crate::errors::Error;
use crate::math::fast;

/// Largest power that is accepted; Orekit makes room for any that a file names, until its memory ends.
const LARGEST: i32 = 10_000_000;

/// What the coefficients without a unit of their own are given in. Those with a degree sign or a sign for arc seconds do not depend on it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PolynomialUnit { Radians, Degrees, ArcSeconds, MilliArcSeconds, MicroArcSeconds, None }

impl PolynomialUnit {
    /// Radians in one of this unit.
    pub fn factor(self) -> f64 {
        match self {
            Self::Radians | Self::None => 1.0,
            Self::Degrees => fast::to_radians(1.0),
            Self::ArcSeconds => fast::to_radians(1.0 / 3600.0),
            Self::MilliArcSeconds => fast::to_radians(1.0 / 3_600_000.0),
            Self::MicroArcSeconds => fast::to_radians(1.0 / 3_600_000_000.0),
        }
    }
}

/// How to read a polynomial like `125.04455501° − 6962890.5431″t + 7.4722″t² + 0.007702″t^3`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Polynomial { pub variable: char, pub unit: PolynomialUnit }

impl Polynomial {
    /// The coefficients by increasing power, up to the first text that is no term; `None` if there is not a single one. The last of several terms with the same power counts.
    /// An error for numbers that cannot be read, such as a lone point.
    pub fn read(&self, text: &str) -> Result<Option<Vec<f64>>, Error> {
        let mut rest = text;
        let mut terms = Vec::new();
        while let Some((coefficient, power, after)) = self.term(rest)? { terms.push((coefficient, power)); rest = after; }
        let Some(degree) = terms.iter().map(|t| t.1).max().filter(|&d| d >= 0) else { return Ok(None) };
        if degree > LARGEST || terms.iter().any(|t| t.1 < 0) { return Err(Error::unchecked(format!("cannot read the powers of {text}"))); }
        let mut all = vec![0.0; degree as usize + 1];
        for (coefficient, power) in terms { all[power as usize] = coefficient; }
        Ok(Some(all))
    }

    /// The first term with its power, and what comes after it.
    fn term<'t>(&self, text: &'t str) -> Result<Option<(f64, i32, &'t str)>, Error> {
        let text = blanks(text);
        let (sign, text) = match (one_of(text, &["-", "\u{2212}"]), text.strip_prefix('+')) { (Some(after), _) => (-1.0, after), (_, Some(after)) => (1.0, after), _ => (1.0, text) };
        let text = blanks(text);
        let Some((number, unit, after)) = coefficient(text) else { return Ok(None) };
        let value: f64 = number.parse().map_err(|_| Error::unchecked(format!("cannot read the number {number}")))?;
        let (power, after) = self.power(blanks(after));
        Ok(Some((sign * (value * unit.unwrap_or(self.unit).factor()), power, after)))
    }

    fn power<'t>(&self, text: &'t str) -> (i32, &'t str) {
        let sign = one_of(text, &["*", "×"]).unwrap_or(text);
        let Some(after) = blanks(sign).strip_prefix(self.variable) else { return (0, text) };
        let (caret, after) = after.strip_prefix('^').map_or((false, after), |after| (true, after));
        let digit = |c: char| if caret { c.to_digit(10) } else { "⁰¹²³⁴⁵⁶⁷⁸⁹".chars().position(|s| s == c).map(|d| d as u32) };
        let end = after.find(|c| digit(c).is_none()).unwrap_or(after.len());
        if end == 0 { return (1, after); }
        (after[..end].chars().filter_map(digit).fold(0i32, |all, d| all.wrapping_mul(10).wrapping_add(d as i32)), &after[end..])
    }
}

/// The digits of a coefficient, with its unit if it has one: after it, or before its point as in `1''.39667721`.
fn coefficient(text: &str) -> Option<(String, Option<PolynomialUnit>, &str)> {
    let (whole, after) = digits(text);
    if !whole.is_empty() && let Some((unit, after)) = unit(after) && let Some((part, after)) = fraction(after) { return Some((format!("{whole}{part}"), Some(unit), after)); }
    let (part, after) = match fraction(after) { Some(found) => found, None if whole.is_empty() => return None, None => ("", after) };
    let (unit, after) = unit(after).map_or((None, after), |(unit, after)| (Some(unit), after));
    Some((format!("{whole}{part}"), unit, after))
}

/// A point with digits, perhaps none, and an exponent if it is complete.
fn fraction(text: &str) -> Option<(&str, &str)> {
    let after = digits(text.strip_prefix('.')?).1;
    let exponent = after.strip_prefix(['e', 'E']).map(|e| digits(e.strip_prefix(['-', '+', '\u{2212}']).unwrap_or(e))).filter(|e| !e.0.is_empty());
    let after = exponent.map_or(after, |e| e.1);
    Some((&text[..text.len() - after.len()], after))
}

fn unit(text: &str) -> Option<(PolynomialUnit, &str)> {
    one_of(text, &["°", "◦"]).map(|after| (PolynomialUnit::Degrees, after)).or_else(|| one_of(text, &["″", "''", "\""]).map(|after| (PolynomialUnit::ArcSeconds, after)))
}

fn digits(text: &str) -> (&str, &str) { text.split_at(text.find(|c: char| !c.is_ascii_digit()).unwrap_or(text.len())) }

fn one_of<'t>(text: &'t str, all: &[&str]) -> Option<&'t str> { all.iter().find_map(|&s| text.strip_prefix(s)) }

/// What Java's `\p{Space}` stands for.
pub(super) fn is_blank(c: char) -> bool { matches!(c, ' ' | '\t'..='\r') }

pub(super) fn blanks(text: &str) -> &str { text.trim_start_matches(is_blank) }
