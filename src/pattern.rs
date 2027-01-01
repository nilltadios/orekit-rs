//! Patterns for lines of files. They match like the regular expressions of Orekit, also where numbers are not separated: each part takes as much as it can, and gives back
//! what the parts after it need.
use Part::*;

#[derive(Clone, Copy)]
pub(crate) enum Part {
    /// At least so many blanks or tabs.
    Blanks(usize),
    /// These characters.
    Text(&'static str),
    /// The same, or nothing.
    Maybe(&'static str),
    /// The rest are values, which are given back. A number with a sign or not.
    Whole,
    /// A number, maybe with a sign, a point and an exponent.
    Real,
    /// Digits, at least and at most so many.
    Digits(usize, usize),
    /// Letters, at least and at most so many.
    Letters(usize, usize),
    /// Digits and blanks.
    Spaced,
    /// One of these words.
    Word(&'static [&'static str]),
    /// Four digits, or else four blanks.
    Year,
}

/// The parts after a number need no more of its end than one character each.
const MOST_BACK: usize = 24;

/// The values in a line, or nothing if it does not match as a whole.
pub(crate) fn matched<'a>(pattern: &[Part], line: &'a str) -> Option<Vec<&'a str>> {
    // most lines of a file do not match, and most of them already in their first characters
    let mut search = Search { pattern, line: line.as_bytes(), failed: Vec::new(), ends: Vec::with_capacity(pattern.len()) };
    if !search.from(0, 0) { return None; }
    let (mut at, mut values) = (0, Vec::new());
    for (part, &end) in pattern.iter().zip(&search.ends) {
        if !matches!(part, Blanks(_) | Text(_) | Maybe(_)) { values.push(line.get(at..end)?); }
        at = end;
    }
    Some(values)
}

/// Whether two numbers follow each other without a blank, so that where the first one ends is a guess.
pub(crate) fn glued(values: &[&str]) -> bool { values.windows(2).any(|w| w[0].as_bytes().as_ptr_range().end == w[1].as_ptr() && w[0].ends_with(|c: char| c.is_ascii_digit() || c == '.')) }

struct Search<'p, 'l> { pattern: &'p [Part], line: &'l [u8], failed: Vec<(usize, usize)>, ends: Vec<usize> }

impl Search<'_, '_> {
    /// Matches the parts from number `k` on, starting at a place in the line.
    fn from(&mut self, k: usize, at: usize) -> bool {
        let Some(part) = self.pattern.get(k) else { return at == self.line.len() };
        if self.failed.contains(&(k, at)) { return false; }
        let rest = &self.line[at..];
        let (longest, least) = match part {
            Blanks(least) => (count(rest, blank), *least),
            Maybe(text) => (if rest.starts_with(text.as_bytes()) { text.len() } else { 0 }, 0),
            Text(text) => (if rest.starts_with(text.as_bytes()) { text.len() } else { 0 }, text.len()),
            Whole => { let sign = sign(rest); (sign + digits(&rest[sign..]), sign + 1) }
            Real => (real(rest), 1),
            Digits(least, most) => (digits(rest).min(*most), *least),
            Letters(least, most) => (count(rest, |b| b.is_ascii_alphabetic()).min(*most), *least),
            Spaced => (count(rest, |b| b == b' ' || b.is_ascii_digit()), 1),
            Word(words) => { let n = words.iter().find(|w| rest.starts_with(w.as_bytes())).map_or(0, |w| w.len()); (n, n.max(1)) }
            Year => (if digits(rest) >= 4 || rest.starts_with(b"    ") { 4 } else { 0 }, 4),
        };
        for n in (least..=longest).rev().take(MOST_BACK) {
            if matches!(part, Real) && real(&rest[..n]) != n { continue; }
            self.ends.push(at + n);
            if self.from(k + 1, at + n) { return true; }
            self.ends.pop();
        }
        self.failed.push((k, at));
        false
    }
}

pub(crate) fn blank(b: u8) -> bool { b == b' ' || b == b'\t' }

fn count(text: &[u8], is: impl Fn(u8) -> bool) -> usize { text.iter().position(|&b| !is(b)).unwrap_or(text.len()) }

fn digits(text: &[u8]) -> usize { count(text, |b| b.is_ascii_digit()) }

fn sign(text: &[u8]) -> usize { matches!(text.first(), Some(b'+' | b'-')) as usize }

/// Length of the number at the start of a text, 0 if there is none.
fn real(text: &[u8]) -> usize {
    let mut at = sign(text);
    let whole = digits(&text[at..]);
    at += whole;
    let part = if text.get(at) == Some(&b'.') { digits(&text[at + 1..]) + 1 } else { 0 };
    if whole == 0 && part < 2 { return 0; }
    at += part;
    if matches!(text.get(at), Some(b'e' | b'E')) {
        let start = at + 1 + sign(&text[at + 1..]);
        let power = digits(&text[start..]);
        if power > 0 { return start + power; }
    }
    at
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn numbers_share_the_digits_of_a_run() {
        let date = [Blanks(1), Whole, Blanks(0), Whole, Blanks(0), Whole, Blanks(1), Digits(5, 5), Blanks(0)];
        let read = |line| matched(&date, line);
        assert_eq!(read(" 17 12 31 58118").unwrap(), ["17", "12", "31", "58118"]);
        assert_eq!(read(" 171231 58118 ").unwrap(), ["1712", "3", "1", "58118"]);
        assert_eq!(read("\t17-12+31\t58118").unwrap(), ["17", "-12", "+31", "58118"]);
        for line in ["17 12 31 58118", " 17 12 31 5811", " 1 7 12 31 58118", " 17 58118", " 17 + 1 58118", " 17 12 31 58118 x", ""] { assert_eq!(read(line), None, "{line}"); }
        let reals = [Real, Blanks(0), Real, Blanks(0), Real];
        assert_eq!(matched(&reals, "1.2.3-4.e5").unwrap(), ["1.2", ".3", "-4.e5"]);
        assert_eq!(matched(&reals, "1.25").unwrap(), ["1.", "2", "5"]);
        assert_eq!(matched(&reals, ".5e"), None);
        assert_eq!(matched(&[Blanks(0), Year, Blanks(1), Word(&["Jan", "Jul"]), Blanks(1), Spaced], "       Jul  1 ").unwrap(), ["    ", "Jul", "1 "]);
    }

    #[test]
    fn long_lines_end_soon() {
        let pattern: Vec<Part> = (0..12).flat_map(|_| [Blanks(0), Real]).collect();
        for c in ["1", " ", "1 ", "1.", "+1", "e", "1e"] { assert_eq!(matched(&pattern, &(c.repeat(500_000) + "x")), None); }
    }

    #[test]
    fn numbers_without_a_blank_between_them() {
        let line = "1.2.3 4x5 6.7";
        assert_eq!([(0, 3, 5), (0, 2, 3), (6, 7, 9), (6, 8, 9)].map(|(a, b, c)| glued(&[&line[a..b], &line[b..c]])), [true, true, true, false]);
        assert!(!glued(&[&line[0..5], &line[6..7]]));
        assert_eq!([&b"1e5"[..], b"1e", b"1e+", b"1", b".", b"-.5E-2x"].map(real), [3, 1, 1, 1, 0, 6]);
    }
}
