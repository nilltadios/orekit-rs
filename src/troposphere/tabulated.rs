//! Delay from a table by altitude and elevation.
use super::{over, Delay, G};
use crate::ellipsoid::Geodetic;
use crate::math::fast::to_radians;
use crate::math::gradient::Real;
use std::array::from_fn;
use std::f64::consts::{FRAC_PI_2, PI};

/// Altitudes (m), elevations (rad), and delays by altitude, then elevation. At least 5 of each.
#[derive(Clone, Debug)]
pub struct Table { altitudes: Vec<f64>, elevations: Vec<f64>, delays: Vec<f64> }

impl Table {
    /// `None` unless there are at least 5 altitudes and 5 elevations, both rising.
    pub fn new(altitudes: Vec<f64>, elevations: Vec<f64>, delays: Vec<f64>) -> Option<Self> {
        let rising = |x: &[f64]| x.len() >= 5 && x.windows(2).all(|w| w[0] < w[1]);
        (rising(&altitudes) && rising(&elevations) && delays.len() == altitudes.len() * elevations.len()).then_some(Self { altitudes, elevations, delays })
    }

    /// Reads a table: after a line with the word `Table`, a line of elevations in degrees; then lines with an altitude and the delays.
    pub fn parse(text: &str) -> Option<Self> {
        let (mut altitudes, mut elevations, mut rows) = (Vec::new(), Vec::new(), Vec::<Vec<f64>>::new());
        let mut header = false;
        // a line ends with its break; the reference also counts a lone carriage return
        for line in text.split(['\n', '\r']) {
            let mut first = true;
            for token in tokens(line) {
                match token {
                    Token::Number(x) => {
                        if header { elevations.push(x); } else if first { altitudes.push(x); rows.push(Vec::new()); } else { rows.last_mut()?.push(x); }
                        first = false;
                    }
                    Token::Word(w) => header |= w.starts_with("Table"),
                }
            }
            if !elevations.is_empty() { header = false; }
        }
        // in all rows but the first, values beyond the last elevation mean nothing
        if rows.first()?.len() != elevations.len() { return None; }
        for r in &mut rows {
            if r.len() < elevations.len() { return None; }
            r.truncate(elevations.len());
        }
        elevations.iter_mut().for_each(|e| *e = to_radians(*e));
        Self::new(altitudes, elevations, rows.concat())
    }

    /// All of the delay is given as hydrostatic. Altitudes are held between 0 and 5000 m; NaN outside the table.
    pub fn delay(&self, point: &Geodetic, elevation: f64) -> Delay {
        let h = point.altitude.clamp(0.0, 5000.0);
        let e = elevation.clamp(0.0, PI);
        let e = if e > 0.5 * PI { PI - e } else { e };
        Delay { zenith: [self.at(h, FRAC_PI_2), 0.0], slant: [self.at(h, e), 0.0] }
    }

    /// The same delay along the line of sight with its derivatives, which come from the elevation. As in Orekit, NaN for a table that does not reach the zenith.
    pub(super) fn with_derivatives(&self, point: &Geodetic, elevation: G) -> G {
        let h = point.altitude.clamp(0.0, 5000.0);
        let number = <G as Real>::constant;
        if self.elevations[self.elevations.len() - 1] < FRAC_PI_2 { return number(f64::NAN); }
        let e = if elevation.v < 0.0 { number(0.0) } else if elevation.v > PI { number(PI) } else { elevation };
        let e = if e.v > 0.5 * PI { -e + PI } else { e };
        let Some((k, start)) = self.piece::<true>(h, e.v) else { return number(f64::NAN) };
        let t = e - start;
        ((t * k[3] + k[2]) * t + k[1]) * t + k[0]
    }

    /// Delay at zenith, rounded as Orekit does next to numbers with derivatives.
    pub(super) fn differentiable_zenith(&self, point: &Geodetic) -> f64 {
        self.piece::<true>(point.altitude.clamp(0.0, 5000.0), FRAC_PI_2).map_or(f64::NAN, |piece| value(piece, FRAC_PI_2))
    }

    fn at(&self, x: f64, y: f64) -> f64 { self.piece::<false>(x, y).map_or(f64::NAN, |piece| value(piece, y)) }

    /// The polynomial of the elevation for an altitude, of Akima's splines through 5 times 5 points, and from where on. With `D`, rounded as Orekit does next to numbers with derivatives.
    fn piece<const D: bool>(&self, x: f64, y: f64) -> Option<([f64; 4], f64)> {
        let (i, j) = (first(&self.altitudes, x)?, first(&self.elevations, y)?);
        let across = |k: usize| value(akima::<false>(from_fn(|n| self.altitudes[i + n]), from_fn(|n| self.delays[(i + n) * self.elevations.len() + j + k]), x), x);
        Some(akima::<D>(from_fn(|n| self.elevations[j + n]), from_fn(across), y))
    }
}

/// Of a polynomial, constant first, whose variable counts from `start`.
fn value((k, start): ([f64; 4], f64), v: f64) -> f64 { let t = v - start; ((k[3] * t + k[2]) * t + k[1]) * t + k[0] }

/// The first of 5 points around `v`: two before the next one up, or before `v` itself if it is a point.
fn first(points: &[f64], v: f64) -> Option<usize> {
    let n = points.len();
    if !(v >= points[0] && v <= points[n - 1]) { return None; }
    Some(points.partition_point(|&p| p < v).saturating_sub(2).min(n - 5))
}

/// The polynomial around `v` of the spline through 5 points, and from where on.
fn akima<const D: bool>(x: [f64; 5], y: [f64; 5], v: f64) -> ([f64; 4], f64) {
    let divide = |a: f64, b: f64| if D { over(a, b) } else { a / b };
    let slope: [f64; 4] = from_fn(|i| divide(y[i + 1] - y[i], x[i + 1] - x[i]));
    let (above, below) = ((slope[3] - slope[2]).abs(), (slope[1] - slope[0]).abs());
    let tiny = |w: f64| w <= f64::from_bits(1);
    let middle = if tiny(above) && tiny(below) {
        divide((x[3] - x[2]) * slope[1] + (x[2] - x[1]) * slope[2], x[3] - x[1])
    } else { divide(above * slope[1] + below * slope[2], above + below) };
    // derivatives of a parabola through three points
    let parabola = |at: usize, k: usize| {
        let (t, t1, t2) = (x[at] - x[k], x[k + 1] - x[k], x[k + 2] - x[k]);
        let a = divide(y[k + 2] - y[k] - (divide(t2, t1) * (y[k + 1] - y[k])), t2 * t2 - t1 * t2);
        let b = divide(y[k + 1] - y[k] - a * t1 * t1, t1);
        2.0 * a * t + b
    };
    let d = [parabola(0, 0), parabola(1, 0), middle, parabola(3, 2), parabola(4, 2)];
    let i = x[1..4].iter().filter(|&&k| k <= v).count();
    let w = x[i + 1] - x[i];
    let rise = y[i + 1] - y[i];
    let [thrice, twice] = [3.0, 2.0].map(|k| if D { over(rise, w) * k } else { k * rise / w });
    ([y[i], d[i], divide(thrice - 2.0 * d[i] - d[i + 1], w), divide(-twice + d[i] + d[i + 1], w * w)], x[i])
}

enum Token<'a> { Number(f64), Word(&'a str) }

/// Numbers and words of a line as Java's `StreamTokenizer` finds them: `/` and `#` start comments, and a number is a sign, digits and one point.
fn tokens(line: &str) -> impl Iterator<Item = Token<'_>> {
    let digit = |c: char| c.is_ascii_digit() || c == '.' || c == '-';
    let letter = |c: char| c.is_ascii_alphabetic() || c >= '\u{a0}';
    let mut rest = line;
    std::iter::from_fn(move || loop {
        let c = rest.chars().next()?;
        if c == '/' || c == '#' { return None; }
        if letter(c) {
            let end = rest.find(|c| !letter(c) && !digit(c)).unwrap_or(rest.len());
            let (word, after) = rest.split_at(end);
            rest = after;
            return Some(Token::Word(word));
        }
        if c == '"' || c == '\'' {
            rest = rest[1..].split_once(c).map_or("", |(_, after)| after);
            continue;
        }
        let unsigned = rest.strip_prefix('-').unwrap_or(rest);
        if unsigned.starts_with(|c: char| c.is_ascii_digit() || c == '.') {
            let mut point = false;
            let end = unsigned.find(|c: char| !(c.is_ascii_digit() || c == '.' && !std::mem::replace(&mut point, true))).unwrap_or(unsigned.len());
            let (number, after) = unsigned.split_at(end);
            let value = decimal(number);
            let value = if unsigned.len() < rest.len() { -value } else { value };
            rest = after;
            return Some(Token::Number(value));
        }
        rest = &rest[c.len_utf8()..];
    })
}

/// Digits added one by one and divided once, which is not always the closest number.
fn decimal(text: &str) -> f64 {
    let value = text.bytes().filter(u8::is_ascii_digit).fold(0.0, |v, d| v * 10.0 + (d - b'0') as f64);
    let after = text.split_once('.').map_or(0, |(_, after)| after.len());
    value / (0..after).fold(1.0, |d, _| d * 10.0)
}
