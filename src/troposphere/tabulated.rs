//! Delay from a table by altitude and elevation.
use super::{at_most, Delay};
use crate::ellipsoid::Geodetic;
use crate::errors::{Error, Hipparchus, Part};
use crate::math::fast::to_radians;
use crate::math::gradient::Real;
use crate::math::rising;
use crate::math::scalar::Scalar;
use std::array::from_fn;
use std::f64::consts::{FRAC_PI_2, PI};

/// What Hipparchus wants of a table, whose first row has so many values.
fn check(altitudes: &[f64], elevations: &[f64], row: usize) -> Result<(), Error> {
    if altitudes.is_empty() { return Err(Error::unchecked("a table without altitudes")); }
    if elevations.is_empty() { return Err(Hipparchus::NoData.into()); }
    rising(altitudes)?;
    rising(elevations)?;
    if row == 0 { return Err(Hipparchus::NoData.into()); }
    if altitudes.len() < 5 || elevations.len() < 5 || row < 5 { return Err(Hipparchus::InsufficientData.into()); }
    if elevations.len() != row { return Err(Error::new(Hipparchus::DimensionsMismatch, [elevations.len().into(), row.into()])); }
    Ok(())
}

/// Altitudes (m), elevations (rad), and delays by altitude, then elevation. At least 5 of each.
#[derive(Clone, Debug)]
pub struct Table { altitudes: Vec<f64>, elevations: Vec<f64>, delays: Vec<f64> }

impl Table {
    /// Of at least 5 altitudes and 5 elevations, both rising.
    pub fn new(altitudes: Vec<f64>, elevations: Vec<f64>, delays: Vec<f64>) -> Result<Self, Error> {
        let row = delays.len() / altitudes.len().max(1);
        check(&altitudes, &elevations, row)?;
        if delays.len() != altitudes.len() * row { return Err(Error::refused("rows of delays that are not of one length")); }
        Ok(Self { altitudes, elevations, delays })
    }

    /// Reads a table: after a line with the word `Table`, a line of elevations in degrees; then lines with an altitude and the delays.
    pub fn parse(text: &str) -> Result<Self, Error> {
        let (mut altitudes, mut elevations, mut rows) = (Vec::new(), Vec::new(), Vec::<Vec<f64>>::new());
        let mut header = false;
        // a line ends with its break; the reference also counts a lone carriage return
        for line in text.split(['\n', '\r']) {
            let mut first = true;
            for token in tokens(line) {
                match token {
                    Token::Number(x) => {
                        if header { elevations.push(x); } else if first { altitudes.push(x); rows.push(Vec::new()); } else if let Some(row) = rows.last_mut() { row.push(x); }
                        first = false;
                    }
                    Token::Word(w) => header |= w.starts_with("Table"),
                }
            }
            if !elevations.is_empty() { header = false; }
        }
        elevations.iter_mut().for_each(|e| *e = to_radians(*e));
        check(&altitudes, &elevations, rows.first().map_or(0, Vec::len))?;
        // in all rows but the first, values beyond the last elevation mean nothing
        for r in &mut rows {
            if r.len() < elevations.len() { return Err(Error::refused("a row with fewer delays than there are elevations")); }
            r.truncate(elevations.len());
        }
        Ok(Self { altitudes, elevations, delays: rows.concat() })
    }

    /// All of the delay is given as hydrostatic. Altitudes are held between 0 and 5000 m; NaN outside the table.
    pub fn delay(&self, point: &Geodetic, elevation: f64) -> Delay {
        // without the sign of a zero, which counts in the search
        let h = point.altitude.clamp(0.0, 5000.0) + 0.0;
        let e = elevation.clamp(0.0, PI) + 0.0;
        let e = if e > 0.5 * PI { PI - e } else { e };
        Delay { zenith: [self.at(h, FRAC_PI_2), 0.0], slant: [self.at(h, e), 0.0] }
    }

    /// The delay at zenith with derivatives by the altitude. An error outside the table, also if it does not reach the zenith.
    pub(super) fn field_zenith<T: Scalar>(&self, altitude: T) -> Result<T, Error> { self.field_at(held(altitude), T::from(FRAC_PI_2), |x| x) }

    /// The delay along the line of sight; see [`Self::field_at`]. An error outside the table.
    pub(super) fn field_slant<T: Scalar, U: Scalar>(&self, altitude: T, elevation: U, lift: impl Fn(T) -> U) -> Result<U, Error> {
        let e = if elevation.value() < 0.0 { U::ZERO } else { elevation.at_most(PI) };
        self.field_at(held(altitude), if e.value() > 0.5 * PI { -e + U::from(PI) } else { e }, lift)
    }

    /// By Akima's splines through 5 times 5 points.
    fn at(&self, x: f64, y: f64) -> f64 {
        let (Some(i), Some(j)) = (first(&self.altitudes, x), first(&self.elevations, y)) else { return f64::NAN };
        value(akima(self.elevations_from(j), from_fn(|k| value(self.at_elevation(i, j + k, x), x)), y), y)
    }

    fn elevations_from(&self, j: usize) -> [f64; 5] { from_fn(|n| self.elevations[j + n]) }

    /// The polynomial of the altitude around `x` for an elevation in the table, through 5 points from altitude `i` on.
    fn at_elevation(&self, i: usize, j: usize, x: f64) -> ([f64; 4], f64) {
        akima(from_fn(|n| self.altitudes[i + n]), from_fn(|n| self.delays[(i + n) * self.elevations.len() + j]), x)
    }

    /// The delay at an altitude and an elevation with derivatives, which may be of two kinds: `lift` turns the numbers of the place into those of the elevation.
    fn field_at<T: Scalar, U: Scalar>(&self, x: T, y: U, lift: impl Fn(T) -> U) -> Result<U, Error> {
        let within = |points: &[f64], v: f64| first(points, v).ok_or_else(|| Error::new(Hipparchus::OutOfRangeSimple, [v, points[0], points[points.len() - 1]].map(Part::from)));
        let (i, j) = (within(&self.altitudes, x.value())?, within(&self.elevations, y.value())?);
        let across = |k: usize| {
            let (piece, start) = self.at_elevation(i, j + k, x.value());
            let t = x - start;
            let used = piece.iter().rposition(|&k| k != 0.0).unwrap_or(0);
            piece[..used].iter().rev().fold(T::from(piece[used]), |sum, &k| sum * t + k)
        };
        let (piece, start) = field_akima(self.elevations_from(j), from_fn(across), y.value());
        let (piece, t) = (piece.map(lift), y - start);
        let used = piece.iter().rposition(|k| !k.is_zero()).unwrap_or(0);
        Ok(piece[..used].iter().rev().fold(piece[used], |sum, &k| t * sum + k))
    }
}

/// An altitude between 0 and 5000 m.
fn held<T: Scalar>(altitude: T) -> T { at_most(if altitude.value() < 0.0 { T::ZERO } else { altitude }, 5000.0) }

/// Of a polynomial, constant first, whose variable counts from `start`.
fn value((k, start): ([f64; 4], f64), v: f64) -> f64 { let t = v - start; ((k[3] * t + k[2]) * t + k[1]) * t + k[0] }

/// Whether `a` comes before `b` in a search in Java, for which a negative zero is smaller than zero.
fn before(a: f64, b: f64) -> bool { a.total_cmp(&b).is_lt() }

/// The first of 5 points around `v`: two before the next one up, or before `v` itself if it is a point.
fn first(points: &[f64], v: f64) -> Option<usize> {
    let n = points.len();
    if v.is_nan() || before(v, points[0]) || before(points[n - 1], v) { return None; }
    Some(points.partition_point(|&p| before(p, v)).saturating_sub(2).min(n - 5))
}

/// The piece around `v` of a spline through 5 points.
fn piece(x: [f64; 5], v: f64) -> usize { x[1..4].iter().filter(|&&k| !before(v, k)).count() }

/// Orekit takes such a weight as 0.
fn tiny(w: f64) -> bool { w <= f64::from_bits(1) }

/// The polynomial around `v` of the spline through 5 points, and from where on.
fn akima(x: [f64; 5], y: [f64; 5], v: f64) -> ([f64; 4], f64) {
    let slope: [f64; 4] = from_fn(|i| (y[i + 1] - y[i]) / (x[i + 1] - x[i]));
    let (above, below) = ((slope[3] - slope[2]).abs(), (slope[1] - slope[0]).abs());
    let middle = if tiny(above) && tiny(below) {
        ((x[3] - x[2]) * slope[1] + (x[2] - x[1]) * slope[2]) / (x[3] - x[1])
    } else { (above * slope[1] + below * slope[2]) / (above + below) };
    // derivatives of a parabola through three points
    let parabola = |at: usize, k: usize| {
        let (t, t1, t2) = (x[at] - x[k], x[k + 1] - x[k], x[k + 2] - x[k]);
        let a = (y[k + 2] - y[k] - (t2 / t1 * (y[k + 1] - y[k]))) / (t2 * t2 - t1 * t2);
        let b = (y[k + 1] - y[k] - a * t1 * t1) / t1;
        2.0 * a * t + b
    };
    let d = [parabola(0, 0), parabola(1, 0), middle, parabola(3, 2), parabola(4, 2)];
    let i = piece(x, v);
    let w = x[i + 1] - x[i];
    let rise = y[i + 1] - y[i];
    ([y[i], d[i], (3.0 * rise / w - 2.0 * d[i] - d[i + 1]) / w, (-(2.0 * rise / w) + d[i] + d[i + 1]) / (w * w)], x[i])
}

/// The same with derivatives, for which Orekit rounds in another way.
fn field_akima<T: Scalar>(x: [f64; 5], y: [T; 5], v: f64) -> ([T; 4], f64) {
    let number = |v: f64| T::from(v);
    let slope: [T; 4] = from_fn(|i| (y[i + 1] - y[i]) / number(x[i + 1] - x[i]));
    let (above, below) = (Real::abs(slope[3] - slope[2]), Real::abs(slope[1] - slope[0]));
    let middle = if tiny(above.value()) && tiny(below.value()) {
        (number(x[3] - x[2]) * slope[1] + number(x[2] - x[1]) * slope[2]) / number(x[3] - x[1])
    } else { (above * slope[1] + below * slope[2]) / (above + below) };
    let parabola = |at: usize, k: usize| {
        let (t, t1, t2) = (x[at] - x[k], x[k + 1] - x[k], x[k + 2] - x[k]);
        let a = (y[k + 2] - y[k] - number(t2) / number(t1) * (y[k + 1] - y[k])) / number(t2 * t2 - t1 * t2);
        let b = (y[k + 1] - y[k] - a * number(t1) * number(t1)) / number(t1);
        a * number(t) * 2.0 + b
    };
    let d = [parabola(0, 0), parabola(1, 0), middle, parabola(3, 2), parabola(4, 2)];
    let i = piece(x, v);
    let w = x[i + 1] - x[i];
    let ratio = (y[i + 1] - y[i]) / number(w);
    ([y[i], d[i], (ratio * 3.0 - (d[i] + d[i]) - d[i + 1]) / number(w), (ratio * -2.0 + d[i] + d[i + 1]) / number(w * w)], x[i])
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
