//! The Earth's magnetic field: models from WMM and IGRF files, and the field at a point.
use crate::ellipsoid::{Ellipsoid, Geodetic};
use crate::ccsds::Motion;
use crate::errors::{format::plain, Error, Orekit};
use crate::frames::{Chain, FullTransform, StaticTransform};
use crate::math::fast::{asin, atan2, cos, hypot, sin, sin_cos};
use crate::math::second::Second;
use crate::math::{Rotation, Vector3};
use crate::reading::Reading;

/// Spherical harmonics in Schmidt's normalization (nT), for one year.
#[derive(Clone, Debug)]
pub struct Field {
    degree: usize,
    /// For each degree from 1 and order from 0.
    terms: Vec<Term>,
}

#[derive(Clone, Copy, Debug, Default)]
struct Term { g: f64, h: f64, norm: f64, k: f64 }

/// The field at a point: vector (T; north, east and down), inclination and declination (rad), total and horizontal
/// intensity (T).
#[derive(Clone, Copy, Debug, PartialEq)]
#[repr(C)]
pub struct Elements { pub field: Vector3, pub inclination: f64, pub declination: f64, pub total: f64, pub horizontal: f64 }

/// Work space, so that evaluation does not allocate.
#[derive(Clone, Debug, Default)]
pub struct FieldWork { p: Vec<[f64; 2]>, turns: Vec<(f64, f64)> }

/// A model valid from one year to another, with its changes per year.
#[derive(Clone, Debug)]
struct Model {
    name: Box<str>,
    epoch: f64, from: f64, to: f64,
    degree: usize, secular_degree: usize,
    /// g, h and their rates, from degree 1 and order 0.
    terms: Vec<[f64; 4]>,
}

/// The models of a file, by year. Orekit calls them `IGRF` or `WMM`.
#[derive(Clone, Debug)]
pub struct MagneticModels { models: Vec<Model>, pub(crate) kind: &'static str }

const fn index(n: usize, m: usize) -> usize { n * (n + 1) / 2 + m - 1 }

/// How many terms a model of this degree has.
const fn terms(degree: usize) -> usize { degree * (degree + 3) / 2 }

impl MagneticModels {
    /// Reads WMM.COF or IGRF.COF, or a WMM file in its original format.
    pub fn parse(text: &str) -> Result<Self, Error> { Self::read(text, &mut Reading::strict()) }

    /// Reads a file strictly or like Orekit, which takes the words of a file one after the other, whatever they are: where a number should be and is none, the last number before it counts, terms that
    /// are missing are zero, and a term with an order above its degree is another one. An error also for files that Orekit never finishes, because they end within a model.
    pub fn read(text: &str, how: &mut Reading) -> Result<Self, Error> {
        let none = || Error::refused("a file without models of the magnetic field");
        Self::read_any(text, how)?.ok_or_else(none)
    }

    /// The same; nothing for a file without models, after which Orekit looks for another one.
    pub(crate) fn read_any(text: &str, how: &mut Reading) -> Result<Option<Self>, Error> {
        let mut words = Words { rest: text, line: 1, slashes: false, number: 0.0, last: 1, ended: false, name: None };
        let mut models: Vec<Model> = Vec::new();
        // no more terms than the lines can give, or many times what any model has, so that a number cannot ask for all memory
        let mut room = text.len() + 1_000_000;
        while let Some(word) = words.next() {
            let line = words.last;
            let whole = |x: f64| x as i32;
            let (epoch, degree, secular_degree, from, to, name);
            if word == Word::Name {
                name = words.name();
                // a name, the year, three degrees, the first and last years, the range of altitudes, the name again and a number
                epoch = words.number(how)?;
                (degree, secular_degree) = (whole(words.number(how)?), whole(words.number(how)?));
                words.next();
                (from, to) = (words.number(how)?, words.number(how)?);
                words.number(how)?;
                words.number(how)?;
                words.skip(how)?;
            } else {
                if word != Word::Number { how.lost(line, "something that is not a number, for which the last one before it counts")?; }
                epoch = words.number;
                words.slashes = true;
                if words.next() != Some(Word::Name) { how.lost(line, "a model without a name")?; }
                name = words.name();
                let (month, day, year) = (whole(words.number(how)?), whole(words.number(how)?), whole(words.number(how)?));
                if !(1..=12).contains(&month) { return Err(how.stop(Error::unchecked(format!("month {month}")))); }
                if !(1..=31).contains(&day) || !(0..=9999).contains(&year) { how.lost(line, "a date that is not one")?; }
                (degree, secular_degree, from, to) = (12, 12, year_with_decimals(day, month, year), epoch + 5.0);
            }
            if words.last != line { how.lost(line, "a model whose first line ends too early")?; }
            if !(1..=200).contains(&degree) || !(0..=degree).contains(&secular_degree) { how.lost(line, "a degree that no model has")?; }
            let size = usize::try_from(degree).ok().filter(|&n| n < 10_000).map(|n| terms(n) + 1).ok_or_else(|| how.stop(Error::refused(format!("a model of degree {degree}"))))?;
            room = room.checked_sub(size).ok_or_else(|| how.stop(Error::refused(format!("a model of degree {degree}, for which the file is too short"))))?;
            let changing = usize::try_from(secular_degree.wrapping_add(1).wrapping_mul(secular_degree.wrapping_add(2)) / 2).ok().filter(|_| secular_degree.unsigned_abs() < 10_000).ok_or_else(|| how.stop(Error::refused(format!("changes up to degree {secular_degree}"))))?;
            let mut found = vec![[0.0; 4]; size];
            // the term that has to be next
            let mut next = (1, 0);
            loop {
                let here = (words.number(how)?, words.last);
                // the last number of the file stands for all of a term from now on
                let over = words.ended;
                let (n, m) = (whole(here.0), whole(words.number(how)?));
                let v = [words.number(how)?, words.number(how)?, words.number(how)?, words.number(how)?];
                let done = (n, m) == (degree, degree);
                // Orekit goes on for ever
                if over && !done { return Err(Error::refused("a file that ends within a model")); }
                if (n, m) != next { how.lost(here.1, "a term that is not the next one")?; }
                next = if m < n { (n, m.wrapping_add(1)) } else { (n.wrapping_add(1), 0) };
                let beyond = || Error::unchecked(format!("coefficient {n}, {m} of a model of degree {degree}"));
                let i = usize::try_from(n.wrapping_mul(n.wrapping_add(1)).wrapping_div(2).wrapping_add(m)).unwrap_or(usize::MAX);
                let term = found.get_mut(i).ok_or_else(|| how.stop(beyond()))?;
                term[..2].copy_from_slice(&v[..2]);
                // changes beyond their degree do not count
                if n <= secular_degree && m <= secular_degree {
                    if i >= changing { return Err(how.stop(beyond())); }
                    term[2..].copy_from_slice(&v[2..]);
                }
                if word == Word::Name { words.skip(how)?; }
                if words.last != here.1 && !words.ended { how.lost(here.1, "a line that ends too early")?; }
                if done { break; }
            }
            // two lines full of nines
            if word != Word::Name { for _ in 0..2 { if words.next().is_some_and(|w| w != Word::Number || words.number < 1e40) { how.lost(words.last, "a word that is lost after a model")?; } } }
            found.remove(0);
            models.push(Model { name, epoch, from, to, degree: degree as usize, secular_degree: secular_degree.max(0) as usize, terms: found });
        }
        // of several models for one year the last counts
        models.reverse();
        models.sort_by_key(Model::key);
        models.dedup_by_key(|m| m.key());
        let kind = if models.last().is_some_and(|m| m.name.contains("GRF")) { "IGRF" } else { "WMM" };
        Ok((!models.is_empty()).then_some(Self { models, kind }))
    }

    /// The field in some year (with decimals), from the last model before it and its changes, or between two models.
    /// An error if the models do not cover it.
    pub fn at(&self, year: f64) -> Result<Field, Error> {
        let key = (year * 100.0) as i32;
        let next = self.models.partition_point(|m| m.key() <= key);
        let none = || Error::new(Orekit::NonExistentGeomagneticModel, [self.kind.into(), year.into()]);
        let model = &self.models[next.checked_sub(1).ok_or_else(none)?];
        if model.epoch >= year || year.is_nan() { return Field::new(model.degree, |i| [model.terms[i][0], model.terms[i][1]]); }
        let inside = || if year < model.from || year > model.to {
            Err(Error::new(Orekit::OutOfRangeTimeTransform, [(&*model.name).into(), plain(model.epoch).into(), year.into(), model.from.into(), model.to.into()]))
        } else { Ok(()) };
        if model.secular_degree > 0 {
            inside()?;
            let dt = year - model.epoch;
            let changing = terms(model.secular_degree);
            return Field::new(model.degree, |i| { let [g, h, dg, dh] = model.terms[i]; if i < changing { [g + dt * dg, h + dt * dh] } else { [g, h] } });
        }
        let other = self.models.get(next).ok_or_else(none)?;
        inside()?;
        let factor = (year - model.epoch) / (other.epoch - model.epoch);
        // terms that only one model has count as 0 in the other
        let term = |m: &Model, i: usize| m.terms.get(i).map_or([0.0; 2], |t| [t[0], t[1]]);
        Field::new(model.degree.max(other.degree), |i| {
            let (a, b) = (term(model, i), term(other, i));
            [a[0] + factor * (b[0] - a[0]), a[1] + factor * (b[1] - a[1])]
        })
    }
}

impl Model { fn key(&self) -> i32 { (self.epoch * 100.0 + 0.5).floor() as i64 as i32 } }

/// The words of a file, as Java's `StreamTokenizer` finds them.
struct Words<'a> {
    rest: &'a str,
    /// Lines are counted from 1.
    line: usize,
    /// Whether slashes are blanks; they start comments before.
    slashes: bool,
    /// The last number.
    number: f64,
    /// The line of the last word.
    last: usize,
    /// Whether a word was wanted after the last one.
    ended: bool,
    /// The last word if it is a name.
    name: Option<&'a str>,
}

#[derive(Clone, Copy, PartialEq)]
enum Word { Number, Name, Other }

impl<'a> Words<'a> {
    /// The last word as the name of a model; Java writes `null` if it is none.
    fn name(&self) -> Box<str> { self.name.unwrap_or("null").into() }

    fn advance(&mut self, n: usize) {
        let (passed, rest) = self.rest.split_at(n);
        self.line += passed.bytes().filter(|&b| b == b'\n').count() + passed.bytes().enumerate().filter(|&(i, b)| b == b'\r' && self.rest.as_bytes().get(i + 1) != Some(&b'\n')).count();
        self.rest = rest;
    }

    fn next(&mut self) -> Option<Word> {
        let blank = |c: char| c <= ' ' || c == '/' && self.slashes;
        self.advance(self.rest.find(|c| !blank(c)).unwrap_or(self.rest.len()));
        let line_ends = |s: &str| s.find(['\n', '\r']).unwrap_or(s.len());
        self.name = None;
        let Some(first) = self.rest.chars().next() else { self.ended = true; return None };
        self.last = self.line;
        let digits = self.rest.strip_prefix('-').unwrap_or(self.rest);
        if digits.starts_with(|c: char| c == '.' || c.is_ascii_digit()) {
            let (mut value, mut power, mut point, mut n) = (0.0, 0, false, self.rest.len() - digits.len());
            for b in digits.bytes() {
                match b {
                    b'.' if !point => point = true,
                    b'0'..=b'9' => { value = value * 10.0 + f64::from(b - b'0'); power += point as i32; }
                    _ => break,
                }
                n += 1;
            }
            if power > 0 { value /= (1..power).fold(10.0, |d, _| d * 10.0); }
            self.number = if first == '-' { -value } else { value };
            self.advance(n);
            return Some(Word::Number);
        }
        let letter = |c: char| c.is_ascii_alphabetic() || c >= '\u{a0}';
        match first {
            '/' => { self.advance(line_ends(self.rest)); return self.next_line(); }
            '"' | '\'' => {
                let mut escaped = false;
                let end = self.rest[1..].find(|c| { let end = matches!(c, '\n' | '\r') && !escaped || c == first && !escaped; escaped = c == '\\' && !escaped; end });
                let n = end.map_or(self.rest.len(), |i| 1 + i + usize::from(self.rest[1 + i..].starts_with(first)));
                self.name = Some(&self.rest[1..end.map_or(n, |i| 1 + i)]);
                self.advance(n);
                return Some(Word::Other);
            }
            _ => {}
        }
        if letter(first) {
            let n = self.rest.find(|c: char| !letter(c) && !c.is_ascii_digit() && c != '.' && c != '-').unwrap_or(self.rest.len());
            self.name = Some(&self.rest[..n]);
            self.advance(n);
            Some(Word::Name)
        } else {
            self.advance(first.len_utf8());
            Some(Word::Other)
        }
    }

    /// The next word after a comment.
    fn next_line(&mut self) -> Option<Word> {
        // many comments in a row must not fill the stack
        while !self.slashes {
            let start = self.rest.trim_start_matches(|c| c <= ' ');
            if !start.starts_with('/') { break; }
            let comment = self.rest.len() - start.len() + start.find(['\n', '\r']).unwrap_or(start.len());
            self.advance(comment);
        }
        self.next()
    }

    /// The next word as a number: the last one before it if it is none.
    fn number(&mut self, how: &mut Reading) -> Result<f64, Error> {
        if self.next() != Some(Word::Number) { how.lost(self.last, "something that is not a number, for which the last one before it counts")?; }
        Ok(self.number)
    }

    /// Passes the name of a model and a number.
    fn skip(&mut self, how: &mut Reading) -> Result<(), Error> {
        let two = [self.next(), self.next()];
        if two != [Some(Word::Name), Some(Word::Number)] { how.lost(self.last, "a line without the name of its model and a number after it")?; }
        Ok(())
    }
}

/// See [`decimal_year`]; days may be beyond the month.
fn year_with_decimals(day: i32, month: i32, year: i32) -> f64 {
    let leap = (year % 4 == 0 && (year % 100 != 0 || year % 400 == 0)) as i32;
    let in_year = BEFORE[month as usize - 1].wrapping_add(day.wrapping_sub(1)).wrapping_add(if month > 2 { leap } else { 0 });
    year as f64 + in_year as f64 / (365.0 + leap as f64)
}

/// Days of a year before each month.
const BEFORE: [i32; 12] = [0, 31, 59, 90, 120, 151, 181, 212, 243, 273, 304, 334];

/// Year with decimals.
pub fn decimal_year(day: u32, month: u32, year: u32) -> f64 { year_with_decimals(day as i32, month as i32, year as i32) }

impl Field {
    /// `gh(i)` gives the coefficients for each degree from 1 and order from 0.
    fn new(degree: usize, gh: impl Fn(usize) -> [f64; 2]) -> Result<Self, Error> {
        if degree == 0 { return Err(Error::refused("a model of the magnetic field without terms")); }
        let mut terms = vec![Term::default(); terms(degree)];
        let mut zonal = 1.0;
        for n in 1..=degree {
            zonal = zonal * (2 * n - 1) as f64 / n as f64;
            let mut norm = zonal;
            for m in 0..=n {
                if m > 0 { norm *= (((n - m + 1) * if m == 1 { 2 } else { 1 }) as f64 / (n + m) as f64).sqrt(); }
                let i = index(n, m);
                let [g, h] = gh(i);
                let k = if n > 1 && m + 2 <= n { ((n - 1) * (n - 1) - m * m) as f64 / ((2 * n - 1) * (2 * n - 3)) as f64 } else { 0.0 };
                terms[i] = Term { g, h, norm, k };
            }
        }
        Ok(Self { degree, terms })
    }

    /// The field at a point, given above the WGS84 ellipsoid.
    pub fn at(&self, point: &Geodetic, work: &mut FieldWork) -> Elements {
        const A: f64 = 6378137.0;
        const E2: f64 = 0.0066943799901413169961;
        const R: f64 = 6371200.0;
        // geocentric coordinates
        let (s, c) = sin_cos(point.latitude);
        let rc = A / (1.0 - E2 * s * s).sqrt();
        let (xp, zp) = ((rc + point.altitude) * c, (rc * (1.0 - E2) + point.altitude) * s);
        let r = hypot(xp, zp);
        let phi = asin(zp / r);
        work.prepare(self, sin(phi), point.longitude);

        let ratio = R / r;
        let mut power = ratio * ratio;
        let (mut x, mut y, mut z) = (0.0, 0.0, 0.0);
        for n in 1..=self.degree {
            power *= ratio;
            let row = index(n, 0)..=index(n, n);
            for (m, ((t, p), &(s, c))) in self.terms[row.clone()].iter().zip(&work.p[row]).zip(&work.turns).enumerate() {
                let along = t.g * c + t.h * s;
                z -= power * along * (1.0 + n as f64) * (p[0] * t.norm);
                y += power * (t.g * s - t.h * c) * m as f64 * (p[0] * t.norm);
                x -= power * along * (-p[1] * t.norm);
            }
        }
        let cos_phi = cos(phi);
        y = if cos_phi.abs() > 1.0e-10 { y / cos_phi } else { self.east_at_pole(sin(phi), ratio, work.turns[1]) };

        // back to the local vertical
        let (s, c) = sin_cos(phi - point.latitude);
        let field = Vector3::new(x * c - z * s, y, x * s + z * c);
        let horizontal = hypot(field.x, field.y);
        Elements { field: field.scale(NT), inclination: atan2(field.z, horizontal), declination: atan2(field.y, field.x), total: NT * field.norm(), horizontal: NT * horizontal }
    }

    /// The change from an inertial frame to axes with x along what Orekit's `LocalMagneticFieldFrame` takes for the direction of the field, and
    /// z towards its cross product with `reference`. That direction is not the one of the field: its parts towards north, east and down
    /// are used as if they were along x, y and z of the Earth-fixed frame. `to_ground` leads from the inertial frame to that one.
    pub fn axes(&self, position: Vector3, reference: Vector3, to_ground: &StaticTransform, work: &mut FieldWork) -> Rotation {
        let p = to_ground.position(position);
        let place = Geodetic::normalized(p.delta(), p.alpha(), p.norm() - Ellipsoid::WGS84.radius);
        let field = to_ground.inverse().rotation.apply(self.at(&place, work).field);
        Rotation::aligning([field, field.cross(reference)], [Vector3::PLUS_I, Vector3::PLUS_K])
    }

    /// The change from an inertial frame to one that moves along with a satellite, whose axes are those of [`Self::axes`]. As in
    /// Orekit its rate is that of the direction to the center, by the momentum, but only if the acceleration of the satellite is exactly
    /// zero; otherwise the axes stand still.
    pub fn frame(&self, [p, v, a]: [Vector3; 3], reference: Vector3, to_ground: &StaticTransform, work: &mut FieldWork) -> FullTransform {
        let rotation = self.axes(p, reference, to_ground, work);
        let turn = if a == Vector3::ZERO { Motion::uniform(rotation, rotation.apply(p.cross(v)).scale(1.0 / p.norm_sq())) } else {
            Motion::of([rotation.q0, rotation.q1, rotation.q2, rotation.q3].map(|q| Second { v: q, d: 0.0, dd: 0.0 }))
        };
        FullTransform { translation: -p, velocity: -v, acceleration: -a, turn }
    }

    fn east_at_pole(&self, sine: f64, ratio: f64, (s, c): (f64, f64)) -> f64 {
        let (mut before, mut p) = (0.0, 1.0);
        let mut power = ratio * ratio;
        let mut y = 0.0;
        for n in 1..=self.degree {
            power *= ratio;
            if n > 1 {
                let k = ((n - 1) * (n - 1) - 1) as f64 / ((2 * n - 1) * (2 * n - 3)) as f64;
                (before, p) = (p, sine * p - k * before);
            } else { before = 1.0; }
            let t = &self.terms[index(n, 1)];
            y += power * (t.g * s - t.h * c) * p * t.norm;
        }
        y
    }
}

/// One nanotesla.
const NT: f64 = 1.0e-9;

impl FieldWork {
    /// Legendre functions and their derivatives, not normalized, and multiples of the longitude.
    fn prepare(&mut self, field: &Field, x: f64, longitude: f64) {
        let z = ((1.0 - x) * (1.0 + x)).sqrt();
        self.p.resize(field.terms.len(), [0.0; 2]);
        // rows of the last two degrees, by order
        let (mut last, mut before): (&[[f64; 2]], &[[f64; 2]]) = (&[[1.0, 0.0]], &[]);
        let (mut p, mut terms) = (&mut self.p[..], &field.terms[..]);
        for n in 1..=field.degree {
            let (row, rest) = p.split_at_mut(n + 1);
            let (now, later) = terms.split_at(n + 1);
            for (((r, q), o), t) in row.iter_mut().zip(last).zip(before).zip(now) {
                *r = [x * q[0] - t.k * o[0], x * q[1] - z * q[0] - t.k * o[1]];
            }
            let q = last[n - 1];
            row[n - 1] = [x * q[0], x * q[1] - z * q[0]];
            row[n] = [z * q[0], z * q[1] + x * q[0]];
            (before, last, p, terms) = (last, row, rest, later);
        }
        let (s, c) = sin_cos(longitude);
        self.turns.clear();
        self.turns.extend([(0.0, 1.0), (s, c)]);
        for m in 2..=field.degree {
            let (sm, cm) = self.turns[m - 1];
            self.turns.push((cm * s + sm * c, cm * c - sm * s));
        }
    }
}
