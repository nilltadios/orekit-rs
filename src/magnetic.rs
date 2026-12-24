//! The Earth's magnetic field: models from WMM and IGRF files, and the field at a point.
use crate::ellipsoid::{Ellipsoid, Geodetic};
use crate::ccsds::Motion;
use crate::frames::{Chain, FullTransform, StaticTransform};
use crate::math::fast::{asin, atan2, cos, hypot, sin, sin_cos};
use crate::math::second::Second;
use crate::math::{Rotation, Vector3};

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
    epoch: f64, from: f64, to: f64,
    degree: usize, secular_degree: usize,
    /// g, h and their rates, from degree 1 and order 0.
    terms: Vec<[f64; 4]>,
}

/// The models of a file, by year.
#[derive(Clone, Debug)]
pub struct MagneticModels { models: Vec<Model> }

const fn index(n: usize, m: usize) -> usize { n * (n + 1) / 2 + m - 1 }

impl MagneticModels {
    /// Reads WMM.COF or IGRF.COF, or a WMM file in its original format.
    pub fn parse(text: &str) -> Option<Self> {
        let mut lines = text.lines().map(|l| l.split_whitespace().collect::<Vec<_>>()).filter(|l| !l.is_empty()).peekable();
        let mut models: Vec<Model> = Vec::new();
        while let Some(head) = lines.next() {
            let number = |i: usize| -> Option<f64> { head.get(i)?.parse().ok().filter(|v: &f64| v.is_finite()) };
            let original = number(0).is_some();
            let (epoch, degree, secular_degree, from, to, width) = if original {
                let mut date = head.get(2)?.split('/').map(|s| s.parse::<u32>().ok());
                let (month, day, year) = (date.next()??, date.next()??, date.next()??);
                if head.len() != 3 || !(1..=12).contains(&month) || !(1..=31).contains(&day) || year > 9999 { return None; }
                (number(0)?, 12, 12, decimal_year(day, month, year), number(0)? + 5.0, 6)
            } else {
                // a name, the year, three degrees, the first and last years, the range of altitudes, the name again and a number
                (number(1)?, head.get(2)?.parse().ok()?, head.get(3)?.parse().ok()?, number(5)?, number(6)?, 8)
            };
            // no more than a few times what any model has
            if !(1..=200).contains(&degree) || secular_degree > degree { return None; }
            let mut terms = Vec::with_capacity(index(degree, degree) + 1);
            for (n, m) in (1..=degree).flat_map(|n| (0..=n).map(move |m| (n, m))) {
                let line = lines.next()?;
                if line.len() != width || line[0].parse() != Ok(n) || line[1].parse() != Ok(m) { return None; }
                let mut v = [0.0; 4];
                for (v, s) in v.iter_mut().zip(&line[2..]) { *v = s.parse().ok().filter(|v: &f64| v.is_finite())?; }
                // changes beyond their degree do not count
                if n > secular_degree { (v[2], v[3]) = (0.0, 0.0); }
                terms.push(v);
            }
            if original { while lines.next_if(|l| l.iter().all(|s| s.bytes().all(|c| c == b'9'))).is_some() {} }
            models.push(Model { epoch, from, to, degree, secular_degree, terms });
        }
        // of several models for one year the last counts
        models.reverse();
        models.sort_by_key(Model::key);
        models.dedup_by_key(|m| m.key());
        (!models.is_empty()).then_some(Self { models })
    }

    /// The field in some year (with decimals), from the last model before it and its changes, or between two models.
    /// None if the models do not cover it.
    pub fn at(&self, year: f64) -> Option<Field> {
        let key = (year * 100.0) as i32;
        let next = self.models.partition_point(|m| m.key() <= key);
        let model = &self.models[next.checked_sub(1)?];
        if model.epoch >= year || year.is_nan() { return Some(Field::new(model.degree, |i| [model.terms[i][0], model.terms[i][1]])); }
        if year < model.from || year > model.to { return None; }
        if model.secular_degree > 0 {
            let dt = year - model.epoch;
            return Some(Field::new(model.degree, |i| { let [g, h, dg, dh] = model.terms[i]; [g + dt * dg, h + dt * dh] }));
        }
        let other = self.models.get(next)?;
        let factor = (year - model.epoch) / (other.epoch - model.epoch);
        // terms that only one model has count as 0 in the other
        let term = |m: &Model, i: usize| m.terms.get(i).map_or([0.0; 2], |t| [t[0], t[1]]);
        Some(Field::new(model.degree.max(other.degree), |i| {
            let (a, b) = (term(model, i), term(other, i));
            [a[0] + factor * (b[0] - a[0]), a[1] + factor * (b[1] - a[1])]
        }))
    }
}

impl Model { fn key(&self) -> i32 { (self.epoch * 100.0 + 0.5).floor() as i32 } }

/// Year with decimals.
pub fn decimal_year(day: u32, month: u32, year: u32) -> f64 {
    const BEFORE: [u32; 12] = [0, 31, 59, 90, 120, 151, 181, 212, 243, 273, 304, 334];
    let leap = (year % 4 == 0 && (year % 100 != 0 || year % 400 == 0)) as u32;
    let in_year = BEFORE[month as usize - 1] + (day - 1) + if month > 2 { leap } else { 0 };
    year as f64 + in_year as f64 / (365.0 + leap as f64)
}

impl Field {
    /// `gh(i)` gives the coefficients for each degree from 1 and order from 0.
    fn new(degree: usize, gh: impl Fn(usize) -> [f64; 2]) -> Self {
        let mut terms = vec![Term::default(); index(degree, degree) + 1];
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
        Self { degree, terms }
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
