//! Displacement of points of the Earth's crust by solid tides and ocean loading (IERS 2010 conventions, chapter 7).
//!
//! What depends on the date only is computed once per date, by `at`, for any number of points.
mod ocean;
mod tables;
pub use ocean::{Loading, OceanMoment};

use crate::bodies::{Body, Ephemeris, Moment};
use crate::ellipsoid::{Ellipsoid, Geodetic};
use crate::frames::poisson::Arguments;
use crate::frames::{Conventions, Earth, EarthShift};
use crate::gnss::sinex::{Axis, PostSeismic};
use crate::math::fast::{exp, log};
use crate::math::Vector3;
use crate::time::Epoch;
use std::f64::consts::PI;

/// Nominal Love and Shida numbers, and the amplitude of the permanent tide.
const H: [f64; 2] = [0.6078, -0.0006];
const H3: f64 = 0.292;
const H_IMAGINARY: [f64; 2] = [-0.0025, -0.0022];
const L: [f64; 2] = [0.0847, 0.0002];
const L1: [f64; 2] = [0.0012, 0.0024];
const L3: f64 = 0.015;
const L_IMAGINARY: [f64; 2] = [-0.0007, -0.0007];
const PERMANENT: f64 = -0.31460;

/// Displacement (m) of a point that moves with its plate since a date, with a velocity (m/s).
pub fn tectonic(since: Epoch, velocity: Vector3, date: Epoch) -> Vector3 { velocity.scale(date.since(since)) }

/// Displacement (m) of a station by the earthquakes until a date, or only by the last of them, as Orekit does with the motions from a SINEX file (finding F68).
pub fn post_seismic(motions: &[PostSeismic], only_last: bool, station: &Geodetic, date: Epoch) -> Vector3 {
    let before = || motions.iter().filter(|m| m.date <= date);
    let last = before().map(|m| m.date).max();
    before().filter(|m| !only_last || Some(m.date) == last).fold(Vector3::ZERO, |sum, m| {
        let t = date.since(m.date) / m.relaxation;
        let factor = if m.logarithmic { log(1.0 + t) } else { 1.0 - exp(-t) };
        sum + match m.axis { Axis::East => station.east(), Axis::North => station.north(), Axis::Up => station.zenith() }.scale(m.amplitude * factor)
    })
}

/// Something that moves a station.
#[derive(Clone, Copy, Debug)]
pub enum Displacement<'a> {
    /// Solid tides, by an ephemeris that must have the Sun and the Moon.
    Tide(SolidTide, &'a Ephemeris),
    Ocean(&'a Loading),
    /// See [`tectonic`].
    Plate { since: Epoch, velocity: Vector3 },
    /// See [`post_seismic`].
    Earthquakes { motions: &'a [PostSeismic], only_last: bool, station: Geodetic },
}

impl Displacement<'_> {
    /// How far (m) a point of the Earth is moved at a date, in the frame of the Earth.
    fn at(&self, earth: &Earth, shift: Option<&EarthShift>, shape: &Ellipsoid, p: Vector3, date: Epoch) -> Vector3 {
        match *self {
            Self::Tide(tide, ephemeris) => tide.at(earth, shift, ephemeris, date).displacement(p),
            // Orekit takes the place for one of the shifted Earth and asks for up, west and south where that is in the known frame (NEW-5 in docs/UPSTREAM-FINDINGS.md)
            Self::Ocean(site) => site.displacement(&OceanMoment::at(earth, shift, date), &shape.geodetic(shift.map_or(p, |s| s.spin(date).rotation.revert().apply(p)))),
            Self::Plate { since, velocity } => tectonic(since, velocity, date),
            Self::Earthquakes { motions, only_last, station } => post_seismic(motions, only_last, &station, date),
        }
    }
}

/// How far (m) all of them move a point that is at `p` without them, if the Earth is turned by a `shift` besides.
pub fn displacement(all: &[Displacement], earth: &Earth, shift: Option<&EarthShift>, shape: &Ellipsoid, p: Vector3, date: Epoch) -> Vector3 {
    all.iter().fold(Vector3::ZERO, |sum, d| sum + d.at(earth, shift, shape, p, date))
}

/// Fundamental arguments with sidereal time and rates.
fn arguments(earth: &Earth, shift: Option<&EarthShift>, date: Epoch) -> Arguments {
    Arguments::sidereal(Conventions::Iers2010, date, shift.map_or_else(|| earth.ut1_tai(date, &earth.eop.at(date)), |s| s.ut1_tai(earth, date).to_f64()))
}

/// Solid tides of the Sun and the Moon.
#[derive(Clone, Copy, Debug)]
pub struct SolidTide { ratios: [[f64; 2]; 2], remove_permanent: bool }

/// The Sun or the Moon at one date, in the Earth frame.
#[derive(Clone, Copy, Debug)]
struct Attractor { p: Vector3, r: f64, factor2: f64, factor3: f64, cos2: f64, sin_2phi: f64, p21: f64, p22: f64, sin_lon: f64, cos_lon: f64 }

/// Solid tides at one date.
#[derive(Clone, Copy, Debug)]
pub struct SolidMoment { bodies: [Attractor; 2], diurnal: [f64; 6], zonal: [f64; 2], remove_permanent: bool }

impl SolidTide {
    /// `sun_ratio` is the mass of the Sun over that of the Earth and the Moon, `moon_ratio` that of the Earth over that of the Moon.
    pub fn new(radius: f64, sun_ratio: f64, moon_ratio: f64, remove_permanent: bool) -> Self {
        let r2 = radius * radius;
        let r4 = r2 * r2;
        let ratios = [sun_ratio * (1.0 + 1.0 / moon_ratio), 1.0 / moon_ratio].map(|m| [r4 * m, r4 * m * radius]);
        Self { ratios, remove_permanent }
    }

    /// The ephemeris must have the Sun and the Moon at this date, else displacements are NaN.
    pub fn at(&self, earth: &Earth, shift: Option<&EarthShift>, ephemeris: &Ephemeris, date: Epoch) -> SolidMoment {
        let a = arguments(earth, shift, date);
        let to_fixed = shift.map_or_else(|| earth.gcrf_to_itrf(date, None).rotation, |s| earth.gcrf_to_shifted(date, s.spin(date).rotation));
        let moment = Moment::new(date);
        let body = |b, r| Attractor::new(to_fixed.apply(ephemeris.position(b, moment)), r);
        SolidMoment { bodies: [body(Body::Sun, self.ratios[0]), body(Body::Moon, self.ratios[1])], diurnal: tables::DIURNAL.value(&a), zonal: tables::ZONAL.value(&a),
            remove_permanent: self.remove_permanent }
    }
}

impl Attractor {
    fn new(p: Vector3, [ratio2, ratio3]: [f64; 2]) -> Self {
        let r2 = p.x * p.x + p.y * p.y + p.z * p.z;
        let r = r2.sqrt();
        let rho = (p.x * p.x + p.y * p.y).sqrt();
        let (sin, cos) = (p.z / r, rho / r);
        let both = sin * cos;
        let cos2 = cos * cos;
        Self { p, r, factor2: ratio2 / (r2 * r), factor3: ratio3 / (r2 * r2), cos2, sin_2phi: 2.0 * both, p21: 3.0 * both, p22: 3.0 * cos2, sin_lon: p.y / rho, cos_lon: p.x / rho }
    }
}

impl SolidMoment {
    /// Displacement (m) of a point, both in the Earth frame.
    pub fn displacement(&self, p: Vector3) -> Vector3 {
        let (x2, y2, z2) = (p.x * p.x, p.y * p.y, p.z * p.z);
        let rho2 = x2 + y2;
        let rho = rho2.sqrt();
        let r2 = rho2 + z2;
        let r = r2.sqrt();
        let (sin, cos) = (p.z / r, rho / r);
        let (sin2, cos2) = (sin * sin, cos * cos);
        let (sin_2phi, cos_2phi) = (2.0 * sin * cos, cos2 - sin2);
        let (sin_lon, cos_lon) = if rho == 0.0 { (0.0, 1.0) } else { (p.y / rho, p.x / rho) };
        let up = Vector3::new(p.x / r, p.y / r, sin);
        let north = Vector3::new(-cos_lon * sin, -sin_lon * sin, cos);
        let east = Vector3::new(-sin_lon, cos_lon, 0.0);
        let f = (z2 - 0.5 * rho2) / r2;
        let (h2, l2) = (H[0] + H[1] * f, L[0] + L[1] * f);

        // in phase: along the point and along each body; and sines and cosines of the difference of longitudes and its double
        let [sun, moon] = self.bodies.map(|b| {
            let dot = b.p.dot(p) / (b.r * r);
            let dot2 = dot * dot;
            let along2 = b.factor2 * 3.0 * l2 * dot;
            let up2 = b.factor2 * 0.5 * h2 * (3.0 * dot2 - 1.0) - along2 * dot;
            let along3 = b.factor3 * L3 * (7.5 * dot2 - 1.5);
            let up3 = b.factor3 * H3 * dot * (2.5 * dot2 - 1.5) - along3 * dot;
            let (s, c) = (sin_lon * b.cos_lon - cos_lon * b.sin_lon, cos_lon * b.cos_lon + sin_lon * b.sin_lon);
            (up2, up3, (along2 + along3) / b.r, [s, c, 2.0 * s * c, c * c - s * s])
        });
        let [bs, bm] = &self.bodies;
        let in_phase = Vector3::combine([sun.0 + moon.0 + sun.1 + moon.1, sun.2, moon.2], [up, bs.p, bm.p]);

        // out of phase: imaginary parts of the Love numbers, then latitude dependence; diurnal and semi-diurnal
        let both = |f: fn(&Attractor) -> f64, k: usize| bs.factor2 * f(bs) * sun.3[k] + bm.factor2 * f(bm) * moon.3[k];
        let up_out = -0.75 * H_IMAGINARY[0] * sin_2phi * both(|b| b.sin_2phi, 0) + -0.75 * H_IMAGINARY[1] * cos2 * both(|b| b.cos2, 2);
        let north_out = -1.5 * L_IMAGINARY[0] * cos_2phi * both(|b| b.sin_2phi, 0)
            + 0.75 * L_IMAGINARY[1] * sin_2phi * both(|b| b.cos2, 2)
            + -L1[0] * sin2 * both(|b| b.p21, 1)
            + -0.25 * L1[1] * sin_2phi * both(|b| b.p22, 3);
        let east_out = -1.5 * L_IMAGINARY[0] * sin * both(|b| b.sin_2phi, 1)
            + -1.5 * L_IMAGINARY[1] * cos * both(|b| b.cos2, 3)
            + L1[0] * sin * cos_2phi * both(|b| b.p21, 0)
            + -0.25 * L1[1] * sin_2phi * sin * both(|b| b.p22, 2);
        let time_domain = in_phase + Vector3::combine([up_out, north_out, east_out], [up, north, east]);

        let (d, z) = (&self.diurnal, &self.zonal);
        let up_d = sin_2phi * (d[0] * cos_lon + d[1] * sin_lon);
        let north_d = cos_2phi * (d[2] * cos_lon + d[3] * sin_lon);
        let east_d = sin * (d[4] * cos_lon + d[5] * sin_lon);
        let total = time_domain + Vector3::combine([up_d + (1.5 * sin2 - 0.5) * z[0], north_d + sin_2phi * z[1], east_d], [up, north, east]);
        if !self.remove_permanent { return total; }
        let factor = (1.25 / PI).sqrt();
        total - Vector3::combine([factor * h2 * PERMANENT * f, factor * 1.5 * l2 * PERMANENT * sin_2phi], [up, north])
    }
}
