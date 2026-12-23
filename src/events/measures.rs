//! What detectors measure. Each function has the sign and the rounding of the detector of Orekit named beside it.
use crate::geodetic::{dual, latitude};
use super::ellipse::Ellipse;
use super::polygon::Polygon;
use super::scene::{Frame, Object, View};
use super::Measure;
use crate::ellipsoid::{Ellipsoid, Geodetic};
use crate::ground::Station;
use crate::math::fast::{self, asin, atan2, normalize_angle, sin_cos, tan, to_degrees, to_radians, TWO_PI};
use crate::math::{roots, Vector3};
use crate::propagation::sunlight::Sunlight;
use std::f64::consts::{FRAC_PI_2, PI};

/// Bending of light by the air at sea level (`EarthStandardAtmosphereRefraction`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Refraction { factor: f64 }

impl Refraction {
    /// Air of 101000 Pa and 283 K.
    pub const STANDARD: Self = Self { factor: 1.0 };
    /// Pressure in Pa, temperature in K.
    pub fn new(pressure: f64, temperature: f64) -> Self { Self { factor: (pressure / 101000.0) * (283.0 / temperature) } }

    fn angle(&self, elevation: f64) -> f64 {
        let degrees = to_degrees(elevation);
        if !(degrees > -2.0 && degrees < 89.89) { return 0.0; }
        let x = degrees + 10.3 / (degrees + 5.11);
        to_radians(self.factor * (1.02 / tan(to_radians(x)) / 60.0))
    }
}

/// Elevation as seen through the air, if any.
fn seen(elevation: f64, air: &Option<Refraction>) -> f64 { air.as_ref().map_or(elevation, |a| elevation + a.angle(elevation)) }

/// Lowest visible elevation in each direction, interpolated between given ones (`ElevationMask`).
#[derive(Clone, Debug, PartialEq)]
pub struct Mask { points: Vec<[f64; 2]> }

impl Mask {
    /// From pairs of azimuth and elevation (rad); `None` if there are none, or two elevations for an azimuth.
    pub fn new(points: &[[f64; 2]]) -> Option<Self> {
        let mut points: Vec<_> = points.iter().map(|p| [normalize_angle(p[0], PI), p[1]]).collect();
        points.sort_by(|a, b| a[0].total_cmp(&b[0]));
        points.dedup();
        if points.windows(2).any(|w| w[0][0] == w[1][0]) { return None; }
        let (first, last) = (*points.first()?, *points.last()?);
        points.insert(0, [last[0] - TWO_PI, last[1]]);
        points.push([first[0] + TWO_PI, first[1]]);
        Some(Self { points })
    }

    /// For an azimuth from 0 to 2 pi.
    pub fn elevation(&self, azimuth: f64) -> f64 {
        // the azimuth is NaN only where the position is
        let after = self.points.iter().position(|p| azimuth <= p[0]).unwrap_or(self.points.len() - 1).max(1);
        let ([az0, el0], [az1, el1]) = (self.points[after - 1], self.points[after]);
        el0 + (azimuth - az0) * (el1 - el0) / (az1 - az0)
    }
}

/// Directions in the axes of a satellite or a station, widened by a margin (rad).
#[derive(Clone, Debug, PartialEq)]
pub enum Field {
    /// A cone with this half aperture (`CircularFieldOfView`).
    Circle { centre: Vector3, half: f64, margin: f64 },
    /// `PolygonalFieldOfView`.
    Polygon { shape: Polygon, margin: f64 },
    /// `EllipticalFieldOfView`.
    Ellipse { shape: Ellipse, margin: f64 },
}

impl Field {
    /// Angle from the boundary, negative inside; `radius` widens the target if positive.
    pub fn offset(&self, sight: Vector3, radius: f64) -> f64 {
        match self {
            Self::Circle { centre, half, margin } => centre.angle(sight) - half + radius - margin,
            Self::Polygon { shape, margin } => shape.offset(sight, margin + radius.abs() + 0.01) + radius - margin,
            Self::Ellipse { shape, margin } => shape.offset(sight, margin + radius.abs() + 0.01) + radius - margin,
        }
    }
}

fn zenith(g: &Geodetic) -> Vector3 { Vector3::from_angles(g.longitude, g.latitude) }

/// Lowest altitude on the way from one point to another, or `None` if it cannot be found.
fn lowest(earth: &Ellipsoid, from: Vector3, to: Vector3) -> Option<f64> {
    let delta = to - from;
    let ends = [earth.geodetic(from), earth.geodetic(to)];
    if delta.dot(zenith(&ends[0])) >= 0.0 { return Some(ends[0].altitude); }
    if delta.dot(zenith(&ends[1])) <= 0.0 { return Some(ends[1].altitude); }
    let at = |x: f64| earth.geodetic(Vector3::combine([1.0 - x, x], [from, to]));
    roots::solve(|x| delta.dot(zenith(&at(x))), 0.0, 1.0, 1.0e-14, 1000).map(|x| at(x).altitude)
}

/// Longitudes made positive, so that a range may cross the meridian opposite to Greenwich.
fn positive(longitude: f64) -> f64 { if longitude < 0.0 { longitude + 2.0 * PI } else { longitude } }

fn sign(x: f64) -> f64 { if x > 0.0 { 1.0 } else if x < 0.0 { -1.0 } else { x } }

/// Rate of the elevation of a moving point in the axes of a station.
fn elevation_rate(p: Vector3, v: Vector3) -> f64 {
    let [x, y, z] = dual(p, v);
    z.over((x.square() + y.square() + z.square()).sqrt()).asin().d
}

impl Measure {
    /// Interpolated frames turn by less than 1e-15 rad from the exact ones. Values this far from zero, in rad or as a share of the
    /// distance from the Earth's centre, keep their sign with room to spare.
    pub(super) const DOUBT: f64 = 1.0e-6;

    pub(super) fn at(&self, s: &View) -> f64 { if s.rough { self.sign(s) } else { self.plain(s) } }

    /// A value with the same sign as from exact frames; NaN if that is not certain or exact frames cost little.
    fn sign(&self, s: &View) -> f64 {
        let r = s.at.p.norm();
        let doubt = match self {
            Self::Apside | Self::Date(_) | Self::Between(..) => 0.0,
            Self::Node(Frame::Itrf | Frame::Own | Frame::Gcrf | Frame::Teme) | Self::Plane(Frame::Itrf | Frame::Own | Frame::Gcrf | Frame::Teme, _) => Self::DOUBT * r,
            // geodetic coordinates are ill-defined around the centre
            Self::Altitude(_) if r > 1.0e6 => Self::DOUBT * r,
            Self::Latitude(_) if r > 1.0e6 => Self::DOUBT,
            // the offset from an ellipse jumps where Orekit does not look for the closest point
            Self::Seen { field: Field::Ellipse { .. }, .. } | Self::InView { field: Field::Ellipse { .. }, .. } => return f64::NAN,
            Self::Longitude(_) | Self::Elevation { air: None, .. } | Self::Masked { air: None, .. } | Self::Night { air: None, .. } | Self::Eclipse { by: Frame::Itrf, .. }
                | Self::Seen { .. } | Self::InView { object: Object::Station(_), .. } => Self::DOUBT,
            // refraction starts and ends with a jump
            Self::Elevation { station, .. } if [-2.0, 89.89].iter().all(|x| (s.station(station).elevation(s.at.p) - to_radians(*x)).abs() > Self::DOUBT) => Self::DOUBT,
            Self::Culmination(_) => Self::DOUBT * s.at.v.norm() / r,
            _ => return f64::NAN,
        };
        let g = self.plain(s);
        // a longitude jumps on the opposite meridian
        if g.abs() > doubt && !(matches!(self, Self::Longitude(_)) && PI - g.abs() < doubt) { g } else { f64::NAN }
    }

    /// The value for measures that need no memory of earlier ones; NaN for the others.
    pub(super) fn plain(&self, s: &View) -> f64 {
        let geodetic = || s.scene.ellipsoid.geodetic(s.position(Frame::Itrf));
        let elevation = |station: &Station| s.station(station).elevation(s.at.p);
        match self {
            Self::Apside => s.at.p.dot(s.at.v),
            Self::Node(frame) => s.position(*frame).z,
            Self::Plane(frame, normal) => s.position(*frame).dot(normal.normalize()),
            Self::Altitude(limit) => geodetic().altitude - limit,
            Self::Latitude(limit) => geodetic().latitude - limit,
            Self::Longitude(limit) => {
                let p = s.position(Frame::Itrf);
                normalize_angle(atan2(p.y, p.x), *limit) - limit
            }
            Self::LatitudeRange(from, to) => { let x = geodetic().latitude; (x - from) * (to - x) }
            Self::LongitudeRange(from, to) => {
                let (x, from, to) = (positive(geodetic().longitude), positive(*from), positive(*to));
                sign(to - from) * (x - from) * (to - x)
            }
            Self::Date(date) => s.date.since(*date),
            Self::Between(from, to) => fast::min(s.date.since(*from), -s.date.since(*to)),
            Self::LatitudeRate => latitude(&s.scene.ellipsoid, s.earth_fixed()).d,
            Self::LongitudeRate => { let [x, y, _] = s.earth_fixed(); y.atan2(x).d }
            Self::Elevation { station, minimum, air } => seen(elevation(station), air) - minimum,
            Self::Masked { station, mask, air } => {
                let p = s.station(station).local(s.at.p);
                let azimuth = atan2(p.x, p.y);
                seen(p.delta(), air) - mask.elevation(if azimuth < 0.0 { azimuth + TWO_PI } else { azimuth })
            }
            Self::Culmination(station) => {
                let (p, v) = s.station_motion(station).position_velocity(s.at.p, s.at.v);
                elevation_rate(p, v)
            }
            Self::Night { station, sun, dusk, air } => dusk - seen(s.station(station).elevation(s.object(sun, Frame::Own)), air),
            Self::Eclipse { light, radius, by, body, umbra, margin } => {
                let a = Sunlight::hidden(body, *radius, s.position(*by), s.object(light, *by));
                // Orekit refuses points inside the body
                let g = (if *umbra { a.separation - a.earth + a.sun } else { a.separation - a.earth - a.sun }) + margin;
                if g.is_nan() { s.fail() } else { g }
            }
            Self::Cylinder { sun, radius } => {
                let (sun, p) = (s.object(sun, Frame::Own).normalize(), s.at.p);
                let along = p.dot(sun);
                if along >= 0.0 { p.norm() / radius } else { (p - sun.scale(along)).norm() / radius - 1.0 }
            }
            Self::Beta { sun, frame, limit } => {
                let (p, v) = s.position_velocity(*frame);
                limit - (FRAC_PI_2 - s.object(sun, *frame).angle(p.cross(v)))
            }
            Self::Alignment { with, angle } => {
                let a = s.at.p.normalize();
                let b = s.at.p.cross(s.at.v).cross(a).normalize();
                let (sin, cos) = sin_cos(*angle);
                let (x, y) = (Vector3::combine([cos, sin], [a, b]), Vector3::combine([sin, -cos], [a, b]));
                let q = s.object(with, Frame::Own);
                let beta = atan2(q.dot(y), q.dot(x));
                let (low, high) = (-PI - beta, PI - beta);
                if beta < low { low } else if beta < high { beta } else { high }
            }
            Self::Separation { beacon, observer, angle } => {
                let (b, o) = (s.object(beacon, Frame::Own), s.object(observer, Frame::Own));
                (s.at.p - o).angle(b - o) - angle
            }
            Self::SeparationSeen { objects: [a, b], angle } =>
                (s.object(a, Frame::Own) - s.at.p).angle(s.object(b, Frame::Own) - s.at.p) - angle,
            Self::Distance(object, limit) => (s.at.p - s.object(object, Frame::Own)).norm() - limit,
            Self::Approach(object) => {
                let (p, v) = s.object_motion(object, Frame::Own);
                (p - s.at.p).dot(v - s.at.v)
            }
            Self::DirectView(object, limit) =>
                lowest(&s.scene.ellipsoid, s.position(Frame::Itrf), s.object(object, Frame::Itrf)).unwrap_or_else(|| s.fail()) - limit,
            Self::InView { object, radius, wholly, field } => {
                let sight = s.attitude().apply(s.object(object, Frame::Own) - s.at.p);
                let radius = asin(radius / sight.norm());
                field.offset(sight, radius.copysign(if *wholly { 1.0 } else { -1.0 }))
            }
            Self::Seen { from, field } => {
                let sight = match from { Some(station) => s.station(station).local(s.at.p), None => s.position(Frame::Itrf) };
                field.offset(sight, 0.0)
            }
            _ => f64::NAN,
        }
    }
}
