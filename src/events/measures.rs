//! What detectors measure. Each function has the sign and the rounding of the detector of Orekit named beside it.
use crate::errors::{Error, Hipparchus, Orekit, Part};
use crate::frames::dual::Dual;
use crate::lof::Axis;
use crate::math::vector::linear_combination;
use crate::geodetic::{dual, latitude};
use super::ellipse::Ellipse;
use super::polygon::Polygon;
use super::scene::{Frame, Object, View};
use super::Measure;
use crate::ground::Station;
use crate::math::fast::{self, asin, atan2, normalize_angle, sin_cos, to_radians, TWO_PI};
use crate::math::Vector3;
use crate::propagation::sunlight::{Angles, Sunlight};
use std::f64::consts::{FRAC_PI_2, PI};

pub use crate::refraction::Refraction;

impl Refraction {
    /// Air of 101000 Pa and 283 K.
    pub const STANDARD: Self = Self::Standard { factor: 1.0 };
    /// Pressure in Pa, temperature in K.
    pub fn new(pressure: f64, temperature: f64) -> Self { Self::standard(pressure, temperature) }
}

/// Elevation as seen through the air, if any.
fn seen(elevation: f64, air: &Option<Refraction>) -> f64 { air.as_ref().map_or(elevation, |a| elevation + a.at(elevation)) }

/// Lowest visible elevation in each direction, interpolated between given ones (`ElevationMask`).
#[derive(Clone, Debug, PartialEq)]
pub struct Mask { points: Vec<[f64; 2]> }

impl Mask {
    /// From pairs of azimuth and elevation (rad); an error if there are none, or two elevations for an azimuth.
    pub fn new(points: &[[f64; 2]]) -> Result<Self, Error> {
        let mut points: Vec<_> = points.iter().map(|p| [normalize_angle(p[0], PI), p[1]]).collect();
        points.sort_by(|a, b| a[0].total_cmp(&b[0]));
        points.dedup();
        if let Some([[_, one], [azimuth, other]]) = points.array_windows().find(|[a, b]| a[0] == b[0]) {
            return Err(Error::new(Orekit::UnexpectedTwoElevationValuesForOneAzimuth, [*one, *other, *azimuth].map(Part::from)));
        }
        let (Some(&first), Some(&last)) = (points.first(), points.last()) else { return Err(Error::unchecked("a mask without directions")) };
        points.insert(0, [last[0] - TWO_PI, last[1]]);
        points.push([first[0] + TWO_PI, first[1]]);
        Ok(Self { points })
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
    /// A polygonal region, including holes and disconnected patches.
    Region(Box<super::FieldOfView>),
    /// `EllipticalFieldOfView`.
    Ellipse { shape: Ellipse, margin: f64 },
}

impl Field {
    /// Angle from the boundary, negative inside; `radius` widens the target if positive.
    pub fn offset(&self, sight: Vector3, radius: f64) -> f64 {
        match self {
            Self::Circle { centre, half, margin } => centre.angle(sight) - half + radius - margin,
            Self::Polygon { shape, margin } => shape.offset(sight, margin + radius.abs() + 0.01) + radius - margin,
            Self::Region(shape) => shape.offset(sight, radius),
            Self::Ellipse { shape, margin } => shape.offset(sight, margin + radius.abs() + 0.01) + radius - margin,
        }
    }
}

/// Longitudes made positive, so that a range may cross the meridian opposite to Greenwich.
fn positive(longitude: f64) -> f64 { if longitude < 0.0 { longitude + 2.0 * PI } else { longitude } }

fn sign(x: f64) -> f64 { if x > 0.0 { 1.0 } else if x < 0.0 { -1.0 } else { x } }

/// Time derivative of FieldVector3D.angle with UnivariateDerivative1 coordinates.
fn separation_rate(s: &View, beacon: &super::Provider, observer: &super::Provider) -> f64 {
    let (p, v) = s.at.motion();
    let o = s.moving(observer);
    let relative = |a: [Dual; 3]| std::array::from_fn(|i| a[i] - o[i]);
    let a = relative(dual(p, v));
    let b = relative(s.moving(beacon));
    let norm = |[x, y, z]: [Dual; 3]| (x.square() + y.square() + z.square()).sqrt();
    let product = norm(a) * norm(b);
    if product.v == 0.0 { return s.fails(Hipparchus::ZeroNorm); }
    let dot = Dual {
        v: linear_combination(a.map(|x| x.v), b.map(|x| x.v)),
        d: linear_combination([a[0].v, a[0].d, a[1].v, a[1].d, a[2].v, a[2].d],
                              [b[0].d, b[0].v, b[1].d, b[1].v, b[2].d, b[2].v]),
    };
    if dot.v.abs() > product.v * 0.9999 {
        let rate = norm(Axis(a).cross(Axis(b)).0).over(product).asin().d;
        if dot.v >= 0.0 { rate } else { -rate }
    } else {
        let cos = dot.over(product);
        cos.d * (-1.0 / (1.0 - cos.v * cos.v).sqrt())
    }
}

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
                | Self::Seen { .. } | Self::Zone(_) | Self::InView { object: Object::Station(_), .. } => Self::DOUBT,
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
        let elevation = |station: &Station| s.station(station).elevation(s.here());
        match self {
            Self::Apside => s.here().dot(s.at.v),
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
                let p = s.station(station).local(s.here());
                let azimuth = atan2(p.x, p.y);
                seen(p.delta(), air) - mask.elevation(if azimuth < 0.0 { azimuth + TWO_PI } else { azimuth })
            }
            Self::Culmination(station) => {
                let (p, v) = s.at.motion();
                let (p, v) = s.station_motion(station).position_velocity(p, v);
                elevation_rate(p, v)
            }
            Self::Night { station, sun, dusk, air } => dusk - seen(s.station(station).elevation(s.object(sun, Frame::Own)), air),
            Self::Eclipse { light, radius, by, body, umbra, margin } => {
                let p = s.position(*by);
                let a: Angles = Sunlight::hidden(body, *radius, p.into(), s.object(light, *by).into());
                // Orekit refuses points inside the body and those that are not numbers
                let g = (if *umbra { a.separation - a.earth + a.sun } else { a.separation - a.earth - a.sun }) + margin;
                if p.x.is_nan() { s.fail() } else if g.is_nan() && Sunlight::is_inside::<f64>(body, p.into()) { s.fails(Orekit::PointInsideEllipsoid) } else { s.known(g) }
            }
            Self::Cylinder { sun, radius } => {
                let (sun, p) = (s.object(sun, Frame::Own), s.here());
                if sun.norm() == 0.0 { return s.fails(Hipparchus::CannotNormalizeAZeroNormVector); }
                let sun = sun.normalize();
                let along = p.dot(sun);
                s.directed(if along >= 0.0 { p.norm() / radius } else { (p - sun.scale(along)).norm() / radius - 1.0 })
            }
            Self::Beta { sun, frame, limit } => {
                let (p, v) = s.position_velocity(*frame);
                s.known(limit - (FRAC_PI_2 - s.object(sun, *frame).angle(p.cross(v))))
            }
            Self::Alignment { with, angle } => {
                let (p, v) = s.at.motion();
                let a = p.normalize();
                let b = p.cross(v).cross(a).normalize();
                let (sin, cos) = sin_cos(*angle);
                let (x, y) = (Vector3::combine([cos, sin], [a, b]), Vector3::combine([sin, -cos], [a, b]));
                let q = s.object(with, Frame::Own);
                let beta = atan2(q.dot(y), q.dot(x));
                let (low, high) = (-PI - beta, PI - beta);
                // a motion straight up or down has no plane
                s.directed(if beta < low { low } else if beta < high { beta } else { high })
            }
            Self::Separation { beacon, observer, angle } => {
                let (b, o) = (s.object(beacon, Frame::Own), s.object(observer, Frame::Own));
                // another satellite that is nowhere is never near
                if b.x.is_nan() { b.x } else { s.known((s.here() - o).angle(b - o) - angle) }
            }
            Self::SeparationRate { beacon, observer } => separation_rate(s, beacon, observer),
            Self::SeparationSeen { objects: [a, b], angle } =>
                (s.object(a, Frame::Own) - s.here()).angle(s.object(b, Frame::Own) - s.here()) - angle,
            Self::Distance(object, limit) => (s.here() - s.object(object, Frame::Own)).norm() - limit,
            Self::Approach(object) => {
                let (p, v) = s.object_motion(object, Frame::Own);
                (p - s.here()).dot(v - s.at.v)
            }
            Self::DirectView(object, limit) =>
                s.scene.ellipsoid.lowest_between(s.position(Frame::Itrf), s.object(object, Frame::Itrf)).map_or_else(|why| s.fails(why), |g| g.altitude) - limit,
            Self::InView { object, radius, wholly, field } => {
                let sight = s.attitude().apply(s.object(object, Frame::Own) - s.here());
                let radius = asin(radius / sight.norm());
                field.offset(sight, radius.copysign(if *wholly { 1.0 } else { -1.0 }))
            }
            Self::Seen { from, field } => {
                let sight = match from { Some(station) => s.station(station).local(s.here()), None => s.position(Frame::Itrf) };
                field.offset(sight, 0.0)
            }
            Self::Zone(zone) => zone.offset(s),
            Self::Footprint(footprint) => footprint.offset(s),
            _ => f64::NAN,
        }
    }
}
