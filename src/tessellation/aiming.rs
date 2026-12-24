//! Directions of the tiles.
use super::{on_ground, on_sphere};
use crate::ellipsoid::{Ellipsoid, Geodetic};
use crate::attitude::Attitude;
use crate::events::{Change, Detector, Fleet, Interval, Measure, Scene, Search};
use crate::frames::{Earth, FullTransform};
use crate::math::fast::sin_cos;
use crate::math::hermite::Hermite;
use crate::math::sphere::Point;
use crate::math::{Rotation, Vector3};
use crate::orbits::{Elements, Keplerian};
use crate::time::Epoch;
use std::f64::consts::PI;

/// Where tiles point.
#[derive(Clone, Debug)]
pub enum Aiming {
    /// In the same direction everywhere, given by its cosine and sine, clockwise from north.
    Azimuth([f64; 2]),
    /// Along the field of a dipole on the ground, for zones that contain a pole: the only point without a direction is the dipole.
    Diverted { dipole: Point, moment: Vector3 },
    /// Along the track of a satellite.
    Track(HalfTrack),
}

/// The track of a satellite on the ground from the lowest latitude to the highest or back.
#[derive(Clone, Debug)]
pub struct HalfTrack { /// Latitude, position and velocity.
    samples: Vec<(f64, [f64; 6])>, retrograde: bool }

const SAMPLES: f64 = 1000.0;
const POLES: [Geodetic; 2] = [Geodetic { latitude: 0.5 * PI, longitude: 0.0, altitude: 0.0 }, Geodetic { latitude: -0.5 * PI, longitude: 0.0, altitude: 0.0 }];

impl Aiming {
    pub fn azimuth(azimuth: f64) -> Self { let (s, c) = sin_cos(azimuth); Self::Azimuth([c, s]) }

    /// `dipole` should be far from the zone. Orekit takes the point opposite to the center of the smallest cap around the zone.
    pub fn diverted(dipole: Point) -> Self { Self::Diverted { dipole, moment: dipole.vector.orthogonal() } }

    /// Along the first complete half of the track after the date of an orbit, `ascending` or not. `None` if there is none within three periods.
    pub fn along_track(earth: &Earth, body: Ellipsoid, date: Epoch, orbit: Keplerian, mu: f64, ascending: bool) -> Option<Self> {
        HalfTrack::find(earth, body, date, orbit, mu, ascending).map(Self::Track)
    }

    /// Points where there is no direction.
    pub(super) fn singular_points(&self) -> Vec<Point> {
        match self { Self::Diverted { dipole, .. } => vec![on_sphere(&on_ground(dipole))], _ => POLES.iter().map(on_sphere).collect() }
    }

    /// The unit vector along the tile at a point on the ground.
    pub fn direction(&self, position: Vector3, ground: &Geodetic) -> Vector3 {
        match self {
            Self::Azimuth(a) => Vector3::combine(*a, [ground.north(), ground.east()]),
            Self::Diverted { dipole, moment } => {
                let p = on_sphere(ground).vector;
                let r = (p - dipole.vector).normalize();
                let field = Vector3::combine([3.0 * moment.dot(r), -1.0], [r, *moment]);
                Vector3::combine([1.0, -field.dot(p)], [field, p]).normalize()
            }
            Self::Track(track) => track.direction(position, ground),
        }
    }
}

impl HalfTrack {
    fn find(earth: &Earth, body: Ellipsoid, date: Epoch, orbit: Keplerian, mu: f64, ascending: bool) -> Option<Self> {
        let (p, v) = orbit.position_velocity(mu);
        let period = 2.0 * PI * orbit.a * (orbit.a / mu).sqrt();
        let detector = Detector { interval: Interval::Constant(0.25 * period), threshold: 1.0e-3, ..Detector::new(Measure::LatitudeRate) };
        let scene = Scene { earth, grids: None, ellipsoid: body, ephemeris: None, others: Fleet::NONE, magnetic: [None; 2], attitude: Attitude::Fixed(Rotation::IDENTITY) };
        let search = Search { fleet: Fleet::Kepler { orbits: &[(date, orbit)], mu }, detectors: &[detector], scene, from: date, to: date.shifted(3.0 * period), together: true };
        let (mut start, mut end) = (None, None);
        for event in search.run(1).ok()?.0 {
            if (event.change == Change::Increasing) == ascending { start = Some(event.date); } else if start.is_some() { end = Some(event.date); break; }
        }
        let (start, end) = (start?, end?);
        let step = end.since(start).abs() / SAMPLES;
        let sample = |&at: &Epoch| {
            let (p, v) = orbit.shifted(mu, at.since(date)).position_velocity(mu);
            let (p, v) = earth.gcrf_to_itrf(at, None).position_velocity(p, v);
            let [p, v, _] = body.project_moving([p, v, Vector3::ZERO], &FullTransform::IDENTITY);
            (body.geodetic(p).latitude, [p.x, p.y, p.z, v.x, v.y, v.z])
        };
        let dates = std::iter::successors(Some(start), |d| Some(d.shifted(step)).filter(|d| *d <= end));
        let samples: Vec<_> = dates.map(|d| sample(&d)).collect();
        (samples.len() >= 4).then_some(Self { samples, retrograde: p.cross(v).z < 0.0 })
    }

    fn direction(&self, position: Vector3, ground: &Geodetic) -> Vector3 {
        let (samples, latitude) = (&self.samples, ground.latitude);
        let (first, last) = (samples[0].0, samples[samples.len() - 1].0);
        // where the satellite never comes
        if latitude < first.min(last) || latitude > first.max(last) { return if self.retrograde { -ground.east() } else { ground.east() }; }
        let (mut low, mut high) = (0, samples.len() - 1);
        while high - low > 1 {
            let middle = (high + low) / 2;
            if (first < last) ^ (samples[middle].0 > latitude) { low = middle; } else { high = middle; }
        }
        let mut track = Hermite::<4, 6>::new();
        for (x, y) in &samples[low.saturating_sub(1).min(samples.len() - 4)..][..4] { track.add(*x, &[*y]); }
        let [x, y, z, vx, vy, vz] = track.at(latitude);
        let turn = Rotation::aligning([Vector3::PLUS_K, Vector3::new(x, y, z)], [Vector3::PLUS_K, position]);
        turn.apply(Vector3::new(vx, vy, vz)).normalize()
    }
}
