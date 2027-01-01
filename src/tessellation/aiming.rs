//! Directions of the tiles.
use super::{on_ground, on_sphere};
use crate::attitude::Attitude;
use crate::ellipsoid::{Ellipsoid, Geodetic};
use crate::errors::Error;
use crate::events::{Change, Detector, Fleet, Interval, Measure, Scene, Search};
use crate::frames::{Earth, FullTransform};
use crate::math::fast::sin_cos;
use crate::math::hermite::Hermite;
use crate::math::sphere::{Point, Region};
use crate::math::{Rotation, Vector3};
use crate::orbits::{Elements, Keplerian};
use crate::time::Epoch;
use std::f64::consts::PI;
use std::fmt;
use std::sync::Arc;

/// Where tiles point.
#[derive(Clone, Debug)]
pub enum Aiming {
    /// In the same direction everywhere, given by its cosine and sine, clockwise from north.
    Azimuth([f64; 2]),
    /// Along the field of a dipole on the ground, for zones that contain a pole: the only point without a direction is the dipole.
    Diverted { dipole: Point, moment: Vector3 },
    /// Along the track of a satellite.
    Track(HalfTrack),
    /// As a function says.
    Own(Own),
}

/// The direction of tiles at a position on the ground, whose coordinates are given too: a unit vector along the ground. `None` if there is none.
type Direction = dyn Fn(Vector3, &Geodetic) -> Option<Vector3> + Send + Sync;

/// Directions by a function, and the points where it has none (`TileAiming`).
#[derive(Clone)]
pub struct Own { singular: Vec<Geodetic>, direction: Arc<Direction> }

impl fmt::Debug for Own { fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result { f.debug_struct("Own").field("singular", &self.singular).finish_non_exhaustive() } }

/// The track of a satellite on the ground from the lowest latitude to the highest or back.
#[derive(Clone, Debug)]
pub struct HalfTrack { /// Latitude, position and velocity.
    samples: Vec<(f64, [f64; 6])>, retrograde: bool }

const SAMPLES: f64 = 1000.0;
const POLES: [Geodetic; 2] = [Geodetic { latitude: 0.5 * PI, longitude: 0.0, altitude: 0.0 }, Geodetic { latitude: -0.5 * PI, longitude: 0.0, altitude: 0.0 }];

impl Aiming {
    pub fn azimuth(azimuth: f64) -> Self { let (s, c) = sin_cos(azimuth); Self::Azimuth([c, s]) }

    /// Around a zone, with the dipole opposite to the center of the smallest cap around it.
    pub fn around(zone: &Region) -> Result<Self, Error> { Ok(Self::diverted(zone.cap()?.center.opposite())) }

    /// By a function that gives a unit vector along the tile. A zone must not contain any of the `singular` points.
    pub fn own(singular: Vec<Geodetic>, direction: impl Fn(Vector3, &Geodetic) -> Option<Vector3> + Send + Sync + 'static) -> Self {
        Self::Own(Own { singular, direction: Arc::new(direction) })
    }

    /// `dipole` should be far from the zone, as in [`Self::around`].
    pub fn diverted(dipole: Point) -> Self { Self::Diverted { dipole, moment: dipole.vector.orthogonal() } }

    /// Along the first complete half of the track after the date of an orbit, `ascending` or not. An error if there is none within three periods.
    pub fn along_track(earth: &Earth, body: Ellipsoid, date: Epoch, orbit: Keplerian, mu: f64, ascending: bool) -> Result<Self, Error> {
        HalfTrack::find(earth, body, date, orbit, mu, ascending).map(Self::Track).ok_or_else(|| Error::unchecked("an orbit without a whole half of a track in three periods"))
    }

    /// Points where there is no direction.
    pub(super) fn singular_points(&self) -> Vec<Geodetic> {
        match self { Self::Diverted { dipole, .. } => vec![on_ground(dipole)], Self::Own(own) => own.singular.clone(), _ => POLES.to_vec() }
    }

    /// The unit vector along the tile at a point on the ground; not numbers where a function gives none.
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
            Self::Own(own) => (own.direction)(position, ground).unwrap_or(Vector3::new(f64::NAN, f64::NAN, f64::NAN)),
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
            let (p, v) = orbit.with_mean().shifted(mu, at.since(date)).position_velocity(mu);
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

#[cfg(test)]
mod tests {
    use super::*;
    use crate::errors::{Orekit, Own};
    use crate::tessellation::{zone, Size, Tessellator};

    #[test]
    fn own_directions_make_tiles_as_built_in_ones() {
        let at = |(latitude, longitude): (f64, f64)| Geodetic { latitude, longitude, altitude: 0.0 };
        let zone = zone(&[(0.5, 0.0), (0.5, 0.1), (0.6, 0.1), (0.6, 0.0)].map(at), 1e-10).unwrap();
        let tiles = |aiming: Aiming| Tessellator { body: Ellipsoid::WGS84, aiming: &aiming, quantization: 2 }.tiles(&zone, Size { width: 2e5, length: 2e5 }, Size { width: 0.0, length: 0.0 }, [false; 2]);
        let north = tiles(Aiming::own(POLES.to_vec(), |_, g| Some(g.north()))).unwrap();
        assert!(!north.is_empty());
        assert_eq!(format!("{north:?}"), format!("{:?}", tiles(Aiming::own(Vec::new(), |_, g| Some(Vector3::combine([1.0, 0.0], [g.north(), g.east()])))).unwrap()));
        assert!(tiles(Aiming::own(Vec::new(), |_, _| None)).unwrap_err().is(Own::Told));
        assert!(tiles(Aiming::own(vec![at((0.55, 0.05))], |_, g| Some(g.north()))).unwrap_err().is(Orekit::CannotComputeAimingAtSingularPoint));
        assert!(tiles(Aiming::around(&zone).unwrap()).is_ok());
    }
}
