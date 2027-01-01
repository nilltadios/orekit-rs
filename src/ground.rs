//! Satellites seen from stations on the ground: azimuth, elevation, range and range rate, as computed by Orekit's
//! `TopocentricFrame` below the exact Earth-fixed frame.
mod field;

use crate::ellipsoid::lines::not_between;
use crate::ellipsoid::{Ellipsoid, Geodetic};
use crate::errors::Error;
use crate::frames::{teme_to_gcrf, teme_to_gcrf_static, Chain, Earth, FullTransform, Spin, StaticTransform, Transform};
use crate::math::fast::{atan2, sin_cos, TWO_PI};
use crate::math::roots::{solve_to, Accuracy};
use crate::math::{Convention, Rotation, Vector3};
use crate::time::Epoch;

/// Where a station is, seen from some frame: positions are first moved by `offset`, then rotated to the axes east,
/// north and zenith.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Station { pub offset: Vector3, pub rotation: Rotation }

/// A station that moves in the frame it is seen from; `drift` is the rate of `offset`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct MovingStation { pub offset: Vector3, pub drift: Vector3, pub spin: Spin }

/// Azimuth from north towards east and elevation (rad), distance (m) and its rate (m/s).
#[derive(Clone, Copy, Debug, PartialEq)]
#[repr(C)]
pub struct Look { pub azimuth: f64, pub elevation: f64, pub range: f64, pub range_rate: f64 }

/// Azimuth from north towards east, elevation (rad) and distance (m).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Tracking { pub azimuth: f64, pub elevation: f64, pub range: f64 }

impl Tracking {
    /// Where a point is, given by its coordinates towards east, north and the zenith.
    pub fn new(local: Vector3) -> Self {
        let azimuth = atan2(local.x, local.y);
        Self { azimuth: if azimuth < 0.0 { azimuth + TWO_PI } else { azimuth }, elevation: local.delta(), range: local.norm() }
    }

    /// Coordinates towards east, north and the zenith.
    pub fn position(&self) -> Vector3 {
        let ((sa, ca), (se, ce)) = (sin_cos(self.azimuth), sin_cos(self.elevation));
        Vector3::new(self.range * ce * sa, self.range * ce * ca, self.range * se)
    }
}

impl Station {
    /// A station fixed to the Earth, in the Earth-fixed frame.
    pub fn new(earth: &Ellipsoid, latitude: f64, longitude: f64, altitude: f64) -> Self {
        Self::at(earth, &Geodetic::normalized(latitude, longitude, altitude))
    }

    /// The same for coordinates in the usual ranges, which must not be brought there twice: next to a longitude of 180 degrees that changes them.
    pub(crate) fn at(earth: &Ellipsoid, p: &Geodetic) -> Self {
        Self { offset: -earth.position(p), rotation: Rotation::aligning([p.east(), p.zenith()], [Vector3::PLUS_I, Vector3::PLUS_K]) }
    }

    /// The same station seen from a frame that `first` turns into the present one.
    pub fn after(&self, first: Rotation) -> Self {
        Self { offset: first.apply_inverse(self.offset), rotation: first.compose(self.rotation, Convention::FrameTransform) }
    }

    /// The change from the Earth-fixed frame to east, north and zenith at the station.
    pub fn frame(&self) -> StaticTransform { StaticTransform { translation: self.offset, rotation: self.rotation } }

    /// The point that is seen from the station in some direction and distance.
    pub fn point(&self, earth: &Ellipsoid, sight: Tracking) -> Geodetic {
        earth.geodetic(self.frame().inverse().position(sight.position()))
    }

    /// The point in some direction where a satellite at `radius` from the center of the Earth is seen. An error if there is none.
    pub fn limit(&self, earth: &Ellipsoid, radius: f64, azimuth: f64, elevation: f64) -> Result<Geodetic, Error> {
        const CLOSE: f64 = 0.001;
        let at = |range| self.point(earth, Tracking { azimuth, elevation, range });
        let accuracy = Accuracy { absolute: CLOSE, relative: CLOSE / Ellipsoid::WGS84.radius, value: CLOSE };
        let (beyond, ends) = (|range| earth.position(&at(range)).norm() - radius, [0.0, 2.0 * radius]);
        solve_to(beyond, (ends[0], ends[1]), accuracy, 1000).map(at).ok_or_else(|| not_between(ends, beyond(ends[0]), beyond(ends[1])))
    }

    /// Position and velocity of the station in a frame, given the change from there to the Earth-fixed frame.
    pub fn state(&self, to_ground: &Transform) -> (Vector3, Vector3) {
        to_ground.then(&Transform { translation: self.offset, velocity: Vector3::ZERO, spin: self.at_rest().spin }).inverse().position_velocity(Vector3::ZERO, Vector3::ZERO)
    }

    /// The change of frame back.
    pub fn inverse(&self) -> Self { Self { offset: -self.rotation.apply(self.offset), rotation: self.rotation.revert() } }

    /// The same with the acceleration.
    pub fn full_state(&self, to_ground: &FullTransform) -> [Vector3; 3] { to_ground.then(&self.frame().into()).inverse().apply([Vector3::ZERO; 3]) }

    /// East, north and zenith coordinates of a position.
    pub fn local(&self, p: Vector3) -> Vector3 { self.rotation.apply(self.offset + p) }

    pub fn elevation(&self, p: Vector3) -> f64 { self.local(p).delta() }

    pub fn at_rest(&self) -> MovingStation {
        MovingStation { offset: self.offset, drift: Vector3::ZERO, spin: Spin { rotation: self.rotation, rate: Vector3::ZERO } }
    }
}

impl MovingStation {
    /// The same station seen from a frame that `first` turns into the present one.
    pub fn after(&self, first: &Spin) -> Self {
        Self { offset: first.rotation.apply_inverse(self.offset),
            drift: first.rotation.apply_inverse(self.drift + first.rate.cross(self.offset)), spin: first.then(&self.spin) }
    }

    pub fn range_rate(&self, p: Vector3, v: Vector3) -> f64 {
        let (p, v) = self.spin.position_velocity(self.offset + p, v + self.drift);
        p.dot(v) / p.norm()
    }
}

/// The frame satellite states are given in.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Source { Itrf, Gcrf, Teme }

/// Looks from every station to every satellite at every date. `states` (x, y, z, vx, vy, vz) holds all dates of the
/// first satellite, then of the second and so on, as `propagate_grid` writes them. `out` holds, for each date and then
/// each station, all satellites. The frames are computed once per date, and each station's place in them once per date.
pub fn look(earth: &Earth, source: Source, stations: &[Station], dates: &[Epoch], states: &[[f64; 6]], out: &mut [Look], threads: usize) {
    let satellites = states.len() / dates.len().max(1);
    let row = stations.len() * satellites;
    if row == 0 { return; }
    let run = |first: usize, out: &mut [Look]| for (k, out) in out.chunks_exact_mut(row).enumerate() {
        let date = dates[first + k];
        let itrf = (source != Source::Itrf).then(|| earth.gcrf_to_itrf(date, None));
        let teme = (source == Source::Teme).then(|| (teme_to_gcrf_static(date), teme_to_gcrf(date)));
        for (station, out) in stations.iter().zip(out.chunks_exact_mut(satellites)) {
            let (mut fixed, mut moving) = (*station, station.at_rest());
            if let Some(q) = &itrf { (fixed, moving) = (fixed.after(q.rotation), moving.after(q)); }
            if let Some((q, spin)) = &teme { (fixed, moving) = (fixed.after(*q), moving.after(spin)); }
            for (i, o) in out.iter_mut().enumerate() {
                let s = states[i * dates.len() + first + k];
                let (p, v) = (Vector3::new(s[0], s[1], s[2]), Vector3::new(s[3], s[4], s[5]));
                let Tracking { azimuth, elevation, range } = Tracking::new(fixed.local(p));
                *o = Look { azimuth, elevation, range, range_rate: moving.range_rate(p, v) };
            }
        }
    };
    let share = dates.len().div_ceil(threads.max(1));
    if share == dates.len() { return run(0, out); }
    std::thread::scope(|s| for (i, out) in out.chunks_mut(share * row).enumerate() { s.spawn(move || run(i * share, out)); });
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_point_is_seen_where_it_was_put() {
        let earth = Ellipsoid::WGS84;
        let station = Station::new(&earth, 0.8, 0.1, 200.0);
        let sight = Tracking { azimuth: 4.0, elevation: 0.3, range: 2e6 };
        let seen = Tracking::new(station.local(earth.position(&station.point(&earth, sight))));
        assert!((seen.azimuth - 4.0).abs() < 1e-14 && (seen.elevation - 0.3).abs() < 1e-14 && (seen.range - 2e6).abs() < 1e-8);
        let far = station.limit(&earth, 7e6, 4.0, 0.3).unwrap();
        assert!((earth.position(&far).norm() - 7e6).abs() < 1e-2);
        assert!(station.limit(&earth, 6e6, 4.0, 0.3).is_err());
        let (p, v) = station.state(&Transform::IDENTITY);
        assert!((p + station.offset).norm() < 1e-8 && v.norm() == 0.0);
    }
}
