//! Satellites seen from stations on the ground: azimuth, elevation, range and range rate, as computed by Orekit's
//! `TopocentricFrame` below the exact Earth-fixed frame.
use crate::ellipsoid::{Ellipsoid, Geodetic};
use crate::frames::{teme_to_gcrf, teme_to_gcrf_static, Earth, Spin};
use crate::math::fast::{atan2, normalize_angle, sin_cos, TWO_PI};
use crate::math::vector::linear_combination;
use crate::math::{Convention, Rotation, Vector3};
use crate::time::Epoch;
use std::f64::consts::{FRAC_PI_2, PI};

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

impl Station {
    /// A station fixed to the Earth, in the Earth-fixed frame.
    pub fn new(earth: &Ellipsoid, latitude: f64, longitude: f64, altitude: f64) -> Self {
        let mut p = Geodetic { latitude: normalize_angle(latitude, FRAC_PI_2), longitude: normalize_angle(longitude, 0.0), altitude };
        if p.latitude > FRAC_PI_2 {
            // beyond the pole
            p.latitude = PI - p.latitude;
            p.longitude = normalize_angle(longitude + PI, 0.0);
        }
        let (s, c) = sin_cos(p.longitude);
        let (east, zenith) = (Vector3::new(-s, c, 0.0), Vector3::from_angles(p.longitude, p.latitude));
        Self { offset: -earth.position(&p), rotation: align([east, zenith], [Vector3::PLUS_I, Vector3::PLUS_K]) }
    }

    /// The same station seen from a frame that `first` turns into the present one.
    pub fn after(&self, first: Rotation) -> Self {
        Self { offset: first.apply_inverse(self.offset), rotation: first.compose(self.rotation, Convention::FrameTransform) }
    }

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

/// The rotation that takes the plane of two vectors to that of two others, and the first vector to its counterpart.
fn align(from: [Vector3; 2], to: [Vector3; 2]) -> Rotation {
    let base = |[a, b]: [Vector3; 2]| {
        let c = a.cross(b).normalize();
        [a.normalize(), c.cross(a).normalize(), c]
    };
    let (u, v) = (base(from), base(to));
    let row = |v: [f64; 3]| [u.map(|u| u.x), u.map(|u| u.y), u.map(|u| u.z)].map(|u| linear_combination(u, v));
    let m = [row(v.map(|v| v.x)), row(v.map(|v| v.y)), row(v.map(|v| v.z))];
    // start from a component of the quaternion that is not small
    let start = |s: f64| { let q = 0.5 * (s + 1.0).sqrt(); (q, 0.25 / q) };
    let s = [m[0][0] + m[1][1] + m[2][2], m[0][0] - m[1][1] - m[2][2], m[1][1] - m[0][0] - m[2][2], m[2][2] - m[0][0] - m[1][1]];
    let (d0, d1, d2) = (m[1][2] - m[2][1], m[2][0] - m[0][2], m[0][1] - m[1][0]);
    let (s0, s1, s2) = (m[2][1] + m[1][2], m[0][2] + m[2][0], m[0][1] + m[1][0]);
    if s[0] > -0.19 {
        let (q, k) = start(s[0]);
        Rotation::new(q, k * d0, k * d1, k * d2)
    } else if s[1] > -0.19 {
        let (q, k) = start(s[1]);
        Rotation::new(k * d0, q, k * s2, k * s1)
    } else if s[2] > -0.19 {
        let (q, k) = start(s[2]);
        Rotation::new(k * d1, k * s2, q, k * s0)
    } else {
        let (q, k) = start(s[3]);
        Rotation::new(k * d2, k * s1, k * s0, q)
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
                let local = fixed.local(p);
                let azimuth = atan2(local.x, local.y);
                *o = Look { azimuth: if azimuth < 0.0 { azimuth + TWO_PI } else { azimuth }, elevation: local.delta(), range: local.norm(),
                    range_rate: moving.range_rate(p, v) };
            }
        }
    };
    let share = dates.len().div_ceil(threads.max(1));
    if share == dates.len() { return run(0, out); }
    std::thread::scope(|s| for (i, out) in out.chunks_mut(share * row).enumerate() { s.spawn(move || run(i * share, out)); });
}
