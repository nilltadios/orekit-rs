//! Celestial and Earth-fixed frames of the IERS 1996, 2003 and 2010 conventions, and TEME.
//!
//! Orekit's ready-made frames interpolate between cached points, so their last digits depend on which
//! dates were asked before. This module always computes the exact transform, which is what Orekit's
//! `FramesFactory.getNonInterpolatingTransform` returns. Passing a [`NutationGrid`] trades the last bits
//! (at most 3.3e-16 rad, see `examples/frames.rs`) for speed.
mod accelerated;
mod conventions;
#[doc(hidden)]
pub mod dual;
mod earth;
mod eop;
mod eop_c04;
mod eop_files;
mod equinox;
mod field;
mod grid;
#[doc(hidden)]
pub mod heap;
mod interpolated;
pub mod prediction;
pub(crate) mod poisson;
mod realizations;
mod series;
mod shift;
pub(crate) mod sidereal;
mod tables;
mod transform;
mod tree;
mod varying;
pub(crate) use varying::turning_to_teme;
pub use conventions::Conventions;
pub use earth::{EarthFrame, FieldDetail};
pub use eop::{Eop, EopEntry, EopKind, EopValues};
pub use eop_files::EopFormat;
pub(crate) use eop_files::{dated, row, Days};
pub use equinox::{gcrf_to_eme2000, gcrf_to_teme, teme_to_gcrf, teme_to_gcrf_static};
pub use field::{FieldKinematicTransform, FieldStaticTransform, FieldTransform, FieldTransformGenerator};
pub use grid::{NutationGrid, TemeGrid};
pub use interpolated::{Conditions, Grid, Interpolating, Shifting};
pub use realizations::{Helmert, ItrfVersion, ItrfVersions};
pub use shift::{Drift, EarthShift};
pub use sidereal::earth_rotation_angle;
pub use transform::{Chain, FullTransform, StaticTransform, Transform};
pub(crate) use tree::Track;
pub use tree::{FieldLevel, FieldProvider, FieldTree, Frame, FrameError, Hanging, Level, ElementsPath, Mover, OrbitPath, Orphan, Path, Provider, Tree, on_elements, on_orbit};
pub(crate) use transform::between_boxed;
#[doc(hidden)]
pub use transform::between;

use crate::ccsds::Motion;
use crate::math::fast::{atan2, sin_cos, TWO_PI};
use crate::math::{Convention, Rotation, Vector3};
use crate::time::{Epoch, Utc, JULIAN_CENTURY, JULIAN_DAY};

/// Rotation from one frame to another, with the angular velocity of the second relative to the first
/// (expressed in the second).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Spin { pub rotation: Rotation, pub rate: Vector3 }

impl Spin {
    pub const IDENTITY: Self = Self { rotation: Rotation::IDENTITY, rate: Vector3::ZERO };
    pub fn position(&self, p: Vector3) -> Vector3 { self.rotation.apply(p) }
    pub fn position_velocity(&self, p: Vector3, v: Vector3) -> (Vector3, Vector3) {
        let p = self.rotation.apply(p);
        (p, self.rotation.apply(v) - self.rate.cross(p))
    }
    /// This change of frame followed by `next`.
    pub fn then(&self, next: &Self) -> Self {
        Self { rotation: self.rotation.compose(next.rotation, Convention::FrameTransform), rate: next.rate + next.rotation.apply(self.rate) }
    }
    /// The constant rotation `first` followed by this change of frame.
    pub fn after(&self, first: Rotation) -> Self {
        Self { rotation: first.compose(self.rotation, Convention::FrameTransform), rate: self.rate }
    }
    pub fn inverse(&self) -> Self {
        Self { rotation: self.rotation.revert(), rate: -self.rotation.apply_inverse(self.rate) }
    }
}

const ERA_1A: f64 = TWO_PI / JULIAN_DAY;
const ERA_1B: f64 = ERA_1A * 0.00273781191135448;
const ERA_RATE: f64 = ERA_1A + ERA_1B;

/// Earth rotation angle, given UT1-TAI in seconds.
fn era_from_ut1(date: Epoch, ut1_tai: f64) -> f64 {
    let dt = date.0.to_f64();
    let whole = 86400.0 * (dt as i64 / 86400) as f64;
    let rest = (dt - whole) + ut1_tai;
    TWO_PI * 0.7790572732640 + ERA_1A * rest + ERA_1B * (whole + rest)
}

/// Earth orientation: leap seconds plus the IERS history, which also says which conventions apply.
pub struct Earth { pub utc: Utc, pub eop: Eop }

impl Earth {
    /// GCRF to CIRF: precession, nutation and frame bias. A grid only serves the 2010 conventions.
    pub fn gcrf_to_cirf(&self, date: Epoch, e: &EopValues, grid: Option<&NutationGrid>) -> Rotation {
        let grid = grid.filter(|_| self.eop.conventions == Conventions::Iers2010);
        let [x, y, s] = grid.and_then(|g| g.at(date)).unwrap_or_else(|| self.eop.conventions.pole(date));
        let (x, y) = (x + e.dx, y + e.dy);
        let s = s - x * y / 2.0;
        let r2 = x * x + y * y;
        let z = 1.0 + (1.0 - r2).sqrt();
        let r = r2.sqrt();
        let (sin, cos) = sin_cos(0.5 * (s + atan2(y, x)));
        let xr = x + r;
        let (xc, xs, yc, ys) = (xr * cos, xr * sin, y * cos, y * sin);
        Rotation::normalized(z * (xc + ys), -r * (yc + xs), r * (xc - ys), z * (yc - xs))
    }

    /// UT1-TAI in seconds.
    pub fn ut1_tai(&self, date: Epoch, e: &EopValues) -> f64 {
        (self.utc.offset_from_tai(date) + crate::time::TimeOffset::from_f64(e.ut1_utc)).to_f64()
    }

    /// CIRF to TIRF: rotation about the pole.
    pub fn cirf_to_tirf(&self, date: Epoch, e: &EopValues) -> Spin {
        self.turning(era_from_ut1(date, self.ut1_tai(date, e)), e)
    }

    /// Rotation by `angle` about the pole, at the rate of the Earth.
    fn turning(&self, angle: f64, e: &EopValues) -> Spin {
        let rate = 7.292115146706979e-5 * (1.0 - e.lod / JULIAN_DAY);
        Spin { rotation: Rotation::from_axis_angle(Vector3::PLUS_K, angle, Convention::FrameTransform),
            rate: Vector3::new(rate * 0.0, rate * 0.0, rate) }
    }

    /// TIRF to ITRF: polar motion.
    pub fn tirf_to_itrf(&self, date: Epoch, e: &EopValues) -> Rotation {
        const S_PRIME_RATE: f64 = -47e-6 * (TWO_PI / 1296000.0);
        let c = Convention::FrameTransform;
        let turn = |axis, angle| Rotation::from_axis_angle(axis, angle, c);
        let s = -S_PRIME_RATE * (date.since(Epoch::J2000) / JULIAN_CENTURY);
        turn(Vector3::PLUS_I, e.y).compose(turn(Vector3::PLUS_J, e.x).compose(turn(Vector3::PLUS_K, s), c), c).revert()
    }

    /// GCRF to ITRF; exact without a grid.
    pub fn gcrf_to_itrf(&self, date: Epoch, grid: Option<&NutationGrid>) -> Spin {
        self.gcrf_to_itrf_with(date, &self.eop.at(date), grid)
    }

    /// GCRF to ITRF with accelerations, which only come from putting the rotations together.
    pub fn gcrf_to_itrf_full(&self, date: Epoch) -> FullTransform {
        let e = self.eop.at(date);
        let step = |turn| FullTransform { turn, ..FullTransform::IDENTITY };
        let spin = self.cirf_to_tirf(date, &e);
        let below = step(Motion::uniform(spin.rotation, spin.rate)).then(&step(Motion::still(self.tirf_to_itrf(date, &e))));
        step(Motion::still(self.gcrf_to_cirf(date, &e, None))).then(&below)
    }

    /// The same for Earth orientation parameters already looked up.
    pub fn gcrf_to_itrf_with(&self, date: Epoch, e: &EopValues, grid: Option<&NutationGrid>) -> Spin {
        let c = Convention::FrameTransform;
        let polar = self.tirf_to_itrf(date, e);
        let spin = self.cirf_to_tirf(date, e);
        // the rate of the polar motion, zero, makes a negative zero positive
        Spin { rotation: self.gcrf_to_cirf(date, e, grid).compose(spin.rotation.compose(polar, c), c), rate: Vector3::ZERO + polar.apply(spin.rate) }
    }
}

/// The changes of frame offered to other languages, by number.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Change { GcrfToItrf, ItrfToGcrf, TemeToGcrf, TemeToItrf }

impl Change {
    pub fn from_id(id: i32) -> Option<Self> {
        [Self::GcrfToItrf, Self::ItrfToGcrf, Self::TemeToGcrf, Self::TemeToItrf].get(usize::try_from(id).ok()?).copied()
    }
    pub fn at(self, earth: &Earth, date: Epoch, grid: Option<&NutationGrid>) -> Spin {
        match self {
            Self::GcrfToItrf => earth.gcrf_to_itrf(date, grid),
            Self::ItrfToGcrf => earth.gcrf_to_itrf(date, grid).inverse(),
            Self::TemeToGcrf => teme_to_gcrf(date),
            Self::TemeToItrf => teme_to_gcrf(date).then(&earth.gcrf_to_itrf(date, grid)),
        }
    }
}

/// Transforms for many dates on several threads, `f` being called once per date.
pub fn map_dates<T: Send>(dates: &[Epoch], out: &mut [T], threads: usize, f: impl Fn(Epoch) -> T + Sync) {
    let share = dates.len().div_ceil(threads.max(1)).max(1);
    let run = |d: &[Epoch], o: &mut [T]| for (o, &d) in o.iter_mut().zip(d) { *o = f(d); };
    if share >= dates.len() { return run(dates, out); }
    std::thread::scope(|s| for (d, o) in dates.chunks(share).zip(out.chunks_mut(share)) { s.spawn(|| run(d, o)); });
}
