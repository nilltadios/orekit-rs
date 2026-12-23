//! Forces that few propagations need. They act after the usual ones of [`Forces`](crate::propagation::Forces) and before the
//! engines of its manoeuvres, one at a time in the order given.
pub mod craft;
pub mod gravity;
pub mod light;

pub use craft::{Craft, Facing, Hull, Panel, Panels};
pub use light::{Hiding, Light, Place, Rediffused, Shadow, Solar};

use crate::atmosphere::{msis::Seasons, wind, Atmosphere};
use crate::attitude::Attitude;
use crate::bodies::Ephemeris;
use crate::ellipsoid::Ellipsoid;
use crate::frames::{Earth, Spin};
use crate::math::{Rotation, Vector3};
use crate::propagation::Event;
use crate::time::Epoch;

/// A satellite at one date, in GCRF. `attitude` leads from there to its own axes, if a force needs it.
#[derive(Clone, Copy, Debug)]
pub struct Satellite { pub date: Epoch, pub p: Vector3, pub v: Vector3, pub mass: f64, pub attitude: Rotation }

pub enum Force<'a> {
    /// Dragging of space by the turning Earth, given the central attraction (`LenseThirringRelativity`).
    LenseThirring { gm: f64 },
    /// Curvature of space by the Sun, given its attraction (`DeSitterRelativity`).
    DeSitter { gm: f64, ephemeris: &'a Ephemeris },
    /// The flattening of the Earth alone (`J2OnlyPerturbation`).
    OnlyJ2 { gm: f64, radius: f64, j2: f64 },
    /// What GCRF adds because it falls with the Earth, as seen from the barycentre of the solar system (`InertialForces`).
    Falling(&'a Ephemeris),
    /// Pressure of sunlight with a choice of shadows (`SolarRadiationPressure`, `RadiationPressureModel`).
    Light(Light<'a>),
    /// Light and heat from the Earth (`KnockeRediffusedForceModel`).
    Rediffused(Rediffused<'a>),
    /// Empirical pressure of sunlight for navigation satellites (`ECOM2`).
    Solar(Solar<'a>),
    /// Drag by any model of the air, on a sphere or on panels (`DragForce`).
    Air { atmosphere: Atmosphere<'a>, ellipsoid: Ellipsoid, hull: Hull<'a> },
}

/// The additional forces on one satellite.
pub struct More<'a> { pub forces: Vec<Force<'a>>, pub earth: &'a Earth, pub attitude: Attitude }

impl More<'_> {
    /// Whether any force depends on the orientation of the Earth.
    pub(crate) fn turns(&self) -> bool {
        self.forces.iter().any(Force::turns) || self.oriented() && matches!(self.attitude, Attitude::Nadir(_) | Attitude::Centre(_))
    }

    /// Whether any force depends on the attitude.
    pub(crate) fn oriented(&self) -> bool { self.forces.iter().any(Force::oriented) }

    /// The number of the force and its own number for each event.
    pub(crate) fn events(&self) -> Vec<(usize, usize)> {
        self.forces.iter().enumerate().flat_map(|(i, f)| (0..f.events().len()).map(move |k| (i, k))).collect()
    }
}

/// The Earth at the date of a satellite, only as a force needs it.
pub(crate) struct Ground<'a> { pub earth: &'a Earth, /// From GCRF to Earth-fixed.
    pub spin: Spin }

impl Force<'_> {
    /// Whether it depends on the orientation of the Earth.
    pub(crate) fn turns(&self) -> bool {
        match self {
            Self::LenseThirring { .. } | Self::OnlyJ2 { .. } | Self::Air { .. } => true,
            Self::Light(l) => l.turns(),
            _ => false,
        }
    }

    /// Whether it depends on the attitude.
    pub(crate) fn oriented(&self) -> bool {
        match self {
            Self::Light(l) => l.craft.turns(),
            Self::Rediffused(r) => r.craft.turns(),
            Self::Air { hull, .. } => hull.turns(),
            _ => false,
        }
    }

    /// Acceleration in GCRF. `seasons` is kept between calls.
    pub(crate) fn acceleration(&self, s: &Satellite, ground: &Ground, seasons: &mut Seasons) -> Vector3 {
        let earth = ground.spin.rotation;
        match self {
            Self::LenseThirring { gm } => gravity::lense_thirring(*gm, s, earth),
            Self::DeSitter { gm, ephemeris } => gravity::de_sitter(*gm, ephemeris, s),
            Self::OnlyJ2 { gm, radius, j2 } => earth.apply_inverse(gravity::only_j2(earth.apply(s.p), *gm, *radius, *j2)),
            Self::Falling(ephemeris) => gravity::falling(ephemeris, s.date),
            Self::Light(l) => l.acceleration(s, earth),
            Self::Rediffused(r) => r.acceleration(s),
            Self::Solar(e) => e.acceleration(s),
            Self::Air { atmosphere, ellipsoid, hull } => {
                let p = ground.spin.position(s.p);
                hull.pushed(s, atmosphere.density(ground.earth, ellipsoid, s.date, p, &ground.spin, seasons), wind(p, s.v, &ground.spin))
            }
        }
    }

    /// Where the integration restarts, because the force has a corner.
    pub(crate) fn events(&self) -> Vec<Event> {
        match self {
            Self::Light(l) => l.events(),
            Self::Solar(e) => e.events(),
            _ => Vec::new(),
        }
    }

    /// Zero when event `k` occurs.
    pub(crate) fn switch(&self, k: usize, s: &Satellite, earth: Rotation) -> f64 {
        match self {
            Self::Light(l) => l.switch(k, s, earth),
            Self::Solar(e) => e.switch(k, s),
            _ => f64::NAN,
        }
    }
}
