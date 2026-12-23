//! Forces that few propagations need. They act after the usual ones of [`Forces`](crate::propagation::Forces) and before the
//! engines of its manoeuvres, one at a time in the order given.
pub mod gravity;
pub mod light;

pub use light::{Craft, Hiding, Light, Place, Rediffused, Shadow, Solar};

use crate::bodies::Ephemeris;
use crate::frames::Earth;
use crate::math::{Rotation, Vector3};
use crate::propagation::Event;
use crate::time::Epoch;

/// A satellite at one date, in GCRF.
#[derive(Clone, Copy, Debug)]
pub struct Satellite { pub date: Epoch, pub p: Vector3, pub v: Vector3, pub mass: f64 }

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
}

/// The additional forces on one satellite.
pub struct More<'a> { pub forces: Vec<Force<'a>>, pub earth: &'a Earth }

impl More<'_> {
    /// Whether any force depends on the orientation of the Earth.
    pub(crate) fn turns(&self) -> bool { self.forces.iter().any(Force::turns) }

    /// The number of the force and its own number for each event.
    pub(crate) fn events(&self) -> Vec<(usize, usize)> {
        self.forces.iter().enumerate().flat_map(|(i, f)| (0..f.events().len()).map(move |k| (i, k))).collect()
    }
}

impl Force<'_> {
    /// Whether it depends on the orientation of the Earth.
    pub(crate) fn turns(&self) -> bool {
        match self {
            Self::LenseThirring { .. } | Self::OnlyJ2 { .. } => true,
            Self::Light(l) => l.turns(),
            _ => false,
        }
    }

    /// Acceleration in GCRF. `earth` is the rotation from there to Earth-fixed axes, if the force needs it.
    pub(crate) fn acceleration(&self, s: &Satellite, earth: Rotation) -> Vector3 {
        match self {
            Self::LenseThirring { gm } => gravity::lense_thirring(*gm, s, earth),
            Self::DeSitter { gm, ephemeris } => gravity::de_sitter(*gm, ephemeris, s),
            Self::OnlyJ2 { gm, radius, j2 } => earth.apply_inverse(gravity::only_j2(earth.apply(s.p), *gm, *radius, *j2)),
            Self::Falling(ephemeris) => gravity::falling(ephemeris, s.date),
            Self::Light(l) => l.acceleration(s, earth),
            Self::Rediffused(r) => r.acceleration(s),
            Self::Solar(e) => e.acceleration(s),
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
