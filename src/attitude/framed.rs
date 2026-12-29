//! Attitude laws that can be asked in any frame of a [`Tree`], and whose own frames may be any of its frames: the counterpart of
//! `AttitudeProvider.getAttitude` with a satellite that moves in a third frame.
//!
//! Whether a law works in its own frame and changes to the wanted one afterwards, or works in the wanted one, shows in the last bits, also in those of a law
//! asked in its own frame. For satellites and laws in GCRF alone [`super::Law`] does the same with less work.
//!
//! ```
//! # use orekit_rs::attitude::{Framed, Sky};
//! # use orekit_rs::frames::{on_orbit, Tree};
//! # use orekit_rs::lof::Lof;
//! # use orekit_rs::math::{Rotation, Vector3};
//! # use orekit_rs::orbits::Orbit;
//! # use orekit_rs::propagation::Variables;
//! # use orekit_rs::time::{Epoch, Utc};
//! # let utc = Utc::parse_tai_utc_dat(" 1972 JAN  1 =JD 2441317.5  TAI-UTC=  10.0       S + (MJD - 41317.) X 0.0      S\n").unwrap();
//! let mut tree = Tree::new(&utc);
//! let teme = tree.teme();
//! let orbit = Orbit::from_motion(Variables::Cartesian, Vector3::new(7e6, 0.0, 0.0), Vector3::new(0.0, 7e3, 2e3), Vector3::ZERO, 3.986004415e14).unwrap();
//! let satellite = on_orbit(teme, orbit, Epoch::J2000);
//! let law = Framed::Local { inertial: Tree::GCRF, axes: Lof::from_name("LVLH").unwrap(), offset: Rotation::IDENTITY };
//! law.check(&tree).unwrap();
//! let attitude = law.motion(&Sky::new(&tree), &satellite, Epoch::J2000.shifted(60.0), teme).unwrap();
//! ```
mod field;
mod following;
mod ground;
mod looks;
mod sky;
mod switching;
pub use field::{FieldSky, Seen};
pub use following::{Following, Relay};
pub use ground::Ground;
pub use looks::{Aligned, Look};
pub use sky::{Mark, Sky};
pub use switching::{Blender, Blending, Event, Switching, Transition};

use super::{celestial, spinning, Motion, State, Table, TorqueFree};
use crate::frames::{Frame, FrameError, FullTransform, Mover, Path, StaticTransform, Tree};
use crate::gnss::attitude::Steering;
use crate::lof::Lof;
use crate::math::{Convention, Rotation, Vector3};
use crate::time::Epoch;
use std::fmt;
use std::sync::{Arc, Mutex, PoisonError};

/// A satellite, or anything else that moves in some frame.
pub type Moving<'m> = Mover<dyn Path + 'm>;

/// An attitude law with the frames in which it works.
#[derive(Clone)]
pub enum Framed {
    /// Along the axes of a frame (`FrameAlignedProvider`), see also [`Framed::fixed`].
    Along(Frame),
    /// Turning on from a motion at a date, relative to a frame (`FixedRate`).
    Turning(Frame, Epoch, Motion),
    /// Local axes, followed by a constant rotation (`LofOffset`).
    Local { inertial: Frame, axes: Lof, offset: Rotation },
    /// Another law, turning about an axis of the satellite at a rate (rad/s) since a date (`SpinStabilized`).
    Spinning { base: Box<Framed>, start: Epoch, axis: Vector3, rate: f64 },
    /// Towards the ground.
    Ground(Ground),
    /// See [`celestial`] (`CelestialBodyPointed`); `sky` is given in the frame.
    Celestial { frame: Frame, body: Mark, sky: Vector3, pointing: Vector3, phasing: Vector3 },
    /// `AlignedAndConstrained`.
    Aligned(Box<Aligned>),
    /// Attitudes at some dates (`TabulatedProvider`, `TabulatedLofOffset`). There is none outside of the table.
    Table(Table, Relative),
    /// Laws that each hold from a date on, the first one also before; in the order of the dates, see [`Framed::joined`].
    Joined(Vec<(Epoch, Framed)>),
    /// Laws that follow each other when something happens.
    Switching(Switching),
    /// A navigation satellite with its turns at noon and midnight, for which the Sun is seen from `inertial` (`GNSSAttitudeProvider`). It remembers the turns, also for its clones.
    Navigation { inertial: Frame, sun: Mark, steering: Arc<Mutex<Steering>> },
    /// Without torque, relative to a frame (`TorqueFree`).
    Free(Frame, TorqueFree),
    /// The rotation of another law without its rates (`AttitudeProviderModifier.getFrozenAttitudeProvider`).
    Frozen(Box<Framed>),
    /// Another law as it is (`AttitudeProviderModifier`): the rotation alone is then the one with rates.
    Modified(Box<Framed>),
}

/// What the attitudes of a table are relative to.
#[derive(Clone)]
pub enum Relative {
    /// A frame (`FixedFrameBuilder`).
    To(Frame),
    /// Local axes of the satellite as seen from an inertial frame.
    ToLocal(Frame, Lof),
    /// Something of the user (`AttitudeBuilder`).
    Own(Builder),
}

/// Makes the attitude in a frame at a date, given that of the table.
pub type Builder = Arc<dyn Fn(&Sky<'_>, &Moving<'_>, Epoch, Frame, Motion) -> Option<Motion> + Send + Sync>;

impl Framed {
    /// A constant rotation from the axes of any frame (`FrameAlignedProvider`). As in Orekit this makes a frame.
    pub fn fixed(tree: &mut Tree<'_>, reference: Frame, rotation: Rotation) -> Self {
        Self::Along(tree.fixed(reference, StaticTransform { translation: Vector3::ZERO, rotation }.into(), "", false))
    }

    /// Laws that each hold from a date on, the first one also before (`AggregateBoundedAttitudeProvider`). Of those with the same date the last one counts.
    pub fn joined(mut laws: Vec<(Epoch, Self)>) -> Self {
        laws.sort_by_key(|l| l.0);
        Self::Joined(laws)
    }

    /// Whether Orekit makes the law.
    pub fn check(&self, tree: &Tree<'_>) -> Result<(), Refused> {
        match self {
            Self::Local { inertial, .. } | Self::Table(_, Relative::ToLocal(inertial, _)) => still(tree, *inertial),
            Self::Aligned(law) => still(tree, law.inertial),
            Self::Ground(law) => law.check(tree),
            Self::Spinning { base, .. } | Self::Frozen(base) | Self::Modified(base) => base.check(tree),
            Self::Joined(laws) => laws.iter().try_for_each(|l| l.1.check(tree)),
            Self::Switching(laws) => laws.laws().iter().try_for_each(|l| l.check(tree)),
            _ => Ok(()),
        }
    }

    /// Whether an attitude can depend on the dates that were asked for before. That of something of the user counts too.
    pub(crate) fn remembers(&self) -> bool {
        match self {
            Self::Navigation { .. } | Self::Table(_, Relative::Own(_)) | Self::Switching(_) => true,
            Self::Spinning { base, .. } | Self::Frozen(base) | Self::Modified(base) => base.remembers(),
            Self::Ground(law) => law.sight().is_some_and(Self::remembers),
            Self::Joined(laws) => laws.iter().any(|l| l.1.remembers()),
            _ => false,
        }
    }

    /// The date that the attitude for a date has, which a constant rate rounds.
    pub fn date(&self, date: Epoch) -> Epoch {
        match self {
            Self::Turning(_, start, _) => start.shifted(date.since(*start)),
            Self::Joined(laws) => joined(laws, date).map_or(date, |l| l.date(date)),
            Self::Switching(laws) => laws.date(date),
            Self::Modified(base) | Self::Ground(Ground::Sight { by: base, .. }) => base.date(date),
            _ => date,
        }
    }

    /// The attitude relative to a frame, with the rate and the acceleration as seen from it; `None` where Orekit has none.
    pub fn motion(&self, sky: &Sky<'_>, satellite: &Moving<'_>, date: Epoch, to: Frame) -> Option<Motion> {
        Some(match self {
            Self::Along(frame) => sky.change::<FullTransform>(to, *frame, date)?.turn,
            Self::Turning(frame, start, motion) => {
                let elapsed = date.since(*start);
                sky.turned(motion.shifted(elapsed), *frame, to, start.shifted(elapsed))?
            }
            Self::Local { inertial, axes, offset } => sky.local(*axes, satellite, *inertial, date, to)?.turned(*offset),
            Self::Spinning { axis, .. } if axis.norm() == 0.0 => return None,
            Self::Spinning { base, start, axis, rate } => spinning(base.motion(sky, satellite, date, to)?, *axis, *rate, date.since(*start)),
            Self::Ground(law) => law.motion(sky, satellite, date, to)?,
            Self::Celestial { frame, body, sky: phase, pointing, phasing } => {
                let (satellite, body) = (sky.state(satellite, date, *frame)?, sky.mark(body, date, *frame)?);
                let motion = certain(celestial(satellite, body, *phase, *pointing, *phasing))?;
                if to == *frame { motion } else { motion.after(sky.change::<FullTransform>(to, *frame, date)?.turn) }
            }
            Self::Aligned(law) => law.motion(sky, satellite, date, to)?,
            Self::Table(table, relative) => {
                let offset = table.at(date)?;
                match relative {
                    Relative::To(frame) => offset.after(sky.change::<FullTransform>(to, *frame, date)?.turn),
                    Relative::ToLocal(inertial, axes) => offset.after(sky.local(*axes, satellite, *inertial, date, to)?),
                    Relative::Own(build) => return build(sky, satellite, date, to, offset),
                }
            }
            Self::Navigation { inertial, sun, steering } => {
                let mut steering = steering.lock().unwrap_or_else(PoisonError::into_inner);
                let motion = steering.seen(date, &|date| sky.state(satellite, date, *inertial), &|date| sky.mark(sun, date, *inertial), &|date| sky.mark_place(sun, date, *inertial))?;
                sky.turned(motion, *inertial, to, date)?
            }
            Self::Joined(laws) => return joined(laws, date)?.motion(sky, satellite, date, to),
            Self::Switching(laws) => return laws.motion(sky, satellite, date, to),
            Self::Free(frame, body) => sky.turned(body.at(date), *frame, to, date)?,
            Self::Frozen(base) => Motion::still(base.rotation(sky, satellite, date, to)?),
            Self::Modified(base) => return base.motion(sky, satellite, date, to),
        })
    }

    /// The rotation as Orekit computes it alone, which it does for forces and most events. Many laws then round in another way, and some leave something out:
    /// yaw compensation and steering their turn (F320 in docs/UPSTREAM-FINDINGS.md), and a constant rate has another rotation (F454).
    pub fn rotation(&self, sky: &Sky<'_>, satellite: &Moving<'_>, date: Epoch, to: Frame) -> Option<Rotation> {
        let next = |a: Rotation, b: Rotation| a.compose(b, Convention::FrameTransform);
        Some(match self {
            Self::Along(frame) => sky.axes(to, *frame, date)?,
            Self::Turning(frame, start, motion) => next(motion.shifted(date.since(*start)).rotation, sky.axes(*frame, to, date)?),
            Self::Local { inertial, axes, offset } => {
                let s = sky.along(*axes, satellite, *inertial, date)?;
                next(next(sky.axes(to, *inertial, date)?, axes.rotation(s.position, s.velocity)), *offset)
            }
            Self::Spinning { axis, .. } if axis.norm() == 0.0 => return None,
            Self::Spinning { base, start, axis, rate } => {
                let turn = Rotation::from_axis_angle(*axis, rate * date.since(*start), Convention::FrameTransform);
                next(base.rotation(sky, satellite, date, to)?, turn)
            }
            Self::Ground(law) => law.rotation(sky, satellite, date, to)?,
            Self::Celestial { frame, body, sky: phase, pointing, phasing } => {
                let p = sky.place(satellite, date, *frame)?;
                let rotation = found(Rotation::aligning([sky.mark_place(body, date, *frame)? - p, *phase], [*pointing, *phasing]))?;
                if to == *frame { rotation } else { next(sky.axes(to, *frame, date)?, rotation) }
            }
            Self::Aligned(law) => law.rotation(sky, satellite, date, to)?,
            Self::Joined(laws) => return joined(laws, date)?.rotation(sky, satellite, date, to),
            Self::Switching(laws) => return laws.rotation(sky, satellite, date, to),
            Self::Frozen(base) => return base.rotation(sky, satellite, date, to),
            Self::Table(..) | Self::Free(..) | Self::Navigation { .. } | Self::Modified(_) => self.motion(sky, satellite, date, to)?.rotation,
        })
    }
}

/// The law that holds at a date.
fn joined(laws: &[(Epoch, Framed)], date: Epoch) -> Option<&Framed> {
    let first = laws.first()?.0;
    laws.iter().rfind(|l| l.0 <= date.max(first)).map(|l| &l.1)
}

/// Why there is no such law.
#[derive(Clone, Debug, PartialEq)]
pub enum Refused {
    /// A frame that must be inertial is not.
    Frame(FrameError),
    /// The phasing axis of yaw steering is the one that points at the ground.
    Phasing,
}

impl fmt::Display for Refused {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self { Self::Frame(e) => e.fmt(f), Self::Phasing => f.write_str("the phasing axis must not be along Z") }
    }
}

impl std::error::Error for Refused {}

/// An error for a frame that is not inertial.
fn still(tree: &Tree<'_>, frame: Frame) -> Result<(), Refused> {
    if tree.is_inertial(frame) { Ok(()) } else { Err(Refused::Frame(FrameError::NotInertial(tree.name(frame).into()))) }
}

/// A rotation that was found: two directions along one line give none, and Orekit fails there.
fn found(rotation: Rotation) -> Option<Rotation> { (!rotation.q0.is_nan()).then_some(rotation) }
fn certain(motion: Motion) -> Option<Motion> { found(motion.rotation).map(|_| motion) }

/// The rotation alone of a law that works in an inertial frame first.
fn seen_from(sky: &Sky<'_>, rotation: Rotation, own: Frame, to: Frame, date: Epoch) -> Option<Rotation> {
    if to == own { Some(rotation) } else { Some(rotation.compose(sky.axes(to, own, date)?, Convention::VectorOperator)) }
}
