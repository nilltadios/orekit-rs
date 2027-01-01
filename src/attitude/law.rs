//! Attitude laws by what they look at: the satellite, the Earth and other bodies.
use super::table::Table;
use super::framed::{Framed, Moving, Sky};
use super::{aligned, no_axes, celestial, compensated, facing, span, spinning, steered, Attitude, Direction, Motion, State, Target, TorqueFree};
use crate::bodies::Body;
use crate::ellipsoid::Ellipsoid;
use crate::errors::{Error, Hipparchus, Orekit};
use crate::frames::{Frame, Spin, Tree};
use crate::lof::Lof;
use crate::math::{Convention, Rotation, Vector3};
use crate::time::Epoch;

/// What a satellite that looks at the ground does about its last axis.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Yaw {
    /// Its velocity stays in the XZ plane.
    Free,
    /// See [`compensated`].
    Compensated,
    /// See [`steered`]: towards the Sun, with this phasing axis.
    Steered(Vector3),
}

#[derive(Clone)]
#[allow(clippy::large_enum_variant)] // a satellite has few of them
pub enum Law {
    /// `FrameAlignedProvider`, for a frame that does not turn.
    Fixed(Rotation),
    /// Turning on from a motion at a date (`FixedRate`).
    Turning(Epoch, Motion),
    /// Local axes, followed by a constant rotation (`LofOffset`).
    Local(Lof, Rotation),
    /// Another law, turning about an axis of the satellite at a rate (rad/s) since a date (`SpinStabilized`).
    Spinning { base: Box<Law>, start: Epoch, axis: Vector3, rate: f64 },
    /// `TargetPointing`, `BodyCenterPointing` and `NadirPointing`, also with `YawCompensation` or `YawSteering`.
    Towards(Target, Yaw),
    /// See [`celestial`] (`CelestialBodyPointed`).
    Celestial { body: Body, sky: Vector3, pointing: Vector3, phasing: Vector3 },
    /// See [`aligned`] (`AlignedAndConstrained`).
    Aligned { ellipsoid: Ellipsoid, axes: [Vector3; 2], directions: [Direction; 2] },
    /// Attitudes at some dates, relative to local axes if there are any (`TabulatedProvider`, `TabulatedLofOffset`). There is none outside of the table.
    Table(Table, Option<Lof>),
    /// Laws that each hold from a date on, the first one also before; in the order of the dates (`AggregateBoundedAttitudeProvider`).
    Joined(Vec<(Epoch, Law)>),
    Free(TorqueFree),
    /// One that works in any frames of a tree, which the propagation has to know (`More::seen_in`).
    Framed(Box<Framed>),
}

/// What a law can look at, at one date; everything is computed only for laws that need it.
pub(crate) trait Around {
    fn satellite(&mut self) -> Result<State, Error>;
    /// From GCRF to the Earth-fixed frame.
    fn earth(&mut self) -> Spin;
    fn body(&mut self, body: Body) -> Result<State, Error>;
    /// The attitude by a law that looks at the Earth, for a satellite in another frame than GCRF; `None` if it is in GCRF.
    fn elsewhere(&mut self, _law: &Law, _date: Epoch) -> Option<Result<Motion, Error>> { None }
    /// The frames, how the satellite moves and the frame from which its attitude is seen, if there is a tree.
    fn sky(&mut self) -> Option<(&Sky<'_>, Box<Moving<'_>>, Frame)> { None }
}

impl Law {
    /// Why it cannot be used: a frame that it needs is not in the tree, or Orekit does not accept it.
    pub(super) fn check(&self, tree: Option<&Tree<'_>>) -> Result<(), Error> {
        match self {
            Self::Framed(law) => law.check(tree.ok_or_else(|| Error::refused("a law needs frames that there are not"))?),
            Self::Spinning { base, .. } => base.check(tree),
            Self::Joined(laws) => if laws.is_empty() { Err(Orekit::NotEnoughAttitudeProviders.into()) } else { laws.iter().try_for_each(|l| l.1.check(tree)) },
            _ => Ok(()),
        }
    }

    /// See [`Framed::remembers`].
    pub(super) fn remembers(&self) -> bool {
        match self {
            Self::Framed(law) => law.remembers(),
            Self::Spinning { base, .. } => base.remembers(),
            Self::Joined(laws) => laws.iter().any(|l| l.1.remembers()),
            _ => false,
        }
    }

    /// The date that the attitude for a date has, which a constant rate rounds.
    pub(crate) fn date(&self, date: Epoch) -> Epoch {
        match self {
            Self::Turning(start, _) => start.shifted(date.since(*start)),
            Self::Joined(laws) => joined(laws, date).map_or(date, |l| l.date(date)),
            Self::Framed(law) => law.date(date),
            _ => date,
        }
    }

    /// The attitude as Orekit computes it with its rate.
    pub(crate) fn motion(&self, date: Epoch, around: &mut dyn Around) -> Result<Motion, Error> {
        if let Self::Towards(..) | Self::Aligned { .. } = self && let Some(seen) = around.elsewhere(self, date) { return seen; }
        Ok(match self {
            Self::Fixed(q) => Motion::still(*q),
            Self::Turning(start, motion) => motion.shifted(date.since(*start)),
            Self::Local(axes, offset) => {
                let mut axes = turning(*axes, along(*axes, around)?)?;
                // Orekit puts the turn together with that from a frame to itself, so a negative zero becomes a positive one
                let none = axes.rotation.apply(Vector3::ZERO);
                axes.acceleration = Vector3::combine([1.0, 1.0, -1.0], [axes.acceleration, none, axes.rate.cross(none)]);
                axes.rate = axes.rate + none;
                axes.turned(*offset)
            }
            Self::Spinning { base, start, axis, rate } => {
                let base = base.motion(date, around)?;
                if axis.norm() == 0.0 { return Err(Hipparchus::ZeroNormForRotationAxis.into()); }
                spinning(base, *axis, *rate, date.since(*start))
            }
            Self::Towards(target, yaw) => {
                let (s, earth) = (around.satellite()?, around.earth());
                let target = target.state(s, earth)?;
                match yaw {
                    Yaw::Free => facing(s, target)?,
                    Yaw::Compensated => compensated(s, target, earth)?,
                    Yaw::Steered(phasing) => steered(facing(s, target)?, s, around.body(Body::Sun)?, *phasing)?,
                }
            }
            Self::Celestial { body, sky, pointing, phasing } => {
                let (s, body) = (around.satellite()?, around.body(*body)?);
                Some(celestial(s, body, *sky, *pointing, *phasing)).filter(|m| !m.rotation.q0.is_nan() || span([body.position - s.position, *sky])).ok_or_else(no_axes)?
            }
            Self::Aligned { ellipsoid, axes, directions } => {
                let (sun, s, earth) = (sun_for(directions, around)?, around.satellite()?, around.earth());
                // two directions along one line give no attitude
                Some(aligned(s, sun, ellipsoid, earth, *axes, *directions)).filter(|m| !m.rotation.q0.is_nan() || both(directions, s, sun, ellipsoid, earth.rotation).is_ok_and(span)).ok_or_else(no_axes)?
            }
            Self::Table(table, axes) => {
                let offset = table.at(date)?;
                let Some(axes) = axes else { return Ok(offset) };
                offset.after(turning(*axes, along(*axes, around)?)?)
            }
            Self::Joined(laws) => return joined(laws, date).ok_or(Orekit::NotEnoughAttitudeProviders)?.motion(date, around),
            Self::Free(body) => body.at(date),
            Self::Framed(law) => { let (sky, satellite, to) = around.sky().ok_or_else(no_tree)?; return law.motion(sky, &satellite, date, to); }
        })
    }

    /// The rotation as Orekit computes it alone, which it does for forces and most events. Yaw compensation and steering are then left out (F320 in
    /// docs/UPSTREAM-FINDINGS.md), and most other laws round it in another way.
    pub(crate) fn rotation(&self, date: Epoch, around: &mut dyn Around) -> Result<Rotation, Error> {
        if let Self::Towards(..) | Self::Aligned { .. } = self && let Some(seen) = around.elsewhere(self, date) { return seen.map(|m| m.rotation); }
        Ok(match self {
            Self::Local(axes, offset) => { let s = along(*axes, around)?; Attitude::Local(*axes, *offset).rotation(s.position, s.velocity, || Rotation::IDENTITY) }
            Self::Spinning { base, start, axis, rate } => {
                let base = base.rotation(date, around)?;
                if axis.norm() == 0.0 { return Err(Hipparchus::ZeroNormForRotationAxis.into()); }
                base.compose(Rotation::from_axis_angle(*axis, rate * date.since(*start), Convention::FrameTransform), Convention::FrameTransform)
            }
            Self::Towards(target, _) => {
                let (s, q) = (around.satellite()?, around.earth().rotation);
                target.pointing(s.position, s.velocity, q)?
            }
            Self::Aligned { ellipsoid, axes, directions } => {
                let (sun, s, earth) = (sun_for(directions, around)?, around.satellite()?, around.earth());
                let seen = both(directions, s, sun, ellipsoid, earth.rotation)?;
                Some(Rotation::aligning(seen, *axes)).filter(|q| !q.q0.is_nan() || span(seen)).ok_or_else(no_axes)?
            }
            Self::Joined(laws) => return joined(laws, date).ok_or(Orekit::NotEnoughAttitudeProviders)?.rotation(date, around),
            Self::Framed(law) => { let (sky, satellite, to) = around.sky().ok_or_else(no_tree)?; return law.rotation(sky, &satellite, date, to); }
            _ => self.motion(date, around)?.rotation,
        })
    }
}

impl Motion {
    /// Followed by a constant rotation.
    pub(super) fn turned(self, offset: Rotation) -> Self {
        Self { rotation: offset.compose(self.rotation, Convention::VectorOperator), rate: offset.apply(self.rate), acceleration: offset.apply(self.acceleration) }
    }
}

/// The satellite, if it has these axes: Orekit fails for one that has not, as straight up.
fn along(axes: Lof, around: &mut dyn Around) -> Result<State, Error> {
    let s = around.satellite()?;
    if axes.is_defined(s.position, s.velocity) { Ok(s) } else { Err(no_axes()) }
}

#[cold]
fn no_tree() -> Error { Error::refused("the law needs a tree of frames") }

/// The motion of the axes. Right above a pole Orekit fails for a satellite that moves on, with axes that point to the East, but not where something is infinite or no number.
fn turning(axes: Lof, s: State) -> Result<Motion, Error> {
    let mut motion = axes.motion(s.position, s.velocity, s.acceleration);
    if motion.rotation.q0.is_nan() {
        if [s.position, s.velocity].iter().all(|v| [v.x, v.y, v.z].iter().all(|x| x.is_finite())) { return Err(no_axes()); }
        // Orekit puts the turn together with others, so nothing stays zero without a rotation
        motion.rate = Vector3::new(f64::NAN, f64::NAN, f64::NAN);
        motion.acceleration = motion.rate;
    }
    Ok(motion)
}

fn joined(laws: &[(Epoch, Law)], date: Epoch) -> Option<&Law> { laws.iter().rev().find(|l| l.0 <= date).or(laws.first()).map(|l| &l.1) }

/// Both directions, unless one has no length.
fn both(directions: &[Direction; 2], s: State, sun: State, ellipsoid: &Ellipsoid, to_earth: Rotation) -> Result<[Vector3; 2], Error> {
    let [a, b] = directions.map(|d| d.now(s.position, s.velocity, sun.position, ellipsoid, to_earth));
    Ok([a?, b?])
}

fn sun_for(directions: &[Direction; 2], around: &mut dyn Around) -> Result<State, Error> {
    if directions.contains(&Direction::Sun) { around.body(Body::Sun) } else { Ok(State::fixed(Vector3::ZERO)) }
}
