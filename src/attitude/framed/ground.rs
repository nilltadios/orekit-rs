//! Laws that look at the ground of a body that turns in any frame.
use super::{found, seen_from, still, Framed, Mark, Motion, Moving, Sky, State};
use crate::attitude::moving::{meets, middle, over_ground, sight_shifts, towards_centre};
use crate::attitude::{central, facing, steered, Target};
use crate::ellipsoid::field::FieldGeodetic;
use crate::ellipsoid::{Ellipsoid, Geodetic};
use crate::errors::{Error, Hipparchus};
use crate::frames::{Chain, Frame, FullTransform, StaticTransform, Tree};
use crate::coordinates::Triple;
use crate::math::hermite::Hermite;
use crate::math::second::Second;
use crate::math::{Convention, Rotation, Vector3};
use crate::time::Epoch;

/// Where a law looks and how it turns about this direction (`GroundPointing`). The frame `body` turns with the ground.
#[derive(Clone)]
pub enum Ground {
    /// Z towards a target, with the velocity in the XZ plane (`TargetPointing`, `BodyCenterPointing`, `NadirPointing`).
    Looking { inertial: Frame, body: Frame, target: Target },
    /// Any law `by`, whose axis meets the ellipsoid (`LofOffsetPointing`).
    Sight { inertial: Frame, body: Frame, ellipsoid: Ellipsoid, by: Box<Framed>, axis: Vector3 },
    /// Turned about Z so that images are not skewed, see [`compensated`](crate::attitude::compensated) (`YawCompensation`).
    Compensated { inertial: Frame, base: Box<Ground> },
    /// Turned about Z towards the Sun or something else, see [`steered`] (`YawSteering`).
    Steered { inertial: Frame, base: Box<Ground>, sun: Mark, phasing: Vector3 },
}

impl From<Ground> for Framed { fn from(law: Ground) -> Self { Self::Ground(law) } }

impl Ground {
    /// The law whose axis meets the ground, if there is one.
    pub(super) fn sight(&self) -> Option<&Framed> {
        match self {
            Self::Looking { .. } => None,
            Self::Sight { by, .. } => Some(by),
            Self::Compensated { base, .. } | Self::Steered { base, .. } => base.sight(),
        }
    }

    /// The frame of the body.
    pub fn body(&self) -> Frame {
        match self {
            Self::Looking { body, .. } | Self::Sight { body, .. } => *body,
            Self::Compensated { base, .. } | Self::Steered { base, .. } => base.body(),
        }
    }

    pub(super) fn inertial(&self) -> Frame { let (Self::Looking { inertial, .. } | Self::Sight { inertial, .. } | Self::Compensated { inertial, .. } | Self::Steered { inertial, .. }) = self; *inertial }

    pub(super) fn check(&self, tree: &Tree<'_>) -> Result<(), Error> {
        match self {
            Self::Looking { .. } => {}
            Self::Sight { by, .. } => by.check(tree)?,
            Self::Compensated { base, .. } | Self::Steered { base, .. } => base.check(tree)?,
        }
        still(tree, self.inertial())?;
        match self { Self::Steered { phasing, .. } if Vector3::PLUS_K.cross(*phasing) == Vector3::ZERO => Err(Hipparchus::CannotNormalizeAZeroNormVector.into()), _ => Ok(()) }
    }

    /// What the satellite looks at, as it moves in a frame (`getTargetPV`).
    pub fn target(&self, sky: &Sky<'_>, satellite: &Moving<'_>, date: Epoch, to: Frame) -> Result<State, Error> {
        match self {
            Self::Looking { body, target: Target::Point(p), .. } => sky.moved(State::fixed(*p), *body, to, date),
            Self::Looking { body, target: Target::Centre(e), .. } => sky.moved(towards_centre(e, sky.state(satellite, date, *body)?), *body, to, date),
            Self::Looking { body, target: Target::Nadir(e), .. } => below(e, sky, satellite, date, to, *body),
            Self::Sight { body, ellipsoid, by, axis, .. } => {
                let mut table = Hermite::<3, 3>::new();
                let mut back = None;
                for (i, shift) in sight_shifts().into_iter().enumerate() {
                    let at = date.shifted_exact(shift);
                    let satellite_axes = facing_from(by, sky, satellite, at, to)?;
                    let to_body = if i == 1 {
                        let change = sky.change::<FullTransform>(to, *body, at)?;
                        back = Some(change.inverse());
                        change.into()
                    } else { sky.change::<StaticTransform>(to, *body, at)? };
                    let p = sight(ellipsoid, *axis, satellite_axes, &to_body)?;
                    table.add(at.since(date), &[[p.x, p.y, p.z]]);
                }
                let target = middle(&table);
                Ok(if to == *body { target } else { back.expect("the second of three").apply(target.parts()).into() })
            }
            Self::Compensated { base, .. } | Self::Steered { base, .. } => base.target(sky, satellite, date, to),
        }
    }

    /// Its position, computed alone (`getTargetPosition`).
    pub fn target_place(&self, sky: &Sky<'_>, satellite: &Moving<'_>, date: Epoch, to: Frame) -> Result<Vector3, Error> {
        match self {
            Self::Looking { body, target: Target::Point(p), .. } => sky.moved_place(*p, *body, to, date),
            Self::Looking { body, target: Target::Centre(e), .. } => sky.moved_place(central(e, sky.place(satellite, date, *body)?), *body, to, date),
            Self::Looking { body, target: Target::Nadir(e), .. } => {
                let p = sky.place(satellite, date, to)?;
                Ok(foot(e, p, there(sky.change(to, *body, date)?, to == *body)))
            }
            Self::Sight { body, ellipsoid, by, axis, .. } => {
                let satellite_axes = facing_from(by, sky, satellite, date, to)?;
                let to_body = sky.change::<StaticTransform>(to, *body, date)?;
                let p = sight(ellipsoid, *axis, satellite_axes, &to_body)?;
                Ok(if to == *body { p } else { to_body.inverse().position(p) })
            }
            Self::Compensated { base, .. } | Self::Steered { base, .. } => base.target_place(sky, satellite, date, to),
        }
    }

    /// How far a law turns about Z from the one that it compensates (`getYawAngle`), in radians. An error for other laws.
    pub fn yaw(&self, sky: &Sky<'_>, satellite: &Moving<'_>, date: Epoch, to: Frame) -> Result<f64, Error> {
        let Self::Compensated { base, .. } = self else { return Err(Error::refused("only a law that compensates the turn of the body has this angle")) };
        let from = base.motion(sky, satellite, date, to)?.rotation;
        Ok(-self.motion(sky, satellite, date, to)?.rotation.compose(from.revert(), Convention::VectorOperator).apply(Vector3::PLUS_I).alpha())
    }

    pub(super) fn motion(&self, sky: &Sky<'_>, satellite: &Moving<'_>, date: Epoch, to: Frame) -> Result<Motion, Error> {
        match self {
            Self::Looking { inertial, .. } => {
                let s = sky.state(satellite, date, *inertial)?;
                sky.turned(facing(s, self.target(sky, satellite, date, *inertial)?)?, *inertial, to, date)
            }
            Self::Sight { by, .. } => by.motion(sky, satellite, date, to),
            // these two work in the wanted frame, whatever their own is
            Self::Compensated { base, .. } => {
                let from_body = sky.change::<FullTransform>(self.body(), to, date)?;
                let target = base.target(sky, satellite, date, to)?;
                let sliding = if to == self.body() { target } else { from_body.inverse().apply(target.parts()).into() };
                over_ground(sky.state(satellite, date, to)?.to(target), sliding, from_body.turn)
            }
            Self::Steered { base, sun, phasing, .. } => {
                let motion = base.motion(sky, satellite, date, to)?;
                steered(motion, sky.state(satellite, date, to)?, sky.mark(sun, date, to)?, *phasing)
            }
        }
    }

    pub(super) fn rotation(&self, sky: &Sky<'_>, satellite: &Moving<'_>, date: Epoch, to: Frame) -> Result<Rotation, Error> {
        if let Self::Sight { by, .. } = self { return by.rotation(sky, satellite, date, to); }
        let own = self.inertial();
        let State { position: p, velocity, .. } = sky.state(satellite, date, own)?;
        let target = self.target_place(sky, satellite, date, own)?;
        // by the way that Orekit goes, since a quicker one gives zeros other signs
        let sight = (target - p).normalize();
        let rotation = Rotation::aligning([sight, sight.cross(velocity).normalize()], [Vector3::PLUS_K, Vector3::PLUS_J]);
        // from the centre of the body there is no point to look at, but that is no error in Orekit
        seen_from(sky, if target.x.is_nan() { rotation } else { found(rotation)? }, own, to, date)
    }
}

/// `None` if both frames are the same, so that Orekit leaves positions as they are.
fn there(change: StaticTransform, same: bool) -> Option<StaticTransform> { if same { None } else { Some(change) } }

/// The point of the ellipsoid below a position, in the same frame.
fn foot(ellipsoid: &Ellipsoid, p: Vector3, to_body: Option<StaticTransform>) -> Vector3 {
    let below = |p: Vector3| { let Geodetic { latitude, longitude, .. } = ellipsoid.geodetic(p); ellipsoid.position(&Geodetic::normalized(latitude, longitude, 0.0)) };
    to_body.map_or_else(|| below(p), |t| t.inverse().position(below(t.position(p))))
}

/// The same as it moves.
fn below(ellipsoid: &Ellipsoid, sky: &Sky<'_>, satellite: &Moving<'_>, date: Epoch, to: Frame, body: Frame) -> Result<State, Error> {
    let s = sky.state(satellite, date, to)?;
    if s.acceleration == Vector3::ZERO { return below_nearby(ellipsoid, sky, satellite, date, to, body); }
    let change = sky.moving_change(to, body, date)?;
    let FieldGeodetic { latitude, longitude, .. } = ellipsoid.field_geodetic(change.position(Triple(s.numbers())));
    let p = ellipsoid.field_position(&FieldGeodetic::normalized(latitude, longitude, Second { v: 0.0, d: 0.0, dd: 0.0 }));
    Ok(change.inverse().position(p).0.into())
}

/// The same from positions at five dates, for a satellite whose acceleration is not known.
fn below_nearby(ellipsoid: &Ellipsoid, sky: &Sky<'_>, satellite: &Moving<'_>, date: Epoch, to: Frame, body: Frame) -> Result<State, Error> {
    const STEP: f64 = 0.01;
    let change = sky.change::<FullTransform>(to, body, date)?;
    let mut table = Hermite::<5, 3>::new();
    for dt in [-2.0 * STEP, -STEP, 0.0, STEP, 2.0 * STEP] {
        let at = date.shifted(dt);
        let p = foot(ellipsoid, sky.state(satellite, at, to)?.position, there(if dt == 0.0 { change } else { change.shifted(dt) }.into(), to == body));
        table.add(at.since(date), &[[p.x, p.y, p.z]]);
    }
    Ok(middle(&table))
}

/// The change from a frame to the satellite with the axes of a law.
fn facing_from(law: &Framed, sky: &Sky<'_>, satellite: &Moving<'_>, date: Epoch, from: Frame) -> Result<StaticTransform, Error> {
    let translation = -sky.place(satellite, date, from)?;
    Ok(StaticTransform { translation, rotation: law.rotation(sky, satellite, date, from)? })
}

/// Where an axis of the satellite meets the ellipsoid.
fn sight(ellipsoid: &Ellipsoid, axis: Vector3, to_satellite: StaticTransform, to_body: &StaticTransform) -> Result<Vector3, Error> {
    let t = to_satellite.inverse().then(to_body);
    meets(ellipsoid, t.rotation.apply(axis), t.position(Vector3::ZERO))
}
