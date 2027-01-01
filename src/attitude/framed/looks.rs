//! Two axes of the satellite along two directions (`AlignedAndConstrained`).
use super::{seen_from, Mark, Moving, Motion, Sky, State};
use crate::attitude::moving::along;
use crate::attitude::Direction;
use crate::coordinates::Triple;
use crate::ellipsoid::field::FieldGeodetic;
use crate::ellipsoid::Ellipsoid;
use crate::attitude::no_axes;
use crate::errors::Error;
use crate::frames::{Frame, StaticTransform};
use crate::math::second::Second;
use crate::math::{Rotation, Vector3};
use crate::time::Epoch;

/// What an axis of the satellite can follow.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Look {
    /// `PredefinedTarget`.
    At(Direction),
    /// A point in the frame of the ground (`GroundPointTarget`).
    Point(Vector3),
}

impl Look {
    /// Whether it goes by the point below the satellite.
    fn from_ground(self) -> bool { matches!(self, Self::At(Direction::Nadir | Direction::North | Direction::East)) }
}

impl From<Direction> for Look { fn from(direction: Direction) -> Self { Self::At(direction) } }

/// The first axis of the satellite along the first direction, and the second as close as possible to the second. The directions are computed in the frame
/// `inertial`, and `ground` turns with the ellipsoid, which need not be that of the Earth.
#[derive(Clone)]
pub struct Aligned { pub inertial: Frame, pub ground: Frame, pub ellipsoid: Ellipsoid, pub axes: [Vector3; 2], pub looks: [Look; 2], pub sun: Mark }

impl Aligned {
    pub(super) fn motion(&self, sky: &Sky<'_>, satellite: &Moving<'_>, date: Epoch, to: Frame) -> Result<Motion, Error> {
        let s = sky.state(satellite, date, self.inertial)?;
        let [first, second] = self.looks;
        let directions = [self.moving(first, sky, s, date)?, self.moving(second, sky, s, date)?];
        let motion = Some(along(self.axes, directions)).filter(|m| self.allows(m.rotation, directions.iter().any(|d| d[0].v.is_nan()))).ok_or_else(no_axes)?;
        sky.turned(motion, self.inertial, to, date)
    }

    pub(super) fn rotation(&self, sky: &Sky<'_>, satellite: &Moving<'_>, date: Epoch, to: Frame) -> Result<Rotation, Error> {
        let s = sky.state(satellite, date, self.inertial)?;
        let [first, second] = self.looks;
        let directions = [self.now(first, sky, s, date)?, self.now(second, sky, s, date)?];
        let rotation = Some(Rotation::aligning(directions, self.axes)).filter(|q| self.allows(*q, directions.iter().any(|d| d.x.is_nan()))).ok_or_else(no_axes)?;
        seen_from(sky, rotation, self.inertial, to, date)
    }

    /// Orekit fails for two parallel directions and always for two parallel axes of the satellite, but goes on without numbers if a direction has none.
    fn allows(&self, rotation: Rotation, nowhere: bool) -> bool { self.axes[0].cross(self.axes[1]) != Vector3::ZERO && (nowhere || !rotation.q0.is_nan()) }

    /// A direction as it moves. Orekit fails for something at the very place of the satellite, but goes on without numbers where there is nothing below it.
    fn moving(&self, look: Look, sky: &Sky<'_>, s: State, date: Epoch) -> Result<[Second; 3], Error> {
        // the change is applied also in the same frame, where it takes the sign from zeros: at the centre of the Earth they decide where east is
        let ground = |axis: fn(&FieldGeodetic<Second>) -> Triple<Second>| {
            let (place, seen) = (Triple(s.numbers()), |place| axis(&self.ellipsoid.field_geodetic(place)));
            // Orekit then changes nothing, not even the sign of a zero, which decides about the side of the Earth at its centre
            if self.inertial == self.ground { return Ok::<_, Error>(seen(place).0); }
            let change = sky.moving_change(self.inertial, self.ground, date)?;
            Ok(change.static_inverse().vector(seen(change.position(place))).0)
        };
        let direction = match look {
            Look::Point(p) => s.to(sky.moved(State::fixed(p), self.ground, self.inertial, date)?).direction(),
            Look::At(Direction::Sun) => s.to(sky.mark(&self.sun, date, self.inertial)?).direction(),
            Look::At(Direction::Nadir) => ground(|g| -g.zenith())?,
            Look::At(Direction::North) => ground(FieldGeodetic::north)?,
            Look::At(Direction::East) => ground(FieldGeodetic::east)?,
            Look::At(own) => own.own(s),
        };
        if look.from_ground() || !direction[0].v.is_nan() { Ok(direction) } else { Err(no_axes()) }
    }

    /// A direction computed alone.
    fn now(&self, look: Look, sky: &Sky<'_>, s: State, date: Epoch) -> Result<Vector3, Error> {
        let State { position: p, velocity, .. } = s;
        let direction = match look {
            Look::Point(point) => {
                let direction = (sky.moved_place(point, self.ground, self.inertial, date)? - p).normalize();
                return if direction.x.is_nan() { Err(no_axes()) } else { Ok(direction) };
            }
            Look::At(direction) => direction,
        };
        let sun = if direction == Direction::Sun { sky.mark_place(&self.sun, date, self.inertial)? } else { Vector3::ZERO };
        let change: Option<StaticTransform> = if look.from_ground() && self.inertial != self.ground { Some(sky.change(self.inertial, self.ground, date)?) } else { None };
        let direction = direction.at_once(p, velocity, || sun, |axis| {
            let seen = |place| axis(&self.ellipsoid.geodetic(place));
            change.map_or_else(|| seen(p), |c| c.rotation.revert().apply(seen(c.position(p))))
        })?;
        if look.from_ground() || !direction.x.is_nan() { Ok(direction) } else { Err(no_axes()) }
    }
}
