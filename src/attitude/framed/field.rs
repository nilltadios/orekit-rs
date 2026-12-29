//! The laws at dates with derivatives, in the frames of a tree (`getAttitude`, `getAttitudeRotation` and `getTargetPV` for `FieldAbsoluteDate`).
//!
//! They are not the plain laws with other numbers: Orekit computes some of them by other steps, so that already the values have other last digits.
use super::switching::{Phase, Slew};
use super::{Aligned, Blending, Framed, Ground, Look, Mark, Relative, Switching};
use crate::attitude::free::FieldTorqueFree;
use crate::attitude::moving::sight_shifts;
use crate::attitude::table::field_between;
use crate::attitude::{Direction, Target, TorqueFree};
use crate::bodies::Ephemeris;
use crate::coordinates::{FieldPlace, FieldRotation, FieldTurn, StampedPlace, Triple};
use crate::ellipsoid::field::FieldGeodetic;
use crate::ellipsoid::Ellipsoid;
use crate::frames::{Chain, FieldLevel, FieldProvider, FieldStaticTransform, FieldTransform, FieldTree, Frame, Tree};
use crate::math::field_line::FieldLine;
use crate::math::scalar::{Derivative2, Scalar};
use crate::math::{Convention, Vector3};
use crate::propagation::field::{AlongPath, Celestial, Error, FieldAttitude, FieldLaw, Whereabouts};
use crate::time::{FieldEpoch, Interpolation};
use std::cell::RefCell;
use std::rc::Rc;

/// Numbers with two derivatives by the time.
type Second<T> = Derivative2<<T as Scalar>::Part>;

/// What the laws need at dates with derivatives beside the tree: the frames for two more derivatives, bodies, and what they computed once.
pub struct FieldSky<'s, T: Scalar> { moving: FieldTree<'s, Second<T>>, ephemeris: Option<&'s Ephemeris>, free: RefCell<Vec<(TorqueFree, Rc<FieldTorqueFree<T>>)>> }

impl<'s, T: Scalar> FieldSky<'s, T> {
    pub fn new(tree: &'s Tree<'_>) -> Self { Self { moving: FieldTree::new(tree), ephemeris: None, free: RefCell::default() } }

    /// With the ephemeris for the laws that look at bodies.
    pub fn with(self, ephemeris: &'s Ephemeris) -> Self { Self { ephemeris: Some(ephemeris), ..self } }

    /// Says how a frame that hangs by something of the user changes, see [`FieldTree::give`]. Only laws that look straight down and those with directions need this.
    pub fn give(&mut self, frame: Frame, provider: impl FieldProvider<Second<T>> + 's) { self.moving.give(frame, provider); }

    fn mark(&self, mark: &Mark) -> Result<Celestial<'s>, Error> { celestial(mark, self.ephemeris) }

    fn free(&self, law: &TorqueFree) -> Result<Rc<FieldTorqueFree<T>>, Error> {
        if let Some((_, model)) = self.free.borrow().iter().find(|(l, _)| l.is(law)) { return Ok(model.clone()); }
        let model = Rc::new(law.with_derivatives().ok_or(Error::Attitude)?);
        self.free.borrow_mut().push((law.clone(), model.clone()));
        Ok(model)
    }
}

fn celestial<'e>(mark: &Mark, ephemeris: Option<&'e Ephemeris>) -> Result<Celestial<'e>, Error> {
    match (mark, ephemeris) {
        (Mark::Body(center, frame), Some(ephemeris)) => Ok(Celestial { ephemeris, center: *center, frame: *frame }),
        (Mark::Body(..), None) => Err(Error::Told("a body without an ephemeris".into())),
        (Mark::Moving(_), _) => Err(own("something that moves")),
    }
}

/// What the user made for plain dates alone.
fn own(what: &str) -> Error { Error::Told(format!("{what} of the user is only known without derivatives")) }

/// A law with what it looks at, as the propagators with derivatives take it.
pub struct Seen<'s, T: Scalar> { pub law: Framed, pub sky: FieldSky<'s, T> }

impl<T: Scalar> FieldLaw<T> for Seen<'_, T> {
    fn attitude(&self, tree: &FieldTree<'_, T>, path: &dyn Whereabouts<T>, at: &FieldEpoch<T>, frame: Frame) -> Result<FieldAttitude<T>, Error> { self.law.field_attitude(tree, &self.sky, path, at, frame) }
    fn rotation(&self, tree: &FieldTree<'_, T>, path: &dyn Whereabouts<T>, at: &FieldEpoch<T>, frame: Frame) -> Result<FieldRotation<T>, Error> { self.law.field_rotation(tree, &self.sky, path, at, frame) }
}

/// A change of frame, or none if Orekit leaves everything as it is.
fn change<T: Scalar, L: FieldLevel<T>>(tree: &FieldTree<'_, T>, from: Frame, to: Frame, at: &FieldEpoch<T>) -> Result<Option<L>, Error> {
    Ok(if tree.leaves(from, to, at) { None } else { Some(tree.transform(from, to, at)?) })
}

/// The turn from one frame to another.
fn turned<T: Scalar>(tree: &FieldTree<'_, T>, from: Frame, to: Frame, at: &FieldEpoch<T>) -> Result<FieldTurn<T>, Error> { Ok(tree.transform::<FieldTransform<T>>(from, to, at)?.turn) }
fn axes<T: Scalar>(tree: &FieldTree<'_, T>, from: Frame, to: Frame, at: &FieldEpoch<T>) -> Result<FieldRotation<T>, Error> { Ok(tree.transform::<FieldStaticTransform<T>>(from, to, at)?.rotation) }

fn next<T: Scalar>(a: FieldRotation<T>, b: FieldRotation<T>) -> FieldRotation<T> { a.compose(b, Convention::FrameTransform) }
fn combined<T: Scalar>(a: FieldTurn<T>, b: FieldTurn<T>) -> FieldTurn<T> { FieldTransform::from(a).then(&b.into()).turn }

/// The rotation alone of a law that works in an inertial frame first.
fn seen_from<T: Scalar>(tree: &FieldTree<'_, T>, rotation: FieldRotation<T>, own: Frame, to: Frame, at: &FieldEpoch<T>) -> Result<FieldRotation<T>, Error> {
    Ok(if to == own { rotation } else { rotation.compose(axes(tree, to, own, at)?, Convention::VectorOperator) })
}

/// A rotation about an axis of the satellite since some seconds.
fn spun<T: Scalar>(axis: Vector3, rate: f64, elapsed: T) -> Result<FieldRotation<T>, Error> { FieldRotation::from_axis_angle(Triple::fixed(axis), elapsed * rate, Convention::FrameTransform).ok_or(Error::Attitude) }

fn axis<T: Scalar>(v: Vector3) -> FieldPlace<T> { FieldPlace::fixed([v, Vector3::ZERO, Vector3::ZERO]) }

/// Goes from numbers to those that take part in derivatives by the time, and back.
fn parts<T: Scalar>(place: &FieldPlace<T>) -> FieldPlace<T::Part> { let [position, velocity, acceleration] = place.parts().map(|Triple(v)| Triple(v.map(T::part))); FieldPlace { position, velocity, acceleration } }
fn whole<T: Scalar>(Triple(v): Triple<T::Part>) -> Triple<T> { Triple(v.map(T::whole)) }

/// The date as the variable.
fn moving<T: Scalar>(at: &FieldEpoch<T>) -> FieldEpoch<Second<T>> { FieldEpoch { date: at.date, shift: at.shift.part() }.accelerating() }

impl Framed {
    /// The attitude relative to a frame at a date with derivatives.
    pub fn field_attitude<T: Scalar>(&self, tree: &FieldTree<'_, T>, sky: &FieldSky<'_, T>, path: &dyn Whereabouts<T>, at: &FieldEpoch<T>, to: Frame) -> Result<FieldAttitude<T>, Error> {
        let relative = |frame: Frame, turn: FieldTurn<T>| FieldAttitude { frame, stamped: turn.at(*at) }.in_frame(tree, to);
        let done = |turn: FieldTurn<T>| Ok(FieldAttitude { frame: to, stamped: turn.at(*at) });
        match self {
            Self::Along(frame) => FieldAttitude::aligned(tree, *frame, at, to),
            Self::Turning(frame, start, motion) => FieldAttitude::fixed(*start, *frame, motion).shifted_by(at.since_epoch(*start)).in_frame(tree, to),
            Self::Local { inertial, axes, offset } => AlongPath { axes: *axes, offset: *offset, inertial: *inertial }.attitude(tree, path, at, to),
            Self::Spinning { base, start, axis, rate } => {
                let base = base.field_attitude(tree, sky, path, at, to)?.stamped.turn;
                done(combined(base, FieldTurn::uniform(spun(*axis, *rate, at.since_epoch(*start))?, Triple::fixed(axis.scale(rate / axis.norm())))))
            }
            Self::Ground(law) => law.field_attitude(tree, sky, path, at, to),
            Self::Celestial { frame, body, sky: phase, pointing, phasing } => {
                let satellite = path.stamped_at(tree, at, *frame)?.place;
                let FieldPlace { position: p, velocity, .. } = sky.mark(body)?.stamped_at(tree, at, *frame)?.place - satellite;
                let rate = p.cross(velocity).by(p.dot(p).inverse());
                let across = p.cross_fixed(*phase);
                let compensation = -rate.cross_fixed(*phase).dot(across) / across.norm_sq();
                let phased = Triple::sum([T::ONE, compensation], [rate, p]);
                let rotation = FieldRotation::aligning([p, Triple::fixed(*phase)], [*pointing, *phasing].map(Triple::fixed)).ok_or(Error::Attitude)?;
                let turn = FieldTurn::uniform(rotation, rotation.apply(phased));
                done(if to == *frame { turn } else { combined(turned(tree, to, *frame, at)?, turn) })
            }
            Self::Aligned(law) => law.field_attitude(tree, sky, path, at, to),
            Self::Table(table, relative) => {
                let offset = table.field_at(at).ok_or(Error::Attitude)?;
                match relative {
                    Relative::To(frame) => done(offset.after(turned(tree, to, *frame, at)?)),
                    Relative::ToLocal(inertial, lof) => {
                        let place = path.stamped_at(tree, at, *inertial)?.place;
                        let axes = lof.field_transform(&place).ok_or(Error::Attitude)?;
                        done(offset.after(tree.transform::<FieldTransform<T>>(to, *inertial, at)?.then(&axes).turn))
                    }
                    Relative::Own(_) => Err(own("an attitude")),
                }
            }
            Self::Navigation { .. } => Err(own("a navigation satellite")),
            Self::Joined(laws) => super::joined(laws, at.date).ok_or(Error::Attitude)?.field_attitude(tree, sky, path, at, to),
            Self::Switching(laws) => laws.field_attitude(tree, sky, path, at, to),
            Self::Free(frame, body) => relative(*frame, sky.free(body)?.at(at).ok_or(Error::Attitude)?),
            Self::Frozen(base) => done(FieldTurn::still(base.field_rotation(tree, sky, path, at, to)?)),
            Self::Modified(base) => base.field_attitude(tree, sky, path, at, to),
        }
    }

    /// The rotation as Orekit computes it alone, see [`Framed::rotation`].
    pub fn field_rotation<T: Scalar>(&self, tree: &FieldTree<'_, T>, sky: &FieldSky<'_, T>, path: &dyn Whereabouts<T>, at: &FieldEpoch<T>, to: Frame) -> Result<FieldRotation<T>, Error> {
        match self {
            Self::Along(frame) => axes(tree, to, *frame, at),
            Self::Turning(frame, start, motion) => {
                let rotation = FieldAttitude::fixed(*start, *frame, motion).shifted_by(at.since_epoch(*start)).stamped.turn.rotation;
                Ok(next(rotation, axes(tree, *frame, to, at)?))
            }
            Self::Local { inertial, axes, offset } => AlongPath { axes: *axes, offset: *offset, inertial: *inertial }.rotation(tree, path, at, to),
            Self::Spinning { base, start, axis, rate } => Ok(next(base.field_rotation(tree, sky, path, at, to)?, spun(*axis, *rate, at.since_epoch(*start))?)),
            Self::Ground(law) => law.field_rotation(tree, sky, path, at, to),
            Self::Celestial { frame, body, sky: phase, pointing, phasing } => {
                let p = path.position_at(tree, at, *frame)?;
                let sight = sky.mark(body)?.position_at(tree, at, *frame)? - p;
                let rotation = FieldRotation::aligning([sight, Triple::fixed(*phase)], [*pointing, *phasing].map(Triple::fixed)).ok_or(Error::Attitude)?;
                Ok(if to == *frame { rotation } else { next(axes(tree, to, *frame, at)?, rotation) })
            }
            Self::Aligned(law) => law.field_rotation(tree, sky, path, at, to),
            Self::Joined(laws) => super::joined(laws, at.date).ok_or(Error::Attitude)?.field_rotation(tree, sky, path, at, to),
            Self::Switching(laws) => match laws.phase(at.date) {
                Phase::Law(k) => laws.laws()[*k].field_rotation(tree, sky, path, at, to),
                Phase::Slew(_) => Ok(laws.field_attitude(tree, sky, path, at, to)?.stamped.turn.rotation),
            },
            Self::Frozen(base) => base.field_rotation(tree, sky, path, at, to),
            Self::Table(..) | Self::Free(..) | Self::Navigation { .. } | Self::Modified(_) => Ok(self.field_attitude(tree, sky, path, at, to)?.stamped.turn.rotation),
        }
    }
}

impl Switching {
    fn field_attitude<T: Scalar>(&self, tree: &FieldTree<'_, T>, sky: &FieldSky<'_, T>, path: &dyn Whereabouts<T>, at: &FieldEpoch<T>, to: Frame) -> Result<FieldAttitude<T>, Error> {
        let slew: &Slew = match self.law(at.date) { Ok(law) => return law.field_attitude(tree, sky, path, at, to), Err(slew) => slew };
        let Blending::Conditions(conditions) = slew.blend else { return Err(own("a transition")) };
        let other = &self.laws()[slew.laws[usize::from(self.forward)]];
        let anchor = FieldAttitude::fixed(slew.anchor.0, slew.frame, &slew.anchor.1);
        let there = match &slew.seen {
            Some(motion) => FieldAttitude::fixed(other.date(slew.date), slew.frame, motion),
            None => other.field_attitude(tree, sky, path, &slew.date.into(), slew.frame)?,
        };
        let ends = if self.forward { [anchor, there] } else { [there, anchor] };
        let samples = [ends[0].in_frame(tree, to)?.stamped, ends[1].in_frame(tree, to)?.stamped];
        Ok(FieldAttitude { frame: to, stamped: field_between(&samples, conditions, at).ok_or(Error::Attitude)?.at(*at) })
    }
}

impl Ground {
    /// What the satellite looks at, as it moves in a frame (`getTargetPV`).
    pub fn field_target<T: Scalar>(&self, tree: &FieldTree<'_, T>, sky: &FieldSky<'_, T>, path: &dyn Whereabouts<T>, at: &FieldEpoch<T>, to: Frame) -> Result<FieldPlace<T>, Error> {
        match self {
            Self::Looking { body, target: Target::Point(p), .. } => Ok(tree.state(*body, to, at, axis(*p))?),
            Self::Looking { body, target: Target::Centre(e), .. } => Ok(tree.state(*body, to, at, towards_centre(e, path.stamped_at(tree, at, *body)?.place))?),
            Self::Looking { body, target: Target::Nadir(e), .. } => {
                let place = path.stamped_at(tree, at, to)?.place;
                if place.acceleration.0.iter().all(|a| a.is_zero()) { return below_nearby(e, tree, path, at, to, *body); }
                let change = change::<_, FieldStaticTransform<_>>(&sky.moving, to, *body, &moving(at))?;
                let Triple(p) = foot(e, parts(&place).second(), change.as_ref());
                let part = |f: fn(&Second<T>) -> T::Part| whole(Triple(p.each_ref().map(f)));
                Ok(FieldPlace { position: part(|c| c.v), velocity: part(|c| c.d), acceleration: part(|c| c.dd) })
            }
            Self::Sight { body, ellipsoid, by, axis, .. } => {
                let (mut samples, mut centre) = (Vec::new(), None);
                for (i, shift) in sight_shifts().into_iter().enumerate() {
                    let at = at.shifted_exact(shift);
                    let to_satellite = FieldStaticTransform { translation: -path.stamped_at(tree, &at, to)?.place.position, rotation: by.field_rotation(tree, sky, path, &at, to)? };
                    let to_body = if i == 1 { centre.insert(tree.transform::<FieldTransform<T>>(to, *body, &at)?).at_rest() } else { tree.transform(to, *body, &at)? };
                    let position = sight(ellipsoid, *axis, &to_satellite, &to_body)?;
                    // the date loses its derivatives here
                    samples.push(StampedPlace { at: at.date.into(), place: FieldPlace { position, velocity: Triple::ZERO, acceleration: Triple::ZERO } });
                }
                let target = StampedPlace::interpolate(&samples, at, &Interpolation { points: 3, ..Interpolation::default() }, 0).ok_or(Error::Attitude)?.place;
                Ok(match centre { Some(change) if !tree.leaves(to, *body, at) => change.inverse().apply(target), _ => target })
            }
            Self::Compensated { base, .. } | Self::Steered { base, .. } => base.field_target(tree, sky, path, at, to),
        }
    }

    /// Its position, computed alone (`getTargetPosition`).
    pub fn field_target_place<T: Scalar>(&self, tree: &FieldTree<'_, T>, sky: &FieldSky<'_, T>, path: &dyn Whereabouts<T>, at: &FieldEpoch<T>, to: Frame) -> Result<Triple<T>, Error> {
        match self {
            Self::Looking { body, target: Target::Point(p), .. } => Ok(fixed_position(tree, *p, *body, to, at)?),
            Self::Looking { body, target: Target::Centre(e), .. } => {
                let p = path.position_at(tree, at, *body)?;
                let k = Triple(over(e, p)).norm().inverse();
                Ok(tree.position(*body, to, at, p.by(k))?)
            }
            Self::Looking { body, target: Target::Nadir(e), .. } => Ok(foot(e, path.position_at(tree, at, to)?, change::<_, FieldStaticTransform<T>>(tree, to, *body, at)?.as_ref())),
            Self::Sight { body, ellipsoid, by, axis, .. } => {
                let to_satellite = FieldStaticTransform { translation: -path.position_at(tree, at, to)?, rotation: by.field_rotation(tree, sky, path, at, to)? };
                let to_body = tree.transform::<FieldStaticTransform<T>>(to, *body, at)?;
                let p = sight(ellipsoid, *axis, &to_satellite, &to_body)?;
                Ok(if tree.leaves(to, *body, at) { p } else { to_body.inverse().position(p) })
            }
            Self::Compensated { base, .. } | Self::Steered { base, .. } => base.field_target_place(tree, sky, path, at, to),
        }
    }

    /// How far a law turns about Z from the one that it compensates, see [`Ground::yaw`].
    pub fn field_yaw<T: Scalar>(&self, tree: &FieldTree<'_, T>, sky: &FieldSky<'_, T>, path: &dyn Whereabouts<T>, at: &FieldEpoch<T>, to: Frame) -> Result<T, Error> {
        let Self::Compensated { base, .. } = self else { return Err(Error::Attitude) };
        let from = base.field_attitude(tree, sky, path, at, to)?.stamped.turn.rotation;
        let turned = self.field_attitude(tree, sky, path, at, to)?.stamped.turn.rotation;
        Ok(-turned.compose(from.revert(), Convention::VectorOperator).apply_fixed(Vector3::PLUS_I).alpha())
    }

    fn field_attitude<T: Scalar>(&self, tree: &FieldTree<'_, T>, sky: &FieldSky<'_, T>, path: &dyn Whereabouts<T>, at: &FieldEpoch<T>, to: Frame) -> Result<FieldAttitude<T>, Error> {
        let done = |frame: Frame, turn: Option<FieldTurn<T>>| Ok::<_, Error>(FieldAttitude { frame, stamped: turn.ok_or(Error::Attitude)?.at(*at) });
        let [y, z] = [Vector3::PLUS_J, Vector3::PLUS_K].map(axis);
        match self {
            Self::Looking { inertial, .. } => {
                let s = path.stamped_at(tree, at, *inertial)?.place;
                let sight = self.field_target(tree, sky, path, at, *inertial)? - s;
                if sight.position.norm().value() == 0.0 { return Err(Error::Attitude); }
                let FieldPlace { position: p, velocity: v, acceleration: a } = s;
                let r2 = p.norm_sq();
                let r = r2.sqrt();
                let jerk = Triple::sum([p.dot(v) * -3.0 / r2, a.norm() / r * -1.0], [a, v]);
                let normal = sight.cross(FieldPlace { position: v, velocity: a, acceleration: jerk }).normalized();
                done(*inertial, FieldTurn::aligning([sight.normalized(), normal], [z, y], 1.0e-6))?.in_frame(tree, to)
            }
            Self::Sight { by, .. } => by.field_attitude(tree, sky, path, at, to),
            // these two work in the wanted frame, whatever their own is
            Self::Compensated { base, .. } => {
                let from_body = tree.transform::<FieldTransform<T>>(self.body(), to, at)?;
                let target = base.field_target(tree, sky, path, at, to)?;
                let sliding = if tree.leaves(self.body(), to, at) { target } else { from_body.inverse().apply(target) };
                let sight = target - path.stamped_at(tree, at, to)?.place;
                let v = from_body.turn.rotation.apply(sliding.velocity);
                let a = Triple::sum_of([1.0, -1.0], [from_body.turn.rotation.apply(sliding.acceleration), from_body.turn.rate.cross(v)]);
                let normal = sight.cross(FieldPlace { position: v, velocity: a, acceleration: Triple::ZERO }).normalized();
                done(to, FieldTurn::aligning([sight.normalized(), normal.normalized()], [z, y], 1.0e-9))
            }
            Self::Steered { base, sun, phasing, .. } => {
                let base = base.field_attitude(tree, sky, path, at, to)?.stamped.turn;
                let satellite = path.stamped_at(tree, at, to)?.place;
                let normal = z.cross(base.apply(sky.mark(sun)?.stamped_at(tree, at, to)?.place - satellite));
                let phasing = axis(Vector3::PLUS_K.cross(*phasing).normalize());
                done(to, FieldTurn::aligning([z, normal.normalized()], [z, phasing], 1.0e-9).map(|turn| turn.after(base)))
            }
        }
    }

    fn field_rotation<T: Scalar>(&self, tree: &FieldTree<'_, T>, sky: &FieldSky<'_, T>, path: &dyn Whereabouts<T>, at: &FieldEpoch<T>, to: Frame) -> Result<FieldRotation<T>, Error> {
        if let Self::Sight { by, .. } = self { return by.field_rotation(tree, sky, path, at, to); }
        let own = self.inertial();
        let FieldPlace { position: p, velocity, .. } = path.stamped_at(tree, at, own)?.place;
        let sight = self.field_target_place(tree, sky, path, at, own)? - p;
        let sight = sight.unit().ok_or(Error::Attitude)?;
        let normal = sight.cross(velocity).unit().ok_or(Error::Attitude)?;
        let rotation = FieldRotation::aligning([sight, normal], [Vector3::PLUS_K, Vector3::PLUS_J].map(Triple::fixed)).ok_or(Error::Attitude)?;
        seen_from(tree, rotation, own, to, at)
    }
}

fn fixed_position<T: Scalar>(tree: &FieldTree<'_, T>, p: Vector3, from: Frame, to: Frame, at: &FieldEpoch<T>) -> Result<Triple<T>, Error> {
    Ok(change::<_, FieldStaticTransform<T>>(tree, from, to, at)?.map_or_else(|| Triple::fixed(p), |t| t.position_fixed(p)))
}

/// Coordinates in units of the axes of an ellipsoid.
fn over<T: Scalar>(e: &Ellipsoid, Triple([x, y, z]): Triple<T>) -> [T; 3] { [x / e.radius, y / e.radius, z / (e.radius * (1.0 - e.flattening))] }

/// The point of the ellipsoid in the direction of its centre, as it moves.
fn towards_centre<T: Scalar>(e: &Ellipsoid, s: FieldPlace<T>) -> FieldPlace<T> {
    let [[u, v, w], [u1, v1, w1], [u2, v2, w2]] = s.parts().map(|a| over(e, a));
    let d2 = u.powi(2) + v.powi(2) + w.powi(2);
    let d = d2.sqrt();
    let ratio = d.inverse();
    let d1 = (u * u1 + v * v1 + w * w1) / d;
    let slope = d1 * -1.0 / d2;
    let second = (u * u2 + v * v2 + (w * w2 + (u1.powi(2) + v1.powi(2) + w1.powi(2) - d1.powi(2)))) / d;
    let bend = (d1.powi(2) * 2.0 - d * second) / (d * d2);
    let FieldPlace { position, velocity, acceleration } = s;
    FieldPlace {
        position: position.by(ratio), velocity: Triple::sum([ratio, slope], [velocity, position]),
        acceleration: Triple::sum([ratio, slope * 2.0, bend], [acceleration, velocity, position]),
    }
}

/// The point of the ellipsoid below a position, in the same frame.
fn foot<T: Scalar>(e: &Ellipsoid, p: Triple<T>, to_body: Option<&FieldStaticTransform<T>>) -> Triple<T> {
    let FieldGeodetic { latitude, longitude, .. } = e.field_geodetic(to_body.map_or(p, |t| t.position(p)));
    let below = e.field_position(&FieldGeodetic::normalized(latitude, longitude, T::ZERO));
    to_body.map_or(below, |t| t.inverse().position(below))
}

/// The same as it moves, from positions at five dates, for a satellite whose acceleration is not known.
fn below_nearby<T: Scalar>(e: &Ellipsoid, tree: &FieldTree<'_, T>, path: &dyn Whereabouts<T>, at: &FieldEpoch<T>, to: Frame, body: Frame) -> Result<FieldPlace<T>, Error> {
    const STEP: f64 = 0.01;
    let change = change::<_, FieldTransform<T>>(tree, to, body, at)?;
    let samples = [-2.0 * STEP, -STEP, 0.0, STEP, 2.0 * STEP].map(|dt| {
        let seen = path.stamped_at(tree, &if dt == 0.0 { *at } else { at.shifted(dt) }, to)?;
        let change = change.map(|t| if dt == 0.0 { t.at_rest() } else { t.static_shifted_by(T::from(dt)) });
        Ok(StampedPlace { at: seen.at, place: FieldPlace { position: foot(e, seen.place.position, change.as_ref()), velocity: Triple::ZERO, acceleration: Triple::ZERO } })
    });
    let samples = samples.into_iter().collect::<Result<Vec<_>, Error>>()?;
    Ok(StampedPlace::interpolate(&samples, at, &Interpolation { points: 5, ..Interpolation::default() }, 0).ok_or(Error::Attitude)?.place)
}

/// Where an axis of the satellite meets the ellipsoid.
fn sight<T: Scalar>(e: &Ellipsoid, axis: Vector3, to_satellite: &FieldStaticTransform<T>, to_body: &FieldStaticTransform<T>) -> Result<Triple<T>, Error> {
    let t = to_satellite.inverse().then(to_body);
    let (direction, from) = (t.vector_fixed(axis), t.position_fixed(Vector3::ZERO));
    let line = FieldLine::through(from, Triple::sum_of([1.0, Ellipsoid::WGS84.radius], [from, direction])).ok_or(Error::Attitude)?;
    let p = e.field_position(&e.field_on_surface(e.field_intersection(&line, from, None).ok_or(Error::Attitude)?));
    if (p - from).dot(direction).value() < 0.0 { Err(Error::Attitude) } else { Ok(p) }
}

impl Aligned {
    fn field_attitude<T: Scalar>(&self, tree: &FieldTree<'_, T>, sky: &FieldSky<'_, T>, path: &dyn Whereabouts<T>, at: &FieldEpoch<T>, to: Frame) -> Result<FieldAttitude<T>, Error> {
        let s = path.stamped_at(tree, at, self.inertial)?;
        let [first, second] = self.looks;
        let directions = [self.field_moving(first, tree, sky, &s)?, self.field_moving(second, tree, sky, &s)?];
        let found = FieldRotation::<Second<T>>::aligning(directions, self.axes.map(Triple::fixed)).ok_or(Error::Attitude)?;
        let FieldTurn { rotation, rate, acceleration } = FieldTurn::<T::Part>::from(found);
        let turn = FieldTurn { rotation: FieldRotation(rotation.0.map(T::whole)), rate: whole(rate), acceleration: whole(acceleration) };
        FieldAttitude { frame: self.inertial, stamped: turn.at(*at) }.in_frame(tree, to)
    }

    fn field_rotation<T: Scalar>(&self, tree: &FieldTree<'_, T>, sky: &FieldSky<'_, T>, path: &dyn Whereabouts<T>, at: &FieldEpoch<T>, to: Frame) -> Result<FieldRotation<T>, Error> {
        let s = path.stamped_at(tree, at, self.inertial)?;
        let [first, second] = self.looks;
        let directions = [self.field_now(first, tree, sky.ephemeris, &s)?, self.field_now(second, tree, sky.ephemeris, &s)?];
        let rotation = FieldRotation::aligning(directions, self.axes.map(Triple::fixed)).ok_or(Error::Attitude)?;
        seen_from(tree, rotation, self.inertial, to, at)
    }

    /// A direction as it moves.
    fn field_moving<T: Scalar>(&self, look: Look, tree: &FieldTree<'_, T>, sky: &FieldSky<'_, T>, s: &StampedPlace<T>) -> Result<Triple<Second<T>>, Error> {
        let at = moving(&s.at);
        let place = parts(&s.place);
        match look {
            Look::Point(p) => parts(&(tree.state(self.ground, self.inertial, &s.at, axis(p))? - s.place)).second().unit(),
            Look::At(Direction::Earth) => (-place.second()).unit(),
            Look::At(Direction::Velocity) => place.accelerating().velocity.unit(),
            Look::At(Direction::Momentum) => place.accelerating().momentum().unit(),
            look => return self.field_now(look, &sky.moving, sky.ephemeris, &place.accelerating().at(at)),
        }.ok_or(Error::Attitude)
    }

    /// A direction computed alone.
    fn field_now<T: Scalar>(&self, look: Look, tree: &FieldTree<'_, T>, ephemeris: Option<&Ephemeris>, s: &StampedPlace<T>) -> Result<Triple<T>, Error> {
        let FieldPlace { position: p, velocity, .. } = s.place;
        let ground = |axis: fn(&FieldGeodetic<T>) -> Triple<T>| {
            let change = change::<_, FieldStaticTransform<T>>(tree, self.inertial, self.ground, &s.at)?;
            let seen = axis(&self.ellipsoid.field_geodetic(change.map_or(p, |t| t.position(p))));
            Ok::<_, Error>(change.map_or(seen, |t| t.static_inverse().vector(seen)))
        };
        match look {
            Look::Point(point) => (fixed_position(tree, point, self.ground, self.inertial, &s.at)? - p).unit(),
            Look::At(Direction::Sun) => (celestial(&self.sun, ephemeris)?.position_at(tree, &s.at, self.inertial)? - p).unit(),
            Look::At(Direction::Earth) => (-p).unit(),
            Look::At(Direction::Nadir) => return ground(|g| -g.zenith()),
            Look::At(Direction::North) => return ground(FieldGeodetic::north),
            Look::At(Direction::East) => return ground(FieldGeodetic::east),
            Look::At(Direction::Velocity) => velocity.unit(),
            Look::At(Direction::Momentum) => s.place.momentum().unit(),
        }.ok_or(Error::Attitude)
    }
}
