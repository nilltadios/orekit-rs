//! The same turns with derivatives by whatever the date and the orbit depend on, as the functions of Orekit's `GNSSAttitudeProvider` for `FieldAbsoluteDate`.
//! Which way a satellite turns is decided by values alone, and so is when it reaches the usual yaw again.
use super::{accuracy, sure, Block, Last, Turns, NEAR_PLANE, TOLERANCE};
use crate::coordinates::{FieldPlace, FieldTurn, Triple};
use crate::frames::dual::Timed;
use crate::frames::{FieldTree, Frame};
use crate::lof::{Axes, Lof, Number};
use crate::math::fast::{self, normalize_angle, to_radians};
use crate::math::field_roots;
use crate::math::gradient::Real;
use crate::math::roots::{find_ends, solve_to, Accuracy};
use crate::math::scalar::{Derivative2, Scalar};
use crate::math::Vector3;
use crate::errors::{Error, Hipparchus};
use crate::propagation::field::{FieldAttitude, FieldLaw, Whereabouts};
use crate::time::{Epoch, FieldEpoch};
use std::cell::{OnceCell, RefCell};
use std::f64::consts::PI;

type Second<T> = Derivative2<<T as Scalar>::Part>;

fn parts<T: Scalar>(p: FieldPlace<T>) -> FieldPlace<T::Part> {
    let part = |v: Triple<T>| Triple(v.0.map(T::part));
    FieldPlace { position: part(p.position), velocity: part(p.velocity), acceleration: part(p.acceleration) }
}

/// Where the satellite and the Sun are, in the same inertial frame; an error where that is not known.
pub trait Sky<T: Scalar> {
    fn satellite(&self, at: &FieldEpoch<T>) -> Result<FieldPlace<T>, Error>;
    fn sun(&self, at: &FieldEpoch<T>) -> Result<FieldPlace<T>, Error>;
    /// The position alone, which can have other last digits.
    fn sun_position(&self, at: &FieldEpoch<T>) -> Result<Triple<T>, Error> { Ok(self.sun(at)?.position) }
    /// The same without derivatives.
    fn plain_sun_position(&self, date: Epoch) -> Result<Vector3, Error> { Ok(self.sun_position(&date.into())?.plain()) }
}

/// When a satellite turns, as far as the dates seen so far tell.
#[derive(Clone, Copy, Debug)]
struct Turn<T> { start: FieldEpoch<T>, end: FieldEpoch<T>, margin: f64, duration: T, trust: [f64; 2] }

impl<T: Scalar> Last for Turn<T> { fn last(&self) -> Epoch { self.end.shifted(self.margin).date } }

impl<T: Scalar> Turn<T> {
    fn holds(&self, date: Epoch) -> bool { date.since(self.start.date) >= 0.0 && date.since(self.last()) <= 0.0 }
    fn set_start(&mut self, start: FieldEpoch<T>, from: Epoch) {
        let distance = start.date.since(from).abs();
        if distance <= self.trust[0] { (self.start, self.trust[0], self.duration) = (start, distance, self.end.since(&start)); }
    }
    fn set_end(&mut self, end: FieldEpoch<T>, from: Epoch) {
        let distance = end.date.since(from).abs();
        if distance <= self.trust[1] { (self.end, self.trust[1], self.duration) = (end, distance, end.since(&self.start)); }
    }
}

enum Yaw<T: Scalar> { Usual, Still, Turning(Second<T>) }

/// The usual yaw at an angle from noon or midnight.
fn yaw<T: Scalar>(beta: T, along: T) -> T { (-beta.tan()).atan2(along.sin()) }

struct Scene<'a, T: Scalar> {
    at: FieldEpoch<T>, sky: &'a dyn Sky<T>,
    here: FieldPlace<T>,
    /// Cosine of the angle between the Sun and the satellite.
    cos: T,
    morning: bool,
    /// Elevation of the Sun over the plane of the orbit, and the angle to noon or midnight, negative after it.
    beta: Second<T>, delta: Second<T>,
    /// Of the satellite on its orbit (rad/s).
    rate: T,
}

impl<'a, T: Scalar> Scene<'a, T> {
    fn new(at: FieldEpoch<T>, sky: &'a dyn Sky<T>) -> Result<Self, Error> {
        let light = sky.sun(&at)?;
        let here = sky.satellite(&at)?;
        let morning = here.velocity.plain().dot(light.position.plain()) >= 0.0;
        if here.momentum().norm().value() == 0.0 || light.position.norm().value() == 0.0 { return Err(Hipparchus::ZeroNorm.into()); }
        let (sun, satellite) = (parts(light).accelerating(), parts(here).accelerating());
        let cos = sun.position.dot(satellite.position) / (sun.position.norm() * satellite.position.norm());
        let beta = -sun.position.angle_to(satellite.momentum())? + 0.5 * PI;
        let delta = Real::acos((if cos.v.value() <= 0.0 { -cos } else { cos }) / beta.cos());
        let delta = Timed::copysign(delta, -delta.d.value());
        Ok(Self { at, sky, here, cos: T::whole(cos.v), morning, beta, delta, rate: here.angular_velocity().norm() })
    }

    fn beta_at(&self, at: &FieldEpoch<T>) -> Result<T, Error> {
        let momentum = self.sky.satellite(at)?.momentum();
        Ok(-self.sky.sun_position(at)?.angle_to(momentum)? + T::from(PI) * 0.5)
    }

    fn along_orbit(&self, angle: T) -> Result<T, Error> { Ok(Real::acos(angle.cos() / self.beta_at(&self.at)?.cos())) }

    /// Half of a turn that starts when the usual yaw gets too fast.
    fn half_of_steep(&self, noon: T) -> Result<T, Error> {
        let beta = Real::abs(self.beta_at(&self.at)?);
        Ok(beta * (noon / beta - 1.0).sqrt())
    }

    fn glonass_noon(&self, rate: f64) -> Result<T, Error> {
        let steepest = (self.rate / rate).atan();
        let beta = self.beta_at(&self.at)?;
        if !(beta.value().abs() < steepest.value()) { return Ok(steepest); }
        let excess = |end: T| {
            let along = self.rate * end / rate;
            end - Real::abs(yaw(beta, along) - yaw(beta, -along)) * 0.5
        };
        let around = field_roots::find_ends(excess, T::from(to_radians(75.0)), [T::ZERO, T::from(PI)], [T::ONE; 2], u32::MAX)?;
        let end = field_roots::find_root(excess, around, Accuracy { absolute: 1.0e-8, relative: 1.0e-14, value: 1.0e-15 }, 50)?;
        Ok(self.rate * end / rate)
    }

    fn estimate<'t>(&self, turn: &'t mut Option<Turn<T>>, half: T, margin: f64) -> &'t mut Turn<T> {
        let delta = T::whole(self.delta.v);
        let [start, end] = [delta - half, delta + half].map(|a| self.at.shifted_by(a / self.rate));
        let date = self.at.date;
        if let Some(t) = turn {
            t.set_start(start, date);
            t.set_end(end, date);
        }
        turn.get_or_insert_with(|| Turn { start, end, margin, duration: end.since(&start), trust: [start.date.since(date).abs(), end.shifted(margin).date.since(date).abs()] })
    }

    /// As without derivatives, but the satellite is where it is at dates with them.
    fn still_turning(&self, turn: &mut Turn<T>, angle: f64, slope: f64) -> Result<bool, Error> {
        let date = self.at.date;
        let end = turn.end.date.since(date);
        let lost = OnceCell::new();
        let approach = |dt: f64| {
            let (light, place) = match self.sky.plain_sun_position(date.shifted(dt)).and_then(|light| Ok((light, self.sky.satellite(&self.at.shifted(dt))?))) {
                Ok(both) => both,
                Err(why) => { lost.get_or_init(|| why); return f64::NAN }
            };
            let [p, v, _] = place.plain();
            let aside = p.cross(light.cross(p));
            if aside == Vector3::ZERO { lost.get_or_init(crate::attitude::no_axes); }
            let (s, c) = fast::sin_cos(angle + dt * slope);
            let (up, normal) = (p.normalize(), p.cross(v).normalize());
            let x = Vector3::combine([-s, -c], [normal, up.cross(normal)]);
            aside.normalize().dot(up.scale(-slope).cross(x))
        };
        let around = 2.0 * PI / slope.abs();
        let from = turn.start.date.since(date).min(end - 60.0);
        let mut found = sure(find_ends(approach, end, [from, (from + around).max(end + 60.0)], around / 100.0, 100), &lost)?;
        if approach(found[0]) <= 0.0 { found = sure(find_ends(approach, 0.5 * (found[0] + found[1] + around), [found[1], found[1] + around], around / 100.0, 100), &lost)?; }
        let dt = sure(solve_to(approach, (found[0], found[1]), accuracy(1.0e-3), 100), &lost)?;
        turn.set_end(self.at.shifted(dt), date);
        Ok(dt > 0.0)
    }

    /// The turn of a Galileo satellite.
    fn smooth(&self, side: T, steepest: f64, limit: f64) -> Second<T> {
        let (sin_beta, cos_beta) = (self.beta.sin(), self.beta.cos());
        let kept = Second::<T>::fixed(Real::copysign(T::from(steepest).sin(), side).part());
        let along = self.delta.sin() * 1f64.copysign(-self.cos.value() * self.delta.d.value()) * cos_beta;
        let weight = (Real::abs(along) * (Second::<T>::from(PI) / fast::sin(limit))).cos();
        ((-sin_beta - kept + (sin_beta - kept) * weight) * 0.5).atan2(along)
    }

    fn far_from_sun(&self) -> Result<Yaw<T>, Error> {
        let (to_still, to_usual) = (to_radians(4.1), to_radians(3.9));
        let rate = self.rate.value();
        let beta = self.beta_at(&self.at)?.value();
        let change = beta - self.beta_at(&self.at.shifted(-(2.0 * PI / rate)))?.value();
        let from_midnight = self.along_orbit(-Real::acos(self.cos) + T::from(PI))?.value();
        let from_midnight = if self.morning { from_midnight } else { -from_midnight };
        if beta.abs() <= to_still - change.abs() { return Ok(Yaw::Still); }
        if beta.abs() > to_usual + change.abs() { return Ok(Yaw::Usual); }
        let closing = beta * change <= 0.0;
        if closing && beta.abs() >= to_still { return Ok(Yaw::Usual); }
        if !closing && beta.abs() <= to_usual { return Ok(Yaw::Still); }
        let since = normalize_angle(from_midnight - 0.5 * PI, PI) / rate;
        let then = self.beta_at(&self.at.shifted(-since))?.value().abs();
        Ok(if then <= if closing { to_still } else { to_usual } { Yaw::Still } else { Yaw::Usual })
    }

    fn attitude(&self, yaw: Yaw<T>) -> Result<FieldTurn<T>, Error> {
        let down = FieldPlace::fixed([Vector3::new(0.0, 0.0, -1.0), Vector3::ZERO, Vector3::ZERO]);
        match yaw {
            Yaw::Usual => {
                let here = self.sky.satellite(&self.at)?;
                let light = self.sky.sun(&self.at)?;
                FieldTurn::aligning([here.normalized(), light.cross(here).normalized()], [down, FieldPlace::fixed([Vector3::PLUS_J, Vector3::ZERO, Vector3::ZERO])], TOLERANCE)
            }
            Yaw::Still => Ok(Lof { axes: Axes::LvlhCcsds, inertial: false }.field_transform(&self.sky.satellite(&self.at)?)?.turn),
            Yaw::Turning(yaw) => {
                let FieldPlace { position: p, velocity: v, acceleration: a } = self.here;
                let r2 = p.norm_sq();
                let jerk = Triple::sum([p.dot(v) * -3.0 / r2, -a.norm() / r2.sqrt()], [a, v]);
                let normal = self.here.cross(FieldPlace { position: v, velocity: a, acceleration: jerk });
                let (s, c) = Timed::sin_cos(yaw);
                let across = |s: T::Part, c: T::Part| Triple([T::whole(s), T::whole(c), T::ZERO]);
                let (s, c) = (-s, -c);
                let axis = FieldPlace { position: across(s.v, c.v), velocity: across(s.d, c.d), acceleration: across(s.dd, c.dd) };
                FieldTurn::aligning([self.here.normalized(), normal.normalized()], [down, axis], TOLERANCE)
            }
        }
    }

    /// As [`Block::yaw`] without derivatives.
    fn yaw(&self, block: Block, turn: &mut Option<Turn<T>>) -> Result<Yaw<T>, Error> {
        let steep = |rate: f64| (self.rate / rate).atan();
        let (noon, night, rate) = match block {
            Block::Generic => return Ok(Yaw::Usual),
            Block::BeidouGeo => return Ok(Yaw::Still),
            Block::BeidouMeo => return self.far_from_sun(),
            Block::GpsIIA { rate, .. } | Block::GpsIIF { rate, .. } => (steep(rate), Some(to_radians(180.0 - 13.25)), rate),
            Block::GpsIIR { rate } => (steep(rate), None, rate),
            Block::Glonass { rate } => (self.glonass_noon(rate)?, Some(to_radians(180.0 - 14.20)), rate),
            Block::Galileo { rate } => (T::from(to_radians(15.0)), None, rate),
        };
        let (galileo, date) = (matches!(block, Block::Galileo { .. }), self.at.date);
        let steepest = fast::atan(self.rate.value() / rate);
        if galileo && !(self.beta_at(&self.at)?.value().abs() < steepest) { return Ok(Yaw::Usual); }
        let most = fast::cos(noon.value());
        let least = night.map_or(-most, fast::cos);
        let cos = self.cos.value();
        if !(cos < least || cos > most || turn.is_some_and(|t| t.holds(date))) { return Ok(Yaw::Usual); }

        let sunny = cos > 0.0;
        let half = match block {
            Block::Glonass { .. } | Block::Galileo { .. } if sunny => noon,
            Block::Galileo { .. } => self.along_orbit(noon)?,
            Block::GpsIIR { .. } => self.half_of_steep(noon)?,
            _ if sunny => self.half_of_steep(noon)?,
            _ => self.along_orbit(T::from(night.expect("a turn at night as well")) - PI)?,
        };
        let turn = self.estimate(turn, half, block.margin());
        if !turn.holds(date) { return Ok(Yaw::Usual); }
        let beta = T::whole(self.beta.v);
        let beta = if beta.value().abs() < NEAR_PLANE { self.beta_at(&turn.start)? } else { beta };
        if galileo { return Ok(Yaw::Turning(self.smooth(beta, steepest, noon.value()))); }

        let half = turn.duration * self.rate * 0.5;
        let (first, last) = (yaw(beta, Real::copysign(half, self.cos)), yaw(beta, Real::copysign(half, -self.cos)));
        let side = rate.copysign(beta.value());
        let slope = match block {
            Block::GpsIIA { bias, .. } if sunny && beta.value() > 0.0 && beta.value() < bias => T::from(side),
            Block::GpsIIF { bias, .. } if sunny && beta.value() > bias && beta.value() < 0.0 => T::from(side),
            _ if sunny => T::from(-side),
            Block::GpsIIA { .. } => T::from(rate),
            Block::GpsIIF { .. } => (last - first) / turn.duration,
            _ => T::from(side),
        };
        let angle = first + slope * self.at.since(&turn.start);
        let turning = |angle: T, slope: T| Yaw::Turning(Derivative2 { v: angle.part(), d: slope.part(), dd: T::Part::ZERO });
        if matches!(block, Block::Glonass { .. }) {
            let share = last.value() / angle.value();
            return Ok(if !sunny && (share < 0.0 || share > 1.0) { turning(last, T::ZERO) } else { turning(angle, slope) });
        }
        Ok(if self.still_turning(turn, angle.value(), slope.value())? { turning(angle, slope) } else { Yaw::Usual })
    }
}

/// The attitudes of one satellite at dates with derivatives, with the turns seen so far. As in Orekit they are not those that were seen at dates without derivatives.
#[derive(Clone, Debug)]
pub struct FieldSteering<T> { block: Block, turns: Turns<Turn<T>> }

impl<T: Scalar> FieldSteering<T> {
    pub fn new(block: Block) -> Self { Self { block, turns: Turns::default() } }

    /// Attitude relative to the frame of `sky`. An error where that gives one, and where Orekit finds no attitude.
    pub fn attitude(&mut self, at: &FieldEpoch<T>, sky: &dyn Sky<T>) -> Result<FieldTurn<T>, Error> {
        let scene = Scene::new(*at, sky)?;
        let known = self.turns.from(at.date).filter(|&i| self.turns.nodes[i].turn.holds(at.date));
        let mut turn = known.map(|i| self.turns.nodes[i].turn);
        let found = scene.yaw(self.block, &mut turn).and_then(|yaw| scene.attitude(yaw));
        if let Some(turn) = turn {
            if let Some(i) = known { self.turns.nodes[i].turn = turn; } else if found.is_ok() { self.turns.insert(turn); }
        }
        found
    }
}

/// The attitudes of one satellite as a law for propagators and for whoever asks (`GNSSAttitudeProvider`). What it knows of the turns is kept from one date to the next.
pub struct Navigator<'s, T: Scalar> { steering: RefCell<FieldSteering<T>>, inertial: Frame, sun: &'s dyn Whereabouts<T> }

impl<'s, T: Scalar> Navigator<'s, T> {
    /// The yaw angles are found in this inertial frame.
    pub fn new(block: Block, inertial: Frame, sun: &'s dyn Whereabouts<T>) -> Self { Self { steering: FieldSteering::new(block).into(), inertial, sun } }
}

struct View<'v, 'f, T: Scalar> { tree: &'v FieldTree<'f, T>, path: &'v dyn Whereabouts<T>, sun: &'v dyn Whereabouts<T>, frame: Frame }

impl<T: Scalar> Sky<T> for View<'_, '_, T> {
    fn satellite(&self, at: &FieldEpoch<T>) -> Result<FieldPlace<T>, Error> { Ok(self.path.stamped_at(self.tree, at, self.frame)?.place) }
    fn sun(&self, at: &FieldEpoch<T>) -> Result<FieldPlace<T>, Error> { Ok(self.sun.stamped_at(self.tree, at, self.frame)?.place) }
    fn sun_position(&self, at: &FieldEpoch<T>) -> Result<Triple<T>, Error> { self.sun.position_at(self.tree, at, self.frame) }
    fn plain_sun_position(&self, date: Epoch) -> Result<Vector3, Error> { self.sun.plain_position_at(self.tree, date, self.frame) }
}

impl<T: Scalar> FieldLaw<T> for Navigator<'_, T> {
    fn attitude(&self, tree: &FieldTree<'_, T>, path: &dyn Whereabouts<T>, at: &FieldEpoch<T>, frame: Frame) -> Result<FieldAttitude<T>, Error> {
        let turn = self.steering.borrow_mut().attitude(at, &View { tree, path, sun: self.sun, frame: self.inertial })?;
        FieldAttitude { frame: self.inertial, stamped: turn.at(*at) }.in_frame(tree, frame)
    }
}
