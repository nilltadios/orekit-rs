//! The bodies and their frames at dates with derivatives, in the order in which Orekit's `Field` versions compute. They give an error
//! at dates that the ephemeris does not cover, for axes that are not defined, and for Lagrange points that it does not find.
use super::poles::{angles, direction, meridian, node_of_earth, since_j2000, still, Angle, Pole};
use super::{BodyAxes, BodyFrame, Center, Detail, Ephemeris, Moment, Track};
use crate::coordinates::{FieldPlace, FieldRotation, FieldTurn, Triple};
use crate::errors::Error;
use crate::frames::heap::{apart, boxed, boxed_ok};
use crate::frames::{between, between_boxed, Chain, FieldDetail, FieldKinematicTransform, FieldStaticTransform, FieldTransform, StaticTransform};
use crate::frames::{FullTransform, Transform};
use crate::math::fast::{cbrt, to_radians};
use crate::math::field_roots::{solve, surround};
use crate::math::roots::Accuracy;
use crate::math::scalar::{Derivative1, Derivative2, Scalar};
use crate::math::{Convention, Vector3};
use crate::time::{FieldEpoch, TimeOffset};
use std::cell::Cell;
use std::ops::{Add, Mul};

/// A date with derivatives, with its TDB reading.
#[derive(Clone, Copy, Debug)]
pub struct FieldMoment<T> { date: FieldEpoch<T>, at: Moment }

impl<T: Scalar> FieldMoment<T> {
    pub fn new(date: FieldEpoch<T>) -> Self { Self { date, at: Moment::new(date.date) } }

    /// Time in TDB since J2000 in some unit.
    fn time(&self) -> impl Fn(f64) -> Angular<T> + use<T> {
        let seconds = self.date.shift - T::ZERO + since_j2000(self.at);
        move |unit| Angular(seconds / unit)
    }

    /// The same date as one that moves or accelerates, see [`FieldEpoch::moving`].
    fn with<D: Scalar>(&self, shift: D) -> FieldMoment<D> { FieldMoment { date: FieldEpoch::from(self.date.date).shifted_by(shift), at: self.at } }
}

/// Numbers for the angles of poles and prime meridians.
#[derive(Clone, Copy)]
struct Angular<T>(T);

impl<T: Scalar> Add for Angular<T> { type Output = Self; fn add(self, b: Self) -> Self { Self(self.0 + b.0) } }
impl<T: Scalar> Mul for Angular<T> { type Output = Self; fn mul(self, b: Self) -> Self { Self(self.0 * b.0) } }
impl<T: Scalar> Mul<f64> for Angular<T> { type Output = Self; fn mul(self, b: f64) -> Self { Self(self.0 * b) } }

impl<T: Scalar> Angle for Angular<T> {
    fn constant(v: f64) -> Self { Self(T::from(v)) }
    fn plus(self, c: f64) -> Self { Self(self.0 + c) }
    fn radians(self) -> Self { Self(self.0.to_radians()) }
    fn sin_cos(self) -> (Self, Self) { let (s, c) = self.0.sin_cos(); (Self(s), Self(c)) }
}

fn unit<T: Scalar>(v: Vector3) -> Triple<T> { Triple::fixed(v) }

fn about_pole<T: Scalar>(angle: T) -> FieldRotation<T> {
    FieldRotation::from_axis_angle(unit(Vector3::PLUS_K), angle, Convention::FrameTransform).expect("the axis is not zero")
}

impl Track {
    /// The first `N` of value, rate and acceleration; none outside the span that was read.
    fn field_at<T: Scalar, const N: usize>(&self, m: &FieldMoment<T>) -> Option<[Triple<T>; N]> {
        let i = self.starts.partition_point(|s| s.0 <= m.at.date);
        let (_, coefficients) = self.offset(m.at)?;
        let since = m.date.shift - T::ZERO + (self.reading(m.at) - self.starts[i - 1].1).to_f64();
        let t = (since * 2.0 - self.duration) / self.duration;
        let twice = t + t;
        let mut sums = [[T::ZERO; 3]; N];
        sums[0] = coefficients.map(|c| T::from(c[0]));
        // the polynomials of the last two degrees and their derivatives
        let (mut old, mut now) = ([T::ZERO; N], [T::ZERO; N]);
        (old[0], now[0]) = (T::ONE, t);
        if N > 1 { now[1] = T::ONE; }
        for k in 1..self.terms {
            for (sum, p) in sums.iter_mut().zip(now) { for (s, c) in sum.iter_mut().zip(coefficients) { *s = *s + p * c[k]; } }
            let older = old;
            old = now;
            now[0] = twice * old[0] - older[0];
            for j in 1..N { now[j] = twice * old[j] + old[j - 1] * (2 * j) as f64 - older[j]; }
        }
        let scale = 2.0 / self.duration;
        let units = [1.0, scale, scale * scale];
        Some(std::array::from_fn(|j| if j == 0 { Triple(sums[0]) } else { Triple(sums[j]).times(units[j]) }))
    }
}

/// `a` times a unit vector along x.
fn along<T: Scalar>(a: T) -> Triple<T> { unit(Vector3::PLUS_I).scale(a) }

fn whole<T: Scalar>(Triple(v): Triple<T::Part>) -> Triple<T> { Triple(v.map(T::whole)) }
fn parts<T: Scalar>(Triple(v): Triple<T>) -> Triple<T::Part> { Triple(v.map(T::part)) }

/// Distance from the primary, in units of that of the secondary, of the point where a small body keeps pace with it. See the one for plain numbers.
fn balance<T: Scalar>(distance: T, ratio: f64, beyond: bool) -> Option<T> {
    const STEPS: u32 = 1000;
    let near = cbrt(ratio / 3.0);
    let square = (distance * distance).inverse();
    let find = |f: &dyn Fn(T) -> T, start: T, end: T, growth: f64| {
        let around = surround(f, start, [T::ZERO, end], [distance * 0.01, T::from(growth)], STEPS)?;
        solve(f, around, Accuracy { absolute: 1e-3, relative: 1e-14, value: 0.0 }, STEPS)
    };
    let r = if beyond {
        find(&|r| {
            let d = r - distance;
            ((r * r).inverse() + (d * d).inverse() * ratio) - (square + d * square * (1.0 + ratio) / distance)
            // the steps of the search do not grow here, as in Orekit
        }, distance * (near + 1.0), distance * 2.0, 0.0)
    } else {
        find(&|r| {
            let d = distance - r;
            (r * r).inverse() - ((d * d).inverse() * ratio + square - d * square * (1.0 + ratio) / distance)
        }, distance * (1.0 - near), distance, 1.0)
    }?;
    Some(r / distance)
}

impl Pole {
    fn field_vectors<T: Scalar>(&self, m: &FieldMoment<T>) -> [Triple<T>; 2] {
        let time = m.time();
        let direction = |[alpha, delta]: [&super::poles::Series; 2]| Triple::from_angles(alpha.at(&time).0, delta.at(&time).0);
        let north = direction(self.north.each_ref());
        [north, self.node.as_ref().map_or_else(|| node(north), |n| direction(n.each_ref()))]
    }
}

/// Where the equator of a pole ascends through that of ICRF.
fn node<T: Scalar>(pole: Triple<T>) -> Triple<T> { unit(Vector3::PLUS_K).cross(pole) }

/// The pole of a body, and the node of its equator.
fn pole_and_node<T: Scalar>(center: Center, m: &FieldMoment<T>) -> Result<[Triple<T>; 2], Error> {
    if let Some(still) = still(center) {
        let [x, y, z] = direction(still.map(to_radians));
        let pole = unit(Vector3::new(x, y, z));
        return Ok([pole, node(pole)]);
    }
    let time = m.time();
    let [alpha, delta] = angles(center, &time).ok_or_else(|| Error::unchecked("a body without a pole"))?;
    let pole = Triple::from_angles(alpha.0, delta.0);
    Ok([pole, if center == Center::Earth { Triple::from_angles(node_of_earth(&time).0, T::ZERO) } else { node(pole) }])
}

/// The rotation that turns two directions along two others, where both have to be some.
fn aligning<T: Scalar>(from: [Triple<T>; 2], to: [Vector3; 2]) -> Result<FieldRotation<T>, Error> {
    Ok(FieldRotation::aligning(from, to.map(unit))?)
}

/// The error for what has no numbers without a date or a direction that is missing.
#[cold]
fn missing() -> Error { Error::unchecked("a place or a direction that is no number") }

impl Ephemeris {
    /// Why a frame at a plain date has no numbers: the first body from it up to the Earth that the ephemeris does not have then.
    #[cold]
    fn undefined(&self, frame: BodyFrame, at: Moment) -> Error { self.fault_of(frame, at).unwrap_or_else(missing) }

    /// The same, if there is such a body.
    #[cold]
    pub(crate) fn fault_of(&self, BodyFrame { center, axes }: BodyFrame, at: Moment) -> Option<Error> {
        let other = match axes { BodyAxes::Rotating { other, .. } | BodyAxes::L1(other) | BodyAxes::L2(other) => Some(other), _ => None };
        let up = |from: Option<Center>| std::iter::successors(from, |c| (*c != Center::Earth).then(|| c.parent()));
        up(Some(center)).chain(up(other)).filter_map(Center::track).find_map(|body| self.fault(body, at))
    }

    /// The first `N` of position, velocity and acceleration of a point from the one it hangs below, along ICRF.
    fn field_leg<T: Scalar, const N: usize>(&self, center: Center, m: &FieldMoment<T>) -> Result<[Triple<T>; N], Error> {
        let k = self.sign_and_scale(center);
        let raw = match center.track() { None => [Triple::ZERO; N], Some(body) => self.track(body, m.at).field_at(m).ok_or_else(|| self.fault(body, m.at).unwrap_or_else(missing))? };
        Ok(raw.map(|u| u.times(k)))
    }

    /// The place of a center as the ephemeris gives it, and the frame that it is given in.
    pub fn field_place<T: Scalar>(&self, center: Center, date: &FieldEpoch<T>) -> Result<(FieldPlace<T>, BodyFrame), Error> {
        let [position, velocity, acceleration] = self.field_leg(center, &FieldMoment::new(*date))?;
        Ok((FieldPlace { position, velocity, acceleration }, above(center)))
    }

    /// Change between frames, with the detail that the wanted type has.
    pub fn field_transform<T: Scalar, L: FieldStep<T>>(&self, from: BodyFrame, to: BodyFrame, date: &FieldEpoch<T>) -> Result<L, Error> { self.field_between(from, to, &FieldMoment::new(*date)).map(|change| *change) }

    /// Axes can hang on the places of other bodies, and these on axes again, so that what is large stays on the heap.
    fn field_between<T: Scalar, L: FieldStep<T>>(&self, from: BodyFrame, to: BodyFrame, m: &FieldMoment<T>) -> Result<Box<L>, Error> {
        if m.date.has_zero_field() {
            let lost = Cell::new(None);
            let step = |frame| <L::Still as Detail>::step(self, frame, m.at);
            let change = between(from, to, BodyFrame::parent, step);
            if let Some(known) = apart(|| L::known(&change)) { return Ok(boxed(|| known)); }
            // that can also come from the formula of the user
            between(from, to, BodyFrame::parent, |frame| {
                let step = step(frame);
                if apart(|| L::known(&step).is_none()) && !self.is_by_formula(frame, m.at) { lost.set(Some(self.undefined(frame, m.at))); }
                step
            });
            return lost.take().map_or_else(|| Ok(boxed(|| L::of(&change))), Err);
        }
        between_boxed(from, to, BodyFrame::parent, |frame| L::body(self, frame, m))
    }

    /// Position, velocity and acceleration of a center in a frame.
    pub fn field_state_in<T: Scalar>(&self, center: Center, frame: BodyFrame, date: &FieldEpoch<T>) -> Result<FieldPlace<T>, Error> { self.state_at(center, frame, &FieldMoment::new(*date)).map(|place| *place) }

    fn state_at<T: Scalar>(&self, center: Center, frame: BodyFrame, m: &FieldMoment<T>) -> Result<Box<FieldPlace<T>>, Error> {
        let place = boxed_ok(|| self.field_leg(center, m).map(|[position, velocity, acceleration]| FieldPlace { position, velocity, acceleration }))?;
        if given_in(center, frame, m) { return Ok(place); }
        let change = self.field_between::<T, FieldTransform<T>>(above(center), frame, m)?;
        Ok(boxed(|| change.apply(*place)))
    }

    /// Position of a center in a frame, as Orekit gives it alone.
    pub fn field_position_in<T: Scalar>(&self, center: Center, frame: BodyFrame, date: &FieldEpoch<T>) -> Result<Triple<T>, Error> { self.position_at(center, frame, &FieldMoment::new(*date)) }

    fn position_at<T: Scalar>(&self, center: Center, frame: BodyFrame, m: &FieldMoment<T>) -> Result<Triple<T>, Error> {
        let [position] = apart(|| self.field_leg(center, m))?;
        if given_in(center, frame, m) { return Ok(position); }
        let change = self.field_between::<T, FieldStaticTransform<T>>(above(center), frame, m)?;
        Ok(apart(|| change.position(position)))
    }

    /// Velocity of a center in a frame, as Orekit gives it alone.
    pub fn field_velocity_in<T: Scalar>(&self, center: Center, frame: BodyFrame, date: &FieldEpoch<T>) -> Result<Triple<T>, Error> {
        let m = FieldMoment::new(*date);
        let [position, velocity, _] = apart(|| self.field_leg::<T, 3>(center, &m))?;
        if given_in(center, frame, &m) { return Ok(velocity); }
        let change = self.field_between::<T, FieldKinematicTransform<T>>(above(center), frame, &m)?;
        Ok(apart(|| change.position_velocity(position, velocity).1))
    }

    /// The turn from ICRF to axes along the equator of a body.
    fn field_equator<T: Scalar>(&self, center: Center, m: &FieldMoment<T>) -> Result<FieldRotation<T>, Error> {
        if let Some(turns) = self.formula_of(center) { return turns.equator(&m.date); }
        let from = self.pole_of(center).map_or_else(|| pole_and_node(center, m), |p| Ok(p.field_vectors(m)))?;
        aligning(from, [Vector3::PLUS_K, Vector3::PLUS_I])
    }

    fn field_meridian<T: Scalar>(&self, center: Center, m: &FieldMoment<T>) -> T {
        if let Some(turns) = self.formula_of(center) { return turns.meridian(&m.date); }
        let time = m.time();
        self.pole_of(center).map_or_else(|| meridian(center, &time).map_or(T::ZERO, |a| a.0), |p| p.meridian.at(&time).0)
    }

    /// Turning with a body, by the angle now and that ten seconds later.
    fn field_turning<T: Scalar>(&self, center: Center, m: &FieldMoment<T>) -> FieldTurn<T> {
        let later = FieldMoment::new(m.date.shifted_exact(TimeOffset { seconds: 10, attos: 0 }));
        let now = self.field_meridian(center, m);
        let rate = (self.field_meridian(center, &later) - now) / 10.0;
        FieldTurn::uniform(about_pole(now), Triple([rate * 0.0, rate * 0.0, rate * 1.0]))
    }

    /// The place of a second body as seen from the equator of the first.
    fn field_orbit<T: Scalar>(&self, primary: Center, secondary: Center, m: &FieldMoment<T>) -> Result<Box<FieldPlace<T>>, Error> { self.state_at(secondary, BodyFrame::new(primary, BodyAxes::Equator), m) }

    /// Where the center of mass of two bodies is, as seen from the equator of the first.
    pub(crate) fn field_barycenter<T: Scalar>(&self, primary: Center, secondary: Center, date: &FieldEpoch<T>) -> Option<Box<FieldTransform<T>>> {
        let place = self.field_orbit(primary, secondary, &FieldMoment::new(*date)).ok()?;
        Some(boxed(|| FieldPlace::new(-place.position.times(self.mass_ratio(primary, secondary)), Triple::ZERO).into()))
    }

    /// Origin at L1 or L2, x away from the primary, y in the plane of the orbit.
    fn field_libration<T: Scalar>(&self, primary: Center, secondary: Center, beyond: bool, m: &FieldMoment<T>) -> Result<Box<FieldTransform<T>>, Error> {
        let orbit = self.field_orbit(primary, secondary, m)?;
        boxed_ok(|| {
            let FieldPlace { position: p, velocity: v, .. } = *orbit;
            let share = balance(p.norm(), self.gm_of(secondary) / self.gm_of(primary), beyond).ok_or_else(|| Error::unchecked("no point between two bodies where a small one keeps pace with them"))?;
            let turn = FieldTurn::still(aligning([p, v], [Vector3::PLUS_I, Vector3::PLUS_J])?);
            Ok(FieldTransform::from(FieldPlace::new(-p.by(share), Triple::ZERO)).then(&turn.into()))
        })
    }

    /// Origin at the center of mass, x towards the secondary, z along the momentum of the orbit. As in Orekit, z points the other way where only the positions are asked for.
    fn field_rotating_at_rest<T: Scalar>(&self, primary: Center, secondary: Center, ratio: f64, m: &FieldMoment<T>) -> Result<Box<FieldStaticTransform<T>>, Error> {
        let orbit = self.field_orbit(primary, secondary, m)?;
        boxed_ok(|| {
            let rotation = aligning([orbit.position, orbit.momentum()], [Vector3::PLUS_I, Vector3::new(0.0, 0.0, -1.0)])?;
            let shift = FieldStaticTransform { translation: -along(orbit.position.norm() * ratio), rotation: FieldRotation::IDENTITY };
            Ok(FieldStaticTransform { translation: Triple::ZERO, rotation }.then(&shift))
        })
    }

    /// The same with rates. As in Orekit, the rates of the angles about x, y and z stand for the angular velocity.
    fn field_rotating<T: Scalar>(&self, primary: Center, secondary: Center, ratio: f64, m: &FieldMoment<T>) -> Result<Box<FieldTransform<T>>, Error> {
        fn step<T: Scalar>(p: Triple<T>, momentum: Triple<T>, ratio: f64) -> Result<(FieldRotation<T>, Triple<T>), Error> {
            Ok((aligning([p, momentum], [Vector3::PLUS_I, Vector3::PLUS_K])?, -along(p.norm() * ratio)))
        }
        let orbit = self.field_orbit(primary, secondary, m)?;
        boxed_ok(|| {
            let (rotation, position) = step(orbit.position, orbit.momentum(), ratio)?;
            let moving = FieldPlace { position: parts(orbit.position), velocity: parts(orbit.velocity), acceleration: parts(orbit.acceleration) }.accelerating();
            let (turning, shift) = step(moving.position, moving.momentum(), ratio)?;
            let angles = Triple(turning.angles_xyz());
            let ([_, rate, acceleration], [_, velocity, faster]) = (by_time(angles), by_time(shift));
            let turn = FieldTurn { rotation, rate: whole(rate), acceleration: whole(acceleration) };
            Ok(FieldTransform::from(turn).then(&FieldPlace { position, velocity: whole(velocity), acceleration: whole(faster) }.into()))
        })
    }
}

/// A vector and its derivatives by time.
fn by_time<T: Scalar>(v: Triple<Derivative2<T>>) -> [Triple<T>; 3] { let FieldPlace { position, velocity, acceleration } = v.into(); [position, velocity, acceleration] }

/// Whether what the ephemeris gives stays as it is: at dates with derivatives Orekit's change from a frame to itself leaves even the signs of zeros.
fn given_in<T: Scalar>(center: Center, frame: BodyFrame, m: &FieldMoment<T>) -> bool { frame == above(center) && !m.date.has_zero_field() }

/// The frame along ICRF in which the ephemeris gives a center.
pub(crate) fn above(center: Center) -> BodyFrame { BodyFrame { center: center.parent(), axes: BodyAxes::Icrf } }

/// A change of frame with derivatives for the bodies: [`FieldStaticTransform`], [`FieldKinematicTransform`] or [`FieldTransform`].
pub trait FieldStep<T: Scalar>: FieldDetail<T> {
    /// The same without derivatives.
    type Still: Detail;
    #[doc(hidden)]
    fn of(change: &Self::Still) -> Self;
    /// The same, or none if there are no numbers: that is how frames at plain dates say that they are not defined, but it can also be what a formula gives.
    #[doc(hidden)]
    fn known(change: &Self::Still) -> Option<Self> {
        let known = Self::of(change);
        let (Triple(p), FieldRotation(q)) = known.pose();
        (!p.iter().chain(&q).any(|x| x.value().is_nan())).then_some(known)
    }
    #[doc(hidden)]
    fn pose(&self) -> (Triple<T>, FieldRotation<T>);
    /// The change from the frame above; an error where it is not defined.
    #[doc(hidden)]
    fn body(ephemeris: &Ephemeris, frame: BodyFrame, m: &FieldMoment<T>) -> Result<Box<Self>, Error>;
}

impl<T: Scalar> FieldStep<T> for FieldStaticTransform<T> {
    type Still = StaticTransform;
    fn of(change: &StaticTransform) -> Self { Self::fixed(change) }
    fn pose(&self) -> (Triple<T>, FieldRotation<T>) { (self.translation, self.rotation) }
    fn body(e: &Ephemeris, frame: BodyFrame, m: &FieldMoment<T>) -> Result<Box<Self>, Error> {
        let BodyFrame { center, axes } = frame;
        match axes {
            BodyAxes::Icrf => boxed_ok(|| Ok(Self { translation: -e.position_at(center, above(center), m)?, rotation: FieldRotation::IDENTITY })),
            BodyAxes::Equator => {
                let place = e.state_at(center, BodyFrame::new(center, BodyAxes::Icrf), m)?;
                boxed_ok(|| Ok(Self { translation: -place.position, rotation: e.field_equator(center, m)? }))
            }
            BodyAxes::Fixed => Ok(boxed(|| Self { translation: Triple::ZERO, rotation: about_pole(e.field_meridian(center, m)) })),
            BodyAxes::Rotating { other, ratio } => e.field_rotating_at_rest(center, other, ratio, m),
            _ => FieldTransform::body(e, frame, m).map(|change| boxed(|| Self::cut(*change))),
        }
    }
}

impl<T: Scalar> FieldStep<T> for FieldKinematicTransform<T> {
    type Still = Transform;
    fn of(change: &Transform) -> Self { Self::fixed(change) }
    fn pose(&self) -> (Triple<T>, FieldRotation<T>) { (self.translation, self.rotation) }
    fn body(e: &Ephemeris, frame: BodyFrame, m: &FieldMoment<T>) -> Result<Box<Self>, Error> {
        if frame.axes != BodyAxes::Equator { return FieldTransform::body(e, frame, m).map(|change| boxed(|| Self::cut(*change))); }
        let place = e.state_at(frame.center, BodyFrame::new(frame.center, BodyAxes::Icrf), m)?;
        boxed_ok(|| {
            let place = -*place;
            let turning = FieldTurn::from(e.field_equator(frame.center, &m.with(Derivative1::variable(m.date.shift.part())))?);
            Ok(Self { translation: place.position, velocity: place.velocity, rotation: e.field_equator(frame.center, m)?, rate: whole(turning.rate) })
        })
    }
}

impl<T: Scalar> FieldStep<T> for FieldTransform<T> {
    type Still = FullTransform;
    fn of(change: &FullTransform) -> Self { Self::fixed(change) }
    fn pose(&self) -> (Triple<T>, FieldRotation<T>) { (self.place.position, self.turn.rotation) }
    fn body(e: &Ephemeris, frame: BodyFrame, m: &FieldMoment<T>) -> Result<Box<Self>, Error> {
        let BodyFrame { center, axes } = frame;
        match axes {
            BodyAxes::Icrf => { let place = e.state_at(center, above(center), m)?; Ok(boxed(|| (-*place).into())) }
            BodyAxes::Equator => {
                let place = e.state_at(center, BodyFrame::new(center, BodyAxes::Icrf), m)?;
                boxed_ok(|| {
                    let turning = FieldTurn::from(e.field_equator(center, &m.with(Derivative2::variable(m.date.shift.part())))?);
                    Ok(Self::from(-*place).then(&FieldTurn { rotation: e.field_equator(center, m)?, rate: whole(turning.rate), acceleration: whole(turning.acceleration) }.into()))
                })
            }
            BodyAxes::Fixed => Ok(boxed(|| e.field_turning(center, m).into())),
            BodyAxes::Rotating { other, ratio } => e.field_rotating(center, other, ratio, m),
            BodyAxes::L1(other) => e.field_libration(center, other, false, m),
            BodyAxes::L2(other) => e.field_libration(center, other, true, m),
            BodyAxes::Local(station) => Ok(boxed(|| Self::fixed(&station.frame().into()))),
        }
    }
}
