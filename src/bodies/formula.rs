//! Bodies that turn by any formula of the user, the counterpart of an own `IAUPole`. [`Pole`](super::Pole) is for those whose angles are polynomials with waves; here the
//! pole, the node and the prime meridian are functions of the date, written once for all types of numbers, so that they also have derivatives.
use super::{BodyAxes, BodyFrame, Center, Ephemeris, Moment};
use crate::coordinates::{FieldRotation, FieldTurn, Triple};
use crate::errors::{Error, Hipparchus};
use crate::frames::dual::Dual;
use crate::math::scalar::{Derivative1, Derivative2, Scalar};
use crate::math::second::Second;
use crate::math::{Convention, Rotation, Vector3};
use crate::time::{Epoch, FieldEpoch, TimeOffset};
use std::any::{type_name, Any, TypeId};
use std::fmt;
use std::sync::Arc;

/// How a body turns, by any formula. It must give the same for the same date.
///
/// For a body that never turns against ICRF (`isGcrfAligned` of Orekit) no formula is needed: its frames are those with the axes [`Icrf`](super::BodyAxes::Icrf).
pub trait Turning: Send + Sync + 'static {
    /// Direction of the north pole in ICRF, of any length but zero.
    fn pole<T: Scalar>(&self, date: &FieldEpoch<T>) -> Triple<T>;

    /// Direction from which the prime meridian is measured, not along the pole. The usual one is where the equator ascends through that of ICRF, which also stands for a zero.
    fn node<T: Scalar>(&self, date: &FieldEpoch<T>) -> Triple<T> { Triple::fixed(Vector3::PLUS_K).cross(self.pole(date)) }

    /// Angle of the prime meridian from the node (rad).
    fn meridian<T: Scalar>(&self, date: &FieldEpoch<T>) -> T;
}

/// A formula for one type of numbers.
trait For<T>: Send + Sync {
    fn vectors(&self, date: &FieldEpoch<T>) -> [Triple<T>; 2];
    fn angle(&self, date: &FieldEpoch<T>) -> T;
}

impl<T: Scalar, P: Turning> For<T> for P {
    fn vectors(&self, date: &FieldEpoch<T>) -> [Triple<T>; 2] {
        let (pole, node) = (self.pole(date), self.node(date));
        // the vector without derivatives comes first here, which some signs of zeros show
        if node.norm_sq().value() >= f64::MIN_POSITIVE || node.norm_sq().value().is_nan() { return [pole, node]; }
        let [x, y, z] = pole.0;
        [pole, Triple([T::weighted::<false>(&[(0.0, z), (-1.0, y)]), T::weighted::<false>(&[(1.0, x), (-0.0, z)]), T::weighted::<false>(&[(0.0, y), (-0.0, x)])])]
    }
    fn angle(&self, date: &FieldEpoch<T>) -> T { self.meridian(date) }
}

/// The formula for numbers of the type `T`, kept as `Any`.
struct Kind<T>(Arc<dyn For<T>>);

/// A formula together with the types of numbers for which it is wanted, for [`Ephemeris::set_formula`].
///
/// The frames without derivatives need no more than [`Formula::new`]. Each other type of numbers in dates has to be named once, `Formula::new(p).with::<Gradient<6>>()`, because a
/// formula is translated for each.
pub struct Formula<P> { turning: Arc<P>, kinds: Vec<(TypeId, Arc<dyn Any + Send + Sync>)> }

impl<P: Turning> Formula<P> {
    pub fn new(turning: P) -> Self { Self { turning: Arc::new(turning), kinds: Vec::new() }.kind::<Derivative1>().kind::<Derivative2>().with::<f64>() }

    /// Also for dates with numbers of this type, with the first two derivatives by time that frames need.
    pub fn with<T: Scalar>(self) -> Self { self.kind::<T>().kind::<Derivative1<T::Part>>().kind::<Derivative2<T::Part>>() }

    fn kind<T: Scalar>(mut self) -> Self {
        let id = TypeId::of::<T>();
        if self.kinds.iter().all(|k| k.0 != id) { self.kinds.push((id, Arc::new(Kind::<T>(self.turning.clone())))); }
        self
    }
}

/// The turning of a body by the formula that the user gave.
///
/// All its functions panic for a type of numbers that was not named, see [`Formula`].
#[derive(Clone)]
pub struct Turns(Vec<(TypeId, Arc<dyn Any + Send + Sync>)>);

impl fmt::Debug for Turns { fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result { write!(f, "Turns for {} types of numbers", self.0.len()) } }

fn whole<T: Scalar>(Triple(v): Triple<T::Part>) -> Triple<T> { Triple(v.map(T::whole)) }

/// Numbers of the date with a time of their own, by which they have derivatives.
fn by_time<T: Scalar, D: Scalar>(date: &FieldEpoch<T>, shift: impl Fn(T::Part) -> D) -> FieldEpoch<D> { FieldEpoch::from(date.date).shifted_by(shift(date.shift.part())) }

impl Turns {
    fn of<T: Scalar>(&self) -> &dyn For<T> {
        let kind = self.0.iter().find(|k| k.0 == TypeId::of::<T>()).and_then(|k| k.1.downcast_ref::<Kind<T>>());
        &*kind.unwrap_or_else(|| panic!("the formula of a body was not given with {}, see Formula::with", type_name::<T>())).0
    }

    /// Directions of the pole and of the node.
    pub fn vectors<T: Scalar>(&self, date: &FieldEpoch<T>) -> [Triple<T>; 2] { self.of().vectors(date) }

    /// Angle of the prime meridian from the node (rad).
    pub fn meridian<T: Scalar>(&self, date: &FieldEpoch<T>) -> T { self.of().angle(date) }

    /// The rotation from ICRF to axes with z along the pole and x towards the node. An error if one of these is zero.
    pub fn equator<T: Scalar>(&self, date: &FieldEpoch<T>) -> Result<FieldRotation<T>, Error> {
        Ok(FieldRotation::aligning(self.vectors(date), [Vector3::PLUS_K, Vector3::PLUS_I].map(Triple::fixed))?)
    }

    /// The same with its angular velocity, for a `FieldKinematicTransform`.
    pub fn moving_equator<T: Scalar>(&self, date: &FieldEpoch<T>) -> Result<FieldTurn<T>, Error> {
        let turn = FieldTurn::from(self.equator(&by_time(date, Derivative1::variable))?);
        Ok(FieldTurn::uniform(self.equator(date)?, whole(turn.rate)))
    }

    /// The same with the angular acceleration too, for a `FieldTransform`. Orekit has it follow the change of the origin, after which zeros can have other signs.
    pub fn full_equator<T: Scalar>(&self, date: &FieldEpoch<T>) -> Result<FieldTurn<T>, Error> {
        let turn = FieldTurn::from(self.equator(&by_time(date, Derivative2::variable))?);
        Ok(FieldTurn { rotation: self.equator(date)?, rate: whole(turn.rate), acceleration: whole(turn.acceleration) })
    }

    /// The turn from the axes along the equator to those that turn with the body, by the prime meridian now and ten seconds later.
    pub fn fixed<T: Scalar>(&self, date: &FieldEpoch<T>) -> FieldTurn<T> {
        let now = self.meridian(date);
        let rate = (self.meridian(&date.shifted_exact(TimeOffset { seconds: 10, attos: 0 })) - now) / 10.0;
        let rotation = FieldRotation::from_axis_angle(Triple::fixed(Vector3::PLUS_K), now, Convention::FrameTransform).expect("the axis is not zero");
        FieldTurn::uniform(rotation, Triple([rate * 0.0, rate * 0.0, rate * 1.0]))
    }
}

impl Ephemeris {
    /// Turns a body by any formula of the user instead of the pole of the IAU or one given before.
    pub fn set_formula<P: Turning>(&mut self, center: Center, formula: Formula<P>) {
        self.poles.retain(|(c, _)| *c != center);
        self.formulas.retain(|(c, _)| *c != center);
        self.formulas.push((center, Turns(formula.kinds)));
    }

    /// The formula that the user gave for a body.
    pub fn formula_of(&self, center: Center) -> Option<&Turns> { self.formulas.iter().find(|(c, _)| *c == center).map(|(_, t)| t) }

    /// Whether the change from the frame above can be none for no other reason than that the formula of the user gives no numbers: Orekit throws no exception then.
    pub(crate) fn is_by_formula(&self, BodyFrame { center, axes }: BodyFrame, at: Moment) -> bool {
        let Some(turns) = self.formula_of(center) else { return false };
        let unturned = || turns.equator(&FieldEpoch::<f64>::from(at.date)).is_ok_and(|q| q.0.iter().any(|q| q.is_nan()));
        match axes {
            BodyAxes::Fixed => true,
            BodyAxes::Equator => unturned(),
            BodyAxes::Rotating { other, .. } => !self.position_in(other, BodyFrame::new(center, BodyAxes::Icrf), at).x.is_nan() && unturned(),
            // the points of two bodies are not found then
            BodyAxes::Icrf | BodyAxes::L1(_) | BodyAxes::L2(_) | BodyAxes::Local(_) => false,
        }
    }
}

/// Numbers of which frames without derivatives by parameters are made.
pub(super) trait Plain: Sized {
    /// Quaternion of [`Turns::equator`], which is not a number where there is none.
    fn equator(turns: &Turns, date: Epoch) -> [Self; 4];
}

impl Plain for f64 {
    fn equator(turns: &Turns, date: Epoch) -> [Self; 4] {
        let q = Rotation::aligning(turns.vectors::<f64>(&date.into()).map(Triple::plain), [Vector3::PLUS_K, Vector3::PLUS_I]);
        [q.q0, q.q1, q.q2, q.q3]
    }
}

impl Plain for Dual {
    fn equator(turns: &Turns, date: Epoch) -> [Self; 4] {
        turns.equator(&FieldEpoch::<f64>::from(date).moving()).map_or([Self::constant(f64::NAN); 4], |q| q.0.map(|q| Self { v: q.v, d: q.d }))
    }
}

impl Plain for Second {
    fn equator(turns: &Turns, date: Epoch) -> [Self; 4] {
        turns.equator(&FieldEpoch::<f64>::from(date).accelerating()).map_or([Self { v: f64::NAN, d: 0.0, dd: 0.0 }; 4], |q| q.0.map(|q| Self { v: q.v, d: q.d, dd: q.dd }))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::math::gradient::Gradient;

    /// A pole that moves along a meridian, and a day of about ten hours.
    struct Tilting;

    impl Turning for Tilting {
        fn pole<T: Scalar>(&self, date: &FieldEpoch<T>) -> Triple<T> {
            let tilt = date.since_epoch(Epoch::J2000) * 1e-9 + 0.3;
            Triple([tilt, T::ZERO, T::ONE])
        }
        fn meridian<T: Scalar>(&self, date: &FieldEpoch<T>) -> T { date.since_epoch(Epoch::J2000) * 1.7e-4 }
    }

    fn date() -> FieldEpoch<Gradient<1>> { FieldEpoch::from(Epoch::J2000).shifted_by(Gradient::variable(0, 0.0)) }

    #[test]
    fn rates_are_derivatives_by_the_date() {
        let turns = Turns(Formula::new(Tilting).with::<Gradient<1>>().kinds);
        let (turn, by_date) = (turns.fixed(&FieldEpoch::<f64>::from(Epoch::J2000)), turns.meridian(&date()));
        assert!((turn.rate.0[2] - 1.7e-4).abs() < 1e-17 && by_date.d[0] == 1.7e-4);
        let (still, moving) = (turns.equator(&date()).unwrap(), turns.moving_equator(&FieldEpoch::<f64>::from(Epoch::J2000)).unwrap());
        assert!(still.0[0].v == moving.rotation.0[0]);
        // the pole tilts by 1e-9 / (1 + 0.3²) rad/s
        assert!((moving.rate.norm() - 1e-9 / 1.09).abs() < 1e-22);
    }

    #[test]
    #[should_panic(expected = "Formula::with")]
    fn numbers_that_were_not_named_say_so() { Turns(Formula::new(Tilting).kinds).meridian(&date()); }
}
