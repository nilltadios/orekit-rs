//! What orbit determination finds of the orientation of the Earth besides what is known, as Orekit's `EstimatedEarthFrameProvider`.
use super::{Chain, Earth, FieldStaticTransform, FieldTransform, FieldTree, Frame, Spin, StaticTransform};
use crate::coordinates::{FieldPlace, FieldTurn, Triple};
use crate::ellipsoid::Ellipsoid;
use crate::errors::Error;
use crate::math::field_rotation::FieldRotation;
use crate::math::scalar::Scalar;
use crate::math::{Convention, Rotation, Vector3};
use crate::time::{Epoch, FieldEpoch, TimeOffset};

/// Rate of the Earth (rad/s).
const RATE: f64 = 7.292115146706979e-5;

/// An angle (rad) that grows with some `rate` (rad/s) and has the value `offset` at a date.
#[derive(Clone, Copy, Debug, PartialEq)]
#[repr(C)]
pub struct Drift { pub since: Epoch, pub offset: f64, pub rate: f64 }

impl Drift {
    pub const NONE: Self = Self { since: Epoch::J2000, offset: 0.0, rate: 0.0 };
    fn at(&self, date: Epoch) -> f64 { date.since(self.since) * self.rate + self.offset }
    fn field_at<T: Scalar>(&self, date: &FieldEpoch<T>) -> T { date.since_epoch(self.since) * self.rate + self.offset }
}

/// How the Earth is turned after its known orientation: first about its axis with the prime `meridian`, then with its `pole` in x and y.
#[derive(Clone, Copy, Debug, PartialEq)]
#[repr(C)]
pub struct EarthShift { pub meridian: Drift, pub pole: [Drift; 2] }

impl EarthShift {
    pub const NONE: Self = Self { meridian: Drift::NONE, pole: [Drift::NONE; 2] };
    /// How many numbers it has.
    pub(crate) const COUNT: usize = 6;
    /// The size of a small change of each.
    pub(crate) const SCALE: f64 = 1.0 / 4194304.0;

    /// The offset and the rate of the meridian, then of the pole in x and in y.
    pub(crate) fn values(&self) -> [f64; Self::COUNT] {
        let (m, [x, y]) = (self.meridian, self.pole);
        [m.offset, m.rate, x.offset, x.rate, y.offset, y.rate]
    }

    pub(crate) fn with_values(self, [a, b, c, d, e, f]: [f64; Self::COUNT]) -> Self {
        let (now, [x, y]) = (|d: Drift, offset, rate| Drift { offset, rate, ..d }, self.pole);
        Self { meridian: now(self.meridian, a, b), pole: [now(x, c, d), now(y, e, f)] }
    }

    pub(crate) fn dates(&self) -> [Epoch; 3] { [self.meridian.since, self.pole[0].since, self.pole[1].since] }

    /// From the known frame of the Earth to the real one.
    pub fn spin(&self, date: Epoch) -> Spin {
        let [x, y] = self.pole;
        let about = |axis: Vector3, angle: f64, rate: f64| Spin { rotation: Rotation::from_axis_angle(axis, angle, Convention::FrameTransform), rate: axis.scale(rate) };
        about(Vector3::PLUS_K, self.meridian.at(date), self.meridian.rate)
            .then(&about(Vector3::PLUS_J, -x.at(date), -x.rate).then(&about(Vector3::PLUS_I, -y.at(date), -y.rate)))
    }

    /// The turns about z, y and x at a date with derivatives. The numbers themselves have none.
    fn turns<T: Scalar>(&self, date: &FieldEpoch<T>) -> [FieldRotation<T>; 3] {
        let [x, y] = self.pole;
        let axis = |k: usize| Triple(std::array::from_fn(|i| if i == k { T::ONE } else { T::ZERO }));
        [(2, self.meridian.field_at(date)), (1, -x.field_at(date)), (0, -y.field_at(date))].map(|(k, angle)| FieldRotation::from_axis_angle(axis(k), angle, Convention::FrameTransform).expect("an axis"))
    }

    /// [`Self::spin`] at a date with derivatives.
    pub fn field_change<T: Scalar>(&self, date: &FieldEpoch<T>) -> FieldTransform<T> {
        let ([z, y, x], none) = (self.turns(date), T::ZERO);
        let about = |rotation, rate: [T; 3]| FieldTransform::from(FieldTurn::uniform(rotation, Triple(rate)));
        about(z, [none, none, T::from(self.meridian.rate)]).then(&about(y, [none, none - self.pole[0].rate, none]).then(&about(x, [none - self.pole[1].rate, none, none])))
    }

    /// The same for positions only.
    pub fn field_static_change<T: Scalar>(&self, date: &FieldEpoch<T>) -> FieldStaticTransform<T> {
        let [z, y, x] = self.turns(date).map(|rotation| FieldStaticTransform { translation: Triple::ZERO, rotation });
        z.then(&y.then(&x))
    }

    /// UT1-TAI with derivatives, given that by the known orientation of the Earth.
    pub fn field_ut1_tai<T: Scalar>(&self, known: T, date: &FieldEpoch<T>) -> T { known + self.meridian.field_at(date) / RATE }

    /// From a station to the frame `to`, at a date with derivatives: the station of the tree, but moved by `offset` to the east, north and zenith, and turned with the Earth, whose known frame is `body`
    /// (`EarthBasedStationTransformProvider`).
    pub fn field_station<T: Scalar>(&self, tree: &FieldTree<'_, T>, [station, body, to]: [Frame; 3], shape: &Ellipsoid, offset: Vector3, date: &FieldEpoch<T>) -> Result<FieldTransform<T>, Error> {
        let origin = tree.transform::<FieldStaticTransform<T>>(station, body, date)?.position(Triple::fixed(offset));
        let turn = FieldTransform::from(FieldTurn::uniform(standing(shape, origin), Triple::ZERO));
        let place = FieldTransform::from(FieldPlace { position: origin, velocity: Triple::ZERO, acceleration: Triple::ZERO });
        let known = self.field_change(date).inverse();
        Ok(turn.then(&place).then(&if to == body { known } else { known.then(&tree.transform(body, to, date)?) }))
    }

    /// The same for positions only. As in Orekit, the origin loses its derivatives by the date.
    pub fn field_static_station<T: Scalar>(&self, tree: &FieldTree<'_, T>, [station, body, to]: [Frame; 3], shape: &Ellipsoid, offset: Vector3, date: &FieldEpoch<T>) -> Result<FieldStaticTransform<T>, Error> {
        let origin = Triple::fixed(tree.plain().transform::<StaticTransform>(station, body, date.date).position(offset));
        let turn = FieldStaticTransform { translation: Triple::ZERO, rotation: standing(shape, origin) };
        let place = FieldStaticTransform { translation: origin, rotation: FieldRotation::IDENTITY };
        let known = self.field_static_change(date).inverse();
        Ok(turn.then(&place).then(&if to == body { known } else { known.then(&tree.transform(body, to, date)?) }))
    }

    /// From GCRF to the real frame of the Earth, or to the known one without a shift.
    pub(crate) fn from_gcrf(shift: Option<&Self>, earth: &Earth, date: Epoch) -> Spin {
        let known = earth.gcrf_to_itrf(date, None);
        shift.map_or(known, |s| known.then(&s.spin(date)))
    }

    /// UT1-TAI by the known orientation of the Earth and what the meridian adds.
    pub fn ut1_tai(&self, earth: &Earth, date: Epoch) -> TimeOffset {
        earth.utc.offset_from_tai(date) + TimeOffset::from_f64(earth.eop.at(date).ut1_utc) + TimeOffset::from_f64(self.meridian.at(date) / RATE)
    }
}

/// From east, north and zenith at a place to the axes of the ellipsoid.
fn standing<T: Scalar>(shape: &Ellipsoid, origin: Triple<T>) -> FieldRotation<T> {
    let (point, [none, one]) = (shape.field_geodetic(origin), [T::ZERO, T::ONE]);
    FieldRotation::aligning([Triple([one, none, none]), Triple([none, none, one])], [point.east(), point.zenith()]).expect("east and zenith")
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn it_turns_with_its_rates() {
        let drift = |offset, rate| Drift { since: Epoch::J2000, offset, rate };
        let shift = EarthShift { meridian: drift(1e-3, 2e-6), pole: [drift(-3e-4, 1e-6), drift(2e-4, -3e-6)] };
        let at = |t: f64| shift.spin(Epoch::J2000.shifted(t)).position(Vector3::new(6e6, 1e6, -2e6));
        let (p, v) = shift.spin(Epoch::J2000.shifted(50.0)).position_velocity(Vector3::new(6e6, 1e6, -2e6), Vector3::ZERO);
        assert!((at(51.0) - at(49.0)).scale(0.5).distance(v) < 1e-6 * v.norm() && p == at(50.0));
        assert_eq!(shift.with_values(shift.values()), shift);
        assert_eq!(EarthShift::NONE.spin(Epoch::J2000).position(p), p);
    }
}
