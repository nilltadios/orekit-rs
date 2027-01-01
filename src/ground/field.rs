//! Stations at dates with derivatives, as the methods of Orekit's `TopocentricFrame` and `TopocentricTransformProvider` for `FieldAbsoluteDate`.
use crate::coordinates::{FieldPlace, FieldTracking, Triple};
use crate::ellipsoid::field::FieldGeodetic;
use crate::ellipsoid::Ellipsoid;
use crate::errors::{Error, Hipparchus};
use crate::frames::dual::Timed;
use crate::frames::{FieldStaticTransform, FieldTree, Frame};
use crate::math::fast::TWO_PI;
use crate::math::field_rotation::FieldRotation;
use crate::math::scalar::Scalar;
use crate::math::Vector3;
use crate::time::FieldEpoch;

impl<T: Scalar> FieldTracking<T> {
    /// Where a point is, given by its coordinates towards east, north and the zenith.
    pub fn new(local: Triple<T>) -> Self {
        let azimuth = local.0[0].atan2(local.0[1]);
        Self { azimuth: if azimuth.value() < 0.0 { azimuth + TWO_PI } else { azimuth }, elevation: local.delta(), range: local.norm() }
    }

    /// Coordinates towards east, north and the zenith.
    pub fn position(&self) -> Triple<T> {
        let ((sa, ca), (se, ce)) = (Timed::sin_cos(self.azimuth), Timed::sin_cos(self.elevation));
        Triple([self.range * ce * sa, self.range * ce * ca, self.range * se])
    }
}

impl Ellipsoid {
    /// The change from the frame of the ellipsoid to east, north and zenith at a point, which may have derivatives itself. None where these are no numbers.
    pub fn field_station<T: Scalar>(&self, p: &FieldGeodetic<T>) -> Result<FieldStaticTransform<T>, Hipparchus> {
        let rotation = FieldRotation::aligning([p.east(), p.zenith()], [Vector3::PLUS_I, Vector3::PLUS_K].map(Triple::fixed))?;
        Ok(FieldStaticTransform { translation: -self.field_position(p), rotation })
    }
}

impl<T: Scalar> FieldTree<'_, T> {
    /// Azimuth, elevation and distance of a point that is given in some frame, as seen from a station of the tree, see [`crate::frames::Tree::standing`].
    pub fn tracking(&self, station: Frame, from: Frame, date: &FieldEpoch<T>, position: Triple<T>) -> Result<FieldTracking<T>, Error> {
        Ok(FieldTracking::new(self.position(from, station, date, position)?))
    }

    /// The rate of the distance between a station and something that moves.
    pub fn range_rate(&self, station: Frame, from: Frame, date: &FieldEpoch<T>, place: &FieldPlace<T>) -> Result<T, Error> {
        let (p, v) = self.position_velocity(from, station, date, place.position, place.velocity)?;
        Ok(p.dot(v) / p.norm())
    }
}
