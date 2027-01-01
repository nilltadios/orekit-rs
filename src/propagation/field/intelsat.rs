//! Geostationary satellites from Intelsat's eleven elements with derivatives, as `FieldIntelsatElevenElementsPropagator`.
use super::formula::{Analytical, Formula};
use super::laws::AlongFrame;
use super::state::DEFAULT_MASS;
use super::{Error, FieldLaw, FieldPath, FieldState};
use crate::analytical::intelsat::{EARTH_RATE, HALF_DEGREE, SYNCHRONOUS_RADIUS_KM};
use crate::coordinates::{FieldPlace, Triple};
use crate::frames::dual::Timed;
use crate::frames::{FieldTransform, FieldTree, Frame};
use crate::math::scalar::{Derivative2, Scalar};
use crate::orbits::field::FieldOrbit;
use crate::propagation::Variables;
use crate::time::FieldEpoch;
use std::array::from_fn;
use std::sync::Arc;

const EARTH_MU: f64 = 3.986004418e14;

/// Eleven elements, in degrees and days.
#[derive(Clone, Debug)]
pub struct FieldEleven<T> {
    pub at: FieldEpoch<T>,
    /// Mean east longitude, its rate and half its acceleration.
    pub mean: [T; 3],
    /// Amplitudes of the daily waves in longitude, each with its rate: cosine, then sine.
    pub longitude: [[T; 2]; 2],
    /// The same in latitude.
    pub latitude: [[T; 2]; 2],
}

type Second<T> = Derivative2<<T as Scalar>::Part>;

impl<T: Scalar> FieldEleven<T> {
    /// East longitude and geocentric latitude (degrees) and the distance from the center of the Earth (m), with their rates and accelerations.
    fn polar(&self, at: &FieldEpoch<T>) -> [Second<T>; 3] {
        let [m0, m1, m2] = self.mean;
        let ([[lon_c, lon_c1], [lon_s, lon_s1]], [[lat_c, lat_c1], [lat_s, lat_s1]]) = (self.longitude, self.latitude);
        let plus = |x: Second<T>, c: T| Derivative2 { v: x.v + c.part(), ..x };
        let t = Second::<T>::variable(at.since(&self.at).part()) / 86400.0;
        let rate = m1 + EARTH_RATE;
        let w = t.times(rate.part()).to_radians();
        let ((s, c), (s2, c2)) = (w.sin_cos(), (w * 2.0).sin_cos());
        let wave = |[c0, c1]: [T; 2], [s0, s1]: [T; 2]| [c * plus(t.times(c1.part()), c0), s * plus(t.times(s1.part()), s0)];

        let twice = (s2.times(((lat_c * lat_c - lat_s * lat_s) * 0.5).part()) - c2.times((lat_c * lat_s).part())) * HALF_DEGREE;
        let [cosine, sine] = wave([lon_c, lon_c1], [lon_s, lon_s1]);
        let longitude = plus((t * t).times(m2.part()) + t.times(m1.part()), m0) + cosine + sine + twice;
        let [cosine, sine] = wave([lat_c, lat_c1], [lat_s, lat_s1]);
        let latitude = cosine + sine;
        let size = (-(m1 * 2.0 / ((rate - m1) * 3.0)) + 1.0) * SYNCHRONOUS_RADIUS_KM;
        let r = (s.times((lon_c * HALF_DEGREE).part()) + 1.0 - c.times((lon_s * HALF_DEGREE).part())).times(size.part()) * 1000.0;
        [longitude, latitude, r]
    }

    /// Where the satellite is in the Earth-fixed frame.
    pub fn place(&self, at: &FieldEpoch<T>) -> FieldPlace<T> {
        let [longitude, latitude, r] = self.polar(at);
        let ((s_lon, c_lon), (s_lat, c_lat)) = (longitude.to_radians().sin_cos(), latitude.to_radians().sin_cos());
        let p = [r * c_lat * c_lon, r * c_lat * s_lon, r * s_lat];
        let part = |f: fn(&Second<T>) -> T::Part| Triple(from_fn(|i| T::whole(f(&p[i]))));
        FieldPlace { position: part(|x| x.v), velocity: part(|x| x.d), acceleration: part(|x| x.dd) }
    }
}

/// A satellite that moves by these elements in an inertial frame. It cannot be reset.
#[derive(Clone, Debug)]
pub struct Intelsat<T> { elements: FieldEleven<T>, inertial: Frame, fixed: Frame, mass: T }

impl<T: Scalar> Intelsat<T> { pub fn elements(&self) -> &FieldEleven<T> { &self.elements } }

impl<T: Scalar> Formula<T> for Intelsat<T> {
    fn frame(&self) -> Option<Frame> { Some(self.inertial) }
    fn path(&self, tree: &FieldTree<'_, T>, at: &FieldEpoch<T>) -> Result<FieldPath<T>, Error> {
        let place = tree.transform::<FieldTransform<T>>(self.fixed, self.inertial, at)?.apply(self.elements.place(at));
        let orbit = FieldOrbit::from_place(Variables::Cartesian, place, *at, T::from(EARTH_MU)).ok().ok_or(Error::Orbit)?;
        FieldPath::on_orbit(tree.plain(), orbit, self.inertial)
    }
    fn mass(&self, _: &FieldTree<'_, T>, _: &FieldEpoch<T>) -> Result<T, Error> { Ok(self.mass) }
}

impl<'t, 'l, T: Scalar> Analytical<'t, 'l, T, Intelsat<T>> {
    /// From Intelsat's elements on, with the axes of the inertial frame, which is of date in Orekit, as attitude and 1000 kg.
    pub fn intelsat(tree: &'t FieldTree<'t, T>, elements: FieldEleven<T>, inertial: Frame, fixed: Frame) -> Result<Self, Error> {
        Self::intelsat_with(tree, elements, inertial, fixed, AlongFrame(inertial), T::from(DEFAULT_MASS))
    }

    /// The same with an attitude law and a mass (kg).
    pub fn intelsat_with(tree: &'t FieldTree<'t, T>, elements: FieldEleven<T>, inertial: Frame, fixed: Frame, law: impl FieldLaw<T> + 'l, mass: T) -> Result<Self, Error> {
        let at = elements.at;
        let formula = Intelsat { elements, inertial, fixed, mass };
        let path = formula.path(tree, &at)?;
        let attitude = law.attitude(tree, &path, &at, inertial)?;
        let state = FieldState::new(tree.plain(), path, attitude, mass)?;
        Ok(Self::with(tree, formula, Arc::new(law), state))
    }
}
