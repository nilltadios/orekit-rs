//! Accelerations by drag and sunlight at a place of the mean orbit, for plain numbers and for those with derivatives.
use super::term::Term;
use super::State;
use crate::atmosphere::gradient::Instant;
use crate::bodies::{Body, Moment};
use crate::frames::Spin;
use crate::lof::Number;
use crate::math::gradient::{Gradient, Real, Triple};
use crate::math::Vector3;
use crate::orbits::smooth::{self, Origin};
use crate::orbits::{Anomaly, Equinoctial};
use crate::propagation::{Forces, Parameter, Sunlight, Variables, Work};
use crate::time::Epoch;

/// What the force is multiplied by: all of these.
#[derive(Clone, Copy)]
pub(super) struct Strength { pub factor: f64, pub coefficient: f64, pub area: f64 }

/// One of the two forces at some date.
pub(super) struct Push<'a, 'w> { pub force: &'a Forces<'a>, pub strength: Strength, pub work: &'w mut Work, pub date: Epoch, pub mass: f64,
    /// Those with respect to which derivatives are wanted.
    pub parameters: &'a [Parameter],
    /// Orientation of the Earth and place of the Sun in GCRF, kept between calls with derivatives.
    around: Option<(Spin, Vector3)> }

impl<'a, 'w> Push<'a, 'w> {
    pub fn new(force: &'a Forces<'a>, strength: Strength, work: &'w mut Work, date: Epoch, mass: f64, parameters: &'a [Parameter]) -> Self { Self { force, strength, work, date, mass, parameters, around: None } }

    fn around(&mut self) -> (Spin, Vector3) {
        *self.around.get_or_insert_with(|| {
            let (earth, sun) = match (&self.force.sunlight, &self.force.drag) {
                (Some((_, ephemeris, earth)), _) => (*earth, ephemeris.position(Body::Sun, Moment::new(self.date))),
                (_, Some(drag)) => (drag.earth, Vector3::ZERO),
                _ => return (Spin::IDENTITY, Vector3::ZERO),
            };
            (earth.gcrf_to_itrf(self.date, None), sun)
        })
    }
}

/// Numbers for averaging these forces.
pub(super) trait Pushed: Term {
    /// The true for a mean longitude argument. Not a number if there is none.
    fn true_longitude(mean: Self, k: Self, h: Self) -> Self;
    /// Acceleration at equinoctial elements with the mean longitude argument, in the order of `Elements`.
    fn acceleration(push: &mut Push, elements: [Self; 6], mu: Self) -> Triple<Self>;
}

impl Pushed for f64 {
    fn true_longitude(mean: f64, k: f64, h: f64) -> f64 { Equinoctial::convert(Anomaly::Mean, mean, k, h, Anomaly::True) }
    fn acceleration(push: &mut Push, [a, k, h, q, p, l]: [f64; 6], mu: f64) -> Triple<f64> {
        let there: State = [a, k, h, q, p, l, push.mass];
        Variables::Equinoctial(Anomaly::Mean).to_cartesian(&there, mu).map_or(Triple([f64::NAN; 3]), |there| push.force.acceleration(push.date, &there, push.work).into())
    }
}

impl<const N: usize> Pushed for Gradient<N> {
    fn true_longitude(mean: Self, k: Self, h: Self) -> Self { smooth::argument(Origin::Longitude, Anomaly::Mean, mean, k, h, Anomaly::True).unwrap_or(Self::constant(f64::NAN)) }
    fn acceleration(push: &mut Push, elements: [Self; 6], mu: Self) -> Triple<Self> {
        let (p, v) = position_velocity(elements, mu);
        let (spin, sun) = push.around();
        let (known, Strength { factor, coefficient, area }) = (|p, v| -> Self { parameter(p, v, push.parameters) }, push.strength);
        if let Some((light, ..)) = &push.force.sunlight {
            let fixed = |p| Triple::moved(p, |p| spin.rotation.apply(p));
            let flux = Sunlight::flux(p - sun.into(), &light.angles_of(fixed(p), spin.rotation.apply(sun).into()));
            return flux.scale(known(Parameter::LightFactor, factor) * (1.0 / push.mass) * area * known(Parameter::ReflectionCoefficient, coefficient));
        }
        let Some(drag) = &push.force.drag else { return Triple([Self::ZERO; 3]) };
        let fixed = Triple::moved(p, |p| spin.position(p));
        let back = spin.inverse();
        let relative = Triple::moved(fixed, |p| back.position_velocity(p, Vector3::ZERO).1) - v;
        let coefficient = known(Parameter::DragFactor, factor) * known(Parameter::DragCoefficient, coefficient);
        let density = drag.atmosphere.density_with_derivatives_in_gcrf(drag.earth, &drag.ellipsoid, Instant::from(push.date), p.0, &spin, &mut push.work.seasons);
        relative.scale(relative.norm() * (density * coefficient * (area / 2.0)) / Self::constant(push.mass))
    }
}

/// A parameter of the forces as a number, which is a variable after the six elements if it is one of `parameters`.
pub(super) fn parameter<T: Term>(which: Parameter, v: f64, parameters: &[Parameter]) -> T {
    parameters.iter().position(|&p| p == which).map_or(T::constant(v), |k| T::variable(6 + k, v))
}

impl<const N: usize> Triple<Gradient<N>> {
    /// After a motion that is linear.
    fn moved(self, motion: impl Fn(Vector3) -> Vector3) -> Self { Gradient::moved(self, &motion, &motion) }
}

/// As Orekit's `FieldEquinoctialParametersConverter`.
pub(crate) fn position_velocity<const N: usize>([a, ex, ey, hx, hy, mean]: [Gradient<N>; 6], mu: Gradient<N>) -> (Triple<Gradient<N>>, Triple<Gradient<N>>) {
    let one = Gradient::ONE;
    let Some(eccentric) = smooth::argument(Origin::Longitude, Anomaly::Mean, mean, ex, ey, Anomaly::Eccentric) else { return (Triple([Gradient::constant(f64::NAN); 3]), Triple([Gradient::constant(f64::NAN); 3])) };
    let (hx2, hy2) = (hx.square(), hy.square());
    let size = one / (hx2 + one + hy2);
    let cross = hx * hy * size * 2.0;
    let (u, v) = ([(hx2 + one - hy2) * size, cross, hy * -2.0 * size], [cross, (hy2 - hx2 + one) * size, hx * size * 2.0]);
    let (ex2, exey, ey2) = (ex.square(), ex * ey, ey.square());
    let beta = one / ((one - (ex2 + ey2)).sqrt() + one);
    let (s, c) = Term::sin_cos(eccentric);
    let e_cos = ex * c + ey * s;
    let x = a * ((one - beta * ey2) * c + beta * exey * s - ex);
    let y = a * ((one - beta * ex2) * s + beta * exey * c - ey);
    let factor = (mu / a).sqrt() / (one - e_cos);
    let (vx, vy) = (factor * (-s + beta * ey * e_cos), factor * (c - beta * ex * e_cos));
    let along = |x: Gradient<N>, y: Gradient<N>| Triple(std::array::from_fn(|i| x * u[i] + y * v[i]));
    (along(x, y), along(vx, vy))
}
