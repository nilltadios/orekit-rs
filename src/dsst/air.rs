//! Density of the air with derivatives with respect to anything, rounded as Orekit's atmospheres for numbers that carry derivatives.
use crate::atmosphere::tables::ALT_RHO;
use crate::atmosphere::{Atmosphere, Drag};
use crate::bodies::{Body, Moment};
use crate::ellipsoid::Ellipsoid;
use crate::frames::Spin;
use crate::lof::Number;
use crate::math::fast::{exp, log, sin_cos, to_radians};
use crate::math::gradient::{Gradient, Triple};
use crate::math::Vector3;
use crate::time::Epoch;

/// Whether there is such a density here.
pub(super) fn has_derivatives(atmosphere: &Atmosphere) -> bool { matches!(atmosphere, Atmosphere::HarrisPriester { .. }) }

/// Density at an Earth-fixed position. Not a number for an atmosphere without derivatives.
pub(super) fn density<const N: usize>(drag: &Drag, date: Epoch, fixed: Triple<Gradient<N>>, spin: &Spin) -> Gradient<N> {
    match drag.atmosphere {
        Atmosphere::HarrisPriester { ephemeris, exponent } =>
            harris_priester(&drag.ellipsoid, exponent, spin.rotation.apply(ephemeris.position(Body::Sun, Moment::new(date))), fixed),
        _ => Gradient::constant(f64::NAN),
    }
}

/// See `harris_priester::density`.
fn harris_priester<const N: usize>(earth: &Ellipsoid, exponent: f64, sun: Vector3, p: Triple<Gradient<N>>) -> Gradient<N> {
    let one = Gradient::ONE;
    let e2 = earth.flattening * (2.0 - earth.flattening);
    let r = p.norm();
    let sl = p.0[2] / r;
    let cl2 = one - sl.square();
    let altitude = r - ((cl2 * -e2 + one).inverse() * (1.0 - e2)).sqrt() * earth.radius;
    if altitude.v > ALT_RHO[ALT_RHO.len() - 1][0] { return Gradient::ZERO; }
    if altitude.v < ALT_RHO[0][0] || altitude.v.is_nan() { return Gradient::constant(f64::NAN); }
    let (sin_lag, cos_lag) = sin_cos(to_radians(30.0));
    let [x, y, z] = Triple::<Gradient<N>>::from(sun).normalize().0;
    let bulge = Triple([x * cos_lag - y * sin_lag, x * sin_lag + y * cos_lag, z]);
    let half2 = (p.normalize().dot(bulge.normalize()) + one) / 2.0;
    let half = half2.sqrt();
    let day = if half.v > 1.0e-12 { half2 * half.pow(exponent - 2.0) } else { Gradient::ZERO };
    let i = ALT_RHO[1..ALT_RHO.len() - 1].partition_point(|row| altitude.v > row[0]);
    let (low, high) = (&ALT_RHO[i], &ALT_RHO[i + 1]);
    let part = (Gradient::constant(low[0]) - altitude) / (low[0] - high[0]);
    let between = |k: usize| power(high[k] / low[k], part) * low[k];
    let night = between(1);
    if day.v == 0.0 { return night; }
    night + (between(2) - night) * day
}

/// a^x by way of the logarithm, as Orekit does here.
fn power<const N: usize>(a: f64, x: Gradient<N>) -> Gradient<N> {
    let x = x * log(a);
    let v = exp(x.v);
    Gradient { v, d: x.d.map(|d| v * d) }
}
