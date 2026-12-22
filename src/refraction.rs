//! Bending of light and radio waves near the horizon: how much higher than in vacuum something is seen.
use crate::math::fast::{tan, to_degrees, to_radians};
use std::f64::consts::PI;

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Refraction {
    /// For light, by Bennett and Saemundsson, with a factor for pressure and temperature.
    Standard { factor: f64 },
    /// For radio waves, by ITU-R P.834, at some altitude; constant below `lowest`.
    ItuP834 { altitude: f64, lowest: f64, at_lowest: f64 },
}

impl Refraction {
    /// Pressure in Pa, temperature in K; the factor is 1 for 101000 Pa and 283 K.
    pub fn standard(pressure: f64, temperature: f64) -> Self { Self::Standard { factor: (pressure / 101000.0) * (283.0 / temperature) } }

    pub fn itu_p834(altitude: f64) -> Self {
        // below this elevation the formula would show a rising satellite going down
        let lowest = minimum(|e| e + bending(altitude, e), -PI / 30.0, PI / 4.0, 1e-5, 1e-10);
        Self::ItuP834 { altitude, lowest, at_lowest: bending(altitude, lowest) }
    }

    /// Refraction (rad) at a true elevation (rad).
    pub fn at(&self, elevation: f64) -> f64 {
        match *self {
            Self::Standard { factor } => {
                let e = to_degrees(elevation);
                if !(e > -2.0 && e < 89.89) { return 0.0; }
                to_radians(factor * (1.02 / tan(to_radians(e + 10.3 / (e + 5.11))) / 60.0))
            }
            Self::ItuP834 { lowest, at_lowest, .. } if elevation < lowest => at_lowest,
            Self::ItuP834 { altitude, .. } => bending(altitude, elevation),
        }
    }
}

/// Formula of ITU-R P.834 for the bending at a true elevation, in SI units.
fn bending(altitude: f64, elevation: f64) -> f64 {
    const D: f64 = 180.0 / PI;
    const KM: f64 = 1000.0;
    let e = to_degrees(elevation);
    let a = D * 1.728 + (D * 0.5411 + D * 0.03723 * e) * e;
    let b = altitude * (D * 0.1815 / KM + (D * 0.06272 / KM + D * 0.011380 / KM * e) * e);
    let c = altitude * altitude * (D * 0.01727 / (KM * KM) + D * 0.008288 / (KM * KM) * e);
    1.0 / (a + b + c)
}

/// Where a function is lowest between `a` and `b`, by Brent's method as in Hipparchus.
fn minimum(f: impl Fn(f64) -> f64, mut a: f64, mut b: f64, relative: f64, absolute: f64) -> f64 {
    let golden = 0.5 * (3.0 - 5f64.sqrt());
    // the best point, the next best and the one before
    let (mut x, mut fx) = { let x = 0.5 * (a + b); (x, f(x)) };
    let ((mut w, mut fw), (mut v, mut fv)) = ((x, fx), (x, fx));
    // last step and the one before
    let (mut d, mut e) = (0.0f64, 0.0f64);
    for _ in 0..200 {
        let middle = 0.5 * (a + b);
        let tol = relative * x.abs() + absolute;
        if (x - middle).abs() <= 2.0 * tol - 0.5 * (b - a) { break; }
        let mut parabola = None;
        if e.abs() > tol {
            let r = (x - w) * (fx - fv);
            let q = (x - v) * (fx - fw);
            let p = (x - v) * q - (x - w) * r;
            let q = 2.0 * (q - r);
            let (p, q) = if q > 0.0 { (-p, q) } else { (p, -q) };
            let before = e;
            e = d;
            if p > q * (a - x) && p < q * (b - x) && p.abs() < (0.5 * q * before).abs() { parabola = Some(p / q); }
        }
        d = match parabola {
            Some(d) if x + d - a < 2.0 * tol || b - (x + d) < 2.0 * tol => if x <= middle { tol } else { -tol },
            Some(d) => d,
            None => { e = if x < middle { b - x } else { a - x }; golden * e }
        };
        let u = if d.abs() >= tol { x + d } else if d >= 0.0 { x + tol } else { x - tol };
        let fu = f(u);
        let same = |p: f64, q: f64| p == q || p.next_up() == q || p.next_down() == q;
        if fu <= fx {
            if u < x { b = x; } else { a = x; }
            ((v, fv), (w, fw), (x, fx)) = ((w, fw), (x, fx), (u, fu));
        } else {
            if u < x { a = u; } else { b = u; }
            if fu <= fw || same(w, x) { ((v, fv), (w, fw)) = ((w, fw), (u, fu)); }
            else if fu <= fv || same(v, x) || same(v, w) { (v, fv) = (u, fu); }
        }
    }
    x
}
