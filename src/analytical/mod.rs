//! Orbit models that give the state at any date by formula: Brouwer-Lyddane and Eckstein-Hechler.
//!
//! A model holds everything that depends only on the orbit, so a state costs no more than its own terms.
pub(crate) mod brouwer_lyddane;
pub(crate) mod dual;
mod eckstein_hechler;
pub mod flight;
pub mod partials;
pub use brouwer_lyddane::BrouwerLyddane;
pub use eckstein_hechler::{Circular, EcksteinHechler};

use crate::math::fast::{atan, cos, hypot, normalize_angle, sin, sin_cos, tan};
use crate::math::lanes::Lanes;
use crate::time::Epoch;
use std::f64::consts::PI;
use std::sync::atomic::{AtomicUsize, Ordering};

/// Gravity field: reference radius (m), central attraction (m^3/s^2), un-normalized C20 to C60.
#[derive(Clone, Copy, Debug)]
pub struct Zonal { pub radius: f64, pub mu: f64, pub c: [f64; 5] }

/// When the search for mean elements stops: relative tolerance and largest number of iterations.
#[derive(Clone, Copy, Debug)]
pub struct Search { pub tolerance: f64, pub limit: u32 }

/// Why there is no model for an orbit.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[repr(i32)]
pub enum Rejected {
    BelowReferenceRadius = 1,
    TooEccentric,
    /// No mean elements found within the allowed iterations.
    NotConverged,
    AlmostEquatorial,
    AlmostCriticalInclination,
    /// The elements left the range of ellipses during the search.
    NotElliptic,
    /// The signs of a and 1 - e disagree.
    ConicMismatch,
    NegativeEccentricity,
    /// A true anomaly beyond the asymptotes of a hyperbola.
    AnomalyOutOfRange,
    /// Kepler's equation was not solved.
    EccentricLatitude,
    /// A matrix that has to be inverted is singular.
    Singular,
    /// The state cannot be changed, or there are no matrices.
    Fixed,
}

/// States (x, y, z, vx, vy, vz) by formula.
pub trait Model: Sync {
    fn start(&self) -> Epoch;
    /// States `dt` seconds after the start; NaN where the model leaves its range.
    fn states<const W: usize>(&self, dt: Lanes<W>) -> [[f64; 6]; W];
}

/// Calls `work` with every item and its `width` places in `out`, on several threads.
pub fn spread<A: Sync, B: Send>(items: &[A], out: &mut [B], width: usize, threads: usize, work: impl Fn(&A, &mut [B]) + Sync) {
    if width == 0 { return; }
    let work = &work;
    let share = items.len().div_ceil(threads.max(1)).max(1);
    std::thread::scope(|s| {
        for (items, out) in items.chunks(share).zip(out.chunks_mut(share * width)) {
            let mut run = move || for (item, out) in items.iter().zip(out.chunks_mut(width)) { work(item, out); };
            if threads > 1 { s.spawn(run); } else { run(); }
        }
    });
}

/// States of many orbits at many dates: `out` holds all dates of the first orbit, then of the second and so on.
/// Returns how many states are NaN, those of rejected orbits included.
pub fn propagate<M: Model>(models: &[Result<M, Rejected>], dates: &[Epoch], out: &mut [[f64; 6]], threads: usize) -> usize {
    let failed = AtomicUsize::new(0);
    spread(models, out, dates.len(), threads, |model, out| {
        match model {
            Ok(m) => one_orbit(m, dates, out),
            Err(_) => out.fill([f64::NAN; 6]),
        }
        failed.fetch_add(out.iter().filter(|s| s[0].is_nan()).count(), Ordering::Relaxed);
    });
    failed.into_inner()
}

pub(crate) fn one_orbit<M: Model>(model: &M, dates: &[Epoch], out: &mut [[f64; 6]]) {
    #[inline(always)]
    fn lanes<M: Model, const W: usize>(model: &M, dates: &[Epoch], out: &mut [[f64; 6]]) {
        for (dates, out) in dates.chunks_exact(W).zip(out.chunks_exact_mut(W)) {
            out.copy_from_slice(&model.states(Lanes::<W>(std::array::from_fn(|i| dates[i].since(model.start())))));
        }
    }
    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx2")]
    fn avx2<M: Model>(model: &M, dates: &[Epoch], out: &mut [[f64; 6]]) { lanes::<M, 4>(model, dates, out) }

    let wide = dates.len() / 4 * 4;
    #[cfg(target_arch = "x86_64")]
    // SAFETY: AVX2 was detected
    if crate::math::lanes::has_avx2() { unsafe { avx2(model, dates, out) } } else { lanes::<M, 4>(model, dates, out) }
    #[cfg(not(target_arch = "x86_64"))]
    lanes::<M, 4>(model, dates, out);
    lanes::<M, 1>(model, &dates[wide..], &mut out[wide..]);
}

/// Mean elements for which `theory` gives the osculating ones, by fixed-point iteration on equinoctial elements
/// (a, ex, ey, hx, hy, true longitude argument).
pub(crate) fn mean_elements<E: Copy>(osculating: E, target: [f64; 6], radius: f64, search: Search,
    theory: impl Fn(E) -> Result<[f64; 6], Rejected>, convert: impl Fn([f64; 6]) -> E) -> Result<E, Rejected> {
    let [a, ex, ey, hx, hy, _] = target;
    if a < radius { return Err(Rejected::BelowReferenceRadius); }
    let (e, h) = (search.tolerance * (1.0 + hypot(ex, ey)), search.tolerance * (1.0 + hypot(hx, hy)));
    let small = [search.tolerance * a.abs(), e, e, h, h, search.tolerance * PI];
    let (mut x, mut mean) = (target, osculating);
    for _ in 0..search.limit {
        let now = theory(mean)?;
        let mut delta: [f64; 6] = std::array::from_fn(|i| target[i] - now[i]);
        delta[5] = normalize_angle(delta[5], 0.0);
        if delta.iter().zip(small).all(|(d, s)| d.abs() < s) { return Ok(mean); }
        for (x, d) in x.iter_mut().zip(delta) { *x += d; }
        if x[1] * x[1] + x[2] * x[2] >= 1.0 { return Err(Rejected::NotElliptic); }
        mean = convert(x);
    }
    Err(Rejected::NotConverged)
}

/// Equinoctial inclination vector; NaN for retrograde equatorial orbits, where it is infinite.
fn inclination_vector(i: f64, node: f64) -> [f64; 2] {
    if (i - PI).abs() < 1.0e-10 { return [f64::NAN; 2]; }
    let t = tan(0.5 * i);
    [cos(node) * t, sin(node) * t]
}

/// Longitude (or latitude) argument from true to eccentric.
fn true_to_eccentric(ex: f64, ey: f64, l: f64) -> f64 {
    let (s, c) = sin_cos(l);
    l + 2.0 * atan((ey * c - ex * s) / ((1.0 - ex * ex - ey * ey).sqrt() + 1.0 + ex * c + ey * s))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::orbits::{Anomaly, Elements, Keplerian};

    const EARTH: Zonal = Zonal { radius: 6378136.46, mu: 3.986004415e14, c: [-1.08262631303e-3, 2.53248017972e-6, 1.61994537014e-6, 2.27888264414e-7, -5.40618601332e-7] };

    #[test]
    fn a_model_starts_from_the_osculating_elements_it_was_given() {
        let start = Epoch::J2000;
        let k = Keplerian::new([9.0e6, 0.2, 0.9, 0.4, 1.1, 0.3], Anomaly::Mean);
        let m = BrouwerLyddane::from_osculating(start, k, EARTH.mu, &EARTH, 1.0e-14, BrouwerLyddane::SEARCH).unwrap();
        for (x, y) in m.osculating(0.0).elements().into_iter().zip(k.elements()) { assert!((x - y).abs() < 1e-11 * x.abs().max(1.0), "{x} {y}"); }
        let c = Circular::new([7.2e6, 1.0e-3, -2.0e-3, 1.7, 1.1, 0.3], Anomaly::Mean);
        let m = EcksteinHechler::from_osculating(start, c, &EARTH, EcksteinHechler::SEARCH).unwrap();
        for (x, y) in m.osculating(0.0).elements().into_iter().zip(c.elements()) { assert!((x - y).abs() < 1e-9 * x.abs().max(1.0), "{x} {y}"); }
    }

    #[test]
    fn threads_and_rejected_orbits_do_not_disturb_the_others() {
        let start = Epoch::J2000;
        let models: Vec<_> = (0..7).map(|i| EcksteinHechler::from_mean(start, Circular::new([7.2e6, 1.0e-3, 0.0, 0.3 * i as f64, 0.0, 0.0], Anomaly::True), &EARTH)).collect();
        assert_eq!(models[0].unwrap_err(), Rejected::AlmostEquatorial);
        let dates: Vec<_> = (0..9).map(|i| start.shifted(600.0 * i as f64)).collect();
        let (mut one, mut many) = (vec![[0.0; 6]; 63], vec![[0.0; 6]; 63]);
        assert_eq!(propagate(&models, &dates, &mut one, 1), 9);
        assert_eq!(propagate(&models, &dates, &mut many, 3), 9);
        assert_eq!(one[9..], many[9..]);
    }
}
