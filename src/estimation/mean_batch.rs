//! Batch least squares with mean elements, as `BatchLSEstimator` with a `DSSTPropagatorBuilder`.
use super::batch::{search, Fit, Limits, Method, Sight, Way};
use super::mean::{attraction, guess, scales};
use super::{Estimate, Guess, Observation, Unfit};
use crate::dsst::{times, Averaged, Forces, Kind, Passing, State};
use crate::frames::Earth;
use crate::math::matrix::inverse;
use crate::measurements::Satellite;
use crate::orbits::{Anomaly, Orbit};
use crate::propagation::{Failure, Parameter, Steps, Variables};
use crate::time::Epoch;

/// How mean elements change, and what to look for besides them.
#[derive(Clone, Copy)]
pub struct MeanOrbits<'a> {
    pub earth: &'a Earth, pub forces: Forces<'a>, pub steps: Steps<7>,
    /// Which elements are looked for.
    pub given: Kind,
    /// Which ones are compared with the observations. The derivatives are always those of the mean ones, as in Orekit (F287 in docs/UPSTREAM-FINDINGS.md).
    pub kind: Kind,
    /// Size of a small change of the position (m), by which the elements are scaled.
    pub scale: f64,
    /// Find these parameters of the forces too, starting from their values. Orekit takes them in the order of their names.
    pub parameters: &'a [Parameter],
    /// Find these numbers of the observations too, see [`super::Model::others`].
    pub others: &'a [Guess],
}

/// Finds the elements that fit the observations best, starting from a first guess with the mean longitude argument. As in Orekit, one attraction of the Earth counts for all forces and for the orbit, see F286 in docs/UPSTREAM-FINDINGS.md.
pub fn fit_mean(orbits: &MeanOrbits, start: Epoch, guess: &State, observations: &[Observation], method: Method, limits: Limits) -> Result<Fit, Unfit> {
    if !orbits.forces.have_derivatives(orbits.parameters) { return Err(Unfit::Propagation(Failure::NoDerivatives)); }
    search(Course { orbits, averaged: None }, start, guess, observations, method, limits)
}

/// The equations stay from one evaluation to the next.
struct Course<'a> { orbits: &'a MeanOrbits<'a>, averaged: Option<Averaged<'a>> }

struct Seen<'s> { earth: &'s Earth, mu: f64, at: Passing<'s> }

impl Way for Course<'_> {
    fn unknowns(&self, state: &State) -> Vec<Guess> {
        let MeanOrbits { forces, scale, parameters, others, .. } = self.orbits;
        // Orekit also keeps the eccentricity's components within 1, but refuses such orbits
        let limits = |i: usize| if i == 0 { [0.0, f64::INFINITY] } else { [f64::NEG_INFINITY, f64::INFINITY] };
        let elements = state.iter().zip(scales(state, forces.mu, *scale)).enumerate().map(|(i, (&value, scale))| Guess { limits: limits(i), ..Guess::new(value, scale) });
        elements.chain(parameters.iter().filter_map(|&p| guess(forces, p))).chain(others.iter().copied()).collect()
    }

    fn coefficients(&self) -> usize { self.orbits.parameters.len() }

    fn follow(&mut self, state: &State, coefficients: &[f64], start: Epoch, ends: [Epoch; 2], dates: &[Epoch], see: &mut dyn FnMut(usize, &dyn Sight)) -> Result<(), Failure> {
        let &MeanOrbits { earth, forces, ref steps, given, kind, parameters, .. } = self.orbits;
        let mut averaged = self.averaged.take().unwrap_or_else(|| {
            let mu = attraction(&forces);
            Averaged::with(Forces { mu, ..forces }, Some(mu), start, state)
        });
        for (&p, &value) in parameters.iter().zip(coefficients) { averaged.set(p, value); }
        let mu = averaged.mu();
        self.averaged = Some(averaged.follow([given, kind], start, state, ends, parameters, steps, dates, |k, at| see(k, &Seen { earth, mu, at }))?);
        Ok(())
    }
}

impl Sight for Seen<'_> {
    fn date(&self) -> Epoch { self.at.date }

    fn estimate(&self, o: &Observation, others: &[f64]) -> Option<Estimate> {
        let six = |y: &State| std::array::from_fn(|i| y[i]);
        let orbit = Orbit::with_rates(Variables::Equinoctial(Anomaly::Mean), six(&self.at.state), six(&self.at.rates), self.mu)?;
        let o = o.with(others);
        let mut e = o.quantity.estimate(self.earth, &Satellite::moving(&orbit, self.at.date, o.clock)?, o.date, o.corrections, o.chosen())?;
        e.value = o.biased(e.value, others);
        // where the satellite was when it sent or returned the signal
        let there = e.steps.iter().filter(|&&dt| dt != 0.0).try_fold(orbit, |orbit, &dt| orbit.shifted(dt))?;
        e.slopes = times(&e.slopes, &inverse(&there.jacobian(Variables::Equinoctial(Anomaly::Mean))?, 0.0)?);
        Some(e)
    }

    fn change(&self, c: usize) -> [[f64; 6]; 2] { self.at.change(c) }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::estimation::Quantity;
    use crate::frames::Eop;
    use crate::measurements::Clock;
    use crate::orbits::{Elements, Equinoctial};
    use crate::time::Utc;

    #[test]
    fn positions_show_orbit_and_attraction() {
        let utc = Utc::parse_tai_utc_dat(" 1972 JAN  1 =JD 2441317.5  TAI-UTC=  10.0       S + (MJD - 41317.) X 0.0      S").unwrap();
        let (earth, mu, start) = (Earth { utc, eop: Eop::EMPTY }, 3.986004415e14, Epoch::J2000);
        let forces = Forces { mu: mu * (1.0 + 1e-6), zonal: None, tesseral: None, j2_squared: None, earth: None, bodies: None, sunlight: None, drag: None };
        let orbits = MeanOrbits { earth: &earth, forces, steps: Steps { min: 86400.0, max: 86400.0, absolute: [1.0; 7], relative: [0.0; 7] }, given: Kind::Mean, kind: Kind::Mean,
            scale: 1.0, parameters: &[Parameter::CentralAttraction], others: &[] };
        let truth = [4.2e7, 1e-3, 1e-3, 0.3, 0.2, 0.0];
        let observations: Vec<Observation> = (0..50).map(|i| {
            let dt = 800.0 * i as f64;
            let p = Equinoctial::new(truth, Anomaly::Mean).shifted(mu, dt).position_velocity(mu).0;
            Observation { quantity: Quantity::Position, date: start.shifted(dt), value: [p.x, p.y, p.z, 0.0, 0.0, 0.0], sigma: [1.0; 6], weight: [1.0; 6], clock: Clock::PERFECT, bias: [None; 6], found: [None; crate::measurements::PARAMETERS], corrections: Default::default(), outlier: None }
        }).collect();
        let guess = [4.2001e7, 1.01e-3, 0.99e-3, 0.30001, 0.2, 1e-5, 500.0];
        for method in [Method::GaussNewton, Method::LevenbergMarquardt] {
            let found = fit_mean(&orbits, start, &guess, &observations, method, Limits { threshold: 1e-3, iterations: 20, evaluations: 50 }).unwrap();
            assert!((found.state[0] - truth[0]).abs() < 1e-2 && (found.parameters[0] / mu - 1.0).abs() < 1e-9 && found.rms < 1e-3, "{found:?}");
            assert_eq!(found.state[6], guess[6]);
        }
    }
}
