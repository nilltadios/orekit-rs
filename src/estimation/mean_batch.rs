//! Batch least squares with mean elements, as `BatchLSEstimator` with a `DSSTPropagatorBuilder`.
use super::batch::{search, Fit, Limits, Method, Sight, Way};
use super::mean::{guess, scales};
use super::{Estimate, Guess, Measurement, Observation, Unfit};
use crate::dsst::{times, Averaged, Forces, Kind, Named, Passing, State};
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
pub fn fit_mean(orbits: &MeanOrbits, start: Epoch, state: &State, observations: &[Observation], method: Method, limits: Limits) -> Result<Fit, Unfit> {
    if !orbits.forces.have_derivatives(orbits.parameters) { return Err(Unfit::Propagation(Failure::NoDerivatives)); }
    let MeanOrbits { forces, scale, parameters, others, .. } = orbits;
    let mut named = Named::of_orbits(*forces);
    named.join();
    // Orekit also keeps the eccentricity's components within 1, but refuses such orbits
    let limits_of = |i: usize| if i == 0 { [0.0, f64::INFINITY] } else { [f64::NEG_INFINITY, f64::INFINITY] };
    let elements = state.iter().zip(scales(state, forces.mu, *scale)).enumerate().map(|(i, (&value, scale))| Guess { limits: limits_of(i), ..Guess::new(value, scale) });
    let unknowns = elements.chain(parameters.iter().filter_map(|&p| guess(&named, p))).chain(others.iter().copied()).collect();
    let measurements: Vec<Measurement> = observations.iter().map(Measurement::One).collect();
    search(Course { orbits, forces: named.forces(), start, mass: state[6], observations, averaged: None }, unknowns, start, &measurements, method, limits)
}

/// The equations stay from one evaluation to the next.
struct Course<'a> { orbits: &'a MeanOrbits<'a>, forces: Forces<'a>, start: Epoch, mass: f64, observations: &'a [Observation<'a>], averaged: Option<Averaged<'a>> }

impl Way for Course<'_> {
    fn follow(&mut self, values: &[f64], ends: [Epoch; 2], next: &[(Epoch, usize)], see: &mut dyn FnMut(usize, Option<Sight>)) -> Result<(), Unfit> {
        let (state, start, observations) = (self.state(values), self.start, self.observations);
        let (coefficients, others) = values[6..].split_at(self.orbits.parameters.len());
        let dates: Vec<Epoch> = next.iter().map(|n| n.0).collect();
        let &MeanOrbits { earth, ref steps, given, kind, parameters, .. } = self.orbits;
        let mut averaged = self.averaged.take().unwrap_or_else(|| Averaged::with(self.forces, start, &state));
        for (&p, &value) in parameters.iter().zip(coefficients) { averaged.set(p, value); }
        let mu = averaged.mu();
        let averaged = averaged.follow([given, kind], start, &state, ends, parameters, steps, &dates, |k, at| {
            let o = &observations[next[k].1];
            let Some(estimate) = estimate(earth, mu, &at, o, others) else { return see(k, None) };
            let changes: Vec<_> = (0..6 + coefficients.len()).map(|c| at.change(c)).collect();
            let partials = |_: usize, j: usize, tell: &mut dyn FnMut(usize, f64)| {
                for (c, &[change, rate]) in changes.iter().enumerate() { tell(c, estimate.along(j, change, rate)); }
                for i in 0..others.len() { tell(changes.len() + i, estimate.by_number(o, j, i)); }
            };
            see(k, Some(Sight { when: estimate.when(at.date), values: vec![estimate.value], partials: &partials }));
        });
        self.averaged = Some(averaged.map_err(Unfit::Propagation)?);
        Ok(())
    }

    fn split(&self, mut values: Vec<f64>) -> (Vec<State>, Vec<f64>) {
        let state = self.state(&values);
        (vec![state], values.split_off(6))
    }
}

impl Course<'_> {
    fn state(&self, values: &[f64]) -> State { std::array::from_fn(|i| if i < 6 { values[i] } else { self.mass }) }
}

/// What should be observed when the satellite is there. `None` if the signal cannot be followed.
fn estimate(earth: &Earth, mu: f64, at: &Passing, o: &Observation, others: &[f64]) -> Option<Estimate> {
    let six = |y: &State| std::array::from_fn(|i| y[i]);
    let orbit = Orbit::with_rates(Variables::Equinoctial(Anomaly::Mean), six(&at.state), six(&at.rates), mu).ok()?;
    let o = o.with(others);
    let mut e = o.quantity.estimate(earth, &Satellite::moving(&orbit, at.date, o.clock)?, o.date, o.corrections, &o.found)?;
    e.value = o.biased(e.value, others);
    // where the satellite was when it sent or returned the signal
    let there = e.steps.iter().filter(|&&dt| dt != 0.0).try_fold(orbit, |orbit, &dt| orbit.shifted(dt)).ok()?;
    e.slopes = times(&e.slopes, &inverse(&there.jacobian(Variables::Equinoctial(Anomaly::Mean)).ok()?, 0.0)?);
    Some(e)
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
        let forces = Forces { mu: mu * (1.0 + 1e-6), zonal: None, tesseral: None, j2_squared: None, earth: None, bodies: None, sunlight: None, drag: None, central: Default::default(), seen: None, grid: Default::default() };
        let orbits = MeanOrbits { earth: &earth, forces, steps: Steps { min: 86400.0, max: 86400.0, absolute: [1.0; 7], relative: [0.0; 7] }, given: Kind::Mean, kind: Kind::Mean,
            scale: 1.0, parameters: &[Parameter::CentralAttraction], others: &[] };
        let truth = [4.2e7, 1e-3, 1e-3, 0.3, 0.2, 0.0];
        let observations: Vec<Observation> = (0..50).map(|i| {
            let dt = 800.0 * i as f64;
            let p = Equinoctial::new(truth, Anomaly::Mean).shifted(mu, dt).position_velocity(mu).0;
            Observation { quantity: Quantity::Position, date: start.shifted(dt), value: [p.x, p.y, p.z, 0.0, 0.0, 0.0], sigma: [1.0; 6], weight: [1.0; 6], covariance: None, of: [0; 2], clock: Clock::PERFECT, bias: [None; 6], found: [None; crate::measurements::PARAMETERS], corrections: Default::default(), outlier: None }
        }).collect();
        let guess = [4.2001e7, 1.01e-3, 0.99e-3, 0.30001, 0.2, 1e-5, 500.0];
        for method in [Method::GaussNewton, Method::LevenbergMarquardt] {
            let found = fit_mean(&orbits, start, &guess, &observations, method, Limits { threshold: crate::estimation::Threshold::Unknowns(1e-3), iterations: 20, evaluations: 50 }).unwrap();
            assert!((found.states[0][0] - truth[0]).abs() < 1e-2 && (found.parameters[0] / mu - 1.0).abs() < 1e-9 && found.rms < 1e-3, "{found:?}");
            assert_eq!(found.states[0][6], guess[6]);
        }
    }
}
