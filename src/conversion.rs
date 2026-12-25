//! Fits an orbit model to states that another one gives, as Orekit's package `propagation.conversion`.
mod least_squares;
mod navigation;
pub use least_squares::{mean_elements, Mean, Theory};
pub(crate) use least_squares::with_derivatives;

use crate::analytical::{BrouwerLyddane, Circular, EcksteinHechler, Zonal};
use crate::dsst::{self, Kind};
use crate::math::fast::normalize_angle;
use crate::math::levenberg_marquardt::{minimize, Optimum, Rule, Sample, Stopped};
use crate::math::lanes::Lanes;
use crate::math::Vector3;
use crate::orbits::{Anomaly, Elements, Keplerian, Orbit};
use crate::propagation::{follow, propagate, Forces, Steps, Variables};
use crate::time::Epoch;
use crate::tle::{Sgp4, Tle};
use std::f64::consts::PI;

/// Where the satellite is to be, in the frame of the model that is fitted.
#[derive(Clone, Copy, Debug)]
#[repr(C)]
pub struct Place { pub date: Epoch, pub position: Vector3, pub velocity: Vector3,
    /// Attraction of the central body that goes with it, on which the weight of the velocity depends.
    pub mu: f64 }

/// How to fit.
#[derive(Clone, Copy, Debug)]
pub struct Request {
    /// The fit ends when no residual changes by more than this (m).
    pub threshold: f64,
    pub iterations: usize,
    /// Whether to leave the velocities out.
    pub only_positions: bool,
}

#[derive(Clone, Debug)]
pub struct Fit {
    /// The elements that were looked for, then the other parameters.
    pub values: Vec<f64>,
    /// Root mean square of the residuals, with their weights.
    pub rms: f64,
    pub evaluations: usize,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Unfit {
    /// The model does not reach all places, or not from an orbit that was tried.
    NoOrbit,
    Search(Stopped),
}

impl From<Stopped> for Unfit { fn from(s: Stopped) -> Self { Self::Search(s) } }

/// A parameter to look for: where to start, how much is a small change, and between what it has to be.
#[derive(Clone, Copy, Debug)]
struct Unknown { first: f64, scale: f64, least: f64, most: f64 }

impl Unknown {
    fn at(&self, x: f64) -> f64 {
        let value = self.first + self.scale * x;
        if value > self.most { self.most } else if value < self.least { self.least } else { value }
    }
}

fn free(first: f64, scale: f64) -> Unknown { Unknown { first, scale, least: f64::NEG_INFINITY, most: f64::INFINITY } }

/// Positions and velocities at the dates of some places.
type Places = Option<Vec<[Vector3; 2]>>;
/// Coordinates and their derivatives, one column for each unknown.
type Slopes = Option<(Vec<f64>, Vec<Vec<f64>>)>;

fn rms(residuals: &[f64]) -> f64 { (residuals.iter().fold(0.0, |sum, r| sum + r * r) / residuals.len() as f64).sqrt() }

impl Request {
    fn width(&self) -> usize { if self.only_positions { 3 } else { 6 } }

    fn coordinates(&self, places: impl IntoIterator<Item = [Vector3; 2]>) -> Vec<f64> {
        places.into_iter().flat_map(|[p, v]| [p.x, p.y, p.z, v.x, v.y, v.z].into_iter().take(self.width())).collect()
    }

    fn fit(&self, unknowns: &[Unknown], places: &[Place], model: impl FnMut(&[f64], &[Place]) -> Slopes) -> Result<Fit, Unfit> {
        self.fit_from(&vec![0.0; unknowns.len()], unknowns, places, model)
    }

    /// First with as few places as the unknowns need, then with all. `start` says how many small changes away from their first guesses the unknowns are.
    fn fit_from(&self, start: &[f64], unknowns: &[Unknown], places: &[Place], mut model: impl FnMut(&[f64], &[Place]) -> Slopes) -> Result<Fit, Unfit> {
        let needed = unknowns.len().div_ceil(self.width()).max(2);
        let apart = places.len().checked_sub(1).ok_or(Unfit::NoOrbit)? / (needed - 1);
        let few: Vec<Place> = (0..needed).map(|i| places[apart * i]).collect();
        let (first, ..) = self.search(start, &few, &mut model)?;
        let (Sample { point, residuals, .. }, evaluations, _) = self.search(&first.point, places, &mut model)?;
        Ok(Fit { values: unknowns.iter().zip(point).map(|(u, x)| u.at(x)).collect(), rms: rms(&residuals), evaluations })
    }

    /// The best sample, and how many evaluations and iterations that took.
    fn search(&self, start: &[f64], places: &[Place], mut model: impl FnMut(&[f64], &[Place]) -> Slopes) -> Result<(Sample<()>, usize, usize), Unfit> {
        let target = self.coordinates(places.iter().map(|p| [p.position, p.velocity]));
        let weights: Vec<f64> = places.iter().flat_map(|p| {
            let w = (p.velocity.norm() * p.position.norm_sq() / p.mu).sqrt();
            [1.0, 1.0, 1.0, w, w, w].into_iter().take(self.width())
        }).collect();
        let mut evaluations = 0;
        let evaluate = |_, point: &[f64]| {
            evaluations += 1;
            let (values, mut columns) = model(point, places).ok_or(Unfit::NoOrbit)?;
            for column in &mut columns { for (x, w) in column.iter_mut().zip(&weights) { *x *= w; } }
            let residuals = target.iter().zip(values).zip(&weights).map(|((t, x), w)| w * (t - x)).collect();
            Ok::<_, Unfit>(Sample { point: point.to_vec(), residuals, columns, more: () })
        };
        let converged = |before: &Sample<()>, now: &Sample<()>| !before.residuals.iter().zip(&now.residuals).any(|(a, b)| (a - b).abs() > self.threshold);
        let Optimum { sample, iterations } = minimize(start, Rule { iterations: self.iterations, evaluations: usize::MAX, one_matrix: false }, evaluate, converged)?;
        Ok((sample, evaluations, iterations))
    }

    /// Derivatives from the differences that small changes make.
    fn by_differences(&self, unknowns: &[Unknown], mut model: impl FnMut(&[f64], &[Place]) -> Places) -> impl FnMut(&[f64], &[Place]) -> Slopes {
        move |x, places| {
            let mut at = |x: &[f64]| Some(self.coordinates(model(&unknowns.iter().zip(x).map(|(u, &x)| u.at(x)).collect::<Vec<f64>>(), places)?));
            let now = at(x)?;
            let columns = (0..x.len()).map(|j| {
                let mut near = x.to_vec();
                near[j] += 1.0;
                Some(at(&near)?.iter().zip(&now).map(|(a, b)| a - b).collect())
            }).collect::<Option<_>>()?;
            Some((now, columns))
        }
    }
}

/// How the integrator of a model chooses its steps: their limits (s), and the error of the position allowed in one (m).
#[derive(Clone, Copy, Debug)]
pub struct Integrator { pub min_step: f64, pub max_step: f64, pub tolerance: f64 }

/// A model to fit, whose elements at the start are looked for.
#[derive(Clone, Copy)]
pub enum Model<'a> {
    Keplerian,
    /// With the drag coefficient M2.
    BrouwerLyddane(Zonal, f64),
    EcksteinHechler(Zonal),
    /// Only for equinoctial elements with the mean longitude argument. They are of the first kind, and what is compared of the second.
    Dsst(dsst::Forces<'a>, [Kind; 2], Integrator),
    /// With whether to integrate the derivatives too, for Cartesian coordinates only, instead of taking differences.
    Numerical(&'a Forces<'a>, Integrator, bool),
}

/// Small changes of the attraction of the central body and of M2.
const MU: f64 = (1u64 << 32) as f64;
const M2: f64 = 1.0 / MU;

/// What to look for: elements in some variables, and the first guess of them.
#[derive(Clone, Copy)]
pub struct Unknowns {
    pub start: Epoch, pub orbit: Orbit, pub mass: f64,
    /// Size of a small change of the position (m), by which the elements are scaled.
    pub scale: f64,
    /// Whether to look for M2 and for the attraction too, which only the analytical models allow.
    pub m2: bool, pub mu: bool,
}

/// Changes of the variables that belong to one of the position, and of the velocity for the same energy.
fn scales(orbit: &Orbit, position: f64) -> Option<[f64; 6]> {
    let speed = orbit.mu * position / (orbit.velocity.norm() * orbit.position.norm_sq());
    let variables = if orbit.variables == Variables::Cartesian { orbit.variables } else { orbit.variables.with_angle(Anomaly::True) };
    let scales = orbit.jacobian(variables)?.map(|[a, b, c, d, e, f]| {
        a.abs() * position + b.abs() * position + c.abs() * position + d.abs() * speed + e.abs() * speed + f.abs() * speed
    });
    scales.iter().all(|s| !s.is_nan()).then_some(scales)
}

impl Integrator {
    fn steps(&self, orbit: &Orbit) -> Option<Steps<7>> {
        let absolute = scales(orbit, self.tolerance)?;
        Some(Steps { min: self.min_step, max: self.max_step, relative: [self.tolerance / orbit.position.norm(); 7], absolute: std::array::from_fn(|i| if i < 6 { absolute[i] } else { 1e-6 }) })
    }
}

impl Unknowns {
    fn list(&self, model: &Model) -> Option<Vec<Unknown>> {
        let (y, s) = (self.orbit.values, scales(&self.orbit, self.scale)?);
        let within = |i: usize, least, most| Unknown { first: y[i], scale: s[i], least, most };
        let mut all: Vec<Unknown> = (0..6).map(|i| match (self.orbit.variables, i) {
            (Variables::Cartesian, _) => free(y[i], s[i]),
            (_, 0) => within(0, 0.0, f64::INFINITY),
            (Variables::Keplerian(_), 1) => within(1, 0.0, 1.0),
            (Variables::Keplerian(_), 2) | (Variables::Circular(_), 3) => within(i, 0.0, PI),
            (Variables::Circular(_) | Variables::Equinoctial(_), 1 | 2) => within(i, -1.0, 1.0),
            _ => free(y[i], s[i]),
        }).collect();
        if let (Model::BrouwerLyddane(_, m2), true) = (model, self.m2) { all.push(free(*m2, M2)); }
        if self.mu { all.push(Unknown { first: self.orbit.mu, scale: MU, least: 0.0, most: f64::INFINITY }); }
        Some(all)
    }

    /// The model that fits the places best.
    pub fn fit(&self, model: &Model, places: &[Place], request: Request) -> Result<Fit, Unfit> {
        let unknowns = self.list(model).ok_or(Unfit::NoOrbit)?;
        if let Model::Numerical(forces, integrator, true) = model {
            return request.fit(&unknowns, places, |x, places| self.integrated(forces, integrator, request, &unknowns, x, places));
        }
        request.fit(&unknowns, places, request.by_differences(&unknowns, |values, places| self.places(model, values, places)))
    }

    fn places(&self, model: &Model, values: &[f64], places: &[Place]) -> Places {
        let variables = self.orbit.variables;
        let mut others = values[6..].iter().copied();
        let m2 = if self.m2 && matches!(model, Model::BrouwerLyddane(..)) { others.next() } else { None };
        // Orekit gives the orbit the attraction of the field, unless it looks for that
        let field = if let Model::BrouwerLyddane(f, _) | Model::EcksteinHechler(f) = model { f.mu } else { self.orbit.mu };
        let orbit = Orbit::new(variables, std::array::from_fn(|i| values[i]), others.next().unwrap_or(field))?;
        let dates = places.iter().map(|p| p.date);
        match model {
            Model::Keplerian => {
                let mut mean = orbit.values;
                if variables != Variables::Cartesian { mean[5] = orbit.angle(Anomaly::Mean)?.0; }
                let mean = Orbit::new(variables.with_angle(Anomaly::Mean), mean, orbit.mu)?;
                dates.map(|d| mean.shifted(d.since(self.start)).map(|o| [o.position, o.velocity])).collect()
            }
            Model::BrouwerLyddane(field, first) => {
                let k = orbit.convert(Variables::Keplerian(Anomaly::Mean))?;
                let k = Keplerian::new(k.values, k.variables.angle()?);
                analytical(&BrouwerLyddane::from_osculating(self.start, k, orbit.mu, field, m2.unwrap_or(*first), BrouwerLyddane::SEARCH).ok()?, dates)
            }
            Model::EcksteinHechler(field) => {
                let c = orbit.convert(Variables::Circular(Anomaly::Mean))?;
                let c = Circular::new(c.values, c.variables.angle()?);
                analytical(&EcksteinHechler::from_osculating(self.start, c, field, EcksteinHechler::SEARCH).ok()?, dates)
            }
            Model::Dsst(forces, [given, wanted], integrator) => {
                let steps = integrator.steps(&orbit)?;
                let (mut kind, mut from, mut y) = (*given, self.start, self.state(&orbit));
                // from each date to the next, as Orekit does
                dates.map(|date| {
                    if date != from {
                        y = dsst::propagate(*forces, [kind, *wanted], from, &y, date, &steps, &[], |_, _| ()).ok()?;
                        (kind, from) = (*wanted, date);
                    }
                    split(variables.to_cartesian(&y, forces.mu)?)
                }).collect()
            }
            Model::Numerical(forces, integrator, _) => {
                let steps = integrator.steps(&orbit)?;
                let (mut from, mut y) = (self.start, self.state(&orbit));
                dates.map(|date| {
                    if date != from {
                        y = propagate(forces, variables, from, &y, date, &steps, &[], |_, _| ()).ok()?.y;
                        from = date;
                    }
                    split(variables.to_cartesian(&y, forces.mu)?)
                }).collect()
            }
        }
    }

    fn state(&self, orbit: &Orbit) -> [f64; 7] { std::array::from_fn(|i| if i < 6 { orbit.values[i] } else { self.mass }) }

    /// The derivatives come from the state transition matrix. Orekit goes on for 10 s after the last place.
    fn integrated(&self, forces: &Forces, integrator: &Integrator, request: Request, unknowns: &[Unknown], x: &[f64], places: &[Place]) -> Slopes {
        if self.orbit.variables != Variables::Cartesian { return None; }
        let orbit = Orbit::new(Variables::Cartesian, std::array::from_fn(|i| unknowns[i].at(x[i])), self.orbit.mu)?;
        let dates: Vec<Epoch> = places.iter().map(|p| p.date).collect();
        let end = dates.last()?.shifted(10.0);
        let (mut values, mut columns) = (Vec::new(), vec![Vec::new(); 6]);
        follow(forces, &[], self.start, &self.state(&orbit), [self.start, end], &integrator.steps(&orbit)?, &dates, |_, _, at| {
            let matrix = at.tangent.matrix();
            for i in 0..request.width() {
                values.push(at.state[i]);
                for (j, (column, unknown)) in columns.iter_mut().zip(unknowns).enumerate() { column.push(matrix[i][j] * unknown.scale); }
            }
        }).ok()?;
        Some((values, columns))
    }
}

fn split(y: [f64; 7]) -> Option<[Vector3; 2]> { Some([Vector3::new(y[0], y[1], y[2]), Vector3::new(y[3], y[4], y[5])]) }

fn analytical(model: &impl crate::analytical::Model, dates: impl Iterator<Item = Epoch>) -> Places {
    dates.map(|d| {
        let [s] = model.states(Lanes([d.since(model.start())]));
        if s[0].is_nan() { None } else { Some([Vector3::new(s[0], s[1], s[2]), Vector3::new(s[3], s[4], s[5])]) }
    }).collect()
}

/// Two-line elements whose SGP4 or SDP4 fits places in TEME best, for the date of others from which the search starts;
/// also with another drag term if `bstar` is true. Orekit counts the new set of elements as the next one.
pub fn fit_tle(template: &Tle, bstar: bool, places: &[Place], request: Request) -> Result<(Tle, Fit), Unfit> {
    const SMALL: f64 = 1.0 / (1u64 << 22) as f64;
    let mut unknowns = vec![Unknown { first: template.mean_motion, scale: M2, least: 0.0, most: f64::INFINITY },
        Unknown { first: template.e, scale: SMALL, least: 0.0, most: 1.0 }, Unknown { first: template.i, scale: SMALL, least: 0.0, most: PI },
        free(template.pa, SMALL), free(template.raan, SMALL), free(template.mean_anomaly, SMALL)];
    if bstar { unknowns.push(free(template.bstar, 1.0 / (1u64 << 20) as f64)); }
    let fit = request.fit(&unknowns, places, request.by_differences(&unknowns, |values, places| {
        let model = Sgp4::new(template.with(values));
        model.at(template.epoch).ok()?;
        places.iter().map(|p| model.at(p.date).ok().map(|(p, v)| [p, v])).collect()
    }))?;
    Ok((template.with(&fit.values), fit))
}

impl Tle {
    /// The same satellite at the same date with other elements, and with another drag term if there is one more value.
    fn with(&self, values: &[f64]) -> Self {
        let [pa, raan, mean_anomaly] = [3, 4, 5].map(|i| normalize_angle(values[i], PI));
        Self { mean_motion: values[0], e: values[1], i: values[2], pa, raan, mean_anomaly, bstar: values.get(6).copied().unwrap_or(self.bstar), element_number: self.element_number + 1, ..self.clone() }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const MU: f64 = 3.986004415e14;
    const START: Epoch = Epoch(crate::time::TimeOffset::ZERO);
    const REQUEST: Request = Request { threshold: 1e-3, iterations: 50, only_positions: false };

    fn orbit(a: f64) -> Orbit { Orbit::new(Variables::Keplerian(Anomaly::Mean), [a, 0.01, 1.0, 0.5, 2.0, 3.0], MU).unwrap() }

    fn places(orbit: &Orbit, step: f64) -> Vec<Place> {
        (0..10).map(|i| { let (t, o) = (step * i as f64, orbit.shifted(step * i as f64).unwrap()); Place { date: START.shifted(t), position: o.position, velocity: o.velocity, mu: MU } }).collect()
    }

    fn unknowns(orbit: Orbit) -> Unknowns { Unknowns { start: START, orbit, mass: 1000.0, scale: 1.0, m2: false, mu: false } }

    #[test]
    fn finds_an_orbit_again() {
        let (truth, guess) = (orbit(7.2e6), orbit(7.201e6));
        let found = unknowns(guess).fit(&Model::Keplerian, &places(&truth, 600.0), REQUEST).unwrap();
        for (x, y) in found.values.iter().zip(truth.values) { assert!((x - y).abs() < 1e-6 * y.abs(), "{x} {y}"); }
        assert!(found.rms < 1e-2);
        assert_eq!(unknowns(guess).fit(&Model::Keplerian, &[], REQUEST).err(), Some(Unfit::NoOrbit));
        let once = Request { iterations: 1, ..REQUEST };
        assert_eq!(unknowns(guess).fit(&Model::Keplerian, &places(&truth, 600.0), once).err(), Some(Unfit::Search(Stopped::TooManyIterations)));
    }

    #[test]
    fn integrated_derivatives_find_the_same_as_differences() {
        let (truth, integrator) = (orbit(7.2e6), Integrator { min_step: 1e-3, max_step: 300.0, tolerance: 1e-3 });
        let guess = orbit(7.2005e6);
        let guess = Orbit::new(Variables::Cartesian, [guess.position.x, guess.position.y, guess.position.z, guess.velocity.x, guess.velocity.y, guess.velocity.z], MU).unwrap();
        let forces = Forces { mu: MU, ..Forces::default() };
        let [a, b] = [false, true].map(|integrated| unknowns(guess).fit(&Model::Numerical(&forces, integrator, integrated), &places(&truth, 300.0), REQUEST).unwrap().values);
        for i in 0..6 { assert!((a[i] - b[i]).abs() < 1e-6 * a[i].abs().max(1.0), "{} {}", a[i], b[i]); }
        assert!((a[0] - truth.position.x).abs() < 1.0);
    }
}
