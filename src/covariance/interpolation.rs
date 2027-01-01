//! Interpolation of covariances between dates: `StateCovarianceBlender` and `StateCovarianceKeplerianHermiteInterpolator`.
use super::{no_elements, change_frame, change_type, convert_at, LocalFrame, Reference, Representation};
use crate::errors::{Error, Hipparchus, Orekit};
use crate::frames::{Frame, Tree};
use crate::lof::Lof;
use crate::interpolation::{hermite, orbit, same_attraction, Nodes};
use crate::math::matrix::{transform_covariance, Matrix6, IDENTITY};
use crate::orbits::{Anomaly, Orbit};
use crate::propagation::Variables;
use crate::time::Epoch;
use std::array::from_fn;

/// Weight of the second of two values, from 0 to 1, for the elapsed part of the time between them.
#[derive(Clone, Copy, Debug)]
pub enum SmoothStep {
    Quadratic,
    /// Of order `2n + 1`: 0 for a straight line, 1 for the cubic step, 2 for the quintic one.
    Order(usize),
}

impl SmoothStep {
    /// For a place between 0 and 1.
    pub(crate) fn weight(self, x: f64) -> Result<f64, Error> {
        between_0_and_1(x)?;
        let Self::Order(n) = self else {
            return Ok(if (0.0..=0.5).contains(&x) { 2.0 * x * x } else { 4.0 * x - 2.0 * x * x - 1.0 });
        };
        let all = self.coefficients(n);
        Ok(all[..=2 * n].iter().rev().fold(all[2 * n + 1], |y, c| x * y + c))
    }

    /// Of the polynomial of order `2n + 1`, from the constant term on.
    pub(crate) fn coefficients(self, n: usize) -> Vec<f64> {
        let k = n as i32;
        (0..=2 * n + 1).map(|i| if i > n { f64::from(pascal(-k - 1, i - n - 1).wrapping_mul(pascal(2 * k + 1, 2 * n + 1 - i))) } else { 0.0 }).collect()
    }
}

pub(crate) fn unit(x: f64) -> bool { (-1e-10..=1.0 + 1e-10).contains(&x) }

fn between_0_and_1(x: f64) -> Result<(), Error> { if unit(x) { Ok(()) } else { Err(Error::new(Hipparchus::InputExpectedBetweenZeroAndOneIncluded, [x.into()])) } }

/// Binomial coefficient, except where Hipparchus' integer divisions round.
fn pascal(k: i32, n: usize) -> i32 { (0..n as i32).fold(1i32, |c, i| c.wrapping_mul((k - i) / (i + 1))) }

#[derive(Clone, Copy, Debug)]
pub enum Method {
    /// The covariances before and after, both moved to the date with two-body motion, weighted.
    Blend(SmoothStep),
    /// Hermite interpolation of equinoctial covariances, the derivatives being those of two-body motion.
    Hermite,
}

#[derive(Clone, Copy, Debug)]
pub struct Interpolator {
    pub method: Method,
    /// The covariances used; of the derivatives, the Hermite method uses 0 to 2.
    pub nodes: Nodes,
    /// The orbits used, among which the covariances are then chosen. Their threshold has no effect.
    pub orbit: Nodes,
}

const EQUINOCTIAL_ELEMENTS: Variables = Variables::Equinoctial(Anomaly::Mean);
const EQUINOCTIAL: Representation = Representation::Inertial(EQUINOCTIAL_ELEMENTS);
const CARTESIAN: Representation = Representation::Inertial(Variables::Cartesian);

/// Covariances and orbits at some dates, in order, all of the orbits in one inertial frame of a tree.
#[derive(Clone, Copy, Debug)]
pub struct Tabulated<'a, L = Lof> { pub dates: &'a [Epoch], pub orbits: &'a [Orbit], pub frame: Frame, pub covariances: &'a [Matrix6], pub about: Reference<L> }

impl Interpolator {
    /// Orbit and covariance at a date, an error where Orekit throws. The covariances are about `from`, the result about `to`.
    pub fn at(&self, dates: &[Epoch], orbits: &[Orbit], covariances: &[Matrix6], date: Epoch, from: Representation, to: Representation) -> Result<(Orbit, Matrix6), Error> {
        let (here, found, variables) = self.found(dates, orbits, date, &Ok, &|i| convert_at(&covariances[i], &orbits[i], from, EQUINOCTIAL))?;
        Ok((here, convert_at(&found, &here, Representation::Inertial(variables), to)?))
    }

    /// The same for orbits and covariances in any frames of a tree. The interpolated orbit is given in the inertial frame `orbits_in`, that of the `OrbitHermiteInterpolator` in Orekit, and the covariance is
    /// about `to`; but if `to` is in a frame that turns, it is about position and velocity there, whatever variables are wanted. What it is about comes last.
    pub fn at_in<L: LocalFrame + Copy + PartialEq>(&self, tree: &Tree<'_>, given: &Tabulated<'_, L>, date: Epoch, orbits_in: Frame, to: Reference<L>) -> Result<(Orbit, Matrix6, Reference<L>), Error> {
        let Tabulated { dates, orbits, frame, covariances, about } = *given;
        if let Reference::Frame(at, variables) = about && variables != Variables::Cartesian && !tree.is_inertial(at) { return Err(no_elements(variables)); }
        if !tree.is_inertial(orbits_in) { return Err(tree.turning(orbits_in)); }
        let equinoctial = |i: usize| {
            // the variables of the wanted frame do not matter
            let (c, now) = change_frame(tree, &covariances[i], dates[i], &orbits[i], frame, about, Reference::Frame(orbits_in, EQUINOCTIAL_ELEMENTS))?;
            change_type(tree, &c, &orbits[i], now, EQUINOCTIAL_ELEMENTS)
        };
        let seen = |orbit| if frame == orbits_in { Ok(orbit) } else { tree.orbit(&orbit, frame, orbits_in, date) };
        let (here, found, variables) = self.found(dates, orbits, date, &seen, &equinoctial)?;
        let (found, now) = change_frame(tree, &found, date, &here, orbits_in, Reference::Frame(orbits_in, variables), to)?;
        let Reference::Frame(at, variables) = to else { return Ok((here, found, now)) };
        if !tree.is_inertial(at) { return Ok((here, found, now)); }
        Ok((here, change_type(tree, &found, &here, now, variables)?, to))
    }

    /// Orbit and covariance at a date and the variables of the latter, in the frame that `seen` changes the interpolated orbit to. `equinoctial` gives the covariances there about [`EQUINOCTIAL_ELEMENTS`] by their number.
    fn found(&self, dates: &[Epoch], orbits: &[Orbit], date: Epoch, seen: &dyn Fn(Orbit) -> Result<Orbit, Error>, equinoctial: &dyn Fn(usize) -> Result<Matrix6, Error>) -> Result<(Orbit, Matrix6, Variables), Error> {
        let all = Nodes { threshold: self.nodes.threshold, ..self.orbit }.around(dates, date)?;
        let (dates, orbits) = (&dates[all.clone()], &orbits[all.clone()]);
        same_attraction(orbits)?;
        let here = seen(orbit(dates, orbits, date, self.orbit.derivatives)?)?;
        // Orekit has another message where it chooses from samples that were chosen before
        if self.nodes.points > dates.len() { return Err(Error::new(Orekit::NotEnoughData, [dates.len().into()])); }
        let near = self.nodes.around(dates, date)?;
        let first = all.start + near.start;
        let (dates, orbits) = (&dates[near.clone()], &orbits[near]);
        let equinoctial = |i: usize| equinoctial(first + i);
        Ok(match self.method {
            Method::Blend(step) => {
                if dates.len() < 2 { return Err(Error::unchecked("no second covariance")); }
                let moved = |i: usize| {
                    let mut transition = IDENTITY;
                    transition[5][0] = orbits[i].mean_motion_slope() * date.since(dates[i]);
                    convert_at(&transform_covariance(&transition, &equinoctial(i)?), &here, EQUINOCTIAL, CARTESIAN)
                };
                let (a, b) = (moved(0)?, moved(1)?);
                let w = step.weight(date.since(dates[0]) / dates[1].since(dates[0]))?;
                between_0_and_1(w)?;
                (here, from_fn(|i| from_fn(|j| a[i][j] * (1.0 - w) + b[i][j] * w)), Variables::Cartesian)
            }
            Method::Hermite => {
                let [found] = hermite::<36, 1>(dates, date, self.nodes.derivatives, |k| {
                    let c = equinoctial(k)?;
                    let m = orbits[k].mean_motion_slope();
                    let slope = |i, j| match (i, j) { (5, 5) => 2.0 * c[0][5] * m, (5, k) | (k, 5) => c[0][k] * m, _ => 0.0 };
                    let mut bend = [0.0; 36];
                    bend[35] = 2.0 * c[0][0] * m * m * 0.5;
                    Ok([from_fn(|k| c[k / 6][k % 6]), from_fn(|k| slope(k / 6, k % 6)), bend])
                })?;
                (here, from_fn(|i| from_fn(|j| found[6 * i + j])), EQUINOCTIAL_ELEMENTS)
            }
        })
    }
}
