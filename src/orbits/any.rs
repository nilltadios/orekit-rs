//! Elements of an orbit whatever its variables are, and their rates.
use super::field::Element;
use super::orbit::{cartesian_rates, Common};
use super::{is_fall, mean_motion, Anomaly, Orbit};
use crate::builders::Errors;
use crate::coordinates::{second, Triple};
use crate::errors::{Error, Hipparchus};
use crate::lof::Number;
use crate::math::differences::Differences;
use crate::math::fast::{atan, min, normalize_angle};
use crate::math::Vector3;
use crate::propagation::Variables;
use std::f64::consts::PI;

fn size(x: f64, y: f64) -> f64 { (x * x + y * y).sqrt() }

impl Orbit {
    /// The orbit for elements that have another kind of angle than it will have, with the rates of these.
    pub fn with_rates_as(variables: Variables, values: [f64; 6], rates: [f64; 6], kind: Anomaly, mu: f64) -> Result<Self, Error> {
        if variables.angle().is_none_or(|given| given == kind) { return Self::with_rates(variables, values, rates, mu); }
        let (mut values, mut rates, given) = (values, rates, Self::accept(variables, values, rates, mu));
        let angle = given.turned(kind)?;
        (values[5], rates[5]) = (angle.v, angle.d);
        Self::with_rates(variables.with_angle(kind), values, rates, mu)
    }

    /// The elements beside the longitude, for which its angle does not matter.
    fn beside(&self) -> Result<Common, Error> {
        let (mut values, mut rates) = (self.values, self.rates);
        (values[5], rates[5]) = (0.0, 0.0);
        let mut orbit = *self;
        (orbit.variables, orbit.values, orbit.rates) = (self.variables.with_angle(Anomaly::True), values, rates);
        orbit.common()
    }

    /// The direction of the momentum, if it does not point to the south pole.
    fn upright(&self) -> Result<Option<Vector3>, Error> {
        let w = self.position.cross(self.velocity);
        if w.norm() == 0.0 { return Err(Hipparchus::CannotNormalizeAZeroNormVector.into()); }
        let w = w.normalize();
        Ok(if w.x * w.x + w.y * w.y == 0.0 && w.z < 0.0 { None } else { Some(w) })
    }

    /// The shorter one of the times (s) from one node to the next, by which `NodeDetector` chooses how often it looks.
    pub fn between_nodes(&self) -> Result<f64, Error> {
        let [a, e, i, perigee, node, _] = self.convert(Variables::Keplerian(Anomaly::Mean))?.values;
        let mean = |truth: f64| Self::new(Variables::Keplerian(Anomaly::True), [a, e, i, perigee, node, truth], self.mu)?.angle_alone(Anomaly::Mean);
        let (up, down) = (mean(-perigee)?, mean(PI - perigee)?);
        let first = normalize_angle(up, down + PI) - down;
        Ok(min(first, 2.0 * PI - first) / mean_motion(a, self.mu))
    }

    /// How the numbers of a function change with each element or coordinate, by finite differences between so many `points` (`Differentiation.differentiate`). They are as far from each other as an error of the position
    /// by `apart` (m) allows, see [`Errors::Position`]. The function may fail, and there may be no orbit.
    pub fn differences<const N: usize>(&self, variables: Variables, points: usize, apart: f64, mut f: impl FnMut(&Self) -> Result<[f64; N], Error>) -> Result<[[f64; 6]; N], Error> {
        // Orekit asks for the whole motion, though none of the errors needs the acceleration
        self.acceleration()?;
        let steps = Errors::Position(apart).of_orbit(self, variables).map_err(|_| Error::told("no scales"))?.absolute;
        let given = self.convert(variables)?;
        let (mut at, mut rates) = (given.values, given.rates);
        if let Some(kind) = variables.angle() { (at[5], rates[5]) = (given.angle_alone(kind)?, given.angle(kind)?.1); }
        let mut all = [[0.0; 6]; N];
        for j in 0..6 {
            let slopes = Differences { points, step: steps[j] }.slopes(0.0, |change| {
                let mut values = at;
                values[j] += change;
                f(&if self.forced { Self::with_rates(variables, values, rates, self.mu)? } else { Self::new(variables, values, self.mu)? })
            })?;
            for (row, slope) in all.iter_mut().zip(slopes) { row[j] = slope; }
        }
        Ok(all)
    }

    /// The value of an element.
    pub fn get(&self, element: Element) -> Result<f64, Error> {
        use Element::*;
        if let (Ex | Ey | Longitude(_), Some(former)) = (element, self.remembered()) { return former.get(element); }
        let (y, a) = (&self.values, self.semi_major_axis());
        Ok(match (element, self.variables) {
            (SemiMajorAxis, _) => a,
            (Eccentricity, Variables::Keplerian(_)) => y[1],
            (Eccentricity, Variables::Circular(_) | Variables::Equinoctial(_)) => size(y[1], y[2]),
            (Eccentricity, Variables::Cartesian) => {
                let (p, v, mu_a) = (self.position, self.velocity, self.mu * a);
                if a > 0.0 { size(p.norm() * v.norm_sq() / self.mu - 1.0, p.dot(v) / mu_a.sqrt()) } else { (1.0 - p.cross(v).norm_sq() / mu_a).sqrt() }
            }
            (Inclination, Variables::Keplerian(_)) => y[2],
            (Inclination, Variables::Circular(_)) => y[3],
            (Inclination, Variables::Equinoctial(_)) => 2.0 * atan(size(y[3], y[4])),
            (Inclination, Variables::Cartesian) => { if is_fall(self.position, self.velocity) { return Err(Hipparchus::ZeroNorm.into()); } Vector3::PLUS_K.angle(self.position.cross(self.velocity)) }
            (Longitude(kind), Variables::Keplerian(_)) => y[3] + y[4] + self.angle_alone(kind)?,
            (Longitude(kind), Variables::Circular(_)) => self.angle_alone(kind)? + y[4],
            (Longitude(kind), Variables::Equinoctial(_)) => self.angle_alone(kind)?,
            (Longitude(_), Variables::Cartesian) => self.convert(Variables::Equinoctial(Anomaly::True))?.get(element)?,
            (Hx | Hy, Variables::Cartesian) => self.upright()?.map_or(f64::NAN, |w| if element == Hx { -w.y } else { w.x } / (1.0 + w.z)),
            (Ex, _) => self.beside()?.values[1],
            (Ey, _) => self.beside()?.values[2],
            (Hx, _) => self.beside()?.values[3],
            (Hy, _) => self.beside()?.values[4],
        })
    }

    /// The rate of an element. If only the central body acts, it is zero for all but the longitude.
    pub fn rate(&self, element: Element) -> Result<f64, Error> {
        use Element::*;
        if let (Ex | Ey | Longitude(_), Some(former)) = (element, self.remembered()) { return former.rate(element); }
        let (y, d) = (&self.values, &self.rates);
        if let Longitude(kind) = element {
            return Ok(match self.variables {
                Variables::Keplerian(_) => d[3] + d[4] + self.turned(kind)?.d,
                Variables::Circular(_) => self.turned(kind)?.d + d[4],
                Variables::Equinoctial(_) => self.turned(kind)?.d,
                Variables::Cartesian => self.convert(Variables::Equinoctial(Anomaly::True))?.rate(element)?,
            });
        }
        // that of an equatorial orbit that goes backwards is not a number for some variables
        if let (Hx | Hy, Variables::Keplerian(_) | Variables::Circular(_)) = (element, self.variables) && self.get(element)?.is_nan() { return Ok(f64::NAN); }
        if !self.forced {
            // Orekit asks these of an equinoctial orbit
            if let (Ex | Ey, Variables::Cartesian) = (element, self.variables) { self.beside()?; }
            return Ok(0.0);
        }
        Ok(match (element, self.variables) {
            (Eccentricity, Variables::Keplerian(_)) => d[1],
            (Eccentricity, Variables::Circular(_) | Variables::Equinoctial(_)) => (y[1] * d[1] + y[2] * d[2]) / size(y[1], y[2]),
            (Inclination, Variables::Keplerian(_)) => d[2],
            (Inclination, Variables::Circular(_)) => d[3],
            (Inclination, Variables::Equinoctial(_)) => {
                let h2 = y[3] * y[3] + y[4] * y[4];
                2.0 * (y[3] * d[3] + y[4] * d[4]) / (h2.sqrt() * (1.0 + h2))
            }
            (Ex | Ey, _) => self.beside()?.rates[if element == Ex { 1 } else { 2 }],
            (_, Variables::Cartesian) => {
                let [p, v, a] = [self.position, self.velocity, self.acceleration()?].map(Triple::<f64>::fixed);
                let (p, v) = (second(p, v, a), second(v, a, Triple::ZERO));
                match element {
                    Eccentricity => {
                        let r = p.norm();
                        let share = r * v.norm_sq() / self.mu;
                        let a = r / (-share + 2.0);
                        let (se, ce) = (p.dot(v) / (a * self.mu).sqrt(), share - 1.0);
                        (ce * ce + se * se).sqrt().d
                    }
                    Inclination => p.cross(v).angle_to_fixed(Vector3::PLUS_K).ok_or(Hipparchus::ZeroNorm)?.d,
                    SemiMajorAxis => { let r = p.norm(); (r / -(r * v.norm_sq() / self.mu - 2.0)).d }
                    _ => {
                        if self.upright()?.is_none() { return Ok(f64::NAN); }
                        let [_, hx, hy] = cartesian_rates(self.position, self.velocity, self.acceleration()?, self.mu);
                        if element == Hx { hx } else { hy }
                    }
                }
            }
            (SemiMajorAxis, _) => d[0],
            (Hx, _) => self.beside()?.rates[3],
            _ => self.beside()?.rates[4],
        })
    }
}
