//! From mean to osculating elements by the short-period terms, and back.
use super::tesseral::turn;
use super::{to_inertial, Auxiliary, Averaged, Elements, Forces, State};
use crate::analytical::Search;
use crate::bodies::Moment;
use crate::frames::Earth;
use crate::math::fast::{hypot, normalize_angle, sin_cos};
use crate::math::hermite::Hermite;
use crate::math::Vector3;
use crate::orbits::{Anomaly, Equinoctial};
use crate::time::Epoch;
use std::f64::consts::PI;

/// Mean elements whose longitude is mean or true, which decides how the other longitudes are rounded.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Orbit(Equinoctial);

impl Orbit {
    pub fn mean(&[a, ex, ey, hx, hy, longitude, _]: &State) -> Self { Self(Equinoctial { a, ex, ey, hx, hy, longitude, kind: Anomaly::Mean }) }

    fn longitude(&self, kind: Anomaly) -> f64 { Equinoctial::convert(self.0.kind, self.0.longitude, self.0.ex, self.0.ey, kind) }

    /// With the mean longitude.
    pub fn state(&self, mass: f64) -> State {
        let Equinoctial { a, ex, ey, hx, hy, .. } = self.0;
        [a, ex, ey, hx, hy, self.longitude(Anomaly::Mean), mass]
    }
}

/// The angles that the terms of a force depend on.
#[derive(Clone, Debug)]
enum Angle {
    /// The true longitude. Before the harmonics there are terms with so many powers of its difference from the mean longitude, 0 included.
    True(usize),
    Eccentric,
    /// j times the mean longitude less m times the Earth's angle, for pairs (m, j).
    Earth(Vec<(i32, i32)>),
}

/// Differences between osculating and mean elements, interpolated between a few dates.
#[derive(Clone)]
pub struct ShortPeriods<'a> { earth: Option<&'a Earth>, dates: Vec<Epoch>,
    /// For each force the factors of its terms, for each date.
    terms: Vec<(Angle, Vec<Vec<Elements>>)> }

impl<'a> Averaged<'a> {
    /// The terms near some dates in order of time or against it, given with orbits and masses.
    pub(super) fn short_periods(&mut self, points: &[(Epoch, Orbit, f64)]) -> ShortPeriods<'a> {
        let Forces { mu, zonal, tesseral, earth, bodies, .. } = self.forces;
        let mut points: Vec<_> = points.iter().map(|&(date, orbit, mass)| {
            let state = orbit.state(mass);
            (date, orbit, state, Auxiliary::of(&state), to_inertial(earth, date).apply(Vector3::PLUS_K))
        }).collect();
        points.sort_by_key(|p| p.0);
        let mut terms = Vec::new();
        if let (Some(z), Some(f)) = (&self.zonal, zonal) { terms.push((Angle::True(2), points.iter().map(|(_, _, _, x, pole)| z.short_period(x, f.mu, *pole)).collect())); }
        if let (Some(t), Some((f, _))) = (&mut self.tesseral, tesseral) { terms.push((Angle::Earth(t.angles()), points.iter().map(|(_, _, _, x, pole)| t.short_period(x, f.mu, *pole)).collect())); }
        if let Some((e, _)) = bodies {
            for (b, t) in &mut self.bodies { terms.push((Angle::Eccentric, points.iter().map(|(date, _, _, x, _)| t.short_period(x, mu, e.position(*b, Moment::new(*date)))).collect())); }
        }
        for s in &mut self.surface {
            terms.push((Angle::True(3), points.iter().map(|(date, orbit, state, x, _)| s.short_period(x, *date, state, orbit.longitude(Anomaly::True))).collect()));
        }
        ShortPeriods { earth, dates: points.iter().map(|p| p.0).collect(), terms }
    }
}

impl<'a> ShortPeriods<'a> {
    pub(super) fn none(earth: Option<&'a Earth>) -> Self { Self { earth, dates: Vec::new(), terms: Vec::new() } }

    /// Osculating elements for mean ones.
    pub(super) fn add_to(&self, date: Epoch, orbit: &Orbit, mass: f64) -> State { self.sum(date, orbit, orbit.state(mass)) }

    /// How much larger the osculating elements are than the mean ones.
    pub(crate) fn differences(&self, date: Epoch, orbit: &Orbit) -> Elements { let [a, k, h, q, p, l, _] = self.sum(date, orbit, [0.0; 7]); [a, k, h, q, p, l] }

    /// Adds the terms of one force after the other to `sum`.
    fn sum(&self, date: Epoch, orbit: &Orbit, mut all: State) -> State {
        let state = orbit.state(0.0);
        let (mean, eccentric, true_) = (state[5], orbit.longitude(Anomaly::Eccentric), orbit.longitude(Anomaly::True));
        let x = Auxiliary::of(&state);
        let since: Vec<f64> = self.dates.iter().map(|d| d.since(date)).collect();
        for (angle, terms) in &self.terms {
            let term = |i: usize| -> Elements {
                let mut h = Hermite::<3, 6>::new();
                for (&t, at) in since.iter().zip(terms) { h.add(t, &[at[i]]); }
                let [value] = h.at_zero();
                value
            };
            let pairs = |from: usize| (from..terms[0].len()).step_by(2).map(|i| (term(i), term(i + 1)));
            let mut sum = [0.0; 6];
            match angle {
                Angle::True(powers) => {
                    sum = term(0);
                    let centre = true_ - mean;
                    let first = term(1);
                    let second = if *powers > 2 { term(2) } else { [0.0; 6] };
                    for i in 0..6 { sum[i] += centre * first[i] + centre * centre * second[i]; }
                    for (j, (c, s)) in pairs(*powers).enumerate() {
                        let (sin, cos) = sin_cos((j + 1) as f64 * true_);
                        for i in 0..6 {
                            sum[i] += c[i] * cos;
                            sum[i] += s[i] * sin;
                        }
                    }
                }
                Angle::Eccentric => {
                    sum = term(0);
                    for (j, (c, s)) in pairs(1).enumerate() {
                        let (sin, cos) = sin_cos((j + 1) as f64 * eccentric);
                        for i in 0..6 { sum[i] += c[i] * cos + s[i] * sin; }
                    }
                }
                Angle::Earth(angles) => {
                    let theta = turn(&x, to_inertial(self.earth, date));
                    for (&(m, j), (c, s)) in angles.iter().zip(pairs(0)) {
                        let (sin, cos) = sin_cos(j as f64 * mean - m as f64 * theta);
                        for i in 0..6 { sum[i] += c[i] * cos + s[i] * sin; }
                    }
                }
            }
            for (s, x) in all.iter_mut().zip(sum) { *s += x; }
        }
        all
    }
}

/// Osculating elements for mean ones. `None` if the orbit is not an ellipse.
pub fn osculating_elements(forces: Forces, date: Epoch, mean: &State) -> Option<State> {
    let orbit = Orbit::mean(mean);
    Some(Averaged::new(forces, date, mean, true)?.short_periods(&[(date, orbit, mean[6])]).add_to(date, &orbit, mean[6]))
}

/// When Orekit stops looking for mean elements, unless told otherwise.
pub(super) const SEARCH: Search = Search { tolerance: 1.0e-13, limit: 200 };

/// Mean elements for osculating ones, by iteration. `None` below the Earth's surface, or if it does not converge.
pub fn mean_elements(forces: Forces, date: Epoch, osculating: &State) -> Option<State> {
    Some(converted(forces, date, Orbit::mean(osculating), osculating[6], SEARCH)?.0.state(osculating[6]))
}

/// The same for elements with any longitude and another limit.
pub(crate) fn mean_orbit(forces: Forces, date: Epoch, osculating: Equinoctial, mass: f64, search: Search) -> Option<Equinoctial> {
    Some(converted(forces, date, Orbit(osculating), mass, search)?.0.0)
}

/// The same as an orbit, with the averaged equations it was made with.
pub(super) fn converted<'a>(forces: Forces<'a>, date: Epoch, given: Orbit, mass: f64, Search { tolerance, limit }: Search) -> Option<(Orbit, Averaged<'a>)> {
    const RADIUS: f64 = 6378136.6;
    if given.0.a < RADIUS { return None; }
    let longitude = given.longitude(Anomaly::True);
    let Equinoctial { a, ex, ey, hx, hy, .. } = given.0;
    let (for_e, for_h) = (tolerance * (1.0 + hypot(ex, ey)), tolerance * (1.0 + hypot(hx, hy)));
    let limits = [tolerance * a.abs(), for_e, for_e, for_h, for_h, tolerance * PI];
    let mut elements = [a, ex, ey, hx, hy, longitude];
    let mut mean = given;
    let mut averaged = Averaged::new(forces, date, &given.state(mass), true)?;
    for _ in 0..limit {
        averaged = averaged.again(date, &mean.state(mass), true)?;
        let updated = averaged.short_periods(&[(date, mean, mass)]).add_to(date, &mean, mass);
        if !Auxiliary::of(&updated).is_elliptic() { return None; }
        let updated_longitude = Orbit::mean(&updated).longitude(Anomaly::True);
        let differences = [a - updated[0], ex - updated[1], ey - updated[2], hx - updated[3], hy - updated[4], normalize_angle(longitude - updated_longitude, 0.0)];
        if differences.iter().zip(limits).all(|(d, limit)| d.abs() < limit) { return Some((mean, averaged)); }
        for (e, d) in elements.iter_mut().zip(differences) { *e += d; }
        let [a, ex, ey, hx, hy, longitude] = elements;
        mean = Orbit(Equinoctial { a, ex, ey, hx, hy, longitude, kind: Anomaly::True });
    }
    None
}
