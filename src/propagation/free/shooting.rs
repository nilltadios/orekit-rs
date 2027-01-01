//! Multiple shooting: points on a trajectory and their dates are moved until the arcs between them join, as `MultipleShooter` does it.
use super::{propagate_free_with_epoch, Free};
use crate::errors::Error;
use crate::math::Vector3;
use crate::propagation::{Failure, Outcome, Steps};
use crate::three_body::{in_order, least_change, no_component};
use crate::time::Epoch;

/// The mass (kg) that Orekit gives a spacecraft of which nothing else is known.
const MASS: f64 = 1000.0;

/// The start of an arc, or the end of the last one. The mass only counts until the first correction: then Orekit forgets it and takes 1000 kg (F232 in docs/UPSTREAM-FINDINGS.md).
#[derive(Clone, Copy, Debug, PartialEq)]
#[repr(C)]
pub struct Patch { pub date: Epoch, pub position: Vector3, pub velocity: Vector3, pub mass: f64 }

impl Patch {
    fn components(&self) -> [f64; 6] {
        let (p, v) = (self.position, self.velocity);
        [p.x, p.y, p.z, v.x, v.y, v.z]
    }
}

/// How to get from one patch to the next. All arcs need the same frame.
#[derive(Clone, Copy)]
pub struct Arc<'a> { pub motion: &'a Free<'a>, pub steps: Steps<7> }

/// What to keep to. A component of a patch is a number from 0 to 5 for x, y, z and the velocities along them.
#[derive(Clone)]
pub struct Shooting<'a> {
    pub arcs: &'a [Arc<'a>],
    /// Patches and components that must not change.
    pub fixed: &'a [(usize, usize)],
    /// Patches whose dates must not change.
    pub fixed_dates: &'a [usize],
    /// Patches and components that must get these values.
    pub wanted: &'a [(usize, usize, f64)],
    /// Units of length (m) and time (s) for the equations, so that all unknowns are of similar size.
    pub length: f64, pub time: f64,
    /// Enough for the length of the vector of all that is missing, in these units.
    pub tolerance: f64,
    pub iterations: u32,
}

impl Shooting<'_> {
    /// Moves the patches, of which there is one more than arcs, and their dates. As in Orekit they come back as they are after the last iteration, close enough or not. Singular equations are
    /// an error here, while Orekit goes on with what is not a number.
    pub fn correct(&self, patches: &mut [Patch]) -> Result<(), Failure> {
        if patches.len() < 2 || self.arcs.len() != patches.len() - 1 { return Err(Error::unchecked("there are not enough points or arcs").into()); }
        let mut free = vec![true; 6 * patches.len()];
        for &(patch, component) in self.fixed {
            if patch >= patches.len() || component >= 6 { return Err(no_component().into()); }
            free[6 * patch + component] = false;
        }
        let mut dated = vec![true; patches.len()];
        for &patch in self.fixed_dates {
            if patch >= patches.len() { return Err(no_component().into()); }
            dated[patch] = false;
        }
        if self.wanted.iter().any(|&(patch, component, _)| patch >= patches.len() || component >= 6) { return Err(no_component().into()); }
        let wanted = in_order(self.wanted);
        let speed = self.length / self.time;
        let mut times: Vec<f64> = patches.windows(2).map(|p| p[1].date.since(p[0].date)).collect();
        for _ in 0..self.iterations {
            let follow = |((arc, patch), time): ((&super::Arc, &Patch), &f64)| {
                let [x, y, z, vx, vy, vz] = patch.components();
                propagate_free_with_epoch(arc.motion, patch.date, &[x, y, z, vx, vy, vz, patch.mass], patch.date.shifted(*time), &arc.steps, &[], |_, _| ())
            };
            let ends = self.arcs.iter().zip(&*patches).zip(&times).map(follow).collect::<Result<Vec<_>, _>>()?;
            let missing = self.missing(patches, &ends, &times, &wanted);
            if missing.iter().fold(0.0, |sum, c| sum + c * c).sqrt() < self.tolerance { break; }

            let change = least_change(&self.slopes(&free, &dated, &ends, &wanted)?, missing)?;
            let (states, change) = change.split_at(free.iter().filter(|f| **f).count());
            let (durations, dates) = change.split_at(times.len());
            for (time, change) in times.iter_mut().zip(durations) { *time -= change * self.time; }
            let (mut states, mut dates) = (states.iter(), dates.iter());
            for (i, patch) in patches.iter_mut().enumerate() {
                let mut d = [0.0; 6];
                for (d, _) in d.iter_mut().zip(&free[6 * i..]).filter(|(_, free)| **free) { *d = *states.next().unwrap_or(&0.0); }
                patch.position = patch.position - Vector3::new(d[0], d[1], d[2]).scale(self.length);
                patch.velocity = patch.velocity - Vector3::new(d[3], d[4], d[5]).scale(speed);
                if dated[i] { patch.date = patch.date.shifted(-dates.next().unwrap_or(&0.0) * self.time); }
                patch.mass = MASS;
            }
            // Orekit finds the attitude at each of them, the last one with the law of the last arc
            if let Some(why) = patches.iter().enumerate().find_map(|(i, p)| self.arcs[i.min(self.arcs.len() - 1)].motion.unturned(p.date, p.position, p.velocity)) { return Err(why.into()); }
        }
        Ok(())
    }

    /// How far the ends of the arcs are from the next patch, their durations from the time between its date and theirs, and the other constraints from what they ask for.
    fn missing(&self, patches: &[Patch], ends: &[Outcome<49>], times: &[f64], wanted: &[(usize, f64)]) -> Vec<f64> {
        let units = [self.length, self.length / self.time];
        let mut out = Vec::new();
        for (end, next) in ends.iter().zip(&patches[1..]) { out.extend((0..6).map(|k| (end.y[k] - next.components()[k]) / units[k / 3])); }
        out.extend(patches.windows(2).zip(times).map(|(p, time)| (p[1].date.since(p[0].date) - time) / self.time));
        out.extend(wanted.iter().map(|(key, value)| (patches[key / 6].components()[key % 6] - value) / units[key % 6 / 3]));
        out
    }

    /// Derivatives of that, by rows, with respect to the free components, to the duration of each arc and to the free dates.
    fn slopes(&self, free: &[bool], dated: &[bool], ends: &[Outcome<49>], wanted: &[(usize, f64)]) -> Result<Vec<Vec<f64>>, Error> {
        let arcs = ends.len();
        let count = free.iter().filter(|f| **f).count();
        let (speed, first_date) = (self.length / self.time, count + arcs);
        let units = [speed, speed / self.time];
        let mut out = vec![vec![0.0; first_date + dated.iter().filter(|d| **d).count()]; 7 * arcs + wanted.len()];
        for (column, component) in (0..free.len()).filter(|&i| free[i]).enumerate() {
            let (i, j) = (component / 6, component % 6);
            if i < arcs {
                for k in 0..6 {
                    let slope = ends[i].y[7 + 6 * k + j];
                    out[6 * i + k][column] = match (k < 3, j < 3) { (true, false) => slope / self.time, (false, true) => slope * self.time, _ => slope };
                }
            }
            if i > 0 { out[6 * (i - 1) + j][column] = -1.0; }
        }
        let mut date = first_date;
        for (i, end) in ends.iter().enumerate() {
            let row = 6 * arcs + i;
            for k in 0..6 { out[6 * i + k][count + i] = if k < 3 { end.y[3 + k] } else { end.slope[k] } / units[k / 3]; }
            out[row][count + i] = -1.0;
            if dated[i] {
                for k in 0..6 { out[6 * i + k][date] = end.y[43 + k] / units[k / 3]; }
                out[row][date] = -1.0;
                date += 1;
            }
            if dated[i + 1] { out[row][date] = 1.0; }
        }
        // Orekit mixes up numbers of components and of columns here if some are fixed (F169 in docs/UPSTREAM-FINDINGS.md)
        for (k, &(key, _)) in wanted.iter().enumerate() {
            if key >= count { return Err(no_component()); }
            out[7 * arcs + k][key] = 1.0;
        }
        Ok(out)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn patch(date: f64) -> Patch {
        Patch { date: Epoch::J2000.shifted(date), position: Vector3::new(7e6, 0.0, 0.0), velocity: Vector3::new(0.0, 7500.0, 0.0), mass: 1000.0 }
    }

    #[test]
    fn rejects_invalid_inputs() {
        use crate::bodies::{tests::file, BodyFrame, Ephemeris};
        use crate::propagation::Forces;
        let ephemeris = Ephemeris::parse(&file(3, 1, 1), &[], None).unwrap();
        let free = Free::new(&ephemeris, BodyFrame::GCRF, vec![], Forces::default(), None).unwrap();
        let steps = Steps { min: 1e-3, max: 100.0, absolute: [1e-3; 7], relative: [0.0; 7] };
        let arcs = [Arc { motion: &free, steps }];
        let base = Shooting { arcs: &arcs, fixed: &[], fixed_dates: &[], wanted: &[], length: 1e6, time: 1e3, tolerance: 1e-8, iterations: 1 };
        assert!(base.correct(&mut []).is_err());
        assert!(base.correct(&mut [patch(0.0)]).is_err());
        let mut two = [patch(0.0), patch(10.0)];
        assert!(Shooting { arcs: &[], ..base.clone() }.correct(&mut two).is_err());
        assert_eq!(Shooting { fixed: &[(0, 6)], ..base.clone() }.correct(&mut two), Err(no_component().into()));
        assert_eq!(Shooting { fixed_dates: &[2], ..base.clone() }.correct(&mut two), Err(no_component().into()));
        assert_eq!(Shooting { wanted: &[(2, 0, 0.0)], ..base }.correct(&mut two), Err(no_component().into()));
    }
}
