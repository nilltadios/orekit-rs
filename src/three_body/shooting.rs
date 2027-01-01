//! Multiple shooting: points on an orbit are moved until the arcs between them join, as `CR3BPMultipleShooter` does it.
use super::orbits::{between_dates, state};
use super::{propagate, transition, with_transition};
use crate::errors::{Error, Hipparchus};
use crate::math::matrix::{by_transposed, dot, dot_in_blocks, solve_by_lu, transposed};
use crate::math::Vector3;
use crate::propagation::{Outcome, Steps};
use crate::time::Epoch;

/// The start of an arc, or the end of the last one, in the units of the problem; a second of the date stands for one unit of time.
#[derive(Clone, Copy, Debug, PartialEq)]
#[repr(C)]
pub struct Patch { pub date: Epoch, pub position: Vector3, pub velocity: Vector3 }

impl Patch {
    fn components(&self) -> [f64; 6] {
        let (p, v) = (self.position, self.velocity);
        [p.x, p.y, p.z, v.x, v.y, v.z]
    }
}

/// What to keep to. A component of a patch is a number from 0 to 5 for x, y, z and the velocities along them.
#[derive(Clone, Debug)]
pub struct Shooting<'a> {
    /// Mass of the smaller body in units of both.
    pub mu: f64,
    /// For each arc.
    pub steps: &'a [Steps<7>],
    /// Patches and components that must not change.
    pub fixed: &'a [(usize, usize)],
    /// Patches and components that must get these values.
    pub wanted: &'a [(usize, usize, f64)],
    /// Whether the last patch must be equal to the first.
    pub closed: bool,
    /// Enough for the length of the vector of all that is missing.
    pub tolerance: f64,
    pub iterations: u32,
}

/// Whether Hipparchus keeps a matrix of this size in blocks, which has its own order of sums.
fn in_blocks(rows: usize, columns: usize) -> bool { rows * columns > 4096 }

/// Orekit looks for it in a list that has no such place.
#[cold]
pub(crate) fn no_component() -> Error { Error::unchecked("there is no such point or component") }

/// The smallest change that would make up for what is missing if all were linear, given the slopes by rows.
pub(crate) fn least_change(slopes: &[Vec<f64>], mut missing: Vec<f64>) -> Result<Vec<f64>, Error> {
    if slopes.is_empty() || slopes[0].is_empty() { return Err(Error::unchecked("nothing can be changed")); }
    let dot = if in_blocks(slopes.len(), slopes[0].len()) { dot_in_blocks } else { dot };
    if !solve_by_lu(&mut by_transposed(slopes, slopes, dot), &mut missing) { return Err(Error::new(Hipparchus::NanAppearingDuringIntegration, [f64::NAN.into()])); }
    Ok(transposed(slopes).into_iter().map(|column| dot(&column, &missing)).collect())
}

/// The wanted components by number, in the order of Java's `HashMap`, which decides how the equations are rounded.
pub(crate) fn in_order(wanted: &[(usize, usize, f64)]) -> Vec<(usize, f64)> {
    let (mut all, mut size): (Vec<(usize, f64)>, _) = (Vec::new(), 16);
    for &(patch, component, value) in wanted {
        let key = 6 * patch + component;
        match all.iter_mut().find(|(k, _)| *k == key) { Some(old) => old.1 = value, None => all.push((key, value)) }
    }
    while 4 * all.len() > 3 * size { size *= 2; }
    all.sort_by_key(|(key, _)| key % size);
    all
}

impl Shooting<'_> {
    /// Moves the patches and their dates; the first date stays. As in Orekit they come back as they are after the last iteration, close enough or not.
    /// Singular equations are an error here, while Orekit goes on with what is not a number until the next integration refuses that.
    pub fn correct(&self, patches: &mut [Patch]) -> Result<(), Error> {
        if patches.len() < 2 || self.steps.len() < patches.len() - 1 { return Err(Error::unchecked("there are not enough points or arcs")); }
        let arcs = patches.len() - 1;
        let mut free = vec![true; 6 * patches.len()];
        for &(patch, component) in self.fixed {
            if patch >= patches.len() || component >= 6 { return Err(no_component()); }
            free[6 * patch + component] = false;
        }
        if self.wanted.iter().any(|&(patch, component, _)| patch >= patches.len() || component >= 6) { return Err(no_component()); }
        let wanted = in_order(self.wanted);
        let mut times: Vec<f64> = patches.windows(2).map(|p| p[1].date.since(p[0].date)).collect();
        for _ in 0..self.iterations {
            let follow = |(i, patch): (usize, &Patch)| {
                let start = with_transition(&state([patch.position, patch.velocity]));
                propagate(self.mu, &start, between_dates(times[i]), false, &self.steps[i], &[], |_, _| ())
            };
            let ends = patches[..arcs].iter().enumerate().map(follow).collect::<Result<Vec<_>, _>>()?;
            let missing = self.missing(patches, &ends, &wanted);
            if missing.iter().fold(0.0, |sum, c| sum + c * c).sqrt() < self.tolerance { break; }

            let mut change = least_change(&self.slopes(&free, &ends, &wanted)?, missing)?.into_iter();
            let mut date = patches[0].date;
            for (i, patch) in patches.iter_mut().enumerate() {
                let mut c = patch.components();
                for (c, _) in c.iter_mut().zip(&free[6 * i..]).filter(|(_, free)| **free) { *c -= change.next().unwrap_or(0.0); }
                (patch.position, patch.velocity) = (Vector3::new(c[0], c[1], c[2]), Vector3::new(c[3], c[4], c[5]));
            }
            for ((time, change), patch) in times.iter_mut().zip(change).zip(&mut patches[1..]) {
                *time -= change;
                date = date.shifted(*time);
                patch.date = date;
            }
        }
        Ok(())
    }

    /// How far the ends of the arcs are from the next patch, and the other constraints from what they ask for.
    fn missing(&self, patches: &[Patch], ends: &[Outcome<43>], wanted: &[(usize, f64)]) -> Vec<f64> {
        let mut out = Vec::new();
        for (end, next) in ends.iter().zip(&patches[1..]) { out.extend(end.y.iter().zip(next.components()).map(|(a, b)| a - b)); }
        if self.closed { out.extend(patches[ends.len()].components().iter().zip(patches[0].components()).map(|(a, b)| a - b)); }
        out.extend(wanted.iter().map(|(key, value)| patches[key / 6].components()[key % 6] - value));
        out
    }

    /// Derivatives of that, by rows, with respect to the free components and to the duration of each arc.
    fn slopes(&self, free: &[bool], ends: &[Outcome<43>], wanted: &[(usize, f64)]) -> Result<Vec<Vec<f64>>, Error> {
        let arcs = ends.len();
        let count = free.iter().filter(|f| **f).count();
        let mut out = vec![vec![0.0; count + arcs]; 6 * arcs + if self.closed { 6 } else { 0 } + wanted.len()];
        for (column, component) in (0..free.len()).filter(|&i| free[i]).enumerate() {
            let (i, j) = (component / 6, component % 6);
            if i < arcs { for (k, row) in transition(&ends[i].y).iter().enumerate() { out[6 * i + k][column] = row[j]; } }
            if i > 0 { out[6 * (i - 1) + j][column] = -1.0; }
        }
        for (i, end) in ends.iter().enumerate() {
            for k in 0..3 { (out[6 * i + k][count + i], out[6 * i + 3 + k][count + i]) = (end.y[3 + k], end.slope[3 + k]); }
        }
        // Orekit mixes up numbers of components and of columns below if some are fixed (F169 in docs/UPSTREAM-FINDINGS.md)
        let mut row = 6 * arcs;
        if self.closed {
            let last = count.checked_sub(6).ok_or_else(no_component)?;
            for (first, sign) in [(0, -1.0), (last, 1.0)] {
                for (column, i) in (0..6).filter(|i| free[first + i]).enumerate() { out[row + i][first + column] = sign; }
            }
            row += 6;
        }
        for (k, &(key, _)) in wanted.iter().enumerate() {
            if key >= count { return Err(no_component()); }
            out[row + k][key] = 1.0;
        }
        Ok(out)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn patch(date: f64) -> Patch {
        Patch { date: Epoch::J2000.shifted(date), position: Vector3::new(1.0, 0.0, 0.0), velocity: Vector3::new(0.0, 1.0, 0.0) }
    }

    #[test]
    fn rejects_invalid_inputs() {
        let steps = [Steps { min: 1e-6, max: 1.0, absolute: [1e-10; 7], relative: [1e-10; 7] }];
        let base = Shooting { mu: 0.012, steps: &steps, fixed: &[], wanted: &[], closed: false, tolerance: 1e-8, iterations: 1 };
        assert!(base.correct(&mut []).is_err());
        assert!(base.correct(&mut [patch(0.0)]).is_err());
        let mut two = [patch(0.0), patch(1.0)];
        let bad_fixed = Shooting { fixed: &[(0, 6)], ..base.clone() };
        assert_eq!(bad_fixed.correct(&mut two), Err(no_component()));
        let bad_wanted = Shooting { wanted: &[(2, 0, 0.0)], ..base };
        assert_eq!(bad_wanted.correct(&mut two), Err(no_component()));
    }
}
