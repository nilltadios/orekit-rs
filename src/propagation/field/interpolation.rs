//! Interpolation between states with derivatives, as `FieldSpacecraftStateInterpolator`.
use super::state::DEFAULT_MASS;
use super::{Error, Extra, FieldAttitude, FieldPath, FieldState, Named};
use crate::coordinates::{FieldAbsolute, StampedTurn};
use crate::frames::{FieldTree, Frame, FrameError};
use crate::math::scalar::Scalar;
use crate::orbits::field::FieldOrbit;
use crate::time::{Dated, FieldEpoch, Interpolation, Stamped};

/// How a part of the states is interpolated, and the frame in which it is given then.
#[derive(Clone, Copy, Debug)]
pub struct Part {
    pub frame: Frame,
    pub rules: Interpolation,
    /// How many derivatives are used: 0 for positions alone, 1 with velocities or the rates of attitudes, 2 with accelerations.
    pub derivatives: usize,
}

/// How states are interpolated. Parts without rules are not: the mass is then 1000 kg, the attitude along the axes of the frame, and other data are left out.
#[derive(Clone, Copy, Debug)]
pub struct Interpolator {
    pub frame: Frame,
    /// Which states are taken for all parts. The number of points counts only if there is a single part, otherwise it is the largest of all.
    pub rules: Interpolation,
    pub orbit: Option<Part>,
    pub free: Option<Part>,
    pub mass: Option<Interpolation>,
    pub attitude: Option<Part>,
    pub extra: Option<Interpolation>,
}

impl Interpolator {
    /// Everything by the same rules, with all derivatives of positions and the rates of attitudes. As in Orekit the frame must be inertial, also for states without an orbit.
    pub fn new(rules: Interpolation, frame: Frame) -> Self {
        let place = Some(Part { frame, rules, derivatives: 2 });
        Self { frame, rules, orbit: place, free: place, mass: Some(rules), attitude: Some(Part { frame, rules, derivatives: 1 }), extra: Some(rules) }
    }

    fn parts(&self) -> impl Iterator<Item = Interpolation> { [self.orbit.map(|p| p.rules), self.free.map(|p| p.rules), self.mass, self.attitude.map(|p| p.rules), self.extra].into_iter().flatten() }
    /// How many samples are taken for all parts.
    pub fn points(&self) -> usize { if self.parts().count() == 1 { self.rules.points } else { self.most() } }
    /// How many the part needs that needs most.
    pub(super) fn most(&self) -> usize { self.parts().map(|r| r.points).max().unwrap_or(0) }

    /// The state at a date from samples in the order of their dates.
    pub fn state<T: Scalar>(&self, tree: &FieldTree<'_, T>, samples: &[FieldState<T>], at: &FieldEpoch<T>) -> Result<FieldState<T>, Error> {
        if let Some(part) = &self.orbit && !tree.plain().is_inertial(part.frame) { return Err(FrameError::NotInertial(tree.plain().name(part.frame).into()).into()); }
        self.check(tree, samples)?;
        // each part then chooses among these
        let near = Interpolation { points: self.points(), ..self.rules }.neighbors(samples, at.date, |s| s.at().date).ok_or(Error::Samples)?;
        let first = near.first().ok_or(Error::Samples)?;
        let mass = match &self.mass { Some(rules) => number(near, at, rules, |s| s.mass)?, None => T::from(DEFAULT_MASS) };
        let (mut extra, mut rates) = (Named::default(), Named::default());
        if let Some(rules) = &self.extra {
            for (name, thing) in first.extra.iter() {
                extra.put(name.clone(), match thing {
                    Extra::Numbers(numbers) => Extra::Numbers((0..numbers.len()).map(|k| number(near, at, rules, |s| s.extra.get(name).and_then(Extra::numbers).map_or(T::from(f64::NAN), |n| n[k]))).collect::<Result<_, _>>()?),
                    // what is not a number is that of the next sample, which need not be the first in the list that is later
                    Extra::Other(_) => near.iter().filter(|s| s.at().is_after(at)).min_by(|a, b| a.at().compare(&b.at())).and_then(|s| s.extra.get(name)).ok_or(Error::Samples)?.clone(),
                });
            }
            for (name, numbers) in first.rates.iter() {
                rates.put(name.clone(), (0..numbers.len()).map(|k| number(near, at, rules, |s| s.rates.get(name).map_or(T::from(f64::NAN), |n| n[k]))).collect::<Result<Vec<_>, _>>()?);
            }
        }
        let path = match (&first.path, &self.orbit, &self.free) {
            (FieldPath::Orbit(_, frame), Some(part), _) => {
                if let Some(s) = near.windows(2).find(|s| s[0].frame() != s[1].frame()) {
                    let [a, b] = [0, 1].map(|i| tree.plain().name(s[i].frame()).to_string());
                    return Err(Error::Frames(a, b));
                }
                let orbits: Vec<_> = near.iter().filter_map(|s| s.orbit().cloned()).collect();
                let orbit = FieldOrbit::interpolate(&orbits, at, &part.rules, part.derivatives).ok_or(Error::Samples)?;
                FieldPath::Orbit(if *frame == part.frame { orbit } else { tree.orbit(&orbit, *frame, part.frame)? }, part.frame)
            }
            (FieldPath::Free(_), _, Some(part)) => {
                let places: Vec<_> = near.iter().filter_map(|s| match &s.path { FieldPath::Free(place) => Some(place.clone()), FieldPath::Orbit(..) => None }).collect();
                let place = FieldAbsolute::interpolate(&places, at, &part.rules, part.derivatives).ok_or(Error::Samples)?;
                FieldPath::Free(FieldAbsolute { frame: part.frame, stamped: tree.place(&place, part.frame)? })
            }
            _ => return Err(Error::Path),
        };
        let attitude = match &self.attitude { Some(part) => attitude(tree, near, at, part)?, None => FieldAttitude::aligned(tree, self.frame, at, self.frame)? };
        let state = FieldState { path, attitude, mass, mass_rate: T::ZERO, extra, rates };
        // Orekit does not check this with an orbit, see finding F412
        if state.orbit().is_some() { Ok(state) } else { state.checked(tree.plain()) }
    }

    /// Whether all samples have the same data and the same kind of path, for which there are rules. Orekit looks at their values alone, so each of them must be a state without derivatives, too.
    fn check<T: Scalar>(&self, tree: &FieldTree<'_, T>, samples: &[FieldState<T>]) -> Result<(), Error> {
        let plain = samples.iter().map(|s| s.plain(tree.plain())).collect::<Result<Vec<_>, _>>()?;
        let Some(first) = plain.first() else { return Err(Error::Samples) };
        for (sample, plain) in samples.iter().zip(&plain) {
            first.is_compatible(plain)?;
            if sample.orbit().is_some() != samples[0].orbit().is_some() { return Err(Error::Path); }
        }
        if samples[0].orbit().is_some() {
            if self.orbit.is_none() { return Err(Error::Path); }
        } else if self.free.is_none() { return Err(Error::Path); }
        Ok(())
    }
}

fn number<T: Scalar>(near: &[FieldState<T>], at: &FieldEpoch<T>, rules: &Interpolation, value: impl Fn(&FieldState<T>) -> T) -> Result<T, Error> {
    let samples: Vec<_> = near.iter().map(|s| Stamped { value: value(s), at: s.at() }).collect();
    Ok(Stamped::interpolate(&samples, at, rules).ok_or(Error::Samples)?.value)
}

fn attitude<T: Scalar>(tree: &FieldTree<'_, T>, near: &[FieldState<T>], at: &FieldEpoch<T>, part: &Part) -> Result<FieldAttitude<T>, Error> {
    let near = part.rules.neighbors(near, at.date, |s| s.attitude.stamped.at.date).ok_or(Error::Samples)?;
    let turns = near.iter().map(|s| Ok(s.attitude.in_frame(tree, part.frame)?.stamped)).collect::<Result<Vec<_>, Error>>()?;
    let stamped = StampedTurn::interpolate(&turns, at, &Interpolation { points: near.len(), ..part.rules }, part.derivatives).ok_or(Error::Samples)?;
    Ok(FieldAttitude { frame: part.frame, stamped })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn what_is_used_if_nothing_is_said() {
        let rules = Interpolation::default();
        let all = Interpolator::new(rules, crate::frames::Tree::GCRF);
        assert_eq!((all.orbit.map(|p| p.derivatives), all.free.map(|p| p.derivatives), all.attitude.map(|p| p.derivatives)), (Some(2), Some(2), Some(1)));
    }
}
