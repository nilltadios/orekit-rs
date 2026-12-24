//! Mean orbits with derivatives past the dates of measurements, as Orekit follows them in batch least squares.
use super::osculating::{converted, SEARCH};
use super::{first, wide, Averaged, Kind, Motion, Orbit, State, FIXED, Surface};
use crate::math::matrix::Matrix6;
use crate::propagation::{integrate, Failure, Parameter, Steps};
use crate::time::Epoch;
use std::cell::RefCell;

/// The satellite at a date.
pub(crate) struct Passing<'s> {
    pub date: Epoch,
    /// Elements of the kind that is wanted, but always with the rates of the mean ones, as in Orekit.
    pub state: State, pub rates: State,
    changes: [&'s [f64]; 2],
}

impl Passing<'_> {
    /// How the mean elements change with those at the start or, from number 6 on, with a parameter, and the rates of that.
    pub fn change(&self, k: usize) -> [[f64; 6]; 2] {
        self.changes.map(|y| std::array::from_fn(|i| if k < 6 { y[7 + 6 * i + k] } else { y[FIXED + 6 * (k - 6) + i] }))
    }
}

impl<'a> Averaged<'a> {
    pub(crate) fn mu(&self) -> f64 { self.forces.mu }

    fn undecided(&self) -> bool { self.surface.iter().any(Surface::undecided) }

    /// Goes from `start` to the first of the `ends` and then past all dates `wanted` to the other. `state` is of the `given` kind, `output` gets the other one.
    /// The equations come back as they are then: Orekit keeps what was decided about sunlight, drag and other bodies for the next time.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn follow(self, [given, kind]: [Kind; 2], start: Epoch, state: &State, ends: [Epoch; 2], parameters: &[Parameter], steps: &Steps<7>, wanted: &[Epoch], output: impl FnMut(usize, Passing)) -> Result<Self, Failure> {
        macro_rules! with { ($count:expr) => { self.follow_with::<{ FIXED + 6 * $count }>([given, kind], start, state, ends, parameters, steps, wanted, output) } }
        match parameters.len() { 0 => with!(0), 1 => with!(1), 2 => with!(2), 3 => with!(3), 4 => with!(4), 5..=8 => with!(8), _ => with!(super::MOST_PARAMETERS) }
    }

    #[allow(clippy::too_many_arguments)]
    fn follow_with<const N: usize>(mut self, [mut given, kind]: [Kind; 2], mut start: Epoch, state: &State, ends: [Epoch; 2], parameters: &[Parameter], steps: &Steps<7>, wanted: &[Epoch], mut output: impl FnMut(usize, Passing)) -> Result<Self, Failure> {
        let short = kind == Kind::Osculating;
        // changes start from none
        let mut y: [f64; N] = std::array::from_fn(|i| if i < 7 { state[i] } else if i < FIXED && (i - 7) % 7 == 0 { 1.0 } else { 0.0 });
        if given == Kind::Osculating && self.undecided() {
            // Orekit converts it several times, and only the first time decides about the quadratures
            self = converted(self, start, Orbit::mean(state), state[6], SEARCH).ok_or(Failure::Singular)?.1;
        }
        for (end, wanted) in [(ends[0], &[][..]), (ends[1], wanted)] {
            if start == end { continue; }
            let mut mean = Orbit::mean(&first(&y));
            if given == Kind::Osculating { (mean, self) = converted(self, start, mean, y[6], SEARCH).ok_or(Failure::Singular)?; }
            let state = mean.state(y[6]);
            y[..7].copy_from_slice(&state);
            self = self.again(start, &state, short).ok_or(Failure::Singular)?;
            let here = [(start, mean, y[6])];
            let near = RefCell::new(self.short_periods(if short { &here } else { &[] }));
            let osculating = |date: Epoch, y: &[f64; N]| if short { near.borrow().add_to(date, &Orbit::mean(&first(y)), y[6]) } else { first(y) };
            let times: Vec<f64> = wanted.iter().map(|d| d.since(start)).collect();
            let span = end.since(start);
            let mut motion = Motion { averaged: self, start, short: short.then_some(&near), parameters };
            let done = integrate(&mut motion, &y, span, &wide(steps), &times, |i, y, slope| {
                let (date, slope) = (start.shifted(times[i]), slope());
                output(i, Passing { date, state: osculating(date, y), rates: first(&slope), changes: [y, &slope] });
            })?;
            self = motion.averaged;
            start = if done.t == span { end } else { start.shifted(done.t) };
            y = done.y;
            let last = osculating(start, &done.y);
            y[..7].copy_from_slice(&last);
            given = kind;
        }
        Ok(self)
    }
}

/// A product of rows of numbers with a matrix.
pub(crate) fn times(rows: &[[f64; 6]; 6], m: &Matrix6) -> [[f64; 6]; 6] { rows.map(|row| std::array::from_fn(|j| (0..6).fold(0.0, |sum, i| sum + row[i] * m[i][j]))) }
