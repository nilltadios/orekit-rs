//! Derivatives by finite differences.
use super::scalar::Derivative1;
use crate::errors::{Error, Hipparchus};

/// How to get derivatives from values at a few points at equal distances, the point asked for in their middle (`FiniteDifferencesDifferentiator`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Differences { pub points: usize, pub step: f64 }

impl Differences {
    /// How each number of a function changes at `x`, if the function does not fail. There must be two points at least, with a step above zero.
    pub fn slopes<const N: usize>(&self, x: f64, mut f: impl FnMut(f64) -> Result<[f64; N], Error>) -> Result<[f64; N], Error> {
        let Self { points, step } = *self;
        if points < 2 { return Err(Error::new(Hipparchus::NumberTooSmallBoundExcluded, [step.into(), 1.into()])); }
        if step <= 0.0 { return Err(Error::new(Hipparchus::NumberTooSmallBoundExcluded, [step.into(), 0.into()])); }
        let first = x - 0.5 * step * (points - 1) as f64;
        let values = (0..points).map(|i| f(first + i as f64 * step)).collect::<Result<Vec<_>, _>>()?;
        Ok(std::array::from_fn(|k| {
            // divided differences, and the polynomial of Newton with them
            let mut lowest = vec![0.0; points];
            let (mut sum, mut power) = (Derivative1 { v: 0.0, d: 0.0 }, Derivative1 { v: 1.0, d: 0.0 });
            for i in 0..points {
                lowest[i] = values[i][k];
                for j in 1..=i { lowest[i - j] = (lowest[i - j + 1] - lowest[i - j]) / (j as f64 * step); }
                if i > 0 { power = power * (Derivative1 { v: x, d: 1.0 } - (first + (i - 1) as f64 * step)); }
                sum = sum + power * lowest[0];
            }
            sum.d
        }))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_cubic_needs_four_points() {
        let slopes = |points| Differences { points, step: 0.01 }.slopes(2.0, |x| Ok([x * x * x, 1.0 - x])).unwrap();
        assert!((slopes(4)[0] - 12.0).abs() < 1e-9 && (slopes(2)[0] - 12.0).abs() > 1e-6 && (slopes(5)[1] + 1.0).abs() < 1e-11);
        assert!(Differences { points: 1, step: 1.0 }.slopes(0.0, |x| Ok([x])).is_err());
        assert!(Differences { points: 3, step: 0.0 }.slopes(0.0, |x| Ok([x])).is_err());
    }
}
