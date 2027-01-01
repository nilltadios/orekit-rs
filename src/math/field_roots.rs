//! Root finding for functions of numbers with derivatives, whose steps differ from those of [`super::roots`] in some details.
use super::roots::{Accuracy, NoRoot};
use super::scalar::Scalar;

const SIZE: usize = 6;

/// Two points around a zero of `f` between two limits, looked for on both sides of `start` in steps that grow: each reaches `growth` times as far as the one before
/// and `step` more. None if there is none.
pub fn surround<T: Scalar>(f: impl Fn(T) -> T, start: T, limits: [T; 2], steps: [T; 2], most: u32) -> Option<[T; 2]> { find_ends(f, start, limits, steps, most).ok() }

/// The same, or why there are none.
pub fn find_ends<T: Scalar>(f: impl Fn(T) -> T, start: T, [lower, upper]: [T; 2], [step, growth]: [T; 2], most: u32) -> Result<[T; 2], NoRoot> {
    if step.value() <= 0.0 { return Err(NoRoot::Step(step.value())); }
    if most == 0 { return Err(NoRoot::Steps); }
    for ends in [[lower, start], [start, upper]] { if ends[0].value() >= ends[1].value() { return Err(NoRoot::Limits(ends.map(T::value))); } }
    let (mut a, mut b, mut reach) = ((start, T::ZERO), (start, T::ZERO), T::ZERO);
    for i in 0..most {
        if !(a.0.value() > lower.value() || b.0.value() < upper.value()) { break; }
        let (near_a, near_b) = (a, b);
        reach = growth * reach + step;
        let (down, up) = (start - reach, start + reach);
        a.0 = if (down - lower).value() <= 0.0 { lower } else { down };
        b.0 = if (up - upper).value() <= 0.0 { up } else { upper };
        (a.1, b.1) = (f(a.0), f(b.0));
        let changes = |a: T, b: T| (a * b).value() <= 0.0;
        if i == 0 {
            if changes(a.1, b.1) { return Ok([a.0, b.0]); }
        } else if changes(a.1, near_a.1) {
            return Ok([a.0, near_a.0]);
        } else if changes(b.1, near_b.1) {
            return Ok([near_b.0, b.0]);
        }
    }
    Err(NoRoot::Sign([a.0, b.0].map(T::value), [a.1, b.1].map(T::value)))
}

/// The zero of a function that changes its sign between two points, as `FieldBracketingNthOrderBrentSolver` of order 5 finds it. None if the sign does not change or
/// if `most` calls are not enough.
pub fn solve<T: Scalar>(f: impl Fn(T) -> T, ends: [T; 2], accuracy: Accuracy, most: u32) -> Option<T> { find_root(f, ends, accuracy, most).ok() }

/// The same, or why there is none.
pub fn find_root<T: Scalar>(f: impl Fn(T) -> T, [min, max]: [T; 2], accuracy: Accuracy, most: u32) -> Result<T, NoRoot> {
    let mut calls = 0;
    let mut f = |x: T| { calls += 1; if calls <= most { Ok(f(x)) } else { Err(NoRoot::Calls(most)) } };
    let start = (min + max) * 0.5;
    let (mut x, mut y) = ([T::ZERO; SIZE], [T::ZERO; SIZE]);
    (x[0], x[1], x[2]) = (min, start, max);
    for i in [1, 0] {
        y[i] = f(x[i])?;
        if y[i].value() == 0.0 { return Ok(x[i]); }
    }
    let (mut points, mut change);
    if (y[0] * y[1]).value() < 0.0 { (points, change) = (2, 1); } else {
        y[2] = f(x[2])?;
        if y[2].value() == 0.0 { return Ok(x[2]); }
        // also refuses a function that is not a number
        if !matches!((y[1] * y[2]).value().partial_cmp(&0.0), Some(std::cmp::Ordering::Less)) { return Err(NoRoot::Sign([min, max].map(T::value), [y[0], y[2]].map(T::value))); }
        (points, change) = (3, 2);
    }
    let (mut a, mut b) = ((x[change - 1], y[change - 1]), (x[change], y[change]));
    // how many times in a row each end has stayed in place
    let (mut age_a, mut age_b) = (0, 0);
    let largest = |a: T, b: T| { let (a, b) = (a.value().abs(), b.value().abs()); if a - b < 0.0 { b } else { a } };
    // as in Hipparchus relative to the first interval, however small the later ones are
    let width = accuracy.absolute + accuracy.relative * largest(a.0, b.0);
    loop {
        let middle = a.0 + (b.0 - a.0) * 0.5;
        if (b.0 - a.0).value() - width <= 0.0 || largest(a.1, b.1) - accuracy.value < 0.0 || a.0.same(middle) || b.0.same(middle) {
            return Ok(if a.1.value().abs() - b.1.value().abs() < 0.0 { a.0 } else { b.0 });
        }
        // aim beyond zero to move an end that has not moved for a while
        let target = if age_a >= 2 { -(b.1 / 16.0) } else if age_b >= 2 { -(a.1 / 16.0) } else { T::ZERO };
        // inverse interpolation through as many points as give a guess inside the bracket
        let (mut from, mut to) = (0, points);
        let next = loop {
            let guess = guess(target, x, &y, from, to);
            if (guess - a.0).value() > 0.0 && (guess - b.0).value() < 0.0 { break Some(guess); }
            if change - from >= to - change { from += 1; } else { to -= 1; }
            if to - from <= 1 { break None; }
        };
        let next = next.unwrap_or_else(|| {
            (from, to) = (change - 1, change);
            middle
        });
        let value = f(next)?;
        if value.value() == 0.0 { return Ok(next); }
        if points > 2 && to - from != points {
            // drop the points that were not used
            points = to - from;
            x.copy_within(from..to, 0);
            y.copy_within(from..to, 0);
            change -= from;
        } else if points == SIZE {
            points -= 1;
            if change >= SIZE.div_ceil(2) {
                x.copy_within(1.., 0);
                y.copy_within(1.., 0);
                change -= 1;
            }
        }
        x.copy_within(change..points, change + 1);
        y.copy_within(change..points, change + 1);
        (x[change], y[change]) = (next, value);
        points += 1;
        if (value * a.1).value() <= 0.0 { b = (next, value); age_a += 1; age_b = 0; }
        else { a = (next, value); age_a = 0; age_b += 1; change += 1; }
    }
}

/// Value at `target` of the polynomial x(y) through points `from..to`.
fn guess<T: Scalar>(target: T, mut x: [T; SIZE], y: &[T; SIZE], from: usize, to: usize) -> T {
    for i in from..to - 1 {
        let delta = i + 1 - from;
        for j in (i + 1..to).rev() { x[j] = (x[j] - x[j - 1]) / (y[j] - y[j - delta]); }
    }
    (from..to).rev().fold(T::ZERO, |v, j| x[j] + v * (target - y[j]))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::math::gradient::Gradient;

    #[test]
    fn a_root_knows_how_it_depends_on_the_function() {
        type N = Gradient<1>;
        let a = N::variable(0, 2.0);
        let f = |x: N| x * x * x - a;
        let limits = [N::from(0.0), N::from(5.0)];
        let around = surround(f, N::from(1.0), limits, [N::from(0.1), N::from(1.0)], 100).unwrap();
        let root = solve(f, around, Accuracy { absolute: 1e-14, relative: 0.0, value: 0.0 }, 100).unwrap();
        assert!((root.v - 2f64.cbrt()).abs() < 1e-14 && (root.d[0] - 1.0 / (3.0 * 4f64.cbrt())).abs() < 1e-12, "{root:?}");
        // steps that do not grow reach nothing
        assert!(surround(f, N::from(1.0), limits, [N::from(0.1), N::from(0.0)], 100).is_none());
        assert!(solve(f, limits.map(|x| x + 3.0), Accuracy { absolute: 1e-14, relative: 0.0, value: 0.0 }, 100).is_none());
    }
}
