//! Root finding with a guaranteed bracket.
use crate::errors::{Error, Hipparchus, Part};
use crate::math::fast::{self, max, min};
use crate::math::scalar::Scalar;

/// A point (x, f(x)).
pub type Point = (f64, f64);

const SIZE: usize = 6;

/// When a root is good enough: width of the bracket, the same relative to the root, and size of the function.
#[derive(Clone, Copy, Debug)]
pub struct Accuracy { pub absolute: f64, pub relative: f64, pub value: f64 }

/// Why no root was found.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum NoRoot {
    /// The step of a search is not positive.
    Step(f64),
    /// No step is allowed.
    Steps,
    /// The start of a search and one of its limits in the wrong order.
    Limits([f64; 2]),
    /// The middle of an interval, which is not inside of its ends.
    Middle(f64, [f64; 2]),
    /// The function has the same sign at both ends, or is not a number.
    Sign([f64; 2], [f64; 2]),
    /// This many calls of the function are not enough.
    Calls(u32),
}

impl From<NoRoot> for Error {
    #[cold]
    fn from(why: NoRoot) -> Self {
        match why {
            NoRoot::Step(step) => Self::new(Hipparchus::NumberTooSmallBoundExcluded, [step.into(), 0.into()]),
            NoRoot::Steps => Self::new(Hipparchus::InvalidMaxIterations, [0.into()]),
            NoRoot::Limits(ends) => Self::new(Hipparchus::EndpointsNotAnInterval, ends.map(Part::from)),
            NoRoot::Middle(middle, [min, max]) => Self::new(Hipparchus::StartPointNotInInterval, [middle, min, max].map(Part::from)),
            NoRoot::Sign([a, b], [fa, fb]) => Self::new(Hipparchus::NotBracketingInterval, [a, b, fa, fb].map(Part::from)),
            NoRoot::Calls(most) => Self::new(Hipparchus::MaxCountExceeded, [most.into()]),
        }
    }
}

/// The root itself as Hipparchus's solver gives it with its usual relative and function accuracy.
pub fn solve(f: impl FnMut(f64) -> f64, min: f64, max: f64, absolute: f64, max_calls: u32) -> Option<f64> {
    solve_to(f, (min, max), Accuracy { absolute, relative: 1e-14, value: 1e-15 }, max_calls).ok()
}

/// The root itself with any accuracy, or why there is none.
pub fn solve_to(f: impl FnMut(f64) -> f64, (min, max): (f64, f64), accuracy: Accuracy, max_calls: u32) -> Result<f64, NoRoot> {
    let (a, b) = bracket(f, min, max, accuracy, max_calls)?;
    Ok(if a.1.abs() < b.1.abs() { a.0 } else { b.0 })
}

/// Two points around a zero of `f` between `limits`, looked for on both sides of `start` in equal steps, as Hipparchus's
/// `UnivariateSolverUtils.bracket` does. `None` if there is none.
pub fn surround(f: impl FnMut(f64) -> f64, start: f64, limits: [f64; 2], step: f64, max_steps: u32) -> Option<[f64; 2]> { find_ends(f, start, limits, step, max_steps).ok() }

/// The same, or why there are none.
pub fn find_ends(mut f: impl FnMut(f64) -> f64, start: f64, [lower, upper]: [f64; 2], step: f64, max_steps: u32) -> Result<[f64; 2], NoRoot> {
    if step <= 0.0 { return Err(NoRoot::Step(step)); }
    if max_steps == 0 { return Err(NoRoot::Steps); }
    for ends in [[lower, start], [start, upper]] { if ends[0] >= ends[1] { return Err(NoRoot::Limits(ends)); } }
    let (mut a, mut b, mut reach) = ((start, f64::NAN), (start, f64::NAN), 0.0);
    for i in 0..max_steps {
        if !(a.0 > lower || b.0 < upper) { break; }
        let (near_a, near_b) = (a, b);
        reach += step;
        (a.0, b.0) = (max(start - reach, lower), min(start + reach, upper));
        (a.1, b.1) = (f(a.0), f(b.0));
        if i == 0 {
            if a.1 * b.1 <= 0.0 { return Ok([a.0, b.0]); }
        } else if a.1 * near_a.1 <= 0.0 {
            return Ok([a.0, near_a.0]);
        } else if b.1 * near_b.1 <= 0.0 {
            return Ok([near_b.0, b.0]);
        }
    }
    Err(NoRoot::Sign([a.0, b.0], [a.1, b.1]))
}

/// Bracketing Brent solver of order 5, the same steps as Hipparchus's `BracketingNthOrderBrentSolver`. `f` must
/// change sign between `min` and `max`. Returns the ends of an interval no wider than `accuracy` around the root,
/// or `None` if there is no sign change or `max_calls` is exceeded.
pub fn bracket_root(f: impl FnMut(f64) -> f64, min: f64, max: f64, accuracy: f64, max_calls: u32) -> Option<(Point, Point)> {
    bracket(f, min, max, Accuracy { absolute: accuracy, relative: 0.0, value: 0.0 }, max_calls).ok()
}

fn bracket(mut f: impl FnMut(f64) -> f64, min: f64, max: f64, accuracy: Accuracy, max_calls: u32) -> Result<(Point, Point), NoRoot> {
    let mut calls = 0;
    let mut f = |x: f64| { calls += 1; if calls <= max_calls { Ok(f(x)) } else { Err(NoRoot::Calls(max_calls)) } };
    let start = min + 0.5 * (max - min);
    if min >= max || start < min || max < start { return Err(NoRoot::Middle(start, [min, max])); }
    let (mut x, mut y) = ([0.0; SIZE], [0.0; SIZE]);
    (x[0], x[1], x[2]) = (min, start, max);
    for i in [1, 0] {
        y[i] = f(x[i])?;
        if y[i] == 0.0 { return Ok(((x[i], y[i]), (x[i], y[i]))); }
    }
    let (mut points, mut change);
    if y[0] * y[1] < 0.0 { (points, change) = (2, 1); } else {
        y[2] = f(x[2])?;
        if y[2] == 0.0 { return Ok(((x[2], y[2]), (x[2], y[2]))); }
        // also refuses a function that is not a number
        if !matches!((y[1] * y[2]).partial_cmp(&0.0), Some(std::cmp::Ordering::Less)) { return Err(NoRoot::Sign([min, max], [y[0], y[2]])); }
        (points, change) = (3, 2);
    }
    let (mut a, mut b) = ((x[change - 1], y[change - 1]), (x[change], y[change]));
    // the reference computes this weight with 32 bits, which start over after 32 steps
    let weight = |p: u32| 1i32.wrapping_shl(p).wrapping_sub(1) as f64;
    // how many times in a row each end has stayed in place
    let (mut age_a, mut age_b) = (0, 0);
    loop {
        let width = accuracy.absolute + accuracy.relative * fast::max(a.0.abs(), b.0.abs());
        if b.0 - a.0 <= width || fast::max(a.1.abs(), b.1.abs()) < accuracy.value || a.0.next_up() >= b.0 { return Ok((a, b)); }
        // aim beyond zero to move an end that has not moved for a while
        let target = if age_a >= 2 {
            let p = age_a - 2;
            let (wa, wb) = (weight(p), (p + 1) as f64);
            (wa * a.1 - wb * (1.0 / 16.0) * b.1) / (wa + wb)
        } else if age_b >= 2 {
            let p = age_b - 2;
            let (wa, wb) = ((p + 1) as f64, weight(p));
            (wb * b.1 - wa * (1.0 / 16.0) * a.1) / (wa + wb)
        } else { 0.0 };
        // inverse interpolation through as many points as give a guess inside the bracket
        let (mut from, mut to) = (0, points);
        let next = loop {
            let guess = guess(target, x, &y, from, to);
            if guess > a.0 && guess < b.0 { break Some(guess); }
            if change - from >= to - change { from += 1; } else { to -= 1; }
            if to - from <= 1 { break None; }
        };
        let next = next.unwrap_or_else(|| {
            (from, to) = (change - 1, change);
            a.0 + 0.5 * (b.0 - a.0)
        });
        let value = f(next)?;
        if value == 0.0 || value.abs() < accuracy.value { return Ok(((next, value), (next, value))); }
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
        if value * a.1 <= 0.0 { b = (next, value); age_a += 1; age_b = 0; }
        else { a = (next, value); age_a = 0; age_b += 1; change += 1; }
    }
}

/// Value at `target` of the polynomial x(y) through points `from..to`.
fn guess(target: f64, mut x: [f64; SIZE], y: &[f64; SIZE], from: usize, to: usize) -> f64 {
    for i in from..to - 1 {
        let delta = i + 1 - from;
        for j in (i + 1..to).rev() { x[j] = (x[j] - x[j - 1]) / (y[j] - y[j - delta]); }
    }
    (from..to).rev().fold(0.0, |v, j| x[j] + v * (target - y[j]))
}

/// The same with derivatives, as `FieldBracketingNthOrderBrentSolver`: the steps differ from those of [`bracket_root`] also for plain numbers, since an end that stays in place is moved in another way.
/// Only values say which of two numbers is larger.
pub fn bracket_root_of<T: Scalar>(mut f: impl FnMut(T) -> T, min: T, max: T, accuracy: T, max_calls: u32) -> Option<[(T, T); 2]> {
    let mut calls = 0;
    let mut f = |x: T| { calls += 1; (calls <= max_calls).then(|| f(x)) };
    let (mut x, mut y) = ([T::ZERO; SIZE], [T::ZERO; SIZE]);
    (x[0], x[1], x[2]) = (min, min + (max - min) * 0.5, max);
    for i in [1, 0] {
        y[i] = f(x[i])?;
        if y[i].value() == 0.0 { return Some([(x[i], y[i]); 2]); }
    }
    let (mut points, mut change) = (2, 1);
    if !((y[0] * y[1]).value() < 0.0) {
        y[2] = f(x[2])?;
        if y[2].value() == 0.0 { return Some([(x[2], y[2]); 2]); }
        // also refuses a function that is not a number
        if !((y[1] * y[2]).value() < 0.0) { return None; }
        (points, change) = (3, 2);
    }
    let (mut a, mut b) = ((x[change - 1], y[change - 1]), (x[change], y[change]));
    // how many times in a row each end has stayed in place
    let (mut age_a, mut age_b) = (0, 0);
    loop {
        let middle = a.0 + (b.0 - a.0) * 0.5;
        if (b.0 - a.0 - accuracy).value() <= 0.0 || a.0.same(middle) || b.0.same(middle) { return Some([a, b]); }
        // aim beyond zero to move an end that has not moved for a while
        let target = if age_a >= 2 { -(b.1 / 16.0) } else if age_b >= 2 { -(a.1 / 16.0) } else { T::ZERO };
        let (mut from, mut to) = (0, points);
        let next = loop {
            let guess = guess_of(target, x, &y, from, to);
            if (guess - a.0).value() > 0.0 && (guess - b.0).value() < 0.0 { break Some(guess); }
            if change - from >= to - change { from += 1; } else { to -= 1; }
            if to - from <= 1 { break None; }
        };
        let next = next.unwrap_or_else(|| {
            (from, to) = (change - 1, change);
            middle
        });
        let value = f(next)?;
        if value.value() == 0.0 { return Some([(next, value); 2]); }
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

fn guess_of<T: Scalar>(target: T, mut x: [T; SIZE], y: &[T; SIZE], from: usize, to: usize) -> T {
    for i in from..to - 1 {
        let delta = i + 1 - from;
        for j in (i + 1..to).rev() { x[j] = (x[j] - x[j - 1]) / (y[j] - y[j - delta]); }
    }
    (from..to).rev().fold(T::ZERO, |v, j| x[j] + v * (target - y[j]))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn roots_do_not_swallow_nan() {
        // Hipparchus refuses only steps that are not positive, and finds nothing where the function is not a number
        assert_eq!(surround(|x| x - 0.5, 0.5, [0.0, 1.0], f64::NAN, 10), None);
        assert_eq!(surround(|x| x - 0.5, 0.5, [0.0, 1.0], 0.0, 10), None);
        assert_eq!(surround(|x| x - 0.5, f64::NAN, [0.0, 1.0], 0.1, 10), None);
        assert!(surround(|_| 0.0, 0.5, [0.0, 1.0], f64::NAN, 10).is_some_and(|ends| ends.iter().all(|x| x.is_nan())));
        // its solver does not refuse such limits either
        assert_eq!(bracket_root(|x| x, f64::NAN, 1.0, 1e-9, 10), None);
        assert!(bracket_root(|_| 0.0, f64::NAN, 1.0, 1e-9, 10).is_some_and(|(a, b)| a.0.is_nan() && b.0.is_nan()));
        // a value that is not a number is not small
        let mut n = 0u32;
        let g = |x: f64| {
            n += 1;
            if x <= 0.0 { -1.0 } else if x >= 1.0 { 1.0e-20 } else if x == 0.5 { -1.0 } else { f64::NAN }
        };
        let r = solve_to(g, (0.0, 1.0), Accuracy { absolute: 1e-12, relative: 0.0, value: 1e-15 }, 100);
        assert!(n > 10, "stopped too early on NaN endpoint after {n} calls: {r:?}");
    }
}
