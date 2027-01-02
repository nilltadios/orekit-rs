//! Integration with derivatives, taking the same steps as the integrators of Hipparchus with `Field` in their names. The size of the steps follows from the values alone, but the last step
//! before an end or an event with derivatives has these too.
use super::Error;
use crate::dsst::Grid;
use crate::math::fast::pow;
use crate::math::roots::bracket_root_of;
use crate::math::scalar::Scalar;
use super::dp853::{Fraction, A, C, D};
use crate::propagation::dp853::{E1, E2};
use crate::propagation::events::{walk, At, Clock, Event, EventState, Lost, Track};
use crate::propagation::Action;
use std::rc::Rc;

/// Limits of the steps (s) and accuracy for each number that takes part in the control of their size.
#[derive(Clone, Debug, PartialEq)]
pub struct Control { pub min: f64, pub max: f64, pub absolute: Vec<f64>, pub relative: Vec<f64>,
    /// The first step (s), if it lies between the limits; otherwise it is estimated.
    pub first: Option<f64> }

impl Control {
    /// With an accuracy the reference goes on for ever once there are no numbers any more, since no error is too large then.
    fn check<T: Scalar>(&self, t: T, y: &[T]) -> Result<(), Error> {
        if y.iter().take(self.absolute.len()).any(|y| y.value().is_nan()) { return Err(Error::Lost(t.value())); }
        Ok(())
    }

    fn tolerance(&self, i: usize, scale: f64) -> f64 { self.absolute[i] + self.relative[i] * scale }
    fn limit<T: Scalar>(&self, h: T, forward: bool, small: bool) -> Result<T, Error> {
        let mut limited = h;
        if (scalar_abs(h) - self.min).value() < 0.0 {
            if !small { return Err(Error::Step(h.value().abs())); }
            limited = T::from(if forward { self.min } else { -self.min });
        }
        Ok(if (limited - self.max).value() > 0.0 { T::from(self.max) } else if (limited + self.max).value() < 0.0 { T::from(-self.max) } else { limited })
    }
}

fn scalar_abs<T: Scalar>(x: T) -> T { crate::math::gradient::Real::abs(x) }

/// How to integrate.
#[derive(Clone, Debug, PartialEq)]
pub enum Method {
    /// Steps of changing size, of order 8 with estimates of order 5 and 3 (`DormandPrince853FieldIntegrator`).
    DormandPrince853(Control),
    /// Steps of this size (s), the last one shorter (`ClassicalRungeKuttaFieldIntegrator`).
    RungeKutta4(f64),
}

/// The weights of a method, with those that are zero, since they show where slopes are infinite and in the signs of zeros.
struct Weights { a: Vec<Vec<f64>>, c: Vec<f64>, b: Vec<f64>,
    /// The stage that is the slope at the end of the step.
    last: Option<usize> }

impl Method {
    fn check<T: Scalar>(&self, t: T, y: &[T]) -> Result<(), Error> { if let Self::DormandPrince853(control) = self { control.check(t, y) } else { Ok(()) } }

    /// Hipparchus computes the weights in the numbers that are integrated and then takes their values. Most numbers with derivatives divide by another one by multiplying with its inverse, so that
    /// the last digits differ from those of plain numbers.
    fn weights<T: Scalar>(&self) -> Weights {
        match self {
            Self::DormandPrince853(_) => {
                let number = |(n, root, d): Fraction| { if root == 0.0 { T::from(n) / T::from(d) } else { (T::from(6.0).sqrt() * root + n) / d }.value() };
                let full = |(k, row): (usize, &&[(usize, Fraction)])| { let mut a = vec![0.0; k + 1]; for &(s, w) in *row { a[s] = number(w); } a };
                let mut b = vec![0.0; 16];
                for &(s, w) in A[11] { b[s] = number(w); }
                Weights { a: A.iter().enumerate().map(full).collect(), c: C.into_iter().map(number).collect(), b, last: Some(12) }
            }
            Self::RungeKutta4(_) => Weights { a: vec![vec![0.5], vec![0.0, 0.5], vec![0.0, 0.0, 1.0]], c: vec![0.5, 0.5, 1.0], b: vec![1.0 / 6.0, 1.0 / 3.0, 1.0 / 3.0, 1.0 / 6.0], last: None },
        }
    }
    /// The polynomials by which steps of order 8 are interpolated.
    fn dense<T: Scalar>(&self) -> Vec<[T; 16]> {
        let Self::DormandPrince853(_) = self else { return Vec::new() };
        let mut d = vec![[T::ZERO; 16]; 7];
        // here it divides by a plain number
        for (j, s, (n, _, q)) in D { d[j][s] = T::from(n) / q; }
        for s in 0..16 { (d[1][s], d[2][s]) = (-d[0][s], d[0][s] * 2.0); }
        d[1][0] = d[1][0] + 1.0;
        d[2][0] = d[2][0] - 1.0;
        d[2][12] = d[2][12] - 1.0;
        d
    }
}

/// Seconds from the start of an integration, with derivatives. Only the value says which of two is earlier.
#[derive(Clone, Copy, Debug)]
pub struct Seconds<T>(pub T);

impl<T: Scalar> PartialEq for Seconds<T> { fn eq(&self, other: &Self) -> bool { self.0.same(other.0) } }

impl<T: Scalar> Clock for Seconds<T> {
    type Span = T;
    type Value = T;
    fn seconds(span: T) -> f64 { span.value() }
    fn number(g: T) -> f64 { g.value() }
    fn is_zero(g: T) -> bool { g.same(T::ZERO) }
    fn is_before(self, other: Self) -> bool { self.0.value() < other.0.value() }
    fn is_at(self, other: Self) -> bool { self.0.value() == other.0.value() }
    fn since(self, other: Self) -> T { self.0 - other.0 }
    fn shifted(self, dt: T) -> Self { Self(self.0 + dt) }
    fn next(self, forward: bool) -> Self { let t = self.0.value().abs(); let ulp = t.next_up() - t; Self(self.0 + if forward { ulp } else { -ulp }) }
    /// The state of a step without length has the time of its end.
    fn serves(self, event: Self) -> bool { let t = self.0.value(); (t - event.0.value()).abs() <= t.abs().next_up() - t.abs() }
    /// The search itself has derivatives here.
    fn bracket(a: Self, b: Self, f: impl FnMut(Self) -> T, accuracy: T, calls: u32) -> Option<[(Self, T); 2]> {
        let mut f = f;
        let (low, high) = if a.is_before(b) { (a.0, b.0) } else { (b.0, a.0) };
        bracket_root_of(|x| f(Self(x)), low, high, accuracy, calls).map(|ends| ends.map(|(x, g)| (Self(x), g)))
    }
}

/// Time, numbers and slopes.
#[derive(Clone, Debug)]
pub struct Point<T> { pub t: T, pub y: Vec<T>, pub slope: Vec<T> }

/// An accepted step, or a part of it between two events.
#[derive(Clone)]
pub struct Stretch<T> { whole: Rc<Whole<T>>, pub from: Rc<Point<T>>, pub to: Rc<Point<T>> }

struct Whole<T> { start: Rc<Point<T>>, end: Rc<Point<T>>, slopes: Vec<Vec<T>>, dense: Rc<Vec<[T; 16]>> }

impl<T: Scalar> Stretch<T> {
    /// The state at a time in the whole step, or a little outside.
    pub fn at(&self, t: T) -> Rc<Point<T>> {
        let Whole { start, end, slopes, dense } = &*self.whole;
        let whole = end.t.value().abs();
        if (end.t - start.t).value().abs() <= whole.next_up() - whole { return end.clone(); }
        let (since, left) = (t - start.t, end.t - t);
        let theta = since / (end.t - start.t);
        let early = theta.value() <= 0.5;
        let (p, q) = if dense.is_empty() { classical(theta, since, left, early) } else { eighth(dense, theta, since, left, early) };
        let combine = |mut y: Vec<T>, weights: &[T]| {
            for (i, y) in y.iter_mut().enumerate() { for (w, k) in weights.iter().zip(slopes) { *y = *y + *w * k[i]; } }
            y
        };
        Rc::new(Point { t, y: combine(if early { start.y.clone() } else { end.y.clone() }, &p), slope: combine(vec![T::ZERO; start.y.len()], &q) })
    }
    /// The states at the start, in between at equal distances and at the end of the whole step, each with the time it was asked for: a step of one last digit has only the state at its end.
    pub fn points(&self, grid: Grid) -> Vec<(T, Rc<Point<T>>)> {
        let (start, end) = (self.whole.start.t, self.whole.end.t);
        let count = grid.points(start.value(), end.value());
        let part = (end - start) / (count as f64 - 1.0);
        (0..count).map(|i| { let t = part * i as f64 + start; (t, self.at(t)) }).collect()
    }
    fn part(&self, from: Rc<Point<T>>, to: Rc<Point<T>>) -> Self { Self { whole: self.whole.clone(), from, to } }
}

fn eighth<T: Scalar>(d: &[[T; 16]], theta: T, since: T, left: T, early: bool) -> (Vec<T>, Vec<T>) {
    let one = T::ONE;
    let (eta, twice, square) = (one - theta, theta * 2.0, theta * theta);
    let dots = [
        one - twice,
        theta * (theta * -3.0 + 2.0),
        twice * (theta * (twice - 3.0) + 1.0),
        square * (theta * (theta * 5.0 - 8.0) + 3.0),
        square * (theta * (theta * (theta * -6.0 + 15.0) - 12.0) + 3.0),
        square * (theta * (theta * (theta * (theta * -7.0 + 18.0) - 15.0) + 4.0)),
    ];
    let (f0, f1) = if early { (since, since * eta) } else { let f0 = -left; (f0, -(f0 * theta)) };
    let f2 = f1 * theta;
    let f3 = f2 * eta;
    let f4 = f3 * theta;
    let f5 = f4 * eta;
    let f = [f0, f1, f2, f3, f4, f5, f5 * theta];
    (0..16).map(|s| ((1..7).fold(f[0] * d[0][s], |p, j| p + f[j] * d[j][s]), (1..7).fold(d[0][s], |q, j| q + dots[j - 1] * d[j][s]))).unzip()
}

fn classical<T: Scalar>(theta: T, since: T, left: T, early: bool) -> (Vec<T>, Vec<T>) {
    let one = T::ONE;
    let (rest, half) = (one - theta, one - theta * 2.0);
    let middle = theta * rest * 2.0;
    let q = vec![rest * half, middle, middle, -(theta * half)];
    let p = if early {
        let four = theta * theta * 4.0;
        let s = since / 6.0;
        let middle = s * (theta * 6.0 - four);
        vec![s * (four - theta * 9.0 + 6.0), middle, middle, s * (four - theta * 3.0)]
    } else {
        let four = theta * 4.0;
        let s = left / 6.0;
        let middle = s * (theta * (four - 2.0) - 2.0);
        vec![s * (theta * (-four + 5.0) - 1.0), middle, middle, s * (theta * (-four - 1.0) - 1.0)]
    };
    (p, q)
}

/// What to integrate: y' = slope(t, y), with functions whose sign changes are events. A failure ends the integration.
pub trait Problem<T: Scalar> {
    /// Before anything is computed.
    fn prepare(&mut self, _t: T, _y: &[T], _end: T) -> Result<(), Error> { Ok(()) }
    fn slope(&mut self, t: T, y: &[T]) -> Result<Vec<T>, Error>;
    /// At the start, with the time where the integration is to end.
    fn begin(&mut self, _start: &Point<T>, _end: T) -> Result<(), Error> { Ok(()) }
    /// The rules for each event with the accuracy of its time.
    fn events(&self) -> Vec<(Event, T)> { Vec::new() }
    fn switch(&mut self, _event: usize, _at: &Point<T>) -> Result<T, Error> { Ok(T::from(f64::NAN)) }
    /// Longest interval to the next check on the way forward or backward.
    fn interval(&mut self, _event: usize, _at: &Point<T>, _forward: bool) -> Result<f64, Error> { Ok(f64::INFINITY) }
    /// What to do about an event, and from which numbers to go on if they change.
    #[allow(clippy::type_complexity)]
    fn respond(&mut self, _event: usize, _at: &Point<T>, _increasing: bool) -> Result<(Action, Option<(T, Vec<T>)>), Error> { Ok((Action::Continue, None)) }
    /// After an event from which the motion goes on in another way. The end can lie in another direction from there.
    fn restart(&mut self, _at: &Point<T>, _forward: bool) -> Result<(), Error> { Ok(()) }
    /// A step that is accepted, before events are looked for in it.
    fn stepped(&mut self, _step: &Stretch<T>) -> Result<(), Error> { Ok(()) }
    /// A part of a step, before the event at its end is told, or the last one.
    fn step(&mut self, _part: &Stretch<T>, _forward: bool, _last: bool) -> Result<(), Error> { Ok(()) }
}

/// A step in which events are looked for.
struct Search<'a, T, P> { part: Stretch<T>, problem: &'a mut P, forward: bool, new: Option<(T, Vec<T>)>, failed: Option<Error> }

impl<T: Scalar, P: Problem<T>> Search<'_, T, P> {
    fn with<R>(&mut self, act: impl FnOnce(&mut P) -> Result<R, Error>) -> Option<R> {
        if self.failed.is_some() { return None; }
        act(self.problem).map_err(|why| self.failed = Some(why)).ok()
    }
}

impl<T: Scalar, P: Problem<T>> Track for Search<'_, T, P> {
    type Time = Seconds<T>;
    type State = Rc<Point<T>>;
    fn at(&mut self, t: Seconds<T>) -> At<Seconds<T>, Rc<Point<T>>> { let at = self.part.at(t.0); (Seconds(at.t), at) }
    fn switch(&mut self, event: usize, at: &At<Seconds<T>, Rc<Point<T>>>) -> T { self.with(|p| p.switch(event, &at.1)).unwrap_or(T::from(f64::NAN)) }
    fn max_check(&mut self, event: usize, at: &At<Seconds<T>, Rc<Point<T>>>) -> Option<f64> { {
        let forward = (self.part.whole.end.t - at.1.t).value() >= 0.0;
        Some(self.with(|p| p.interval(event, &at.1, forward)).unwrap_or(f64::INFINITY))
    } }
    fn is_lost(&self) -> bool { self.failed.is_some() }
    /// The handler of steps sees the way up to the event all the same.
    fn give_up(&mut self, (_, at): &At<Seconds<T>, Rc<Point<T>>>) {
        let (part, forward) = (self.part.part(self.part.from.clone(), at.clone()), self.forward);
        self.with(|p| p.step(&part, forward, false));
    }
    fn respond(&mut self, event: usize, (_, at): &At<Seconds<T>, Rc<Point<T>>>, increasing: bool, _: Action) -> Action {
        let part = self.part.part(self.part.from.clone(), at.clone());
        let forward = self.forward;
        let told = self.with(|p| { p.step(&part, forward, false)?; p.respond(event, at, increasing) });
        self.part.from = at.clone();
        match told { Some((action, new)) => { self.new = new; action } None => Action::Stop }
    }
}

/// How many times slopes may still be computed.
struct Left { of: Option<u32>, used: usize }

impl Left {
    fn take(&mut self, n: usize) -> Result<(), Error> {
        self.used += n;
        match self.of { Some(of) if self.used > of as usize => Err(Error::Evaluations(of)), _ => Ok(()) }
    }
}

/// Integrates from `start` to `end`, and gives the last state. It fails after too many evaluations, if there is a limit.
pub fn integrate<T: Scalar, P: Problem<T>>(problem: &mut P, method: &Method, most: Option<u32>, start: T, y: Vec<T>, end: T) -> Result<Rc<Point<T>>, Error> {
    let largest = start.value().abs().max(end.value().abs());
    if (start - end).value().abs() < 1000.0 * (largest.next_up() - largest) { return Err(Error::Step((start - end).value().abs())); }
    problem.prepare(start, &y, end)?;
    method.check(start, &y)?;
    let mut left = Left { of: most, used: 0 };
    left.take(1)?;
    let slope = problem.slope(start, &y)?;
    let mut here = Rc::new(Point { t: start, y, slope });
    problem.begin(&here, end)?;
    let forward = (end - start).value() > 0.0;
    let past_end = |t: T| { let over = (t - end).value(); if forward { over >= 0.0 } else { over <= 0.0 } };
    let (weights, dense) = (method.weights::<T>(), Rc::new(method.dense::<T>()));
    let growth = |error: f64| {
        let wanted = T::from(0.9) * pow(error, -1.0 / 8.0);
        let least = if (T::from(0.2) - wanted).value() >= 0.0 { T::from(0.2) } else { wanted };
        if (T::from(10.0) - least).value() >= 0.0 { least } else { T::from(10.0) }
    };
    let mut events: Vec<EventState<Seconds<T>>> = problem.events().into_iter().map(|(e, threshold)| EventState::with(e, threshold, forward, Seconds(start))).collect();
    let mut begun = false;
    let mut next = match method {
        Method::DormandPrince853(control) => {
            if control.absolute.len() != control.relative.len() || control.absolute.len() > here.y.len() { return Err(Error::Length("tolerances".into())); }
            T::ZERO + first_step(problem, control, &here, forward, &mut left)?
        }
        // checked at each step below
        // going backward its derivatives are -0.0, which can be seen in what does not depend on anything
        Method::RungeKutta4(h) => if forward { T::from(h.abs()) } else { -T::from(h.abs()) },
    };
    loop {
        let (h, slopes, y, error) = loop {
            let h = if past_end(here.t + next) { end - here.t } else { next };
            let slopes = stages(problem, &weights, &here, h)?;
            left.take(slopes.len() - 1)?;
            let y = after(&here.y, &slopes, &weights.b, h);
            let Method::DormandPrince853(control) = method else { break (h, slopes, y, 0.0) };
            let error = estimate(control, &slopes, &here.y, &y, h);
            // the reference has no check here and then goes on without an end
            if error.is_nan() { return Err(Error::Lost(here.t.value())); }
            if error < 1.0 { break (h, slopes, y, error); }
            next = control.limit(h * growth(error), forward, false)?;
        };
        let t = here.t + h;
        let slope = match weights.last { Some(k) => slopes[k].clone(), None => { left.take(1)?; problem.slope(t, &y)? } };
        let to = Rc::new(Point { t, y, slope });
        let part = Stretch { whole: Rc::new(Whole { start: here.clone(), end: to.clone(), slopes, dense: dense.clone() }), from: here.clone(), to: to.clone() };
        let ends = [&here, &to].map(|p| (Seconds(p.t), p.clone()));
        let mut search = Search { part, problem: &mut *problem, forward, new: None, failed: None };
        let started = if begun { Ok(()) } else { events.iter_mut().enumerate().try_for_each(|(i, e)| e.begin(i, &ends[0], &mut search)) };
        begun = true;
        if started.is_ok() { search.problem.stepped(&search.part)?; }
        let [from, end_of_step] = ends;
        let gone = started.and_then(|()| walk(&mut events, from, end_of_step, &mut search, &mut Vec::new()));
        let Search { part, new, failed, .. } = search;
        if let Some(why) = failed { return Err(why); }
        match gone.map_err(|Lost(at)| Error::Search(at.0.value()))? {
            Some((Action::Stop, (_, stop))) => {
                problem.step(&part.part(part.from.clone(), stop.clone()), forward, true)?;
                return Ok(stop);
            }
            Some((_, (_, at))) => {
                let (t, y) = new.unwrap_or_else(|| (at.t, at.y.clone()));
                method.check(t, &y)?;
                left.take(1)?;
                let slope = problem.slope(t, &y)?;
                here = Rc::new(Point { t, y, slope });
                problem.restart(&here, (end - here.t).value() >= 0.0)?;
            }
            None => {
                let size = end.value().abs();
                let last = (to.t - end).value().abs() < size.next_up() - size;
                problem.step(&part, forward, last)?;
                if last { return Ok(to); }
                here = to;
            }
        }
        match method {
            Method::DormandPrince853(control) => {
                let scaled = h * growth(error);
                next = control.limit(scaled, forward, past_end(here.t + scaled))?;
                if past_end(here.t + next) { next = end - here.t; }
            }
            // also the length of a step that was cut
            Method::RungeKutta4(_) => next = h,
        }
    }
}

/// The slopes at all stages.
fn stages<T: Scalar>(problem: &mut impl Problem<T>, weights: &Weights, here: &Point<T>, h: T) -> Result<Vec<Vec<T>>, Error> {
    let mut slopes = vec![here.slope.clone()];
    for (row, c) in weights.a.iter().zip(&weights.c) {
        slopes.push(problem.slope(here.t + h * *c, &after(&here.y, &slopes, row, h))?);
    }
    Ok(slopes)
}

fn after<T: Scalar>(y: &[T], slopes: &[Vec<T>], weights: &[f64], h: T) -> Vec<T> {
    y.iter().enumerate().map(|(i, y)| *y + h * slopes[1..].iter().zip(&weights[1..]).fold(slopes[0][i] * weights[0], |sum, (k, w)| sum + k[i] * *w)).collect()
}

fn estimate<T: Scalar>(control: &Control, slopes: &[Vec<T>], before: &[T], after: &[T], h: T) -> f64 {
    let (mut e1, mut e2) = (0.0, 0.0);
    let sum = |e: &[(usize, f64); 8], i: usize| e[1..].iter().fold(e[0].1 * slopes[0][i].value(), |a, &(s, w)| a + w * slopes[s][i].value());
    for i in 0..control.absolute.len() {
        let tolerance = control.tolerance(i, crate::math::fast::max(before[i].value().abs(), after[i].value().abs()));
        let (a, b) = (sum(&E1, i) / tolerance, sum(&E2, i) / tolerance);
        e1 += a * a;
        e2 += b * b;
    }
    let den = e1 + 0.01 * e2;
    h.value().abs() * e1 / (control.absolute.len() as f64 * if den <= 0.0 { 1.0 } else { den }).sqrt()
}

/// The size of the first step, from values alone.
fn first_step<T: Scalar>(problem: &mut impl Problem<T>, control: &Control, start: &Point<T>, forward: bool, left: &mut Left) -> Result<f64, Error> {
    let sign = if forward { 1.0 } else { -1.0 };
    if let Some(first) = control.first.filter(|h| *h >= control.min && *h <= control.max && *h > 0.0) { return Ok(sign * first); }
    let n = control.absolute.len();
    let scale: Vec<f64> = (0..n).map(|i| (scalar_abs(start.y[i]) * control.relative[i] + control.absolute[i]).value()).collect();
    let (mut size, mut speed) = (0.0, 0.0);
    for i in 0..n {
        let (a, b) = (start.y[i].value() / scale[i], start.slope[i].value() / scale[i]);
        size += a * a;
        speed += b * b;
    }
    let mut h = if size < 1.0e-10 || speed < 1.0e-10 { 1.0e-6 } else { 0.01 * (size / speed).sqrt() };
    if h > control.max { h = control.max; }
    h *= sign;
    let y: Vec<T> = start.y.iter().zip(&start.slope).map(|(y, k)| *y + *k * h).collect();
    control.check(start.t + h, &y)?;
    left.take(1)?;
    let slope = problem.slope(start.t + h, &y)?;
    let mut bend = 0.0;
    for i in 0..n { let r = (slope[i].value() - start.slope[i].value()) / scale[i]; bend += r * r; }
    let largest = crate::math::fast::max(speed.sqrt(), bend.sqrt() / h);
    let other = if largest < 1.0e-15 { crate::math::fast::max(1.0e-6, 0.001 * h.abs()) } else { pow(0.01 / largest, 1.0 / 8.0) };
    h = crate::math::fast::max(crate::math::fast::min(100.0 * h.abs(), other), 1.0e-12 * start.t.value().abs());
    if h < control.min { h = control.min; }
    if h > control.max { h = control.max; }
    Ok(sign * h)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_next_time_backward() { assert_eq!([true, false].map(|forward| Seconds(8.0).next(forward).0), [8f64.next_up(), 8.0 - (8f64.next_up() - 8.0)]); }

    #[test]
    fn a_step_without_length_has_the_time_of_its_end() {
        let at = |t: f64| Seconds(t);
        assert!(at(1.0).serves(at(1.0f64.next_up())) && !at(1.0).serves(at(1.0f64.next_up().next_up())));
    }

    /// A step that is just as long as allowed stays as it is, with its derivatives.
    #[test]
    fn the_longest_step_keeps_its_derivatives() {
        use crate::math::scalar::Derivative1;
        let control = Control { min: 1.0, max: 10.0, absolute: Vec::new(), relative: Vec::new(), first: None };
        for (h, limited) in [(10.0, (10.0, 3.0)), (10.5, (10.0, 0.0)), (-10.0, (-10.0, 3.0)), (-10.5, (-10.0, 0.0)), (1.0, (1.0, 3.0)), (0.5, (1.0, 0.0))] {
            let found = control.limit(Derivative1 { v: h, d: 3.0 }, true, true).unwrap();
            assert_eq!((found.v, found.d), limited, "{h}");
        }
    }
}
