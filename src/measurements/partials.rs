//! Measurements with their derivatives with respect to the state of the satellite. Their values are rounded differently from those
//! without derivatives, as in Orekit.
use super::ellipse::Ellipse;
use super::passage::Passage;
use super::{ahead, faster, handed_on, has_other_forces, oneway, ulp, ByNumber, Clock, Found, Kind, Observer, Satellite, C, PER_C};
use crate::clocks::{Offset, Reading, Term, When};
use crate::frames::dual::Timed;
use crate::frames::{Earth, EarthShift, Spin};
use crate::geodetic;
use crate::lof::{from_axes, Axis, Number};
use crate::math::fast::normalize_angle;
use crate::math::gradient::{Gradient, Real, Triple};
use crate::math::quaternion::{apply, compose, revert, turned};
use crate::math::{Rotation, Vector3};
use crate::time::Epoch;
use std::array::from_fn;
use std::cell::RefCell;

/// Derivatives with respect to one state.
pub(super) type G = Gradient<6>;
pub(super) type V<const N: usize> = Triple<Gradient<N>>;

pub(super) fn number<const N: usize>(v: f64) -> Gradient<N> { Gradient { v, d: [0.0; N] } }
pub(super) fn quaternion<const N: usize>(q: Rotation) -> [Gradient<N>; 4] { [q.q0, q.q1, q.q2, q.q3].map(number) }

impl<const N: usize> Gradient<N> {
    /// With zeros behind.
    pub(crate) fn wider<const M: usize>(self) -> Gradient<M> { Gradient { v: self.v, d: from_fn(|i| if i < N { self.d[i] } else { 0.0 }) } }

    /// The value followed by the derivatives; `M` is one more than `N`.
    pub(crate) fn row<const M: usize>(self) -> [f64; M] {
        const { assert!(M == N + 1) };
        from_fn(|i| if i == 0 { self.v } else { self.d[i - 1] })
    }
}

/// Which numbers besides the states are variables: those whose bit is set, the lowest being variable number `first`. The others are known.
/// With `columns`, these tell which variables there are.
#[derive(Clone, Copy)]
pub(super) struct Unknowns<'a> { first: usize, chosen: u32, columns: Option<&'a Columns> }

impl<'a> Unknowns<'a> {
    pub const NONE: Self = Self { first: 0, chosen: 0, columns: None };
    pub fn bits(first: usize, chosen: u32) -> Self { Self { first, chosen, columns: None } }
    pub fn columns(first: usize, columns: &'a Columns) -> Self { Self { first, chosen: chosen(&columns.found), columns: Some(columns) } }

    pub fn has(self, i: usize) -> bool { self.chosen >> i & 1 != 0 }
    pub fn number<const N: usize>(self, i: usize, v: f64) -> Gradient<N> {
        if !self.has(i) { return number(v); }
        Gradient::variable(self.first + self.columns.map_or(i, |c| c.slot(i).unwrap_or(c.spare)), v)
    }
    /// Adds something to the derivative by a parameter, if it is a variable.
    pub fn add<const N: usize>(self, i: usize, row: &mut Gradient<N>, change: f64) { if self.has(i) { row.d[self.first + self.columns.map_or(i, |c| c.slot(i).unwrap_or(c.spare))] += change; } }
    fn three<const N: usize>(self, i: usize, v: [f64; 3]) -> [Gradient<N>; 3] { from_fn(|k| self.number(i + k, v[k])) }
    pub fn clock<'c, const N: usize>(self, i: usize, clock: &Clock<'c>) -> Running<'c, N> where 'a: 'c {
        match *clock {
            Clock::Terms(c) => Running::Terms { reference: c.reference, terms: self.three(i, c.terms) },
            Clock::Model(model, others) => Running::Model { model, others, unknowns: self },
        }
    }
}

/// Those of the [`PARAMETERS`] that are to be found, as bits.
pub(crate) fn chosen(found: &Found) -> u32 { found.iter().enumerate().fold(0, |bits, (i, f)| bits | u32::from(f.is_some()) << i) }

/// Which variable each number is that is to be found, where the clocks have more of them than there are among the [`PARAMETERS`], or have some in common.
pub(super) struct Columns {
    /// The number of each variable.
    numbers: Vec<usize>,
    pub found: Found,
    /// The variable of all numbers that are not needed.
    spare: usize,
    /// Numbers without a variable that were needed.
    missed: RefCell<Vec<usize>>,
}

impl Columns {
    fn of(&self, number: usize) -> Option<usize> {
        let at = self.numbers.iter().position(|&n| n == number);
        if at.is_none() { self.missed.borrow_mut().push(number); }
        at
    }

    fn slot(&self, i: usize) -> Option<usize> { self.of(self.found[i]?) }

    /// Finds something with variables for `numbers`, of which there may be more than `count` as long as no more are needed.
    /// Orekit has them in some order, which decides about the last bit of the sum of the derivatives that ends the iterations; those that do not matter change nothing there.
    pub fn with<T>(numbers: &[usize], found: Found, count: usize, f: impl Fn(&Self) -> Option<T>) -> Option<(T, Self)> {
        let all = numbers.len() <= count;
        let start = if all { numbers.to_vec() } else { numbers.iter().copied().filter(|&n| found.contains(&Some(n))).collect() };
        let mut columns = Self { numbers: start, found, spare: count - 1, missed: RefCell::default() };
        loop {
            if !all && columns.numbers.len() >= count { return None; }
            let result = f(&columns);
            let missed = columns.missed.take();
            if missed.is_empty() { return Some((result?, columns)); }
            // one that is not among them would be missed again and again
            if !missed.iter().all(|n| numbers.contains(n)) { return None; }
            columns.numbers = numbers.iter().copied().filter(|n| columns.numbers.contains(n) || missed.contains(n)).collect();
        }
    }

    /// The derivatives of a `row` with those by the [`PARAMETERS`] in their order from number `first` on, where the variables are.
    pub fn slots<const N: usize, const M: usize>(&self, first: usize, row: Gradient<N>) -> Gradient<M> {
        let at = |i: usize| self.found[i].and_then(|n| self.numbers.iter().position(|&m| m == n)).map_or(0.0, |k| row.d[first + k]);
        Gradient { v: row.v, d: from_fn(|j| if j < first { row.d[j] } else { at(j - first) }) }
    }

    /// The same by the `numbers` of clock models.
    pub fn by_number<const N: usize>(&self, first: usize, rows: [Gradient<N>; 2], numbers: &[usize]) -> ByNumber {
        numbers.iter().map(|&n| (n, rows.map(|r| self.numbers.iter().position(|&m| m == n).map_or(0.0, |k| r.d[first + k])))).collect()
    }
}

/// Leaves only the last one of the same `numbers`, or the first one.
pub(super) fn distinct(numbers: Vec<usize>, last: bool) -> Vec<usize> {
    let mut all: Vec<usize> = Vec::with_capacity(numbers.len());
    let mut add = |n: usize| if !all.contains(&n) { all.push(n); };
    if last { numbers.into_iter().rev().for_each(&mut add); all.reverse(); } else { numbers.into_iter().for_each(&mut add); }
    all
}

/// The numbers of the terms of a clock that are to be found, of which the first is that one of the [`PARAMETERS`] unless it is a model.
pub(super) fn terms(clock: &Clock, first: usize, found: &Found) -> Vec<usize> {
    if let Clock::Terms(_) = clock { found[first..first + 3].iter().copied().flatten().collect() } else { clock.variables() }
}

/// A clock whose terms may be variables.
#[derive(Clone, Copy)]
pub(super) enum Running<'a, const N: usize> { Terms { reference: Epoch, terms: [Gradient<N>; 3] }, Model { model: &'a Reading, others: &'a [f64], unknowns: Unknowns<'a> } }

impl<const N: usize> Running<'_, N> {
    /// None where a model has no offset, or no derivatives of it.
    pub fn offset(&self, date: Moment<N>) -> Option<Gradient<N>> {
        match self { Self::Terms { reference, terms } => Some(ahead(*terms, date.since(Moment::still(*reference)))), Self::Model { .. } => self.modelled(date).map(|o| o.bias) }
    }

    pub fn rate(&self, date: Moment<N>) -> Option<Gradient<N>> {
        match self { Self::Terms { reference, terms } => Some(faster(*terms, date.since(Moment::still(*reference)))), Self::Model { .. } => self.modelled(date).map(|o| o.rate) }
    }

    fn modelled(&self, date: Moment<N>) -> Option<Offset<Gradient<N>>> {
        let Self::Model { model, others, unknowns } = self else { return None };
        let variable = |t: &Term| {
            let value = t.now(others);
            match (t.variable(), unknowns.columns) { (Some(n), Some(c)) => Gradient::variable(unknowns.first + c.of(n).unwrap_or(c.spare), value), _ => number(value) }
        };
        model.clock.offset_with_derivatives(&When { date: date.date, shift: date.shift }, &variable)
    }
}

/// A date that depends on the state: `shift` holds the derivatives (s) and has no value.
#[derive(Clone, Copy)]
pub(super) struct Moment<const N: usize> { pub date: Epoch, pub shift: Gradient<N> }

impl<const N: usize> Moment<N> {
    /// One that does not depend on the state.
    pub fn still(date: Epoch) -> Self { Self { date, shift: Gradient::ZERO } }
    /// The same without the derivatives.
    pub fn fixed(self) -> Self { Self::still(self.date) }
    pub fn later(self, dt: Gradient<N>) -> Self { Self { date: self.date.shifted(dt.v), shift: self.shift + Gradient { v: 0.0, ..dt } } }
    pub fn since(self, b: Self) -> Gradient<N> { self.shift - b.shift + self.date.since(b.date) }
}

pub(super) fn value<const N: usize>(v: V<N>) -> Vector3 { let [x, y, z] = v.0; Vector3::new(x.v, y.v, z.v) }

/// Position, velocity and acceleration, at a date.
#[derive(Clone, Copy)]
pub(super) struct Orbit<const N: usize> { pub date: Moment<N>, pub p: V<N>, pub v: V<N>, a: V<N>, mu: f64,
    /// See [`Satellite::elements`].
    elements: Option<Ellipse<N>>,
    /// The acceleration by other forces, if that is known already.
    extra: Option<V<N>> }

impl<const N: usize> Orbit<N> {
    /// The variables are position and velocity, from number `first`.
    pub fn of(s: &Satellite, first: usize) -> Self {
        let (p, v) = (V::variables(first, s.position), V::variables(first + 3, s.velocity));
        let orbit = Self { date: Moment::still(s.date), p, v, a: s.acceleration.into(), mu: s.mu, elements: None, extra: None };
        if s.elements.is_none() { return orbit; }
        if !has_other_forces(s.position, s.acceleration, s.mu) { return Self { elements: Some(Ellipse::new(p, v, s.mu)), ..orbit }; }
        // not a number if Kepler's equation cannot be solved, which stops all that uses it
        let forced = Ellipse::converted(p, v, orbit.a, s.mu);
        let extra = forced.and_then(|e| e.extra()).flatten();
        Self { elements: Some(forced.unwrap_or(Ellipse::new(p.scale(number(f64::NAN)), v, s.mu))), extra, ..orbit }
    }
    /// With the central attraction in the acceleration, also if none is given.
    pub fn whole(s: &Satellite, first: usize) -> Self { Self::of(&Satellite { acceleration: s.whole_acceleration(), ..*s }, first) }
    pub fn fixed(s: &Satellite) -> Self { Self { p: s.position.into(), v: s.velocity.into(), ..Self::whole(s, 0) } }
    pub fn shifted(self, dt: Gradient<N>) -> Option<Self> {
        let date = self.date.later(dt);
        if self.mu == 0.0 { return Some(self.straight(dt)); }
        if let Some(e) = self.elements { return self.on(if dt == Gradient::ZERO { e.anew() } else { self.moved(e, dt)? }, date); }
        if dt == Gradient::ZERO { return Some(Self { date, ..self }); }
        let mu = number(self.mu);
        let (p, v) = two_body(self.p, self.v, mu, dt)?;
        if !has_other_forces(value(self.p), value(self.a), self.mu) { return Some(Self { date, p, v, a: Triple([Gradient::ZERO; 3]), ..self }); }
        let r = self.p.norm();
        let other = self.a + self.p.scale(mu / (r.square() * r));
        let (q, w) = (other.scale(dt.square() / 2.0) + p, other.scale(dt) + v);
        let r2 = q.norm_sq();
        Some(Self { date, p: q, v: w, a: other + p.scale(-mu / (r2.sqrt() * r2)), ..self })
    }
    /// The same, but moved by its position and velocity whatever the state is given by.
    pub fn by_position(self) -> Self { Self { elements: None, ..self } }
    /// The same, but moved by the central attraction only, if there is one.
    pub fn by_attraction(self) -> Self { if self.mu == 0.0 { self } else { Self { a: Triple([Gradient::ZERO; 3]), ..self } } }
    fn moved(self, e: Ellipse<N>, dt: Gradient<N>) -> Option<Ellipse<N>> { self.pushed(e)?.map_or_else(|| e.shifted(dt), |a| e.pushed(a, dt)) }
    /// The acceleration by other forces.
    fn pushed(self, e: Ellipse<N>) -> Option<Option<V<N>>> { if self.extra.is_some() { Some(self.extra) } else { e.extra() } }
    fn on(self, e: Ellipse<N>, date: Moment<N>) -> Option<Self> {
        let (p, v) = e.given()?;
        Some(Self { date, p, v, elements: Some(e), extra: None, ..self })
    }
    pub fn position(self, at: Moment<N>) -> Option<V<N>> {
        let dt = at.since(self.date);
        if self.mu == 0.0 { return Some(if dt == Gradient::ZERO { self.p } else { self.p + (self.v + self.a.scale(dt / 2.0)).scale(dt) }); }
        let p = match self.elements {
            // as Orekit without the rates there, for which an iteration may never settle
            Some(e) if dt != Gradient::ZERO => match self.pushed(e)? { Some(a) => e.pushed_position(a, dt), None => Some(e.shifted(dt)?.place()?.0) },
            _ => Some(self.shifted(dt)?.p),
        };
        // for a date without derivatives Orekit turns it into the same frame by all operations, which changes signs of zeros
        if at.shift == Gradient::ZERO { p.map(|p| Triple(apply([Gradient::ONE, Gradient::ZERO, Gradient::ZERO, Gradient::ZERO], p.0.map(|x| Gradient::ZERO + x)))) } else { p }
    }
    /// Later with the same acceleration all the way, instead of on an orbit.
    pub fn straight(self, dt: Gradient<N>) -> Self {
        let position = Triple(from_fn(|i| Real::combine3([Gradient::ONE, dt, dt.square() * 0.5], [self.p.0[i], self.v.0[i], self.a.0[i]])));
        Self { date: self.date.later(dt), p: position, v: V::combine([Gradient::ONE, dt], [self.v, self.a]), ..self }
    }
    /// First to the date itself, then on by what depends on the state.
    pub fn at(self, date: Moment<N>) -> Option<Self> {
        let whole = date.date.since_exact(self.date.date);
        let rest = date.since(self.date) - number(whole.to_f64());
        let (first, date) = (number(whole.to_f64()), Moment { date: self.date.date.shifted_exact(whole), ..self.date });
        if self.mu == 0.0 { return Some(Self { date, ..self.straight(rest).straight(first) }); }
        // Orekit does this even for no time at all
        if let Some(e) = self.elements { return Self { elements: Some(self.moved(e, first)?), extra: None, date, ..self }.shifted(rest); }
        Self { date, ..self.shifted(first)? }.shifted(rest)
    }
}

/// Position and velocity of a satellite on elements that other forces change, moved by some `steps` (s) one after the other, with derivatives for the position and velocity at first, and then its position after the first
/// of them alone. Each number has its value and its derivatives, and so has each step. Not numbers if Kepler's equation cannot be solved.
pub fn after_steps(p: Vector3, v: Vector3, a: Vector3, mu: f64, steps: &[[f64; 7]]) -> [[f64; 7]; 9] {
    let start = <crate::orbits::Equinoctial as crate::orbits::Elements>::from_cartesian_orbit(p, v, mu, crate::orbits::Anomaly::True).map(|around|
        Orbit::<6>::of(&Satellite { position: p, velocity: v, acceleration: a, ..Satellite::on(around, Epoch::J2000, mu, super::Clock::PERFECT) }, 0));
    let step = |&[v, ref d @ ..]: &[f64; 7]| Gradient { v, d: *d };
    let there = start.and_then(|start| steps.iter().try_fold(start, |o, s| o.shifted(step(s))));
    let place = start.and_then(|start| start.position(start.date.later(step(steps.first()?))));
    let none = Triple([number(f64::NAN); 3]);
    let rows = [there.map_or(none, |o| o.p), there.map_or(none, |o| o.v), place.unwrap_or(none)];
    from_fn(|i| { let g: Gradient<6> = rows[i / 3].0[i % 3]; from_fn(|j| if j == 0 { g.v } else if g.v.is_nan() { f64::NAN } else { g.d[j - 1] }) })
}

/// See [`crate::orbits::cartesian::shifted`].
fn two_body<const N: usize>(p: V<N>, v: V<N>, mu: Gradient<N>, dt: Gradient<N>) -> Option<(V<N>, V<N>)> {
    let r = p.norm();
    let a = r / (-(r * v.norm_sq() / mu) + 2.0);
    let sigma = p.dot(v) / mu.sqrt();
    let c0 = -(r / a) + 1.0;
    let (size, s, c) = if a.v >= 0.0 {
        let (s, c) = ellipse(sigma / a.sqrt(), c0, (mu / (a * a * a)).sqrt() * dt)?.sin_cos();
        (a, s, c)
    } else {
        let size = -a;
        let (s, c) = hyperbola(sigma / size.sqrt(), c0, (mu / (size * size * size)).sqrt() * dt)?.sinh_cosh();
        (size, s, c)
    };
    let less = -c + 1.0;
    let f = -(a / r * less) + 1.0;
    let g = a * sigma / mu.sqrt() * less + r * (size / mu).sqrt() * s;
    let q = V::combine([f, g], [p, v]);
    let r1 = q.norm();
    let (df, dg) = (-((mu * size).sqrt() / (r1 * r) * s), -(a / r1 * less) + 1.0);
    Some((q, V::combine([df, dg], [p, v])))
}

fn solve<const N: usize>(mut x: Gradient<N>, step: impl Fn(Gradient<N>) -> Gradient<N>) -> Option<Gradient<N>> {
    for _ in 0..50 {
        let d = step(x);
        x = x - d;
        if d.size() <= 1e-10 || d.is_small(x, 1e-13) { return Some(x); }
    }
    None
}

fn ellipse<const N: usize>(s0: Gradient<N>, c0: Gradient<N>, mean: Gradient<N>) -> Option<Gradient<N>> {
    solve(mean, |x| {
        let (s, c) = x.sin_cos();
        (x + s0 * (-c + 1.0) - c0 * s - mean) / (s0 * s - c0 * c + 1.0)
    })
}

fn hyperbola<const N: usize>(s0: Gradient<N>, c0: Gradient<N>, mean: Gradient<N>) -> Option<Gradient<N>> {
    let start = mean.sinh();
    let start = if start.v.abs() > 1.0e3 { number(1.0e3f64.copysign(mean.v)) } else { start };
    Some(solve(start, |s| {
        let c = (s * s + 1.0).sqrt();
        (s.asinh() + s0 * (-c + 1.0) - c0 * s + mean) / (c.inverse() - s0 * s / c - c0)
    })?.asinh())
}

/// See [`super::delay`].
pub(super) fn delay<const N: usize>(receiver: V<N>, guess: Moment<N>, offset: Gradient<N>, warm: bool, emitter: impl Fn(Moment<N>) -> Option<V<N>>) -> Option<Gradient<N>> {
    settle(receiver, offset, warm, |shift| emitter(guess.later(shift)))
}

/// See [`super::first`].
fn first<const N: usize>(receiver: V<N>, date: Moment<N>, emitter: impl Fn(Moment<N>) -> Option<V<N>>) -> Option<Gradient<N>> {
    let guess = date.later((receiver - emitter(date)?).norm() * -PER_C);
    delay(receiver, guess, date.since(guess), false, emitter)
}

/// See [`super::arrival`].
fn arrival<const N: usize>(emitter: V<N>, date: Moment<N>, receiver: impl Fn(Moment<N>) -> Option<V<N>>) -> Option<Gradient<N>> {
    let guess = date.later((receiver(date)? - emitter).norm() * PER_C);
    settle(emitter, guess.since(date), false, |shift| receiver(guess.later(-shift)))
}

/// See [`super::settle`].
fn settle<const N: usize>(end: V<N>, offset: Gradient<N>, warm: bool, other: impl Fn(Gradient<N>) -> Option<V<N>>) -> Option<Gradient<N>> {
    let (mut delay, mut previous) = (offset, Gradient::ZERO);
    for count in usize::from(warm).. {
        if count != 0 && (count > 10 || (previous - delay).size() <= 2.0 * ulp(delay.v)) { break; }
        previous = delay;
        delay = other(offset - delay)?.distance(end) * PER_C;
    }
    Some(delay)
}

/// See [`super::Signal`].
#[derive(Clone, Copy)]
pub(super) struct Signal<const N: usize> { pub orbit: Orbit<N>, pub date: Moment<N>, pub receiver: V<N> }

impl<const N: usize> Signal<N> {
    fn from(&self, guess: Moment<N>, warm: bool) -> Option<Gradient<N>> { delay(self.receiver, guess, self.date.since(guess), warm, |d| self.orbit.position(d)) }

    pub fn first(&self) -> Option<Gradient<N>> { first(self.receiver, self.date, |d| self.orbit.position(d)) }

    pub fn return_trip(&self, back: Moment<N>, start: Option<Moment<N>>, station: impl Fn(Moment<N>) -> Option<V<N>>) -> Option<[Gradient<N>; 2]> {
        let second = self.from(back, false)?;
        let relay = self.date.later(-second);
        let guess = start.unwrap_or(relay);
        Some([delay(self.orbit.position(relay)?, guess, relay.since(guess), false, station)?, second])
    }

    /// See [`super::Signal::turn_around`]; `orbit` has the central attraction in its acceleration.
    fn turn_around(&self, orbit: Orbit<N>, station: impl Fn(Moment<N>) -> Option<V<N>>, second: impl Fn(Moment<N>) -> Option<V<N>>) -> Option<[Gradient<N>; 4]> {
        let down = self.from(orbit.date, false)?;
        let dt = -down + number(self.date.date.since(orbit.date.date));
        let back = orbit.straight(dt);
        let up = first(back.p, back.date, &second)?;
        let turn = self.date.later(-(down + up));
        let out = Signal { date: turn, receiver: second(turn)?, ..*self }.from(back.date, false)?;
        let there = orbit.straight(dt - up - out);
        Some([down, up, out, first(there.p, there.date, station)?])
    }

    /// See [`super::Signal::passing`].
    fn passing(&self, second: impl Fn(Moment<N>) -> Option<V<N>>) -> Option<[Gradient<N>; 2]> {
        let time = self.first()?;
        let sent = self.date.later(-time);
        Some([time, arrival(self.orbit.position(sent)?, sent, second)?])
    }

    fn sight(&self, guess: Moment<N>) -> Option<V<N>> { Some(self.orbit.position(self.date.later(-self.from(guess, true)?))? - self.receiver) }
}

/// A rotation with its rate.
#[derive(Clone, Copy)]
struct Turn<const N: usize> { rotation: [Gradient<N>; 4], rate: V<N> }

impl<const N: usize> Turn<N> {
    /// About one of the axes, by an angle.
    fn about(axis: usize, angle: Gradient<N>, rate: Gradient<N>) -> Self {
        let (s, c) = (angle * 0.5).sin_cos();
        // the length of the axis and its zeros count for the signs of zeros
        let s = s / Gradient::ONE;
        let [x, y, z] = from_fn(|k| s * if k == axis { Gradient::ONE } else { Gradient::ZERO });
        Self { rotation: [c, x, y, z], rate: Triple(from_fn(|k| if k == axis { rate } else { Gradient::ZERO })) }
    }
    fn then(self, next: Self) -> Self {
        Self { rotation: compose(next.rotation, self.rotation), rate: next.rate + Triple(apply(next.rotation, self.rate.0)) }
    }
    fn inverse(self) -> Self {
        let back = revert(self.rotation);
        Self { rotation: back, rate: Triple(apply(back, self.rate.0.map(|x| -x))) }
    }
}

/// See [`EarthShift`]; its numbers may be variables.
struct Shift<const N: usize> { dates: [Epoch; 3], values: [Gradient<N>; EarthShift::COUNT] }

impl<const N: usize> Shift<N> {
    /// From the known frame of the Earth to the real one.
    fn at(&self, date: Moment<N>) -> Turn<N> {
        let angle = |k: usize| date.since(Moment::still(self.dates[k])) * self.values[2 * k + 1] + self.values[2 * k];
        Turn::about(2, angle(0), self.values[1]).then(Turn::about(1, -angle(1), -self.values[3]).then(Turn::about(0, -angle(2), -self.values[5])))
    }
}

/// A station whose clock and offset may be variables. `origin` is where it is if nothing moves it, and `shift` how the Earth is turned for a station that looks at that.
pub(super) struct Place<'a, const N: usize> { observer: &'a Observer<'a>, earth: &'a Earth, origin: V<N>, clock: Running<'a, N>, shift: Option<Shift<N>> }

/// Rotation from GCRF to the Earth-fixed frame.
fn to_itrf<const N: usize>(earth: &Earth, date: Moment<N>) -> [Gradient<N>; 4] {
    let spin = earth.gcrf_to_itrf(date.date, None);
    turned(quaternion(spin.rotation), V::from(spin.rate).0, date.shift)
}

/// The same and its opposite. Orekit has no derivatives of a change of frame where the date has none, and else composes it with none, which matters for the signs of zeros.
fn to_itrf_and_back<const N: usize>(earth: &Earth, date: Moment<N>) -> [[Gradient<N>; 4]; 2] {
    let (there, one) = (to_itrf(earth, date), quaternion(Rotation::IDENTITY));
    if date.shift == Gradient::ZERO { [there, revert(there)].map(|q| q.map(|x| number(x.v))) } else { [compose(there, one), compose(one, revert(there))] }
}

impl<'a, const N: usize> Place<'a, N> {
    /// The first of its variables has number `i`: three of the clock, then the offsets. Those of the shift of the Earth may be anywhere, or none.
    pub fn new(observer: &'a Observer<'a>, earth: &'a Earth, unknowns: Unknowns<'a>, i: usize, shift: Option<[usize; EarthShift::COUNT]>) -> Self {
        let variable = shift.filter(|s| s.iter().any(|&k| unknowns.has(k)));
        // Orekit turns the Earth for these stations also if it is not turned at all, which matters for the signs of zeros
        let shift = observer.moves.is_some().then(|| {
            let known = observer.shift.values();
            Shift { dates: observer.shift.dates(), values: from_fn(|k| variable.map_or(number(known[k]), |v| unknowns.number(v[k], known[k]))) }
        });
        let Vector3 { x, y, z } = observer.offset;
        let local = V::from(observer.center()) + Triple(unknowns.three(i + 3, [x, y, z]));
        Self { observer, earth, origin: Triple(apply(revert(quaternion(observer.base.rotation)), local.0)), clock: unknowns.clock(i, &observer.clock), shift }
    }

    /// Without variables.
    pub fn known(observer: &'a Observer<'a>, earth: &'a Earth) -> Self { Self::new(observer, earth, Unknowns::NONE, 0, None) }

    fn at(&self, date: Moment<N>) -> Option<V<N>> { Some(self.moving(date).0) }

    /// Where it is on the Earth at a date. Orekit has no derivatives of what moves it.
    fn origin(&self, date: Epoch) -> V<N> {
        if self.observer.moves.is_none() { return self.origin; }
        let [x, y, z] = self.origin.0;
        self.origin + V::from(self.observer.moved(self.earth, date, Vector3::new(x.v, y.v, z.v)))
    }

    /// Position and velocity in GCRF.
    pub fn moving(&self, date: Moment<N>) -> (V<N>, V<N>) {
        self.turning(self.origin(date.date), self.earth.gcrf_to_itrf(date.date, None).inverse(), date)
    }

    /// The same in the frame that `axes` leads to from GCRF.
    pub fn moving_seen_from(&self, date: Epoch, axes: Rotation) -> (V<N>, V<N>) {
        self.turning(self.origin(date), self.earth.gcrf_to_itrf(date, None).inverse().then(&Spin { rotation: axes, rate: Vector3::ZERO }), Moment::still(date))
    }

    fn turning(&self, origin: V<N>, spin: Spin, date: Moment<N>) -> (V<N>, V<N>) {
        let rate = V::from(spin.rate);
        let back = self.known_from(Turn { rotation: turned(quaternion(spin.rotation), rate.0, date.shift), rate }, date);
        // Orekit adds the place of the center, which is zero, and turns the velocity on the Earth, which is zero too: both can change the signs of zeros
        let none = Triple([Gradient::ZERO; 3]);
        let p = Triple(apply(back.rotation, (origin + none).0));
        (p, Triple(apply(back.rotation, none.0)) - back.rate.cross(p))
    }

    /// The change from the real frame of the Earth, given that from the known one.
    fn known_from(&self, known: Turn<N>, date: Moment<N>) -> Turn<N> { self.shift.as_ref().map_or(known, |s| s.at(date).inverse().then(known)) }

    /// The same, but the position is that of [`Self::in_own_frame`].
    pub fn moving_in_own_frame(&self, date: Moment<N>) -> (V<N>, V<N>) {
        let (p, back) = (self.in_own_frame(date), self.earth.gcrf_to_itrf(date.date, None).inverse());
        (p, Triple([Gradient::ZERO; 3]) - self.known_from(Turn { rotation: quaternion(back.rotation), rate: V::from(back.rate) }, date).rate.cross(p))
    }

    /// The position again, but by way of the frame of the station at its latitude, longitude and altitude, which is rounded differently.
    fn in_own_frame(&self, date: Moment<N>) -> V<N> {
        let (ellipsoid, origin) = (&self.observer.ellipsoid, self.origin(date.date).0);
        let place = geodetic::normalized(geodetic::coordinates(ellipsoid, origin));
        let ((sp, cp), (sl, cl)) = (place[0].sin_cos(), place[1].sin_cos());
        let (east, zenith) = (Axis([-sl, cl, Gradient::ZERO]), Axis([cl * cp, sl * cp, sp]));
        let south = east.cross(zenith).normalize();
        let axes = from_axes([east.normalize().0, south.opposite().0, south.cross(east).normalize().0]);
        let origin = if self.observer.moves.is_none() { geodetic::position(ellipsoid, place) } else { origin };
        let back = self.known_from(Turn { rotation: to_itrf_and_back(self.earth, date)[1], rate: Triple([Gradient::ZERO; 3]) }, date).rotation;
        Triple(apply(compose(back, revert(axes)), apply(axes, origin)))
    }
}

/// The same as [`super::measure`], each number followed by its derivatives with respect to the position and velocity of the satellite.
pub fn measure_with_derivatives(kind: Kind, earth: &Earth, observer: &Observer, satellite: &Satellite, date: Epoch) -> Option<[[f64; 7]; 2]> {
    Some(estimate(kind, earth, observer, satellite, date, 0)?.0.map(G::row))
}

/// How many numbers besides the state a measurement may depend on: three terms of the clock of the satellite; three of the clock of the station and its offset to the
/// east, to the north and up; the same six of the second station; the ambiguity; for the station, how far the prime meridian is turned and at what rate, and the same for the pole in x and
/// in y; these six for the second station. Orekit names the last ones alike for all stations. So if one of them is chosen for one station, its derivative is that for the change of both.
pub const PARAMETERS: usize = 28;
/// Which of them is the ambiguity.
pub const AMBIGUITY: usize = 15;
/// How many there are without the last ones.
pub(super) const WITHOUT_SHIFT: usize = 16;

/// The same with derivatives also for those of the [`PARAMETERS`] whose bits are set in `chosen`, the lowest first; the others stay zero.
pub fn measure_with_parameters(kind: Kind, earth: &Earth, observer: &Observer, satellite: &Satellite, date: Epoch, chosen: u32) -> Option<[[f64; 7 + PARAMETERS]; 2]> {
    if chosen >> WITHOUT_SHIFT == 0 { return Some(estimate::<{ 6 + WITHOUT_SHIFT }>(kind, earth, observer, satellite, date, chosen)?.0.map(|r| r.wider::<{ 6 + PARAMETERS }>().row())); }
    Some(estimate::<{ 6 + PARAMETERS }>(kind, earth, observer, satellite, date, chosen)?.0.map(Gradient::row))
}

/// Which variables are which of the [`PARAMETERS`] while a measurement is computed: the first ones of both stations, those of the shift of the Earth, and the ambiguity.
#[derive(Clone, Copy)]
struct Order { stations: [usize; 2], shift: Option<[usize; EarthShift::COUNT]>, ambiguity: usize }

/// The same, with where the signal was.
pub(crate) fn estimate<const N: usize>(kind: Kind, earth: &Earth, observer: &Observer, satellite: &Satellite, date: Epoch, chosen: u32) -> Option<([Gradient<N>; 2], Passage)> {
    // Orekit has the emitter before the receiver, and the order of the derivatives decides about the last bit of their sum, which ends the iterations
    let emitter_first = N > 6 && matches!(kind, Kind::BistaticRange { .. } | Kind::BistaticRangeRate { .. });
    if N == 6 + PARAMETERS { return with_shift(kind, earth, observer, satellite, date, chosen, emitter_first); }
    let (mut rows, passage) = if !emitter_first {
        in_order(kind, earth, observer, satellite, date, Unknowns::bits(6, chosen), Order { stations: [3, 9], shift: None, ambiguity: 15 })?
    } else {
        let swapped = chosen & 0x8007 | chosen >> 6 & 0x1f8 | (chosen & 0x1f8) << 6;
        let (mut rows, passage) = in_order(kind, earth, observer, satellite, date, Unknowns::bits(6, swapped), Order { stations: [9, 3], shift: None, ambiguity: 15 })?;
        for row in &mut rows { row.d[9..21].rotate_left(6); }
        (rows, passage)
    };
    for row in &mut rows { for j in 6..N { if chosen >> (j - 6) & 1 == 0 { row.d[j] = 0.0; } } }
    Some((rows, passage))
}

/// The same with all parameters, of which Orekit has those of the shift right after the others of each station.
fn with_shift<const N: usize>(kind: Kind, earth: &Earth, observer: &Observer, satellite: &Satellite, date: Epoch, chosen: u32, emitter_first: bool) -> Option<([Gradient<N>; 2], Passage)> {
    let [own, other] = if emitter_first { [15, 3] } else { [3, 15] };
    let place = |i: usize| match i { 0..3 => i, 3..9 => own + i - 3, 9..15 => other + i - 9, 15 => 27, 16..22 => own + 6 + i - 16, _ => other + 6 + i - 22 };
    // a station of the other class knows no shift
    let known = |o: &Observer, bits: u32| if o.moves.is_some() { 0 } else { bits };
    let chosen = chosen & !known(observer, 0x3f << 16) & !kind.second().map_or(0x3f << 22, |o| known(o, 0x3f << 22));
    let moved = (0..PARAMETERS).filter(|&i| chosen >> i & 1 != 0).fold(0, |bits, i| bits | 1 << place(i));
    // both stations have the same variable, that of the first one that it is chosen for
    let shift = from_fn(|k| if moved >> (9 + k) & 1 != 0 { 9 + k } else { 21 + k });
    let (rows, passage) = in_order(kind, earth, observer, satellite, date, Unknowns::bits(6, moved), Order { stations: [own, other], shift: Some(shift), ambiguity: 27 })?;
    let column = |i: usize| if i < WITHOUT_SHIFT { place(i) } else { shift[(i - WITHOUT_SHIFT) % EarthShift::COUNT] };
    let given = |row: Gradient<N>| Gradient { v: row.v, d: from_fn(|j| if j < 6 { row.d[j] } else if chosen >> (j - 6) & 1 == 0 { 0.0 } else { row.d[6 + column(j - 6)] }) };
    Some((rows.map(given), passage))
}

/// The same where clocks are models, whose terms are variables too: the derivatives by the [`PARAMETERS`] that are `found`, and by the numbers of these terms.
pub(super) fn estimate_modelled(kind: Kind, earth: &Earth, observer: &Observer, satellite: &Satellite, date: Epoch, found: &Found) -> Option<([Gradient<{ 6 + PARAMETERS }>; 2], ByNumber, Passage)> {
    // a station of the other class knows no shift, and both have the same variables for it, those of the first one that they are to be found for
    let moves = |o: &Observer| o.moves.is_some();
    let known = [moves(observer), kind.second().is_some_and(moves)];
    let own: Found = from_fn(|i| found[i].filter(|_| match i { 16..22 => known[0], 22.. => known[1], _ => true }));
    let shared: Found = from_fn(|i| if i < WITHOUT_SHIFT { own[i] } else { let k = (i - WITHOUT_SHIFT) % EarthShift::COUNT; own[WITHOUT_SHIFT + k].or(own[WITHOUT_SHIFT + EarthShift::COUNT + k]) });
    let mut numbers = terms(&satellite.clock, 0, &own);
    let mut shifts = Vec::new();
    let mut station = |o: &Observer, first: usize, shift: usize| {
        numbers.extend(terms(&o.clock, first, &own));
        numbers.extend(own[first + 3..first + 6].iter().flatten());
        for (k, _) in own[shift..shift + EarthShift::COUNT].iter().enumerate().filter(|f| f.1.is_some()) {
            if let Some(n) = shared[WITHOUT_SHIFT + k].filter(|n| !shifts.contains(n)) { shifts.push(n); numbers.push(n); }
        }
    };
    let emitter_first = matches!(kind, Kind::BistaticRange { .. } | Kind::BistaticRangeRate { .. });
    if !emitter_first { station(observer, 3, 16); }
    if let Some(second) = kind.second() { station(second, 9, 22); }
    if emitter_first { station(observer, 3, 16); }
    numbers.extend(own[15]);
    let mut modelled = satellite.clock.variables();
    modelled.extend(observer.clock.variables());
    modelled.extend(kind.second().map(|o| o.clock.variables()).unwrap_or_default());
    let order = Order { stations: [3, 9], shift: Some(from_fn(|k| WITHOUT_SHIFT + k)), ambiguity: 15 };
    let ((rows, passage), columns) = Columns::with(&distinct(numbers, true), shared, PARAMETERS, |c| in_order::<{ 6 + PARAMETERS }>(kind, earth, observer, satellite, date, Unknowns::columns(6, c), order))?;
    let by_number = columns.by_number(6, rows, &distinct(modelled, true));
    let given = |row: Gradient<{ 6 + PARAMETERS }>| { let mut all = columns.slots(6, row); for i in 0..PARAMETERS { if own[i].is_none() { all.d[6 + i] = 0.0; } } all };
    Some((rows.map(given), by_number, passage))
}

fn in_order<const N: usize>(kind: Kind, earth: &Earth, observer: &Observer, satellite: &Satellite, date: Epoch, unknowns: Unknowns, order: Order) -> Option<([Gradient<N>; 2], Passage)> {
    let [own, other] = order.stations;
    let place = |o, i| Place::new(o, earth, unknowns, i, order.shift);
    let (station, clock) = (place(observer, own), unknowns.clock(0, &satellite.clock));
    let measured = Moment::still(date);
    // the sender of a signal has a clock then, but maybe not now, and Orekit does not correct the other one with derivatives (F192 in docs/UPSTREAM-FINDINGS.md)
    let date = if let Kind::OneWay(_) | Kind::TurnAroundRange { .. } = kind { measured } else { measured.later(-station.clock.offset(measured)?) };
    let orbit = Orbit::of(satellite, 0);
    let (receiver, receiver_velocity) = station.moving(date);
    let signal = Signal { orbit, date, receiver };
    let to = |there: Moment<N>| there.date.since(satellite.date);
    let one = |x: Gradient<N>, sent: Moment<N>| Some(([x, Gradient::ZERO], Passage::new(to(sent), [satellite.stamp(sent.date), date.date], true)));
    let relay = |x: Gradient<N>, date: Moment<N>, transit: Moment<N>, up: Gradient<N>| Some(([x, Gradient::ZERO], Passage::new(to(transit), [transit.later(-up).date, satellite.stamp(transit.date), date.date], true)));
    let angles = |a: Gradient<N>, near: f64, b: Gradient<N>, sent: Moment<N>| Some(([a + (normalize_angle(a.v, near) - a.v), b], Passage::new(to(sent), [sent.date, date.date], true)));
    match kind {
        Kind::Range { two_way: false } => {
            let time = signal.first()?;
            let sent = date.later(-time);
            one((station.clock.offset(date.fixed())? - clock.offset(sent.fixed())? + time) * C, sent)
        }
        Kind::Range { two_way: true } => {
            let [up, down] = signal.return_trip(date, None, |d| station.at(d))?;
            relay((up + down) * (C / 2.0), date, date.later(-down), up)
        }
        Kind::RangeRate { two_way: false } => {
            let emission = date.later(-signal.first()?);
            let there = orbit.at(date.later(-signal.from(emission, true)?))?;
            let drift = station.clock.rate(date.fixed())? - clock.rate(Moment::still(satellite.stamp(emission.date)))?;
            one((receiver_velocity - there.v).dot((receiver - there.p).normalize()) + drift * C, emission)
        }
        Kind::RangeRate { two_way: true } => {
            let [up, down] = signal.return_trip(date, None, |d| station.at(d))?;
            let first = date.later(-down);
            let [up, down] = signal.return_trip(first, Some(first.later(-up)), |d| station.at(d))?;
            let transit = date.later(-down);
            let there = orbit.at(transit)?;
            let (q, w) = station.moving(transit.later(-up));
            relay(((receiver - there.p).normalize().dot(receiver_velocity - there.v) + (q - there.p).normalize().dot(w - there.v)) / 2.0, date, first, up)
        }
        Kind::AzimuthElevation { near } => {
            let emission = date.later(-signal.from(date, false)?);
            let [itrf, back] = to_itrf_and_back(earth, date);
            // adding no translation matters for the signs of zeros
            let moved = |p: [Gradient<N>; 3]| p.map(|x| Gradient::ZERO + x);
            let place = geodetic::normalized(geodetic::coordinates(&observer.ellipsoid, apply(itrf, moved(receiver.0))));
            let receiver = Triple(apply(back, moved(geodetic::position(&observer.ellipsoid, place))));
            let sight = Signal { receiver, ..signal }.sight(emission)?.normalize();
            let ((sp, cp), (sl, cl)) = (place[0].sin_cos(), place[1].sin_cos());
            let along = |x: [Gradient<N>; 3]| sight.dot(Triple(apply(back, x)));
            let azimuth = along([-sl, cl, Gradient::ZERO]).atan2(along([-(cl * sp), -(sl * sp), cp]));
            angles(azimuth, near, Real::asin(along([cl * cp, sl * cp, sp]) / sight.norm()), emission)
        }
        Kind::RaDec { near, axes } => {
            // where the date varies, Orekit composes the changes of frame with derivatives, starting from none at both ends, which matters for the signs of zeros
            let (still, one) = (quaternion(axes), quaternion(Rotation::IDENTITY));
            let moving = compose(compose(one, still), one);
            let turn = |m: Moment<N>, v: V<N>| {
                let varies = m.shift.d.iter().any(|&d| d != 0.0);
                if axes == Rotation::IDENTITY && varies { v } else { Triple(apply(if varies { moving } else { still }, v.0)) }
            };
            // Orekit takes the satellite in the other frame here but not the station; the result is an estimate only. Without a central body it forgets that frame (F233 in docs/UPSTREAM-FINDINGS.md)
            let guess = delay(receiver, date, Gradient::ZERO, false, |d| orbit.position(d).map(|p| if orbit.mu == 0.0 { p } else { turn(d, p) }))?;
            let emission = date.later(-guess);
            let sight = turn(date, signal.sight(emission)?.normalize());
            let [x, y, z] = sight.0;
            angles(y.atan2(x), near, Real::asin(z / sight.norm()), emission)
        }
        Kind::TurnAroundRange { second } => {
            let second = place(&second, other);
            let [down, up, out, start] = signal.turn_around(Orbit::whole(satellite, 0), |d| station.at(d), |d| second.at(d))?;
            let passage = Passage::turn_around(satellite, date.date, to(date), [down, up, out, start].map(|t| t.v), true);
            Some(([((down + up) + (out + start)) * (0.5 * C), Gradient::ZERO], passage))
        }
        Kind::BistaticRange { emitter } => {
            let emitter = place(&emitter, other);
            let [up, down] = signal.return_trip(date, None, |d| emitter.at(d))?;
            let date = Moment { date: handed_on(date.date, measured.date), ..date };
            let transit = date.later(-down);
            relay((down + up + station.clock.offset(date.fixed())? - emitter.clock.offset(transit.later(-up).fixed())?) * C, date, transit, up)
        }
        Kind::BistaticRangeRate { emitter } => {
            let emitter = place(&emitter, other);
            let place = |d: Moment<N>| emitter.at(d);
            let [up, down] = signal.return_trip(date, None, place)?;
            let again = Moment { date: handed_on(date.date, measured.date), ..date };
            let (receiver, receiver_velocity) = if again.date == date.date { (receiver, receiver_velocity) } else { station.moving(again) };
            let (date, signal) = (again, Signal { date: again, receiver, ..signal });
            let first = date.later(-down);
            let [up, down] = signal.return_trip(first, Some(first.later(-up)), place)?;
            let transit = date.later(-down);
            let there = orbit.at(transit)?;
            let (q, w) = emitter.moving(transit.later(-up));
            relay((receiver - there.p).normalize().dot(receiver_velocity - there.v) + (q - there.p).normalize().dot(w - there.v), date, first, up)
        }
        Kind::ArrivalTime { second } => {
            let second = place(&second, other);
            let [here, there] = signal.passing(|d| second.at(d))?;
            let sent = date.later(-here);
            one((here + station.clock.offset(sent.fixed())?) - (there + second.clock.offset(sent.fixed())?), sent)
        }
        Kind::ArrivalFrequency { second, frequency } => {
            let second = place(&second, other);
            let [here, there] = signal.passing(|d| second.at(d))?;
            let sent = date.later(-here);
            let orbit = orbit.at(sent)?;
            let rate = |(q, w): (V<N>, V<N>)| (q - orbit.p).normalize().dot(w - orbit.v);
            one((rate((receiver, receiver_velocity)) - rate(second.moving(sent.later(there)))) * (-frequency / C), sent)
        }
        Kind::Phase { wavelength, ambiguity } => {
            let time = Signal { receiver: station.in_own_frame(date), ..signal }.from(orbit.date, false)?;
            let cycles = (time + station.clock.offset(measured)? - clock.offset(orbit.date)?) * (C / wavelength) + unknowns.number(order.ambiguity, ambiguity);
            let step = date.date.since(satellite.date) - time.v;
            Some(([cycles, Gradient::ZERO], Passage::new(step, [satellite.date.shifted(step), date.date], true)))
        }
        Kind::OneWay(kind) => {
            let way = oneway::way_with_derivatives(Orbit::whole(satellite, 0), measured, [clock, station.clock], |d| station.at(d), |d| Some(station.moving(d)))?;
            let dates = way.dates;
            Some(([kind.value(way, unknowns.number(order.ambiguity, kind.ambiguity())), Gradient::ZERO], Passage::new(0.0, dates, true)))
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Values of signals between a satellite and a point that does not move.
    fn values(state: [f64; 6], a: Vector3, date: Epoch) -> [G; 4] {
        let (p, v) = (Vector3::new(state[0], state[1], state[2]), Vector3::new(state[3], state[4], state[5]));
        let orbit = Orbit { date: Moment::still(Epoch::J2000), p: V::variables(0, p), v: V::variables(3, v), a: a.into(), mu: 3.986004415e14, elements: None, extra: None };
        let receiver = V::from(Vector3::new(4e6, 4.9e6, 0.7e6));
        let signal = Signal { orbit, date: Moment::still(date), receiver };
        let [up, down] = signal.return_trip(Moment::still(date), None, |_| Some(receiver)).unwrap();
        let there = orbit.at(Moment::still(date).later(-down)).unwrap();
        let sight = signal.sight(Moment::still(date).later(-down)).unwrap().normalize();
        [(up + down) * C, there.v.dot(sight), sight.0[2], signal.first().unwrap() * C]
    }

    #[test]
    fn derivatives_match_differences() {
        for speed in [1.0, 1.6] {
            let state = [7e6, 0.0, 3e5, 0.0, 5e3 * speed, 5.5e3 * speed];
            for (seconds, a) in [(0.0, Vector3::ZERO), (-900.0, Vector3::ZERO), (2500.0, Vector3::ZERO), (-60.0, Vector3::new(-8.2, 0.03, -0.3))] {
                let date = Epoch::J2000.shifted(seconds);
                let middle = values(state, a, date);
                for i in 0..6 {
                    let h = if i < 3 { 10.0 } else { 0.1 };
                    let [low, high] = [-h, h].map(|h| { let mut s = state; s[i] += h; values(s, a, date) });
                    for k in 0..4 {
                        let slope = (high[k].v - low[k].v) / (2.0 * h);
                        let scale = middle[k].d.iter().skip(i / 3 * 3).take(3).fold(0.0, |m: f64, d| m.max(d.abs()));
                        assert!((slope - middle[k].d[i]).abs() < 1e-5 * scale, "{speed} {seconds} {i} {k}: {slope} {}", middle[k].d[i]);
                    }
                }
            }
        }
    }

    #[test]
    fn numbers_that_are_sought() {
        let mut found: Found = Default::default();
        assert_eq!(chosen(&found), 0);
        (found[0], found[4]) = (Some(7), Some(9));
        assert_eq!(chosen(&found), 0b10001);
        assert_eq!((terms(&Clock::PERFECT, 3, &found), terms(&Clock::PERFECT, 0, &found)), (vec![9], vec![7]));
        found[2] = Some(8);
        assert_eq!(terms(&Clock::PERFECT, 0, &found), [7, 8]);
    }
}
