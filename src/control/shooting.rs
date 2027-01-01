//! Newton's method for the adjoint variables at the start that lead to a wanted state at a fixed time.
use super::{integration, Dynamics, Equations, Method, Model, State};
use crate::lof::Number;
use crate::math::gradient::Gradient;
use crate::math::matrix::dot;
use crate::math::Vector3;
use crate::propagation::dp853::{A, C};
use crate::errors::Hipparchus;
use crate::propagation::{Failure, Steps};
use crate::time::Epoch;
use std::array::from_fn;

/// A wanted position and velocity, and how to look for the way there.
pub struct Shooting {
    pub date: Epoch,
    pub position: Vector3,
    pub velocity: Vector3,
    /// Largest distance (m), difference of velocity (m/s) and adjoint variable of the mass that count as reached.
    pub tolerances: [f64; 3],
    pub max_iterations: u32,
    /// Units in which the adjoint variables are varied, and in which misses of the position and velocity are counted.
    pub scales: [f64; 7],
    pub miss_scales: [f64; 2],
    /// Part of each correction that is made.
    pub factor: f64,
    /// Smallest element to divide by when solving the equations.
    pub singular: f64,
}

/// Result of a search: the states at both ends, with their adjoint variables, whether they are as wanted, and the number of iterations.
#[derive(Clone, Copy, Debug)]
pub struct Shot { pub converged: bool, pub iterations: u32, pub start: State, pub end: State }

impl Shooting {
    /// Starts from the adjoint variables in `state`. The path that is found is optimal if that of the mass is 0 at the end, or if it has none.
    pub fn solve(&self, dynamics: &Dynamics, start: Epoch, state: &State, steps: &Steps<7>) -> Result<Shot, Failure> {
        self.run(dynamics, start, state, steps, &|p, v| self.reached(p, v))
    }

    /// Initial and wanted coordinates are both in the propagation frame.
    pub fn solve_in(&self, equations: &Equations, start: Epoch, state: &State, steps: &Steps<7>) -> Result<Shot, Failure> {
        self.solve_checking(equations, start, state, steps, |p, v| self.reached(p, v))
    }

    /// Supply the Cartesian boundary check on the actual position and velocity. The terminal mass adjoint is tested separately.
    pub fn solve_checking(&self, equations: &Equations, start: Epoch, state: &State, steps: &Steps<7>,
        check: impl Fn(Vector3, Vector3) -> bool) -> Result<Shot, Failure> {
        self.run(equations, start, state, steps, &check)
    }

    fn run(&self, dynamics: &impl Model, start: Epoch, state: &State, steps: &Steps<7>, check: &dyn Fn(Vector3, Vector3) -> bool) -> Result<Shot, Failure> {
        let mut state = *state;
        if dynamics.engine().with_mass() { return self.search::<7, 8>(dynamics, start, state, steps, check); }
        state[13] = 0.0;
        self.search::<6, 7>(dynamics, start, state, steps, check)
    }

    /// `N` is the number of adjoint variables, `M` one more.
    fn search<const N: usize, const M: usize>(&self, dynamics: &impl Model, start: Epoch, state: State, steps: &Steps<7>,
        check: &dyn Fn(Vector3, Vector3) -> bool) -> Result<Shot, Failure> {
        let fly = |state: State, iterations| {
            let path = dynamics.path(start, &state, self.date, steps, &[], |_, _| {})?;
            let y = path.last;
            let converged = check(Vector3::new(y[0], y[1], y[2]), Vector3::new(y[3], y[4], y[5]))
                && (N == 6 || y[13].abs() < self.tolerances[2].abs());
            Ok::<_, Failure>((Shot { converged, iterations, start: state, end: path.last }, path))
        };
        let (mut shot, mut path) = fly(state, 0)?;
        let mut next = state;
        for iteration in 1..self.max_iterations {
            if shot.converged { break; }
            // Orekit adds each number to zero, which leaves no negative zeros
            let current = next.map(|x| 0.0 + x);
            // Orekit differentiates along the steps of the path before, and then follows the path that it started from
            let varied: State<Gradient<N>> = from_fn(|i| {
                let v = Gradient::constant(current[i]);
                if (7..7 + N).contains(&i) { Gradient::variable(i - 7, 0.0) * self.scales[i - 7] + v } else { v }
            });
            let end = Course::<'_, N, _> { dynamics, start }.follow::<M>(varied, &path)?;
            let correction = self.correction(&end)?;
            for (l, c) in next[7..].iter_mut().zip(correction) { *l += c; }
            if next[7].is_nan() { break; }
            // the first one was followed already, but for the sign of a zero
            if iteration == 1 && current.map(f64::to_bits) == state.map(f64::to_bits) { shot.iterations = 1; } else { (shot, path) = fly(current, iteration)?; }
        }
        Ok(shot)
    }

    fn reached(&self, p: Vector3, v: Vector3) -> bool {
        (self.position - p).norm() < self.tolerances[0].abs() && (self.velocity - v).norm() < self.tolerances[1].abs()
    }

    /// Change of the adjoint variables that corrects the end if it depends on them linearly.
    fn correction<const N: usize>(&self, end: &State<Gradient<N>>) -> Result<[f64; N], Failure> {
        let (p, v) = (self.position, self.velocity);
        let wanted = [p.x, p.y, p.z, v.x, v.y, v.z];
        let miss: [Gradient<N>; N] = from_fn(|i| if i == 6 { end[13] } else {
            let unit = 1.0 / self.miss_scales[i / 3];
            let scaled = end[i] * unit;
            Gradient { v: scaled.v - wanted[i] * unit, ..scaled }
        });
        let lu = Lu::new(miss.map(|m| m.d), self.singular).ok_or_else(singular)?;
        let solved = lu.solve(miss.map(|m| [-m.v]));
        Ok(from_fn(|i| solved[i][0] * self.scales[i] * self.factor.abs()))
    }
}

#[cold]
fn singular() -> Failure { Failure::Because(Hipparchus::SingularMatrix.into()) }

/// A path along given steps, with derivatives.
struct Course<'a, const N: usize, D> { dynamics: &'a D, start: Epoch }

impl<const N: usize, D: Model> Course<'_, N, D> {
    fn slope<const K: usize>(&self, t: f64, y: &State<Gradient<K>>) -> State<Gradient<K>> { self.dynamics.varied(self.start.shifted(t), y) }

    fn follow<const M: usize>(&self, mut y: State<Gradient<N>>, path: &super::Path) -> Result<State<Gradient<N>>, Failure> {
        let time = |t: f64| -self.start.since(self.start.shifted(t));
        let mut from = 0.0;
        for &to in &path.ends {
            y = self.step(time(from), time(to), &y);
            for event in path.switches.iter().filter(|e| e.t == to) {
                if let Some(i) = self.switch_at(event.event, &y) { y = self.through_switch::<M>(from, i, &y)?; }
            }
            from = to;
        }
        // numbers that grew beyond all bounds end the search, which gives its last path then
        Ok(y)
    }

    /// One step by the same method as that of the path, whose weights Hipparchus rounds differently with derivatives.
    fn step(&self, t: f64, end: f64, y: &State<Gradient<N>>) -> State<Gradient<N>> {
        const ROUNDED: [(usize, usize, f64); 6] = [(7, 5, 27.592099699446706), (8, 0, 0.4776625364382644), (8, 5, 21.230051448181197),
            (11, 0, 0.05429373411656876), (11, 7, -5.801203960010584), (11, 11, 0.044710615727772594)];
        let h = end - t;
        let method = self.dynamics.method();
        if method != Method::DormandPrince853 {
            return integration::step(method, t, h, y, self.slope(t, y), |t, y| self.slope(t, y)).0;
        }
        let mut k = [[Gradient::ZERO; 14]; 12];
        k[0] = self.slope(t, y);
        for (s, row) in A.iter().enumerate() {
            let weight = |stage: usize, w: f64| ROUNDED.iter().find(|r| (r.0, r.1) == (s, stage)).map_or(w, |r| r.2);
            let next = from_fn(|i| {
                let sum = row[1..].iter().fold(k[0][i] * weight(0, row[0].1), |sum, &(stage, w)| sum + k[stage][i] * weight(stage, w));
                y[i] + sum * h
            });
            if s == 11 { return next; }
            let part = if s == 8 { 0.6000000000000001 } else { C[s] };
            k[s + 1] = self.slope(t + h * part, &next);
        }
        unreachable!("the last row gives the end of the step")
    }

    /// Which of the functions that change sign with the control did so at the end of a step, by its value.
    fn switch_at(&self, event: usize, y: &State<Gradient<N>>) -> Option<usize> {
        let value = self.dynamics.engine().switch(event, &y.map(|y| y.v));
        (0..self.dynamics.engine().switches()).find(|&i| (self.dynamics.engine().switch(i, y).v - value).abs() < 1e-10)
    }

    /// Changes the derivatives where the control changes, since a change of the start also changes when that is. As in Orekit, the slopes are those
    /// at the time `t` at which the step began, whose sign also decides that of the change, and the function is taken a second after the change.
    fn through_switch<const M: usize>(&self, t: f64, switch: usize, y: &State<Gradient<N>>) -> Result<State<Gradient<N>>, Failure> {
        let t = self.start.shifted(t).since(self.start);
        let values = y.map(|y| Gradient::<0>::constant(y.v));
        let slope = self.slope(t, &values).map(|s| s.v);
        let twice = self.dynamics.engine().detection.1 * 2.0;
        let dt = if t > 0.0 { twice } else { -twice };
        let [before, after] = [-dt, dt].map(|dt| self.slope(t, &from_fn(|i| values[i] + Gradient::constant(slope[i] * dt))));
        let second = Gradient::<M> { v: 1.0, d: from_fn(|k| if k == N { 1.0 } else { 0.0 }) };
        let second = if t >= 0.0 { second } else { -second };
        let later: State<Gradient<M>> = from_fn(|i| Gradient { v: y[i].v, d: from_fn(|k| y[i].d.get(k).copied().unwrap_or(0.0)) } + second * slope[i]);
        let mut rows: [[f64; M]; M] = from_fn(|i| from_fn(|j| if i == j { 1.0 } else { 0.0 }));
        let units = rows;
        rows[N] = self.dynamics.engine().switch(switch, &later).d;
        let inverse = Lu::new(rows, 0.0).ok_or_else(singular)?.solve(units);
        Ok(from_fn(|i| {
            let row: [f64; M] = from_fn(|k| y[i].d.get(k).copied().unwrap_or(before[i].v - after[i].v));
            Gradient { v: y[i].v, d: from_fn(|j| dot(&row, &inverse.map(|r| r[j]))) }
        }))
    }
}

/// Decomposition of a matrix with pivots, as Hipparchus' `LUDecomposition`.
pub(crate) struct Lu<const N: usize> { rows: [[f64; N]; N], pivot: [usize; N] }

impl<const N: usize> Lu<N> {
    /// `None` if it would have to divide by an element smaller than `threshold`.
    pub fn new(mut a: [[f64; N]; N], threshold: f64) -> Option<Self> {
        let mut pivot = from_fn(|i| i);
        for col in 0..N {
            let (mut max, mut largest) = (col, f64::NEG_INFINITY);
            for row in 0..N {
                let sum = (0..row.min(col)).fold(a[row][col], |sum, i| sum - a[row][i] * a[i][col]);
                a[row][col] = sum;
                if row >= col && sum.abs() > largest { (max, largest) = (row, sum.abs()); }
            }
            if a[max][col].abs() < threshold { return None; }
            a.swap(max, col);
            pivot.swap(max, col);
            for row in col + 1..N { a[row][col] /= a[col][col]; }
        }
        Some(Self { rows: a, pivot })
    }

    /// The solution x of a x = b, for each column of `b`.
    pub fn solve<const K: usize>(&self, b: [[f64; K]; N]) -> [[f64; K]; N] {
        let mut x = self.pivot.map(|p| b[p]);
        for col in 0..N {
            let done = x[col];
            for i in col + 1..N { for (x, d) in x[i].iter_mut().zip(done) { *x -= d * self.rows[i][col]; } }
        }
        for col in (0..N).rev() {
            for x in &mut x[col] { *x /= self.rows[col][col]; }
            let done = x[col];
            for i in 0..col { for (x, d) in x[i].iter_mut().zip(done) { *x -= d * self.rows[i][col]; } }
        }
        x
    }
}
