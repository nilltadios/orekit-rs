//! Gragg-Bulirsch-Stoer integration: modified midpoint steps with more and more parts are extrapolated, which changes the order as well as the length of the steps. With the settings that Hipparchus takes by itself.
use super::methods::{at_end, mean_square, Run, Shape};
use super::{first_step, Failure, Outcome, Problem, Steps};
use crate::math::fast::{log10, max, min, pow, powi};
use std::array::from_fn;

/// Into how many parts a step is divided, one series after the other.
const PARTS: [usize; 9] = [2, 6, 10, 14, 18, 22, 26, 30, 34];
const LAST: usize = PARTS.len() - 2;
/// How much shorter a step is tried after one that went wrong.
const SHRINK: f64 = 0.5;

/// Slopes that all series need up to each of them.
fn cost(k: usize) -> f64 { (PARTS[..=k].iter().sum::<usize>() + 1) as f64 }

fn coefficient(k: usize, l: usize) -> f64 {
    let ratio = PARTS[k] as f64 / PARTS[k - l - 1] as f64;
    1.0 / (ratio * ratio - 1.0)
}

/// Improves `last` with the results of the series before, which are kept in `diagonal`.
fn extrapolate<const N: usize>(offset: usize, k: usize, diagonal: &mut [[f64; N]], last: &mut [f64; N]) {
    for j in 1..k {
        let c = coefficient(k + offset, j - 1);
        diagonal[k - j - 1] = from_fn(|i| diagonal[k - j][i] + c * (diagonal[k - j][i] - diagonal[k - j - 1][i]));
    }
    let c = coefficient(k + offset, k - 1);
    *last = from_fn(|i| diagonal[0][i] + c * (diagonal[0][i] - last[i]));
}

/// One series: the state in the middle and at the end of the step, or nothing if the slope changes too much at its beginning.
fn series<P: Problem<N>, const N: usize>(run: &mut Run<P, N>, k: usize, scale: &[f64; N], f: &mut [[f64; N]]) -> Result<Option<[[f64; N]; 2]>, Failure> {
    let (n, y0) = (PARTS[k], run.step.y0);
    let part = run.step.h / n as f64;
    let mut t = run.step.t0 + part;
    let mut end: [f64; N] = from_fn(|i| y0[i] + part * f[0][i]);
    f[1] = run.slope(t, &end)?;
    let (mut before, mut middle) = (y0, y0);
    for j in 1..n {
        if 2 * j == n { middle = end; }
        t += part;
        let next = from_fn(|i| before[i] + 2.0 * part * f[j][i]);
        before = std::mem::replace(&mut end, next);
        f[j + 1] = run.slope(t, &end)?;
        if j <= 1 && k < 2 {
            let size = |of: &dyn Fn(usize) -> f64| (0..P::CONTROLLED).fold(0.0, |sum, i| { let r = of(i) / scale[i]; sum + r * r });
            if size(&|i| f[j + 1][i] - f[0][i]) > 4.0 * max(1.0e-15, size(&|i| f[0][i])) { return Ok(None); }
        }
    }
    Ok(Some([middle, from_fn(|i| 0.5 * (before[i] + end[i] + part * f[n][i]))]))
}

/// What is known of the series from the steps before: the best length of a step with each of them, and what it costs.
#[derive(Default)]
struct Worth { step: [f64; PARTS.len()], cost: [f64; PARTS.len()] }

impl Worth {
    /// One series less, if that is cheaper.
    fn cheaper(&self, target: usize) -> usize { if target > 1 && self.cost[target - 1] < 0.8 * self.cost[target] { target - 1 } else { target } }

    /// How many series are best after a step that was accepted with `k` of them.
    fn best(&self, k: usize, target: usize, rejected: bool) -> usize {
        if k == 1 { return if rejected { 1 } else { 2 }; }
        if k <= target {
            return if self.cost[k - 1] < 0.8 * self.cost[k] { k - 1 } else if self.cost[k] < 0.9 * self.cost[k - 1] { (k + 1).min(LAST) } else { k };
        }
        let best = if k > 2 && self.cost[k - 2] < 0.8 * self.cost[k - 1] { k - 2 } else { k - 1 };
        if self.cost[k] < 0.9 * self.cost[best] { k.min(LAST) } else { best }
    }
}

/// How the series of a step ended: accepted with the last of them, or the length of the step to try instead.
enum Tried { Good(usize), Again(f64) }

pub(super) fn integrate<const N: usize, P: Problem<N>>(problem: &mut P, y: &[f64; N], end: f64, steps: &Steps<N>) -> Result<Outcome<N>, Failure> {
    let forward = end > 0.0;
    let mut run = Run::new(problem, y, end, Shape::Polynomial).map_err(|why| at_end(why, f64::NAN))?;
    let scaled = |a: &[f64; N], b: &[f64; N]| -> [f64; N] { from_fn(|i| steps.tolerance(i, max(a[i].abs(), b[i].abs()))) };
    let mut scale = scaled(y, y);
    let mut target = ((0.5 - 0.6 * log10(max(1.0e-10, steps.relative[0]))).floor() as i32).clamp(1, LAST as i32) as usize;
    let mut slopes = PARTS.map(|n| vec![[0.0; N]; n + 1]);
    let mut work = Work { middles: [[0.0; N]; PARTS.len() - 1], ends: [[0.0; N]; PARTS.len() - 1], dots: vec![[0.0; N]; 1 + 2 * PARTS.len()] };
    let (mut worth, mut largest, mut rejected, mut first) = (Worth::default(), f64::MAX, false, true);
    let mut h = first_step(&mut run.problem, 0.0, y, &{ run.step.k[0] }, forward, steps, scale, (2 * target + 1) as f64);
    if h.is_nan() { return Err(Failure::NotANumber(f64::NAN)); }
    loop {
        for f in &mut slopes { f[0] = run.step.k[0]; }
        run.step.h = run.fitting(h);
        run.step.t1 = run.step.t0 + run.step.h;
        let last = run.past(run.step.t1);
        let filter = |h: f64, small: bool| steps.filter(h, forward, small);

        let mut k = 0;
        let tried = loop {
            let Some([middle, close]) = series(&mut run, k, &scale, &mut slopes[k])? else { break Tried::Again(filter(run.step.h * SHRINK, false)?.abs()) };
            if k == 0 { (work.dots[0], run.step.y1) = (middle, close); k = 1; continue; }
            (work.middles[k - 1], work.ends[k - 1]) = (middle, close);
            extrapolate(0, k, &mut work.ends, &mut run.step.y1);
            scale = scaled(&run.step.y0, &run.step.y1);
            let error = mean_square::<P, N>(|i| (run.step.y1[i] - work.ends[0][i]).abs() / scale[i]);
            if error.is_nan() { return Err(Failure::NotANumber(run.step.t1)); }
            if error > 1.0e15 || k > 1 && error > largest { break Tried::Again(filter(run.step.h * SHRINK, false)?.abs()); }
            largest = max(4.0 * error, 1.0);
            let exponent = 1.0 / (2 * k + 1) as f64;
            let bound = pow(0.02, exponent);
            let factor = max(bound / 4.0, min(1.0 / bound, 0.94 / pow(error / 0.65, exponent)));
            worth.step[k] = filter(run.step.h * factor, k < target)?.abs();
            worth.cost[k] = cost(k) / worth.step[k];
            let good = error <= 1.0;
            // whether the series that are still allowed cannot bring the error down
            let hopeless = |ratio: f64| error > ratio * ratio;
            if k + 1 == target {
                if target > 1 && !rejected {
                    if good { break Tried::Good(k); }
                    if hopeless(PARTS[target] as f64 * PARTS[target + 1] as f64 / (PARTS[0] * PARTS[0]) as f64) {
                        target = worth.cheaper(k);
                        break Tried::Again(filter(worth.step[target], false)?);
                    }
                }
            } else if k == target || k == target + 1 {
                if good { break Tried::Good(k); }
                if k > target || hopeless(PARTS[k + 1] as f64 / PARTS[0] as f64) {
                    target = worth.cheaper(target);
                    break Tried::Again(filter(worth.step[target], false)?);
                }
            } else if (first || last) && good { break Tried::Good(k); }
            k += 1;
        };

        let mut longest = steps.max;
        let mut again = None;
        let accepted = match tried {
            Tried::Again(h) => { again = Some(h); None }
            Tried::Good(k) => {
                let mu = work.derivatives(k, run.step.h, &mut slopes);
                run.step.k[12] = run.slope(run.step.t1, &{ run.step.y1 })?;
                run.step.more = polynomials(&run.step, &work.dots, mu);
                let error = mean_square::<P, N>(|i| run.step.more[mu + 4][i] / scale[i]) * error_factor(mu);
                longest = (run.step.h / max(pow(error, 1.0 / (mu + 4) as f64), 0.01)).abs();
                if error > 10.0 { again = Some(filter(longest, false)?); }
                again.is_none().then_some(k)
            }
        };
        let next = if let Some(k) = accepted {
            let length = run.step.h.abs();
            if run.accept(last)?.done { return Ok(run.outcome()); }
            let best = worth.best(k, target, rejected);
            let longer = |series: usize| filter(worth.step[k] * cost(series) / cost(k), false);
            if rejected {
                target = best.min(k);
                min(length, worth.step[target])
            } else {
                let h = if best <= k { filter(worth.step[best], false)? } else if k < target && worth.cost[k] < 0.9 * worth.cost[k - 1] { longer(best + 1)? } else { longer(best)? };
                target = best;
                h
            }
        } else { again.unwrap_or(f64::NAN) };
        rejected = accepted.is_none();
        let length = min(next, longest);
        h = if forward { length } else { -length };
        first = false;
    }
}

/// Results of the series, and the state and its derivatives in the middle of the step.
struct Work<const N: usize> { middles: [[f64; N]; PARTS.len() - 1], ends: [[f64; N]; PARTS.len() - 1], dots: Vec<[f64; N]> }

impl<const N: usize> Work<N> {
    /// Finds the derivatives in the middle from differences of the slopes, which are lost by that, and says how many there are.
    fn derivatives(&mut self, k: usize, h: f64, slopes: &mut [Vec<[f64; N]>]) -> usize {
        for j in 1..=k { extrapolate(0, j, &mut self.middles, &mut self.dots[0]); }
        let mu = 2 * k - 1;
        for l in 0..mu {
            let half = l / 2;
            let central = |series: usize| { let (factor, f) = (powi(0.5 * PARTS[series] as f64, l as i64), &slopes[series]); f[f.len() / 2 + l].map(|x| factor * x) };
            self.dots[l + 1] = central(half);
            for j in 1..=k - half {
                self.middles[j - 1] = central(half + j);
                extrapolate(half, j, &mut self.middles, &mut self.dots[l + 1]);
            }
            for x in &mut self.dots[l + 1] { *x *= h; }
            for f in &mut slopes[l.div_ceil(2)..=k] { for m in (2 * (l + 1)..f.len()).rev() { for i in 0..N { f[m][i] -= f[m - 2][i]; } } }
        }
        mu
    }
}

/// The polynomials of the state inside the step.
fn polynomials<const N: usize>(step: &super::Step<N>, dots: &[[f64; N]], mu: usize) -> Vec<[f64; N]> {
    let mut p = vec![[0.0; N]; mu + 5];
    let h = step.t1 - step.t0;
    for i in 0..N {
        let (before, after) = (step.y0[i], step.y1[i]);
        let (yp0, yp1, change) = (h * step.k[0][i], h * step.k[12][i], after - before);
        let (a, b) = (change - yp1, yp0 - change);
        [p[0][i], p[1][i], p[2][i], p[3][i]] = [before, change, a, b];
        p[4][i] = 16.0 * (dots[0][i] - (0.5 * (before + after) + 0.125 * (a + b)));
        p[5][i] = 16.0 * (dots[1][i] - (change + 0.25 * (a - b)));
        if mu > 1 { p[6][i] = 16.0 * (dots[2][i] - (yp1 - yp0) + p[4][i]); }
        if mu > 2 { p[7][i] = 16.0 * (dots[3][i] - 6.0 * (b - a) + 3.0 * p[5][i]); }
        for j in 4..=mu {
            let x = j as f64;
            let f1 = 0.5 * x * (x - 1.0);
            let f2 = 2.0 * f1 * (x - 2.0) * (x - 3.0);
            p[j + 4][i] = 16.0 * (dots[j][i] + f1 * p[j + 2][i] - f2 * p[j][i]);
        }
    }
    p
}

/// What turns the last polynomial into an error of the interpolation.
fn error_factor(mu: usize) -> f64 {
    let e = 0.5 * (mu as f64 / (mu + 4) as f64).sqrt();
    (1..=mu).fold(1.0 / ((mu + 4) * (mu + 4)) as f64, |f, j| f * (e / j as f64))
}

impl<const N: usize> super::Step<N> {
    /// State and slope from the polynomials.
    pub(super) fn polynomial(&self, since: f64, theta: f64) -> ([f64; N], [f64; N]) {
        let (p, h) = (&self.more, since / theta);
        let (rest, off) = (1.0 - theta, theta - 0.5);
        let both = theta * rest;
        let (t4, t4_dot) = (both * both, 2.0 * both * (1.0 - 2.0 * theta));
        let (dot1, dot2, dot3) = (1.0 / h, theta * (2.0 - 3.0 * theta) / h, ((3.0 * theta - 4.0) * theta + 1.0) / h);
        let (mut y, mut slope) = ([0.0; N], [0.0; N]);
        for i in 0..N {
            let (mut c, mut c_dot) = (p[p.len() - 1][i], 0.0);
            for j in (4..p.len() - 1).rev() {
                let d = 1.0 / (j - 3) as f64;
                c_dot = d * (off * c_dot + c);
                c = p[j][i] + c * d * off;
            }
            y[i] = p[0][i] + theta * (p[1][i] + rest * (p[2][i] * theta + p[3][i] * rest)) + t4 * c;
            slope[i] = dot1 * p[1][i] + dot2 * p[2][i] + dot3 * p[3][i] + (t4 * c_dot + t4_dot * c) / h;
        }
        (y, slope)
    }
}
