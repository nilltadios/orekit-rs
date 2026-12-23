//! A polynomial plus oscillations of known frequencies, fitted to values over time, as Orekit's `SecularAndHarmonic`.
use crate::math::fast::{hypot, sin_cos};
use crate::math::levenberg_marquardt::{fit_polynomial, minimize, Rule, Sample, Stopped};
use crate::time::Epoch;

/// Coefficients: first those of the powers of the seconds since `reference`, then of the cosine and the sine for each of the angular `rates` (rad/s).
#[derive(Clone, Debug, PartialEq)]
pub struct Trend { pub degree: usize, pub rates: Vec<f64>, pub reference: Epoch, pub coefficients: Vec<f64> }

/// A value at a date.
#[derive(Clone, Copy, Debug, PartialEq)]
#[repr(C)]
pub struct Observed { pub date: Epoch, pub value: f64, pub weight: f64 }

impl Trend {
    /// Fits again, starting from the present coefficients. Stops early once the root mean square of the weighted residuals is at most `rms`. An
    /// error leaves everything as it was.
    pub fn fit(&mut self, observed: &[Observed], rms: f64, max_iterations: usize) -> Result<(), Stopped> {
        if self.coefficients.len() != self.degree + 1 + 2 * self.rates.len() { return Err(Stopped::NotFinite); }
        if observed.is_empty() { return Err(Stopped::NotFinite); }
        let times: Vec<f64> = observed.iter().map(|o| o.date.since(self.reference)).collect();
        let roots: Vec<f64> = observed.iter().map(|o| o.weight.sqrt()).collect();
        let mut columns = Vec::with_capacity(self.coefficients.len());
        let mut power = vec![1.0; times.len()];
        for _ in 0..=self.degree {
            columns.push(power.clone());
            for (p, t) in power.iter_mut().zip(&times) { *p *= t; }
        }
        for rate in &self.rates {
            let (s, c) = times.iter().map(|t| sin_cos(rate * t)).unzip();
            columns.extend([c, s]);
        }
        for column in &mut columns { for (c, root) in column.iter_mut().zip(&roots) { *c *= root; } }
        let sample = |_, p: &[f64]| {
            let residuals = observed.iter().zip(&times).zip(&roots).map(|((o, &t), root)| root * (o.value - self.sum(p, self.degree, self.rates.len(), t))).collect();
            Ok::<_, Stopped>(Sample { point: p.to_vec(), residuals, columns: columns.clone(), more: () })
        };
        let small = |_: &Sample<()>, s: &Sample<()>| (s.residuals.iter().fold(0.0, |sum, r| sum + r * r) / observed.len() as f64).sqrt() <= rms;
        self.coefficients = minimize(&self.coefficients, Rule { iterations: max_iterations, evaluations: usize::MAX, one_matrix: false }, sample, small)?.sample.point;
        Ok(())
    }

    fn sum(&self, k: &[f64], degree: usize, harmonics: usize, t: f64) -> f64 {
        let (mut value, mut power) = (0.0, 1.0);
        for k in &k[..=degree] { value += k * power; power *= t; }
        for (rate, k) in self.rates.iter().zip(k[self.degree + 1..].chunks_exact(2)).take(harmonics) {
            let (s, c) = sin_cos(rate * t);
            value += k[0] * c + k[1] * s;
        }
        value
    }

    /// The value and its first and second derivatives by time, of the powers up to `degree` and the first `harmonics` oscillations only.
    pub fn at(&self, date: Epoch, degree: usize, harmonics: usize) -> [f64; 3] {
        let (t, k) = (date.since(self.reference), &self.coefficients);
        let (mut rate, mut power) = (0.0, 1.0);
        for i in 1..=degree { rate += i as f64 * k[i] * power; power *= t; }
        let (mut second, mut power) = (0.0, 1.0);
        for i in 2..=degree { second += ((i - 1) * i) as f64 * k[i] * power; power *= t; }
        for (w, k) in self.rates.iter().zip(k[self.degree + 1..].chunks_exact(2)).take(harmonics) {
            let (s, c) = sin_cos(w * t);
            rate += w * (-k[0] * s + k[1] * c);
            second += -w * w * (k[0] * c + k[1] * s);
        }
        [self.sum(k, degree, harmonics, t), rate, second]
    }

    /// Sum of the amplitudes of all oscillations.
    pub fn amplitude(&self) -> f64 { self.coefficients[self.degree + 1..].chunks_exact(2).fold(0.0, |sum, k| sum + hypot(k[0], k[1])) }

    /// Coefficients of one polynomial of the seconds since `reference` that comes close to the powers up to `degree` and the first `harmonics`
    /// oscillations between two dates, where it is fitted every `step` seconds.
    #[allow(clippy::too_many_arguments)]
    pub fn as_polynomial(&self, combined: usize, reference: Epoch, degree: usize, harmonics: usize, start: Epoch, end: Epoch, step: f64) -> Result<Vec<f64>, Stopped> {
        // it would never end
        if start < end && !(start.shifted(step) > start) { return Err(Stopped::NotFinite); }
        let dates: Vec<Epoch> = std::iter::successors(Some(start), |d| Some(d.shifted(step))).take_while(|d| *d < end).collect();
        let times: Vec<f64> = dates.iter().map(|d| d.since(reference)).collect();
        let values: Vec<f64> = dates.iter().map(|d| self.at(*d, degree, harmonics)[0]).collect();
        fit_polynomial(&times, &values, combined)
    }
}
