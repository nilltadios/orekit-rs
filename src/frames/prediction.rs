//! Earth orientation beyond the end of the data, by polynomials and oscillations fitted to its last part, as Orekit's `EOPFitter`, `EOPFittedModel` and `PredictedEOPHistory`.
use super::eop::{Eop, EopEntry, EopKind};
use crate::errors::{Error, Hipparchus, Part};
use crate::math::fast::{exp, rint, TWO_PI};
use crate::time::{Epoch, JULIAN_DAY, JULIAN_YEAR};
use crate::trend::{Observed, Trend};

/// Angular rates (rad/s) of the Sun in a year, and of the Moon from one node to the same one.
pub const SUN: f64 = TWO_PI / JULIAN_YEAR;
pub const MOON: f64 = TWO_PI / (27.212221 * JULIAN_DAY);

/// How one of the parameters is fitted (`SingleParameterFitter`).
#[derive(Clone, Debug, PartialEq)]
pub struct Fitter {
    /// Values count less the older they are, by a factor of e after so many seconds.
    pub memory: f64,
    /// The fit ends once the root mean square of the weighted residuals is not larger.
    pub rms: f64,
    /// Of the polynomial.
    pub degree: usize,
    /// Of the oscillations (rad/s).
    pub rates: Vec<f64>,
}

impl Fitter {
    /// With up to three waves in a year and in a month, and a memory of so many days.
    pub fn usual(days: f64) -> Self { Self { memory: days * JULIAN_DAY, rms: 1.0e-12, degree: 3, rates: vec![SUN, 2.0 * SUN, 3.0 * SUN, MOON, 2.0 * MOON, 3.0 * MOON] } }

    /// Orekit's usual ones for UT1 over days, for the pole and the nutation over days, and for all of them over weeks.
    pub fn ut1_soon() -> Self { Self::usual(6.0) }
    pub fn pole_soon() -> Self { Self::usual(12.0) }
    pub fn later() -> Self { Self::usual(60.0) }

    /// Fits a value of the entries, which is asked for from the last entry to the first, for the last one twice.
    fn fit(&self, entries: &[EopEntry], mut value: impl FnMut(&EopEntry) -> f64) -> Result<Trend, Error> {
        let last = entries.last().ok_or_else(nothing)?;
        let mut coefficients = vec![0.0; self.degree + 1 + 2 * self.rates.len()];
        coefficients[0] = value(last);
        let mut trend = Trend { degree: self.degree, rates: self.rates.clone(), reference: last.date, coefficients };
        let observed: Vec<_> = entries.iter().rev().map(|e| Observed { date: e.date, value: value(e), weight: exp(e.date.since(last.date) / self.memory) }).collect();
        // any number of steps is allowed, so only numbers that are none or infinite end the search
        trend.fit(&observed, self.rms, usize::MAX).map_err(|_| Error::new(Hipparchus::UnableToPerformQrDecompositionOnJacobian, [observed.len(), trend.coefficients.len()].map(Part::from)))?;
        Ok(trend)
    }
}

/// The error of data without days.
#[cold]
fn nothing() -> Error { Error::unchecked("no Earth orientation to go on from") }

/// What the parameters do after the end of the data: UT1-UTC (s) without its leaps, and the coordinates and offsets of the pole (rad).
#[derive(Clone, Debug, PartialEq)]
pub struct Prediction { pub ut1_utc: Trend, pub x: Trend, pub y: Trend, pub dx: Trend, pub dy: Trend }

impl Eop {
    /// Fits all days that there are, with one of the fitters for each parameter, in the order of [`Prediction`].
    pub fn fitted(&self, [ut1_utc, x, y, dx, dy]: &[Fitter; 5]) -> Result<Prediction, Error> {
        let entries = self.entries();
        let mut before = f64::NAN;
        let without_leaps = |e: &EopEntry| {
            let leaps = if before.is_nan() { 0 } else { rint(e.ut1_utc - before) as i32 };
            before = e.ut1_utc - leaps as f64;
            before
        };
        Ok(Prediction { ut1_utc: ut1_utc.fit(entries, without_leaps)?, x: x.fit(entries, |e| e.x)?, y: y.fit(entries, |e| e.y)?, dx: dx.fit(entries, |e| e.dx)?, dy: dy.fit(entries, |e| e.dy)? })
    }

    /// The same data, and after them so many seconds, rounded to whole days, of a prediction. Leap seconds that are not known yet are not in it.
    pub fn extended(&self, seconds: f64, by: &Prediction) -> Result<Self, Error> {
        let last = *self.entries().last().ok_or_else(nothing)?;
        let mut entries = self.entries().to_vec();
        let all = |t: &Trend, date: Epoch| { let [value, rate, _] = t.at(date, t.degree, t.rates.len()); [value, rate] };
        for i in 0..rint(seconds / JULIAN_DAY) as i32 {
            let date = last.date.shifted((i + 1) as f64 * JULIAN_DAY);
            let ([ut1_utc, rate], [x, x_rate], [y, y_rate], [dx, _], [dy, _]) = (all(&by.ut1_utc, date), all(&by.x, date), all(&by.y, date), all(&by.dx, date), all(&by.dy, date));
            let [dd_psi, dd_epsilon] = self.conventions.to_nutation_offsets(date, [dx, dy]);
            entries.push(EopEntry { date, ut1_utc, lod: -JULIAN_DAY * rate, x, y, x_rate, y_rate, dx, dy, dd_psi, dd_epsilon, itrf: last.itrf, kind: EopKind::Predicted });
        }
        Self::new(entries, self.conventions, self.tides)
    }
}
