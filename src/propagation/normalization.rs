//! Between normalized and plain coefficients of gravity fields, as Orekit's `Normalizer` and `Unnormalizer`.
use crate::errors::{Error, Orekit};

/// What a normalized coefficient of each degree (up to `degree`) and order (up to `order`) is multiplied by. An error if the factors get too small,
/// which happens above degree 85 or so.
pub fn factors(degree: usize, order: usize) -> Result<Vec<Vec<f64>>, Error> {
    let mut all = vec![vec![1.0]];
    for n in 1..=degree {
        let mut square = 2.0 * (2 * n + 1) as f64;
        let mut row = vec![((2 * n + 1) as f64).sqrt()];
        for m in 1..=n.min(order) {
            square /= ((n - m + 1) * (n + m)) as f64;
            let factor = square.sqrt();
            if factor < f64::MIN_POSITIVE { return Err(Error::new(Orekit::GravityFieldNormalizationUnderflow, [n.into(), m.into()])); }
            row.push(factor);
        }
        all.push(row);
    }
    Ok(all)
}
