//! Between normalized and plain coefficients of gravity fields, as Orekit's `Normalizer` and `Unnormalizer`.

/// What a normalized coefficient of each degree (up to `degree`) and order (up to `order`) is multiplied by. `None` where the factors get too small,
/// which happens above degree 85 or so.
pub fn factors(degree: usize, order: usize) -> Option<Vec<Vec<f64>>> {
    let mut all = vec![vec![1.0]];
    for n in 1..=degree {
        let mut square = 2.0 * (2 * n + 1) as f64;
        let mut row = vec![((2 * n + 1) as f64).sqrt()];
        for m in 1..=n.min(order) {
            square /= ((n - m + 1) * (n + m)) as f64;
            let factor = square.sqrt();
            if factor < f64::MIN_POSITIVE { return None; }
            row.push(factor);
        }
        all.push(row);
    }
    Some(all)
}
