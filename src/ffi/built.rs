//! Orbit determination with builders of propagators.
use super::estimation::{code, size_of_matrices, spread, write, write_matrices, Observations, Search, Uncertain};
use super::errors::keep;
use super::propagator::with_orders;
use super::tree::Growing;
use super::Context;
use crate::bodies::Ephemeris;
use crate::ellipsoid::Ellipsoid;
use crate::estimation::{fit_built, BuiltFilter, Guess};
use crate::propagator::State;
use super::slice;

/// The numbers of the observations that are looked for, as in `Wanted`.
unsafe fn guesses(others: *const [f64; 5], count: usize) -> Vec<Guess> {
    unsafe { slice::from_raw_parts(others, count) }.iter().map(|&[value, scale, least, most, start]| Guess { value, scale, limits: [least, most], start }).collect()
}

fn row(s: Option<&State>) -> [f64; 7] { s.map_or([f64::NAN; 7], |s| s.row()) }

/// The shape of the Earth for corrections, and the attraction for satellites whose orbit is known.
fn earth(orders: &[i64], mu: f64) -> (Ellipsoid, f64) { (Ellipsoid { radius: f64::from_bits(orders[0] as u64), flattening: f64::from_bits(orders[1] as u64) }, mu) }

/// The best values of all selected parameters of some builders, and of `count` numbers of the observations. `orders` are those of `orekit_rs_propagator` up to the first of them, and then the builders with their changes. For n unknowns, `summary` gets
/// position, velocity and mass of each satellite at its date, the root mean square of the residuals, the unknowns and their covariance; the rest is as for `orekit_rs_fit`. -9 if there are no such builders.
/// # Safety
/// As for `orekit_rs_propagator` and `orekit_rs_fit`; `summary` must point to 7 numbers for each builder and 1 + n + n^2.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_fit_built(ctx: &Context, tree: &Growing, ephemeris: Option<&Ephemeris>, ground: i32, orders: *const i64, len: usize, mu: f64, given: &Observations, others: *const [f64; 5], count: usize,
    way: &Search, estimates: *mut [f64; 12], summary: *mut f64) -> i32 {
    let (orders, (method, limits)) = (unsafe { slice::from_raw_parts(orders, len) }, way.read());
    unsafe { with_orders(ctx, tree, ephemeris, ground, orders, |o| {
        let Ok(mut builders) = o.builders()? else { return Some(-9) };
        let (ellipsoid, mu) = earth(orders, mu);
        given.with(ellipsoid, mu, builders.len(), count, |all| {
            let all = given.together(all)?;
            Some(match fit_built(&ctx.earth, &mut builders, &all, &guesses(others, count), method, limits) {
                Err(e) => code(e),
                Ok(b) => {
                    for (i, (a, b)) in b.fit.estimates.iter().zip(&b.fit.residuals).enumerate() { write(&mut *estimates.add(i), a.iter().chain(b).copied()); }
                    let n = b.fit.parameters.len();
                    if let Err(e) = &b.fit.covariance { keep(e.clone()); }
                    let states = b.propagators.iter().flat_map(|p| row(p.initial().ok().as_ref()));
                    write(slice::from_raw_parts_mut(summary, 7 * b.propagators.len() + 1 + n + n * n), states.chain([b.fit.rms]).chain(b.fit.parameters).chain(b.fit.covariance.into_iter().flatten().flatten()));
                    b.fit.iterations as i32
                }
            })
        })?
    }) }.unwrap_or(-5)
}

/// A Kalman filter for one builder, over the measurements in the order given. For n unknowns, `out` gets for each measurement position, velocity and mass, the unknowns, their covariance, six values as predicted and as corrected, and then (n + 6)^2 numbers
/// for the matrices as in `orekit_rs_filter`; what was not reached is not a number. Returns 0, or an error as `orekit_rs_fit_built`.
/// # Safety
/// As for `orekit_rs_propagator` and `orekit_rs_filter`; `out` must point to 19 + n + n^2 + (n + 6)^2 numbers for each measurement.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_filter_built(ctx: &Context, tree: &Growing, ephemeris: Option<&Ephemeris>, ground: i32, orders: *const i64, len: usize, mu: f64, given: &Observations, others: *const [f64; 5], count: usize,
    errors: &Uncertain, unknowns: usize, out: *mut f64) -> i32 {
    let orders = unsafe { slice::from_raw_parts(orders, len) };
    unsafe { with_orders(ctx, tree, ephemeris, ground, orders, |o| {
        let Ok(mut builders) = o.builders()? else { return Some(-9) };
        let (builder, n, (ellipsoid, mu)) = (builders.pop()?, unknowns, earth(orders, mu));
        let read = errors.read(&[n])?;
        given.with(ellipsoid, mu, 1, count, |all| {
            let all = given.together(all)?;
            let own = 19 + n + n * n;
            let each = own + size_of_matrices(n, 6);
            let out = slice::from_raw_parts_mut(out, each * all.len());
            out.fill(f64::NAN);
            let mut filter = match BuiltFilter::new(&ctx.earth, builder, &guesses(others, count), read[0].errors()) { Ok(f) => f, Err(e) => return Some(code(e)) };
            for (m, out) in all.iter().zip(out.chunks_mut(each)) {
                let parts = match errors.spread { None => filter.update(m), Some(s) => filter.update_unscented(m, &spread(s, n)) };
                let parts = match parts { Ok(p) => p, Err(e) => return Some(code(e)) };
                let (out, told) = out.split_at_mut(own);
                let width = m.parts()[0].quantity.width();
                write_matrices(told, filter.matrices(), n, width);
                write(out, row(Some(filter.state())).into_iter().chain(filter.values()).chain(filter.covariance().into_iter().flatten()).chain(parts[0].predicted).chain(parts[0].corrected));
            }
            Some(0)
        })?
    }) }.unwrap_or(-5)
}
