//! Elements of navigation satellites from parameters, states and fits.
use super::errors::keep;
use super::flights::StateRow;
use super::gnss::broadcasts;
use super::matrices::inertial;
use super::Context;
use crate::conversion::{Place, Request};
use crate::gnss::factory::{parameters, Factory, ALL};
use crate::gnss::{Broadcast, Calendar};
use crate::math::matrix::Matrix6;
use crate::time::Epoch;
use super::slice;

fn calendar(id: i32) -> Option<Calendar> { [Calendar::Gps, Calendar::Galileo, Calendar::Beidou, Calendar::Navic].get(usize::try_from(id).ok()?).copied() }

/// A factory for messages like this one, which starts from it or, if `blank` is not 0, from Orekit's first values without a date. `week_by` is 0 for weeks as GPS counts them,
/// 1 for Galileo, 2 for BeiDou, 3 for NavIC. `rollover` is as for `orekit_rs_gnss_read`. Null if the message is not valid.
/// # Safety
/// The result must be given to `orekit_rs_gnss_factory_free`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_gnss_factory(ctx: &Context, message: *const Broadcast, week_by: i32, eme2000: i32, rollover: i32, blank: i32) -> *mut Factory {
    let (Some([m]), Some(calendar)) = (unsafe { broadcasts(message, 1) }, calendar(week_by)) else { return std::ptr::null_mut() };
    let rollover = if rollover == i32::MIN { super::gnss::last_day(ctx) } else { Some(rollover) };
    let frame = inertial(eme2000);
    Box::into_raw(Box::new(if blank != 0 { Factory::new(m.system, m.message, calendar, frame, rollover) } else { Factory::of(m, calendar, frame, rollover) }))
}

/// # Safety
/// `factory` must come from `orekit_rs_gnss_factory` and not be used afterwards.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_gnss_factory_free(factory: *mut Factory) { if !factory.is_null() { drop(unsafe { Box::from_raw(factory) }); } }

/// Writes the first value of parameter `k`, the size of a small change and its limits, and its name, which has at most 32 bytes. Returns the length of the name, or -1 if there is no such parameter.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_gnss_parameter(k: i32, numbers: &mut [f64; 4], name: &mut [u8; 32]) -> i32 {
    let Some(kind) = usize::try_from(k).ok().and_then(|k| parameters().get(k).copied()) else { return -1 };
    *numbers = [kind.first, kind.scale, kind.limits[0], kind.limits[1]];
    name[..kind.name.len()].copy_from_slice(kind.name.as_bytes());
    kind.name.len() as i32
}

/// Changes parameter `k`, and if `from_here` is not 0 also the value from which small changes are counted. -1 if there is no such parameter.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_gnss_factory_set(factory: &mut Factory, k: i32, value: f64, from_here: i32) -> i32 {
    let Some(k) = usize::try_from(k).ok().filter(|&k| k < ALL) else { return -1 };
    if from_here != 0 { factory.start(k, value); } else { factory.set(k, value); }
    0
}

/// Moves the reference date.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_gnss_factory_date(factory: &mut Factory, date: &Epoch) { factory.set_date(*date); }

/// Takes the elements of an orbit in the inertial frame at a date: see `Factory::reset`. 1 if it has none.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_gnss_factory_reset(ctx: &Context, factory: &mut Factory, state: &StateRow) -> i32 {
    state.read().and_then(|s| factory.reset(s.date, &s.orbit, &ctx.earth)).map_or(1, |()| 0)
}

/// Writes the values of the parameters, the values from which small changes are counted, the central attraction, and the message with these parameters. 1 if there is no
/// message yet, because the date is missing.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_gnss_factory_read(factory: &Factory, numbers: &mut [f64; 2 * ALL + 1], message: &mut Broadcast) -> i32 {
    numbers[..ALL].copy_from_slice(factory.values());
    numbers[ALL..2 * ALL].copy_from_slice(factory.references());
    numbers[2 * ALL] = factory.mu;
    factory.message().map(|m| *message = m.message).map_or(1, |()| 0)
}

/// Derivatives of position and velocity by the six elements and of the elements by position and velocity, or not numbers. 1 if there is no date or orbit, 2 if the second ones do not exist.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_gnss_factory_jacobians(ctx: &Context, factory: &Factory, out: &mut [Matrix6; 2]) -> i32 {
    const NONE: Matrix6 = [[f64::NAN; 6]; 6];
    *out = [NONE; 2];
    let Some((by, back)) = factory.jacobians(&ctx.earth) else { return 1 };
    *out = [by, back.unwrap_or(NONE)];
    if back.is_some() { 0 } else { 2 }
}

/// Looks for the parameters whose bits are set in `free`, so that the satellite comes to these places in the inertial frame. Writes the root mean square of the residuals and the
/// number of evaluations. 1 if the model does not reach the places, 2 if the search does not end well.
/// # Safety
/// `places` must point to `n` places.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_gnss_factory_fit(ctx: &Context, factory: &mut Factory, free: i32, threshold: f64, iterations: i32, only_positions: i32, n: usize, places: *const Place, out: &mut [f64; 2]) -> i32 {
    let places = if n == 0 { &[] } else { unsafe { slice::from_raw_parts(places, n) } };
    let request = Request { threshold, iterations: iterations.max(0) as usize, only_positions: only_positions != 0 };
    match factory.fit(&std::array::from_fn(|k| free >> k & 1 != 0), places, request, &ctx.earth) {
        Ok(fit) => { *out = [fit.rms, fit.evaluations as f64]; 0 }
        Err(e) => { *out = [f64::NAN; 2]; let code = super::conversion::code(&e); keep(e); if code == 1 { 1 } else { 2 } }
    }
}

/// The message with other elements, so that the satellite takes the position and velocity of a state: see `Orbiting::through`. Writes the message and the central attraction. -1 if the
/// message is not valid, 1 if there are no such elements.
/// # Safety
/// `message` must point to a message.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_gnss_elements(ctx: &Context, message: *const Broadcast, eme2000: i32, state: &StateRow, out: &mut Broadcast, mu: &mut f64) -> i32 {
    let Some([m]) = (unsafe { broadcasts(message, 1) }) else { return -1 };
    let found = state.read().and_then(|s| crate::gnss::refit::Orbiting::from(*m).through(s.date, &s.orbit, inertial(eme2000), &ctx.earth).ok());
    let Some(found) = found else { return 1 };
    (*out, *mu) = (found.message, found.mu);
    0
}
