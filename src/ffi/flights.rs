//! Satellites on analytical models whose states change on the way.
use super::gnss::broadcasts;
use super::Context;
use crate::analytical::flight::{Flight, State, Theory};
use crate::analytical::{spread, Rejected, Zonal};
use crate::gnss::partials::Inertial;
use crate::gnss::Broadcast;
use crate::math::Vector3;
use crate::orbits::Orbit;
use crate::propagation::Variables;
use crate::time::Epoch;
use crate::tle::Sgp4;
use std::slice;

/// An orbit with the mass (kg) at a date: its values and their rates, for Cartesian coordinates the velocity and acceleration, its central
/// attraction, and the numbers of [`Variables::from_ids`]. An orbit in Orekit that was made from a position and velocity keeps them, and they
/// are not quite the ones that its elements give; NaN if the elements are all there is.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct StateRow { date: Epoch, values: [f64; 6], rates: [f64; 6], mu: f64, mass: f64, position: Vector3, velocity: Vector3, set: i32, angle: i32 }

impl StateRow {
    fn read(&self) -> Option<State> {
        let mut orbit = Orbit::with_rates(Variables::from_ids(self.set, self.angle)?, self.values, self.rates, self.mu)?;
        if !self.position.x.is_nan() { (orbit.position, orbit.velocity) = (self.position, self.velocity); }
        Some(State { date: self.date, orbit, mass: self.mass })
    }
}

/// Number of an error for a state that is no orbit; the others are those of [`Rejected`].
const NO_ORBIT: i32 = -1;

fn number(result: Result<(), Rejected>) -> i32 { result.map_or_else(|e| e as i32, |()| 0) }

/// Satellites from osculating states: `theory` is 0 for two-body motion about `field[1]`, 1 for Brouwer-Lyddane with the drag coefficients
/// `m2`, 2 for Eckstein-Hechler. `field` holds the reference radius, the central attraction and un-normalized C20 to C60. Writes 0 or the
/// reason of rejection for each satellite; null if there is one.
/// # Safety
/// `states`, `m2` and `status` must point to `n` items.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_flights_new(theory: i32, field: &[f64; 7], n: usize, states: *const StateRow, m2: *const f64, status: *mut i32) -> *mut Vec<Flight> {
    let (states, m2, status) = unsafe { (slice::from_raw_parts(states, n), slice::from_raw_parts(m2, n), slice::from_raw_parts_mut(status, n)) };
    let [radius, mu, c @ ..] = *field;
    let field = Zonal { radius, mu, c };
    let mut flights = Vec::with_capacity(n);
    for ((state, &m2), status) in states.iter().zip(m2).zip(status) {
        let theory = match theory { 0 => Theory::Kepler(mu), 1 => Theory::BrouwerLyddane(field, m2), _ => Theory::EcksteinHechler(field) };
        *status = state.read().map_or(NO_ORBIT, |s| number(Flight::new(theory, &s).map(|f| flights.push(f))));
    }
    if flights.len() == n { Box::into_raw(Box::new(flights)) } else { std::ptr::null_mut() }
}

/// Satellites on two-line elements, which are copied.
/// # Safety
/// `masses` must point to as many numbers as there are models.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_flights_of_tles(models: &Vec<Sgp4>, masses: *const f64) -> *mut Vec<Flight> {
    let masses = unsafe { slice::from_raw_parts(masses, models.len()) };
    Box::into_raw(Box::new(models.iter().zip(masses).map(|(m, &mass)| Flight::of_tle(m.clone(), mass)).collect()))
}

/// Navigation satellites, with states in GCRF or, if `eme2000` is not 0, in EME2000. Null if a message is not valid.
/// # Safety
/// `messages` and `masses` must point to `n` items.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_flights_of_messages(n: usize, messages: *const Broadcast, masses: *const f64, eme2000: i32) -> *mut Vec<Flight> {
    let Some(messages) = (unsafe { broadcasts(messages, n) }) else { return std::ptr::null_mut() };
    let masses = unsafe { slice::from_raw_parts(masses, n) };
    let frame = if eme2000 == 0 { Inertial::Gcrf } else { Inertial::Eme2000 };
    Box::into_raw(Box::new(messages.iter().zip(masses).map(|(&m, &mass)| Flight::navigation(m.into(), frame, mass)).collect()))
}

/// # Safety
/// `flights` must come from one of the functions above and not be used afterwards.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_flights_free(flights: *mut Vec<Flight>) { drop(unsafe { Box::from_raw(flights) }); }

/// Gives `n` new states, one after the other, to the satellites with the numbers `which`: `how` is 0 for a new initial state, 1 for a state
/// from its date on and 2 for one before its date. Writes 0 or why the state was rejected, which then has no effect; -2 for a number without a satellite.
/// # Safety
/// `which`, `how`, `states` and `status` must point to `n` items.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_flights_reset(ctx: &Context, flights: &mut Vec<Flight>, n: usize, which: *const i64, how: *const i32, states: *const StateRow, status: *mut i32) {
    let (which, how, states, status) = unsafe { (slice::from_raw_parts(which, n), slice::from_raw_parts(how, n), slice::from_raw_parts(states, n), slice::from_raw_parts_mut(status, n)) };
    let earth = Some(&ctx.earth);
    for (((&i, how), state), status) in which.iter().zip(how).zip(states).zip(status) {
        let Some(flight) = usize::try_from(i).ok().and_then(|i| flights.get_mut(i)) else { *status = -2; continue };
        *status = state.read().map_or(NO_ORBIT, |s| number(if *how == 0 { flight.reset_initial(&s, earth) } else { flight.reset_from(&s, *how == 1, earth) }));
    }
}

/// States (x, y, z, vx, vy, vz, mass) of every satellite at `m` dates, all dates of the first one first; NaN where a model has left its range.
/// # Safety
/// `dates` must point to `m` dates and `out` to 7 doubles per satellite and date.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_flights_states(ctx: &Context, flights: &Vec<Flight>, m: usize, dates: *const Epoch, out: *mut [f64; 7], threads: i32) {
    let (dates, out) = unsafe { (slice::from_raw_parts(dates, m), slice::from_raw_parts_mut(out, flights.len() * m)) };
    spread(flights, out, m, threads.max(1) as usize, |flight, out| {
        flight.states(dates, &ctx.earth, out);
    });
}
