//! Satellites on analytical models whose states change on the way.
use super::errors::{forget, note};
use crate::errors::{Error, Hipparchus};
use super::control::{corrected, CorrectedRow, Correcting};
use super::events::{grids, hand_over, EventRow, Reader, Watcher};
use super::field_tree::given;
use super::framed::Laws;
use super::gnss::broadcasts;
use super::maneuvers::attitude;
use super::matrices::all;
use super::tree::Growing;
use super::Context;
use crate::analytical::flight::effects::{Impulse, SmallEffect};
use crate::analytical::flight::{Flight, State, Theory};
use crate::analytical::partials::Rows;
use crate::analytical::{spread, Zonal};
use crate::attitude::{Framed, Sky};
use crate::bodies::Ephemeris;
use crate::ellipsoid::Ellipsoid;
use crate::events::{fly_all, fly_facing, Effect, Facing, Found, Halt, Scene, Search, Watch};
use crate::frames::Frame;
use crate::gnss::partials::{matrices_of, Inertial};
use crate::gnss::Broadcast;
use crate::math::Vector3;
use crate::orbits::{Anomaly, Orbit};
use crate::propagation::{Cost, Variables};
use crate::stored::J2Effect;
use crate::time::Epoch;
use crate::tle::Sgp4;
use std::ops::Range;
use super::slice;

/// An orbit with the mass (kg) at a date: its values and their rates, for Cartesian coordinates the velocity and acceleration, its central
/// attraction, and the numbers of [`Variables::from_ids`]. An orbit in Orekit that was made from a position and velocity keeps them, and they
/// are not quite the ones that its elements give; NaN if the elements are all there is. One in Cartesian coordinates that was made from equinoctial elements keeps ex, ey, the
/// true longitude argument and their rates in the same way. Elements are not checked: they are those of an orbit that Orekit has.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct StateRow { date: Epoch, values: [f64; 6], rates: [f64; 6], mu: f64, mass: f64, position: Vector3, velocity: Vector3, equinoctial: [[f64; 3]; 2], set: i32, angle: i32 }

impl StateRow {
    pub(super) fn read(&self) -> Option<State> {
        let variables = Variables::from_ids(self.set, self.angle)?;
        let cartesian = variables == Variables::Cartesian;
        let mut orbit = if cartesian { Orbit::with_rates(variables, self.values, self.rates, self.mu).ok()? } else { Orbit::accept(variables, self.values, self.rates, self.mu) };
        if !self.position.x.is_nan() { (orbit.position, orbit.velocity) = (self.position, self.velocity); }
        if !self.equinoctial[0][0].is_nan() { orbit = orbit.remembering(self.equinoctial); }
        Some(State { date: self.date, orbit, mass: self.mass })
    }
}

/// Number of an error for a state that is no orbit; the others are those of [`super::errors::number`].
const NO_ORBIT: i32 = -1;

fn number(result: Result<(), Error>) -> i32 { result.map_or_else(|e| super::errors::number(&e), |()| 0) }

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
pub unsafe extern "C" fn orekit_rs_flights_free(flights: *mut Vec<Flight>) { if !flights.is_null() { drop(unsafe { Box::from_raw(flights) }); } }

/// A small effect on a satellite. `kind` is 0 for an impulse `delta_v` (m/s, in the frame of the state) with a specific impulse (s) at `state`, in the
/// elements with the number `elements` of [`Variables::from_ids`] or, if it is negative, those that Orekit chooses; 1 for the drift by J2 that follows from the change of
/// the orbit of `state` to the one of `other`, and 2 for the drift after such an impulse. `field` holds the radius, central attraction and J2 of the gravity
/// field, and `before` is not 0 if the drift holds before the date of the state too.
#[repr(C)]
pub struct EffectRow { satellite: i64, kind: i32, elements: i32, before: i64, state: StateRow, other: StateRow, delta_v: Vector3, isp: f64, field: [f64; 3] }

impl EffectRow {
    fn read(&self) -> Option<SmallEffect> {
        let (state, before) = (self.state.read()?, self.before != 0);
        let impulse = || {
            let elements = if self.elements < 0 { None } else { Some(Variables::from_ids(self.elements, Anomaly::Mean as i32)?) };
            Impulse::new(state.date, &state.orbit, elements, self.delta_v, self.isp).ok().map(SmallEffect::Impulse)
        };
        match self.kind {
            0 => impulse(),
            1 => J2Effect::new(state.date, &state.orbit, &self.other.read()?.orbit, before, self.field).ok().map(SmallEffect::Drift),
            _ => impulse()?.drift(&state, before, self.field).ok().map(SmallEffect::Drift),
        }
    }
}

/// Copies of satellites with small effects, which each one gets in the order given. Null if an effect cannot be computed, whose number is then in `refused`.
/// # Safety
/// `effects` must point to `n` items.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_flights_with_effects(flights: &Vec<Flight>, n: usize, effects: *const EffectRow, refused: &mut i64) -> *mut Vec<Flight> {
    let mut lists = vec![Vec::new(); flights.len()];
    for (i, row) in unsafe { slice::from_raw_parts(effects, n) }.iter().enumerate() {
        let (Some(list), Some(effect)) = (usize::try_from(row.satellite).ok().and_then(|i| lists.get_mut(i)), row.read()) else {
            *refused = i as i64;
            return std::ptr::null_mut();
        };
        list.push(effect);
    }
    Box::into_raw(Box::new(flights.iter().zip(lists).map(|(f, list)| f.clone().with_effects(list)).collect()))
}

/// Satellite number `which` of `flights`, from the first to the last of `dates`.
#[repr(C)]
pub struct Part { flights: *const Vec<Flight>, which: i64, dates: [Epoch; 2] }

/// `n` satellites that each follow several others one after the other: `counts` parts for each. Writes the first and last date of each one.
/// Null if one has no parts or parts in different frames.
/// # Safety
/// `counts` and `dates` must point to `n` items and `parts` to all parts, whose flights must exist.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_flights_joined(n: usize, counts: *const i64, parts: *const Part, dates: *mut [Epoch; 2]) -> *mut Vec<Flight> {
    let (counts, dates) = unsafe { (slice::from_raw_parts(counts, n), slice::from_raw_parts_mut(dates, n)) };
    let mut parts = unsafe { slice::from_raw_parts(parts, counts.iter().sum::<i64>() as usize) }.iter();
    let joined = counts.iter().zip(dates).map(|(&count, dates)| {
        let own: Option<Vec<_>> = parts.by_ref().take(count as usize).map(|p| Some((unsafe { &*p.flights }.get(usize::try_from(p.which).ok()?)?, p.dates))).collect();
        let (flight, all) = super::errors::kept(Flight::joined(&own?))?;
        *dates = all;
        Some(flight)
    });
    joined.collect::<Option<Vec<_>>>().map_or(std::ptr::null_mut(), |f| Box::into_raw(Box::new(f)))
}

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

/// Derivatives of position and velocity by those of the initial state, for every satellite at its own `m` dates: with `columns` = 7 also by the drag
/// coefficient M2 or the drag term of two-line elements, with 21 by the 15 parameters of navigation satellites. `out` and `status` are as for
/// `orekit_rs_analytical_matrices`. Returns 0, or -1 if a satellite has no such parameters.
/// # Safety
/// `dates` must point to `m` dates for every satellite, `status` to an integer for each, and `out` to 6 times `columns` doubles for every date.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_flights_matrices(ctx: &Context, flights: &Vec<Flight>, columns: i32, m: usize, dates: *const Epoch, out: *mut f64,
    status: *mut i32, threads: i32) -> i32 {
    let (n, earth, threads) = (flights.len(), &ctx.earth, threads.max(1) as usize);
    let (dates, status) = unsafe { (slice::from_raw_parts(dates, n * m), slice::from_raw_parts_mut(status, n)) };
    let fits = |f: &Flight| match (columns, f.theory()) {
        (_, Theory::Joined(_)) => false,
        _ if f.has_effects() => false,
        (6, _) | (7, Theory::BrouwerLyddane(..) | Theory::Tle(_)) | (21, Theory::Navigation(..)) => true,
        _ => false,
    };
    if !flights.iter().all(fits) { return -1; }
    match columns {
        6 => all(flights, dates, m, unsafe { slice::from_raw_parts_mut(out.cast(), n * m) }, status, threads, |f, dates, out| f.matrices(earth, dates, out)),
        7 => all(flights, dates, m, unsafe { slice::from_raw_parts_mut(out.cast(), n * m) }, status, threads,
            |f, dates, out| f.matrices_with_drag(earth, dates, out).unwrap_or(Err(Hipparchus::SingularMatrix.into()))),
        _ => all(flights, dates, m, unsafe { slice::from_raw_parts_mut(out.cast::<Rows<21>>(), n * m) }, status, threads, |f, dates, out| match f.theory() {
            Theory::Navigation(satellite, frame) => matrices_of(satellite, *frame, earth, dates, out),
            _ => Err(Hipparchus::SingularMatrix.into()),
        }),
    }
    0
}

impl Reader<'_> {
    /// 0 for none, or one of [`Effect`] with its numbers.
    pub(super) fn effect(&mut self, ellipsoid: Ellipsoid) -> Option<Option<Effect>> {
        Some(match self.int()? {
            0 => None,
            1 => Some(Effect::Restart),
            2 => Some(Effect::Add { position: self.vector()?, velocity: self.vector()?, mass: self.double()? }),
            3 => {
                let (aim, isp, cost) = (self.aim()?, self.double()?, *Cost::ALL.get(usize::try_from(self.int()?).ok()?)?);
                let own = if self.flag()? {
                    let id = i32::try_from(self.int()?).ok()?;
                    Some(attitude(id, &[self.double()?, self.double()?, self.double()?, self.double()?], ellipsoid)?)
                } else { None };
                Some(Effect::Impulse { aim, isp, cost, attitude: own })
            }
            _ => return None,
        })
    }
}

impl From<&Found> for EventRow {
    fn from(f: &Found) -> Self { Self { satellite: f.satellite as i64, detector: f.detector as i64, date: f.date, change: f.change as i64 } }
}

/// A tree of frames, the frame of a flight in it, the law, the laws of impulses, and where the attitude at the end goes.
struct Turned<'a> { growing: &'a Growing, frame: Frame, law: Framed, impulses: Vec<(usize, Framed)>, attitude: *mut [f64; 10] }

/// What follows the detectors if the attitude comes from one of `ffi::framed`: the address of the tree, the frame of the flight, the law, those of single impulses after the numbers of their
/// detectors, and the address for the attitude at the end. The caller vouches for both addresses.
fn facing<'a>(c: &mut Reader, ephemeris: Option<&Ephemeris>) -> Option<Turned<'a>> {
    let growing = usize::try_from(c.int()?).ok()? as *mut Growing;
    // it lives as long as the propagation, which is all that the tree is asked for
    let ephemeris = ephemeris.map(|e| unsafe { &*std::ptr::from_ref(e) });
    let mut laws = Laws::new(unsafe { growing.as_mut() }?, ephemeris);
    let (frame, law) = (laws.frame(c)?, laws.law(c)?);
    let impulses = c.list(|c| Some((usize::try_from(c.int()?).ok()?, laws.law(c)?)))?;
    let attitude = usize::try_from(c.int()?).ok()? as *mut [f64; 10];
    (c.at_end() && !attitude.is_null()).then(|| Turned { growing: unsafe { &*growing }, frame, law, impulses, attitude })
}

/// Where a propagation ended: its date, state and mass, NaN after a failure.
#[repr(C)]
pub struct End { date: Epoch, state: [f64; 7] }

/// What is watched, and which part of it belongs to each of `n` satellites.
fn watches_of(n: usize, reader: &mut Reader, scene: &Scene) -> Option<(Vec<Watch>, Vec<Range<usize>>)> {
    let (mut watches, mut owned) = (Vec::new(), Vec::with_capacity(n));
    for _ in 0..n {
        let own = reader.list(|r| Some(Watch { detector: r.detector()?, effect: r.effect(scene.ellipsoid)? }))?;
        owned.push(watches.len()..watches.len() + own.len());
        watches.extend(own);
    }
    Some((watches, owned))
}

/// The same where nothing comes after it.
pub(super) fn read_watches(n: usize, code: &[i64], scene: &Scene) -> Option<(Vec<Watch>, Vec<Range<usize>>)> {
    let mut reader = Reader::new(code, scene.ellipsoid).with(scene.ephemeris);
    watches_of(n, &mut reader, scene).filter(|_| reader.at_end())
}

/// Propagates every satellite to its date in `to`, from its date in `from` or, if that is null, from where it is. The list in `watcher` holds for each
/// satellite the number of its detectors and these, each followed by what it does to the state: see `Reader::effect`. `fast` interpolates the slow motions of the
/// frames. A single satellite may have more after its detectors, see `facing`. The rest is as for `orekit_rs_events_find`.
/// # Safety
/// The pointers in `watcher` must point to what the numbers next to them say; `from`, `to` and `ends` to an item for each satellite.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_flights_run(ctx: &Context, flights: &mut Vec<Flight>, watcher: &Watcher, from: *const Epoch, to: *const Epoch, fast: i32,
    ends: *mut End, threads: i32, count: &mut i64) -> *mut EventRow {
    let n = flights.len();
    let (to, ends) = unsafe { (slice::from_raw_parts(to, n), slice::from_raw_parts_mut(ends, n)) };
    let from = (!from.is_null()).then(|| unsafe { slice::from_raw_parts(from, n) });
    let starts = || flights.iter().enumerate().map(|(i, f)| from.map_or(f.start, |d| d[i])).chain(to.iter().copied());
    let (Some(first), Some(last)) = (starts().min(), starts().max()) else { return hand_over(Vec::new(), count) };
    let (orbits, tables) = (unsafe { watcher.others.orbits() }, grids(fast != 0, first, last));
    let Some((code, scene)) = (unsafe { watcher.scene(&ctx.earth, &tables, &orbits) }) else { return std::ptr::null_mut() };
    let mut reader = Reader::new(code, scene.ellipsoid).with(scene.ephemeris);
    let Some((watches, owned)) = watches_of(n, &mut reader, &scene) else { return std::ptr::null_mut() };
    // a single satellite can have a law that works in the frames of a tree
    if !reader.at_end() {
        let [flight] = &mut flights[..] else { return std::ptr::null_mut() };
        let Some(Turned { growing, frame, law, impulses, attitude }) = facing(&mut reader, scene.ephemeris) else { return std::ptr::null_mut() };
        let mut sky = Sky::new(&growing.tree);
        if let Some(ephemeris) = scene.ephemeris { sky = sky.with(ephemeris); }
        for (frame, provider) in given(growing) { sky.give(frame, provider); }
        let facing = Facing { sky: &sky, frame, law, impulses };
        let (rows, end) = match fly_facing(flight, &scene, None, &facing, &watches, from.map(|d| d[0]), to[0], 0) {
            Ok((f, motion)) => {
                unsafe { *attitude = motion.to_array() };
                (f.found.iter().map(EventRow::from).collect(), End { date: f.end.date, state: f.end.row() })
            }
            Err(Halt { date, .. }) => (vec![EventRow { satellite: 0, detector: 0, date, change: -1 }], End { date, state: [f64::NAN; 7] }),
        };
        ends[0] = end;
        return hand_over(rows, count);
    }
    // usually hundreds of dates are checked for each satellite and day
    let quick = scene.grids.is_none() && Search::quick(&ctx.earth, 30 * watches.len(), last.since(first));
    let rough_tables = grids(quick, first, last);
    let rough = rough_tables.as_ref().map(|g| Scene { grids: Some(g), ..scene });
    let mut rows = Vec::new();
    for (i, (flown, end)) in fly_all(flights, &scene, rough.as_ref(), &watches, &owned, from, to, threads.max(1) as usize).into_iter().zip(ends).enumerate() {
        match flown {
            Ok(f) => {
                rows.extend(f.found.iter().map(|f| EventRow { satellite: i as i64, ..EventRow::from(f) }));
                *end = End { date: f.end.date, state: f.end.row() };
            }
            Err(Halt { date, .. }) => {
                rows.push(EventRow { satellite: i as i64, detector: 0, date, change: -1 });
                *end = End { date, state: [f64::NAN; 7] };
            }
        }
    }
    hand_over(rows, count)
}

/// Two dates and places to join, with a guess of the velocity at the first one, the mass there and the central attraction.
#[repr(C)]
pub struct Joining { dates: [Epoch; 2], positions: [Vector3; 2], velocity: Vector3, mass: f64, mu: f64 }

/// Corrects the velocity of each satellite at the start of its job so that it leads to the wanted position, as `orekit_rs_lambert_correct` does; each stays on the last orbit that was tried.
/// `watcher` is as for `orekit_rs_flights_run`. Returns 1 if what it holds is not understood.
/// # Safety
/// `jobs` and `out` must point to an item for each satellite.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_flights_correct(ctx: &Context, flights: &mut Vec<Flight>, watcher: &Watcher, jobs: *const Joining, how: &Correcting, out: *mut CorrectedRow) -> i32 {
    let n = flights.len();
    let (jobs, out) = unsafe { (slice::from_raw_parts(jobs, n), slice::from_raw_parts_mut(out, n)) };
    let (orbits, exact) = (unsafe { watcher.others.orbits() }, None);
    let Some((code, scene)) = (unsafe { watcher.scene(&ctx.earth, &exact, &orbits) }) else { return 1 };
    let Some((watches, owned)) = read_watches(n, code, &scene) else { return 1 };
    forget();
    for (i, (((flight, job), own), out)) in flights.iter_mut().zip(jobs).zip(owned).zip(out).enumerate() {
        *out = corrected(how.between(job.dates, job.positions, job.mass).solve_flight(flight, job.mu, &scene, None, &watches[own], job.velocity).map_err(|why| note(i, why)));
    }
    0
}
