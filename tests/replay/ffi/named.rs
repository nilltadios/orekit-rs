//! Stations, satellites, ambiguities and other parameters of measurements with their names, for measurements and orbit determination.
use super::clocks::Made;
use super::estimation::Observations;
use super::events::Reader;
use super::parameters::Out;
use super::Context;
use crate::ellipsoid::Ellipsoid;
use crate::estimation::Numbers;
use crate::gnss::ambiguity::{unfix, Cache, Method, Solver, Unfixed};
use crate::math::Vector3;
use crate::measurements::{Clock, Found, Now, Participant, Role, Satellite, AMBIGUITY, PARAMETERS};
use crate::parameters::{Driver, Drivers};
use crate::time::Epoch;
use super::slice;

/// Which parameters are among the numbers that are to be found, and where.
enum Sought {
    /// All that are selected, in the order in which the measurements have them; nothing is joined.
    Names(Vec<String>),
    Numbers(Numbers),
}

impl Sought {
    fn of(&self, all: &Drivers, d: &Driver) -> Option<usize> {
        match self { Self::Names(names) => names.iter().position(|n| *n == d.name), Self::Numbers(numbers) => numbers.of(all, d) }
    }
}

/// The parameters of a measurement in their order: who takes part, each with a role (0 the satellite, 1 the station or the other satellite, 2 the second station), the ambiguity or -1, and others.
struct Measured { parts: Vec<(usize, Role)>, ambiguity: Option<usize>, more: Vec<usize> }

/// All of them and what is measured.
pub struct Named { all: Drivers, participants: Vec<Participant>, ambiguities: Vec<usize>, measured: Vec<Measured>, sought: Sought, now: Vec<Now> }

/// Reads which parameter is meant: that at a place of a participant, or if this is -1, one of the others.
fn parameter(c: &mut Reader, participants: &[Participant], more: &[usize]) -> Option<usize> {
    let (who, place) = (c.int()?, usize::try_from(c.int()?).ok()?);
    if who < 0 { more.get(place).copied() } else { participants.get(who as usize)?.parameters().get(place).copied() }
}

impl Named {
    /// First the stations and satellites: 0 a satellite with a number and maybe a name, 1 a station, 2 one that moves, both with a name, and then maybe a clock as in [`Made::read`]. Then other parameters: 0 one with a name, reference, scale and limits, 1 the ambiguity
    /// of a signal by emitter, receiver and wavelength. Then changes of them: 0 the value, 1 whether it is to be found, 2 the reference date, 3 the least and 4 the largest value, 5 the scale and 6 the reference value. Then what is measured, see [`Measured`].
    /// At last what is to be found: 0 what is selected for each measurement by itself, 1 for a fit with a default date, 2 for a filter with the date where it starts, those that it gets, and the date before each measurement.
    fn read(mut c: Reader) -> Option<Self> {
        let (mut all, mut made, mut cache) = (Drivers::new(), Made::default(), Cache::default());
        let (mut participants, mut more, mut kinds) = (Vec::new(), Vec::new(), Vec::new());
        for _ in 0..c.int()? {
            let kind = c.int()?;
            let number = if kind == 0 { usize::try_from(c.int()?).ok()? } else { 0 };
            let name = if kind != 0 || c.flag()? { Some(c.text()?) } else { None };
            let clock = if c.flag()? { Some(made.read(&mut c, &mut all)?.ok()?) } else { None };
            participants.push(match (kind, &name) {
                (0, name) => Participant::satellite(&mut all, number, name.as_deref(), clock),
                (1, Some(name)) => Participant::station(&mut all, name, clock),
                (2, Some(name)) => Participant::moved_station(&mut all, name, clock),
                _ => return None,
            });
        }
        for _ in 0..c.int()? {
            let kind = c.int()?;
            kinds.push(kind);
            more.push(match kind {
                0 => { let d = Driver::new(&c.text()?, c.double()?, c.double()?, [c.double()?, c.double()?]).ok()?; all.insert(d) }
                1 => cache.parameter(&mut all, &c.text()?, &c.text()?, c.double()?),
                _ => return None,
            });
        }
        for _ in 0..c.int()? {
            let what = c.int()?;
            let id = parameter(&mut c, &participants, &more)?;
            match what {
                0 => all.set(id, c.double()?),
                1 => all.select(id, c.flag()?),
                2 => { let date = if c.flag()? { Some(c.date()?) } else { None }; all.set_reference_date(id, date); }
                3 => all.set_least(id, c.double()?).ok()?,
                4 => all.set_most(id, c.double()?).ok()?,
                5 => all.set_scale(id, c.double()?),
                6 => all.set_reference(id, c.double()?),
                _ => return None,
            }
        }
        let measured = c.list(|c| {
            let parts = c.list(|c| {
                let who = usize::try_from(c.int()?).ok().filter(|&i| i < participants.len())?;
                Some((who, *[Role::Satellite, Role::Observer, Role::Second].get(usize::try_from(c.int()?).ok()?)?))
            })?;
            let ambiguity = usize::try_from(c.int()?).ok().and_then(|i| more.get(i)).copied();
            Some(Measured { parts, ambiguity, more: c.list(|c| more.get(usize::try_from(c.int()?).ok()?).copied())? })
        })?;
        let parameters = |m: &Measured| Self::parameters(&participants, m);
        let sought = match c.int()? {
            0 => {
                let mut names: Vec<String> = Vec::new();
                for id in measured.iter().flat_map(parameters) { let d = &all[id]; if d.selected && !names.contains(&d.name) { names.push(d.name.clone()); } }
                Sought::Names(names)
            }
            1 => { let date = c.date()?; Sought::Numbers(Numbers::of_fit(&mut all, measured.iter().flat_map(parameters), date).ok()?) }
            2 => {
                let date = c.date()?;
                let wanted = c.list(|c| parameter(c, &participants, &more))?;
                let numbers = Numbers::of_filter(&mut all, wanted, date).ok()?;
                for m in &measured { let last = c.date()?; Numbers::before(&mut all, parameters(m), last); }
                Sought::Numbers(numbers)
            }
            _ => return None,
        };
        let ambiguities = kinds.iter().zip(&more).filter(|k| *k.0 == 1).map(|k| *k.1).collect();
        let mut named = Self { all, participants, ambiguities, measured, sought, now: Vec::new() };
        named.update();
        Some(named)
    }

    fn parameters(participants: &[Participant], m: &Measured) -> Vec<usize> {
        let of = m.parts.iter().flat_map(|&(i, _)| participants[i].parameters());
        of.chain(m.ambiguity).chain(m.more.iter().copied()).collect()
    }

    fn update(&mut self) { self.now = self.participants.iter().map(|p| p.read(&self.all, &|d| self.sought.of(&self.all, d))).collect(); }

    /// For each measurement which numbers the [`PARAMETERS`] are, or -1, and all its parameters, each with its number. Then those that are to be found: the reference, the scale, the limits and the scaled value of each.
    fn tell(&self) -> Out {
        let mut out = Out::default();
        let number = |d: &Driver| self.sought.of(&self.all, d);
        for m in &self.measured {
            let mut found: Found = [None; PARAMETERS];
            for &(i, role) in &m.parts { self.participants[i].find(&self.all, role, &number, &mut found); }
            found[AMBIGUITY] = m.ambiguity.and_then(|id| number(&self.all[id]));
            for f in found { out.int(f.map_or(-1, |k| k as i64)); }
            let all = Self::parameters(&self.participants, m);
            out.int(all.len() as i64);
            for id in all { out.driver(&self.all[id]); out.int(number(&self.all[id]).map_or(-1, |k| k as i64)); }
        }
        if let Sought::Numbers(numbers) = &self.sought {
            for (g, id) in numbers.guesses(&self.all).iter().zip(numbers.parameters(&self.all)) {
                out.name(&self.all[id].name);
                for x in [g.value, g.scale, g.limits[0], g.limits[1], g.start] { out.double(x); }
            }
        }
        out
    }
}

/// Makes stations, satellites and other parameters with names, see [`Named::read`]. Null if it makes no sense.
/// # Safety
/// `code` must point to `n` numbers.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_named(code: *const i64, n: usize) -> *mut Named {
    let code = Reader::new(unsafe { slice::from_raw_parts(code, n) }, Ellipsoid { radius: f64::NAN, flattening: f64::NAN });
    Named::read(code).map_or(std::ptr::null_mut(), |n| Box::into_raw(Box::new(n)))
}

/// # Safety
/// It must come from `orekit_rs_named` and not be used again.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_named_free(named: *mut Named) { if !named.is_null() { drop(unsafe { Box::from_raw(named) }); } }

/// Writes what [`Named::tell`] says as far as there is `room`, and returns how many numbers there are.
/// # Safety
/// `out` must point to `room` numbers.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_named_tell(named: &Named, out: *mut i64, room: usize) -> i64 { unsafe { named.tell().give(out, room) } }

/// A station or satellite for a [`super::measurements::Measurement`], as long as the values are not changed.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_named_participant(named: &Named, i: usize) -> *const Now { named.now.get(i).map_or(std::ptr::null(), |n| n) }

/// Gives the parameters that were looked for the `n` values that were found.
/// # Safety
/// `values` must point to `n` numbers.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_named_take(named: &mut Named, values: *const f64, n: usize) {
    if let Sought::Numbers(numbers) = &named.sought { numbers.take(&mut named.all, unsafe { slice::from_raw_parts(values, n) }); }
    named.update();
}

/// Fixes the ambiguities after an orbit determination, whose `covariance` of `n` numbers has `first` others before those of the measurements. The method is 0 for LAMBDA, 1 for the modified one and 2 for bootstrapping with at `least` such a
/// probability. The places of the fixed ones among the numbers go to `fixed`. Returns how many there are, or -1 for an unknown parameter, -2 for others that were estimated, -3 without candidates or for a singular covariance and -4 for an integer beyond limits.
/// # Safety
/// `covariance` must point to `n * n` numbers, and `fixed` to one for each that is looked for.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_named_fix(named: &mut Named, method: i32, least: f64, ratio: f64, first: usize, covariance: *const f64, n: usize, fixed: *mut i64) -> i64 {
    let rows: Vec<Vec<f64>> = (0..n).map(|i| unsafe { slice::from_raw_parts(covariance.add(n * i), n) }.to_vec()).collect();
    let Sought::Numbers(numbers) = &named.sought else { return -1 };
    let estimated = numbers.parameters(&named.all);
    let solver = Solver { method: match method { 0 => Method::Lambda, 1 => Method::ModifiedLambda, _ => Method::Bootstrapping(least) }, ratio };
    let done = solver.fix(&mut named.all, &named.ambiguities, &estimated, first, &rows);
    named.update();
    match done {
        Ok(ids) => {
            for (k, id) in ids.iter().enumerate() { unsafe { *fixed.add(k) = estimated.iter().position(|e| e == id).map_or(-1, |p| p as i64); } }
            ids.len() as i64
        }
        Err(Unfixed::Unknown(_)) => -1,
        Err(Unfixed::Others) => -2,
        Err(Unfixed::Failed(_)) => -3,
        Err(Unfixed::Limit(_)) => -4,
    }
}

/// Lets the ambiguity `k` have any value again.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_named_unfix(named: &mut Named, k: usize) {
    if let Some(&id) = named.ambiguities.get(k) { unfix(&mut named.all, id); }
    named.update();
}

/// The state of a satellite in GCRF: position, velocity and acceleration.
#[repr(C)]
pub struct State { date: Epoch, state: [f64; 9] }

/// What a measurement should be: the values alone, and again with the derivatives by the states of two satellites.
#[repr(C)]
pub struct Values { alone: [f64; 6], value: [f64; 6], by_state: [[[f64; 6]; 6]; 2] }

/// Measures the observations with `states` of two satellites for each, where `others` are the values of the `count` numbers that are to be found, and gives the derivatives of six values by each of these numbers. What Orekit does not have is not a number.
/// Returns 1 for unknown observations.
/// # Safety
/// `states` must point to two for each observation, `out` to one, and `by_number` to `6 * count` numbers for each.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_observe(ctx: &Context, radius: f64, flattening: f64, mu: f64, given: &Observations, states: *const [State; 2], others: *const f64, count: usize, out: *mut Values, by_number: *mut f64) -> i32 {
    let others = if count == 0 { &[] } else { unsafe { slice::from_raw_parts(others, count) } };
    let done = unsafe { given.with(Ellipsoid { radius, flattening }, mu, 2, count, |all| {
        for (i, o) in all.iter().enumerate() {
            let states = (*states.add(i)).each_ref().map(|s| {
                let part = |j: usize| Vector3::new(s.state[j], s.state[j + 1], s.state[j + 2]);
                Satellite { date: s.date, position: part(0), velocity: part(3), acceleration: part(6), mu, clock: Clock::PERFECT, elements: None }
            });
            let states = states.each_ref();
            let nothing = [f64::NAN; 6];
            let m = o.measure(&ctx.earth, others, states);
            *out.add(i) = Values { alone: o.measure_value(&ctx.earth, others, states).unwrap_or(nothing), value: m.as_ref().map_or(nothing, |m| m.value), by_state: m.as_ref().map_or([[nothing; 6]; 2], |m| m.by_state) };
            for k in 0..count { *by_number.add(6 * (i * count + k)).cast() = m.as_ref().map_or(nothing, |m| m.by_number[k]); }
        }
    }) };
    i32::from(done.is_none())
}
