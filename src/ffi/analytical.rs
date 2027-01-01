//! Analytical orbit models.
use super::errors::{forget, kept, note};
use crate::errors::Error;
use super::{dsst::Field, events::Reader, interpolation::Row, scale, Context};
use crate::analytical::averaged::Theory;
use crate::analytical::{glonass, intelsat, propagate, spread, BrouwerLyddane, Circular, EcksteinHechler, Search, Zonal};
use crate::attitude::{Motion, State};
use crate::dsst;
use crate::ellipsoid::Ellipsoid;
use crate::math::{Rotation, Vector3};
use crate::orbits::{Anomaly, Elements, Keplerian};
use crate::time::{Date, Epoch, Scale};
use super::slice;

/// One orbit: elements with the anomaly or latitude argument last, the central attraction that goes with them, the
/// drag coefficient M2 (Brouwer-Lyddane only), the date, and the kind of the last element (0 mean, 1 eccentric, 2 true).
#[repr(C)]
#[derive(Clone, Copy)]
pub struct Orbit { elements: [f64; 6], mu: f64, m2: f64, start: Epoch, kind: i64 }

/// Models of a list of orbits, some of which may have been rejected.
pub enum Models {
    BrouwerLyddane(Vec<Result<BrouwerLyddane, Error>>),
    EcksteinHechler(Vec<Result<EcksteinHechler, Error>>),
}

/// Builds the models of `n` orbits: Brouwer-Lyddane from Keplerian elements if `theory` is 0, else Eckstein-Hechler
/// from circular elements. The elements are osculating ones if `osculating` is not zero. `field` holds the reference
/// radius, the central attraction and un-normalized C20 to C60. A negative `limit` stands for the usual `tolerance` and
/// limit. Writes the mean elements (NaN if rejected), with the kind of their last element, and 0 or the reason of
/// rejection (`errors::number`). Null if a kind is unknown.
/// # Safety
/// `field` must point to 7 doubles, `orbits` to `n` orbits, `mean` to `6n` doubles, `kinds` and `status` to `n` integers.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_analytical_new(theory: i32, osculating: i32, field: &[f64; 7], tolerance: f64, limit: i32, n: usize,
    orbits: *const Orbit, mean: *mut [f64; 6], kinds: *mut i32, status: *mut i32, threads: i32) -> *mut Models {
    let orbits = unsafe { slice::from_raw_parts(orbits, n) };
    if orbits.iter().any(|o| anomaly(o).is_none()) { return std::ptr::null_mut(); }
    let (mean, kinds, status) = unsafe { (slice::from_raw_parts_mut(mean, n), slice::from_raw_parts_mut(kinds, n), slice::from_raw_parts_mut(status, n)) };
    let [radius, mu, c @ ..] = *field;
    let field = Zonal { radius, mu, c };
    let search = |usual| if limit < 0 { usual } else { Search { tolerance, limit: limit as u32 } };
    let mut report = |i: usize, model: Result<([f64; 6], Anomaly), Error>| match model {
        Ok((m, kind)) => (mean[i], kinds[i], status[i]) = (m, kind as i32, 0),
        Err(e) => (mean[i], kinds[i], status[i]) = ([f64::NAN; 6], 0, super::errors::number(&e)),
    };
    let models = if theory == 0 {
        let search = search(BrouwerLyddane::SEARCH);
        let models = build(orbits, threads, |o, kind| {
            let k = Keplerian::new(o.elements, kind);
            if osculating != 0 { BrouwerLyddane::from_osculating(o.start, k, o.mu, &field, o.m2, search) } else { BrouwerLyddane::from_mean(o.start, k, &field, o.m2) }
        });
        for (i, m) in models.iter().enumerate() { report(i, m.as_ref().map_err(Error::clone).map(|m| (m.mean().elements(), m.mean().kind))); }
        Models::BrouwerLyddane(models)
    } else {
        let search = search(EcksteinHechler::SEARCH);
        let models = build(orbits, threads, |o, kind| {
            let c = Circular::new(o.elements, kind);
            if osculating != 0 { EcksteinHechler::from_osculating(o.start, c, &field, search) } else { EcksteinHechler::from_mean(o.start, c, &field) }
        });
        for (i, m) in models.iter().enumerate() { report(i, m.as_ref().map_err(Error::clone).map(|m| (m.mean().elements(), m.mean().kind))); }
        Models::EcksteinHechler(models)
    };
    Box::into_raw(Box::new(models))
}

fn anomaly(o: &Orbit) -> Option<Anomaly> { Anomaly::from_id(i32::try_from(o.kind).ok()?) }

fn build<M: Clone + Send>(orbits: &[Orbit], threads: i32, model: impl Fn(&Orbit, Anomaly) -> Result<M, Error> + Sync) -> Vec<Result<M, Error>> {
    let mut models = vec![Err(Error::refused("no kind of anomaly")); orbits.len()];
    spread(orbits, &mut models, 1, threads.max(1) as usize, |o, out| if let Some(kind) = anomaly(o) { out[0] = model(o, kind) });
    models
}

/// # Safety
/// `models` must come from `orekit_rs_analytical_new` and not be used afterwards.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_analytical_free(models: *mut Models) { if !models.is_null() { drop(unsafe { Box::from_raw(models) }); } }

/// States (x, y, z, vx, vy, vz) of every orbit at `m` dates, all dates of the first orbit first. Returns how many
/// states are NaN: those of rejected orbits, and those where the model has left its range.
/// # Safety
/// `dates` must point to `m` dates and `out` to 6 doubles per orbit and date.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_analytical_states(models: &Models, m: usize, dates: *const Epoch, out: *mut [f64; 6], threads: i32) -> i64 {
    let dates = unsafe { slice::from_raw_parts(dates, m) };
    let threads = threads.max(1) as usize;
    let out = |n: usize| unsafe { slice::from_raw_parts_mut(out, n * m) };
    (match models {
        Models::BrouwerLyddane(models) => propagate(models, dates, out(models.len()), threads),
        Models::EcksteinHechler(models) => propagate(models, dates, out(models.len()), threads),
    }) as i64
}

/// Date (year, month, day and nothing) and seconds in Moscow, then longitude of the node, corrections to the inclination, argument of
/// perigee, eccentricity, corrections to the period and its rate.
#[repr(C)]
pub struct Almanac { day: [i32; 4], seconds: f64, values: [f64; 6] }

/// Position, velocity and acceleration, seen from the frame a transform leads to.
fn seen(s: State, transforms: Option<&[[f64; 7]]>, i: usize) -> [Vector3; 3] {
    let s = transforms.map_or(s, |t| {
        let [q0, q1, q2, q3, x, y, z] = t[i];
        Motion { rotation: Rotation::new(q0, q1, q2, q3), rate: Vector3::new(x, y, z), acceleration: Vector3::ZERO }.apply(s)
    });
    [s.position, s.velocity, s.acceleration]
}

/// An almanac as a list of numbers: what the satellite is like (channel, health and three corrections of clocks), how the time is given, the time, the seconds in the
/// day and six numbers of the orbit. The time is a day (0) with the number of a scale, where 10 is that of GLONASS, or the date of the node (1). The inner one is an error where
/// Orekit refuses the time.
pub(super) fn almanac(ctx: &Context, c: &mut Reader) -> Option<Result<glonass::Almanac, Error>> {
    let satellite = glonass::Satellite { channel: c.int()? as i32, health: c.int()? as i32, glonass_to_utc: c.double()?, gps_to_glonass: c.double()?, clock: c.double()? };
    let utc = &ctx.earth.utc;
    let dut1 = |date| ctx.earth.eop.at(date).ut1_utc;
    let node = if c.flag()? { Ok(c.date()?) } else {
        let day = Date::new(c.int()? as i32, c.int()? as i32, c.int()? as i32).map_err(Error::from);
        let id = c.int()? as i32;
        Err((day, if id == 10 { Scale::Glonass(utc) } else { scale(ctx, id, &dut1)? }))
    };
    let seconds = c.double()?;
    let mut orbit = [0.0; 6];
    for x in &mut orbit { *x = c.double()?; }
    let made = match node {
        Ok(date) => Ok(glonass::Almanac::from_node(date, seconds, orbit, Scale::Glonass(utc), utc)),
        Err((day, scale)) => day.and_then(|day| glonass::Almanac::in_scale(day, seconds, orbit, scale, utc)),
    };
    Some(made.map(|a| a.about(satellite)))
}

/// What an almanac says, 16 numbers: its date (seconds and attoseconds), the number of the day and of its interval of four years, channel, health, then as the bits of doubles
/// the seconds, the six numbers of the orbit and the corrections of the clocks. Returns 1, 0 where Orekit refuses the almanac, and -1 if `code` makes no sense.
/// # Safety
/// `code` must point to `len` numbers and `out` to 16.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_glonass_almanac(ctx: &Context, code: *const i64, len: usize, out: &mut [i64; 16]) -> i32 {
    let mut c = Reader::new(unsafe { slice::from_raw_parts(code, len) }, Ellipsoid { radius: 1.0, flattening: 0.0 });
    let Some(made) = almanac(ctx, &mut c) else { return -1 };
    let Some(a) = kept(made) else { return 0 };
    let whole = [a.date.0.seconds, a.date.0.attos, a.day.into(), a.interval.into(), a.satellite.channel.into(), a.satellite.health.into()];
    let orbit = [a.seconds, a.node, a.inclination, a.perigee, a.eccentricity, a.period, a.period_rate, a.satellite.glonass_to_utc, a.satellite.gps_to_glonass, a.satellite.clock];
    for (out, x) in out.iter_mut().zip(whole.into_iter().chain(orbit.map(|x| x.to_bits() as i64))) { *out = x; }
    1
}

const NOTHING: Vector3 = Vector3::new(f64::NAN, f64::NAN, f64::NAN);

/// Position, velocity and acceleration of `n` GLONASS satellites at `m` dates, all dates of the first satellite first. They are
/// Earth-fixed if `transforms` is null, else in the frame these (see `orekit_rs_transforms`), one per date, lead to. Not numbers for
/// an almanac without a proper date.
/// # Safety
/// `almanacs` must point to `n` items, `dates` and `transforms` to `m` and `out` to `n * m`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_glonass_almanacs(ctx: &Context, n: usize, almanacs: *const Almanac, m: usize, dates: *const Epoch, transforms: *const [f64; 7], out: *mut [Vector3; 3]) {
    let (almanacs, dates, out) = unsafe { (slice::from_raw_parts(almanacs, n), slice::from_raw_parts(dates, m), slice::from_raw_parts_mut(out, n * m)) };
    let transforms = (!transforms.is_null()).then(|| unsafe { slice::from_raw_parts(transforms, m) });
    let utc = &ctx.earth.utc;
    for (k, a) in almanacs.iter().enumerate() {
        let [year, month, day, _] = a.day;
        let almanac = Date::new(year, month, day).ok().and_then(|day| glonass::Almanac::new(day, a.seconds, a.values, utc).ok());
        for (i, &date) in dates.iter().enumerate() { out[k * m + i] = almanac.map_or([NOTHING; 3], |a| seen(a.state(date, utc), transforms, i)); }
    }
}

/// The same for satellites with Intelsat's elements. `polar` receives longitude and latitude (degrees) and distance (m), each with rate
/// and acceleration, unless it is null.
/// # Safety
/// `elements` must point to `n` items, `dates` and `transforms` to `m`, `out` and `polar` to `n * m`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_intelsat(n: usize, elements: *const intelsat::Elements, m: usize, dates: *const Epoch, transforms: *const [f64; 7], out: *mut [Vector3; 3], polar: *mut [[f64; 3]; 3]) {
    let (elements, dates, out) = unsafe { (slice::from_raw_parts(elements, n), slice::from_raw_parts(dates, m), slice::from_raw_parts_mut(out, n * m)) };
    let transforms = (!transforms.is_null()).then(|| unsafe { slice::from_raw_parts(transforms, m) });
    let mut polar = (!polar.is_null()).then(|| unsafe { slice::from_raw_parts_mut(polar, n * m) });
    for (k, e) in elements.iter().enumerate() {
        for (i, &date) in dates.iter().enumerate() {
            let place = e.at(date);
            out[k * m + i] = seen(place.state, transforms, i);
            if let Some(polar) = &mut polar { polar[k * m + i] = place.polar; }
        }
    }
}

/// Mean elements by a theory: 0 Brouwer-Lyddane, 1 Eckstein-Hechler, 2 SGP4 (in TEME), 3 DSST with zonal terms, whose field is only not
/// needed for SGP4. Without `orbits`, turns the `n` mean `elements` into osculating positions and velocities; with them, finds the mean
/// elements for these osculating orbits. Not numbers where there are none. Returns -1 for an unknown theory or a field that is too small.
/// # Safety
/// `dates`, `elements` and `orbits` must point to `n` items.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_averaged(ctx: &Context, theory: i32, field: Option<&Field>, tolerance: f64, limit: i32, n: usize, dates: *const Epoch, elements: *mut [f64; 6], orbits: *const Row) -> i32 {
    let (dates, elements) = unsafe { (slice::from_raw_parts(dates, n), slice::from_raw_parts_mut(elements, n)) };
    let harmonics = field.map(|f| unsafe { f.harmonics() });
    let theory = match (theory, &harmonics) {
        (2, _) => Theory::Sgp4(&ctx.earth.utc),
        (3, Some(h)) => Theory::Dsst(dsst::Forces { mu: h.mu, zonal: Some(h), tesseral: None, j2_squared: None, earth: None, bodies: None, sunlight: None, drag: None, central: Default::default(), seen: None, grid: Default::default() }),
        (0 | 1, Some(h)) if h.degree >= 5 + theory as usize => {
            let field = Zonal { radius: h.radius, mu: h.mu, c: std::array::from_fn(|i| h.c.get(i + 2).map_or(0.0, |c| c[0])) };
            if theory == 0 { Theory::BrouwerLyddane(field) } else { Theory::EcksteinHechler(field) }
        }
        _ => return -1,
    };
    let search = Search { tolerance, limit: limit.max(0) as u32 };
    forget();
    for (i, (&date, e)) in dates.iter().zip(elements).enumerate() {
        let found = if orbits.is_null() { theory.osculating(date, *e).map(|(p, v)| [p.x, p.y, p.z, v.x, v.y, v.z]) } else {
            unsafe { &*orbits.add(i) }.made().and_then(|o| theory.mean(date, &o, search))
        };
        *e = found.unwrap_or_else(|why| { note(i, why); [f64::NAN; 6] });
    }
    0
}
