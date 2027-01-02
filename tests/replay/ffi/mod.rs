//! C interface used by the Java bridge (`bridge/`).
//!
//! Conventions: arrays are caller-allocated `f64` buffers; a non-zero return value is an error.
use crate::atmosphere::{msis::Seasons, Activities, Atmosphere, Drag, SpaceWeather};
use crate::bodies::{Body, Ephemeris, Moment};
use crate::ellipsoid::{Ellipsoid, Geodetic};
use crate::frames::{map_dates, Change, Earth, Eop, NutationGrid, Spin};
use crate::lambert::Lambert;
use crate::math::matrix::{inverse, IDENTITY};
use crate::math::vector::linear_combination;
use crate::math::lanes::Lanes;
use crate::math::{fast, Convention, Rotation, Vector3};
use crate::orbits::{convert_anomaly, propagate_kepler, Anomaly, Elements, Keplerian};
use crate::propagation::{propagate, propagate_watching, Central, Failure, Forces, Gravity, GravityFile, GravityFormat, GravityWork, Maneuvers, Parameter, Steps, Sunlight, Variables};
use crate::reading::Reading;
use crate::sp3::{Sp3, Sp3State};
use crate::time::{Date, DateTime, Epoch, Scale, TimeOffset, Utc};
use crate::tle::{propagate_grid, Sgp4, Tle};
use std::sync::Arc;

/// As `std::slice`, but a list without items may also be a null pointer, as Java gives it.
mod slice {
    pub(super) use std::slice::from_ref;
    /// # Safety
    /// `at` must point to `n` items that nothing else writes, unless `n` is 0.
    pub(super) unsafe fn from_raw_parts<'a, T>(at: *const T, n: usize) -> &'a [T] { if n == 0 { &[] } else { unsafe { std::slice::from_raw_parts(at, n) } } }
    /// # Safety
    /// `at` must point to `n` items that nothing else uses, unless `n` is 0.
    pub(super) unsafe fn from_raw_parts_mut<'a, T>(at: *mut T, n: usize) -> &'a mut [T] { if n == 0 { &mut [] } else { unsafe { std::slice::from_raw_parts_mut(at, n) } } }
}

pub mod aims;
pub mod analytical;
pub mod attitudes;
pub mod bodies;
pub mod calendar;
pub mod builders;
pub mod built;
pub mod ccsds;
pub mod clocks;
pub mod collision;
pub mod control;
pub mod context;
pub mod conversion;
pub mod crd;
pub mod covariance;
pub mod daf;
pub mod data;
pub mod dates;
pub mod dsst;
pub mod earth_models;
pub mod elements;
pub mod environment;
pub mod ephemeris;
pub mod escorts;
pub mod estimation;
pub mod events;
pub mod field_aims;
pub mod field_collision;
pub mod field_covariance;
pub mod field_control;
pub mod field_coordinates;
pub mod field_frames;
pub mod field_intelsat;
pub mod field_messages;
pub mod field_orbits;
pub mod field_detectors;
pub mod field_propagators;
pub mod field_relative;
pub mod field_relative_maneuver;
pub mod field_samples;
pub mod field_spacecraft;
pub mod field_ground;
pub mod field_states;
pub mod field_tles;
pub mod field_tree;
pub mod field_environment;
pub mod field_ionosphere;
pub mod field_troposphere;
pub mod field_weather;
pub mod field_dates;
pub mod field_interpolation;
pub mod field_forces;
pub mod fields;
pub mod formulas;
pub mod fields_of_view;
pub mod flights;
pub mod forces;
pub mod framed;
pub mod frames;
pub mod free;
pub mod generation;
pub mod gnss;
pub mod maneuvers;
pub mod matrices;
pub mod mean_events;
pub mod named;
pub mod ntrip;
pub mod names;
pub mod orbit_covariances;
pub mod measurements;
pub mod gnss_attitudes;
pub mod gnss_files;
pub mod gnss_fits;
pub mod gnss_messages;
pub mod gnss_processing;
pub mod iers;
pub mod ground;
pub mod guidance;
pub mod interpolation;
pub mod lambert;
pub mod parameters;
pub mod partials;
pub mod prediction;
pub mod propagator;
pub mod random;
pub mod reading;
pub mod utilities;
pub mod relative;
pub mod shapes;
pub mod short_periods;
pub mod signals;
pub mod streams;
pub mod tessellation;
pub mod three_body;
pub mod stored;
pub mod tree;
pub mod tides;
pub mod troposphere;
pub mod units;
use tides::TideModels;

/// Bumped whenever a signature below changes; the Java side refuses a mismatched library.
pub const ABI_VERSION: i32 = 210;

#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_abi_version() -> i32 { ABI_VERSION }

/// Applies one-argument function `op` to `n` values.
/// # Safety
/// `x` and `out` must each point to `n` doubles.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_math1(op: i32, n: usize, x: *const f64, out: *mut f64) -> i32 {
    let f: fn(f64) -> f64 = match op {
        0 => fast::sin, 1 => fast::cos, 2 => fast::tan, 3 => fast::asin, 4 => fast::acos, 5 => fast::atan,
        6 => fast::exp, 7 => fast::log, 8 => fast::log10, 9 => fast::cbrt, 10 => fast::to_radians,
        11 => fast::to_degrees, 12 => |x| fast::sin_cos(x).0, 13 => |x| fast::sin_cos(x).1,
        14 => fast::rint, 15 => f64::floor, 16 => f64::ceil,
        17 => fast::sinh, 18 => fast::tanh, 19 => fast::asinh, 20 => fast::cosh, 24 => fast::log1p, 23 => |x| fast::round(x) as f64,
        // four at a time
        21 | 22 => |x| x,
        _ => return 1,
    };
    let (x, out) = unsafe { (slice::from_raw_parts(x, n), slice::from_raw_parts_mut(out, n)) };
    if op == 21 || op == 22 {
        for (o, x) in out.as_chunks_mut().0.iter_mut().zip(x.as_chunks::<4>().0) {
            let (sin, cos) = Lanes(*x).sin_cos();
            *o = if op == 21 { sin.0 } else { cos.0 };
        }
        return 0;
    }
    for (o, &v) in out.iter_mut().zip(x) { *o = f(v); }
    0
}

/// Applies two-argument function `op` to `n` pairs.
/// # Safety
/// `x`, `y` and `out` must each point to `n` doubles.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_math2(op: i32, n: usize, x: *const f64, y: *const f64, out: *mut f64) -> i32 {
    let f: fn(f64, f64) -> f64 = match op {
        0 => fast::atan2, 1 => fast::pow, 2 => fast::hypot, 3 => fast::normalize_angle,
        4 => |x, y| fast::scalb(x, y as i32), 5 => |x, y| fast::powi(x, y as i64), 6 => fast::min, 7 => fast::max,
        // four at a time, a power with the first exponent of the four
        8 | 9 => |x, _| x,
        _ => return 1,
    };
    let (x, y, out) = unsafe { (slice::from_raw_parts(x, n), slice::from_raw_parts(y, n), slice::from_raw_parts_mut(out, n)) };
    if op == 8 || op == 9 {
        for ((o, x), y) in out.as_chunks_mut().0.iter_mut().zip(x.as_chunks::<4>().0).zip(y.as_chunks().0) {
            *o = if op == 8 { Lanes(*x).atan2(Lanes(*y)).0 } else { Lanes(*x).pow(y[0]).0 };
        }
        return 0;
    }
    for i in 0..n { out[i] = f(x[i], y[i]); }
    0
}

/// Vector/rotation self-check: from 6 doubles (u, v) and an angle, writes 23 derived values.
/// # Safety
/// `input` must point to 7 doubles and `out` to 23.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_geometry_probe(input: *const f64, out: *mut f64) {
    let (i, o) = unsafe { (slice::from_raw_parts(input, 7), slice::from_raw_parts_mut(out, 23)) };
    let (u, v) = (Vector3::new(i[0], i[1], i[2]), Vector3::new(i[3], i[4], i[5]));
    let r = Rotation::from_axis_angle(u, i[6], Convention::VectorOperator);
    let s = Rotation::between(u, v);
    let c = r.compose(s, Convention::FrameTransform);
    let d = r.compose_inverse(s, Convention::VectorOperator);
    let (x, a, b) = (u.cross(v), c.apply(v), d.apply_inverse(u));
    let l = Vector3::combine([i[6], 2.5, -1.25], [u, v, x]);
    o.copy_from_slice(&[u.dot(v), u.angle(v), u.alpha(), u.delta(), x.x, x.y, x.z, a.x, a.y, a.z, b.x, b.y, b.z,
        l.x, l.y, l.z, c.angle(), c.q0, c.q1, c.q2, c.q3, d.axis(Convention::VectorOperator).x,
        // a long sum that nearly cancels, so that its rounding shows
        linear_combination([u.x, u.y, u.z, -u.z, -u.x, -u.y], [v.x, v.y, v.z, v.z, v.x, v.y * (1.0 + 1e-15)])]);
}

/// Data shared by the functions below; created once and then only read, so it can be used from many threads.
pub struct Context { earth: Earth }

/// Creates a context from the text of `tai-utc.dat` and of `finals2000A.all` (which may be empty: no Earth
/// orientation corrections). `tides` adds the ocean tide corrections. Returns null if parsing fails.
/// # Safety
/// `text` must point to `len` bytes and `eop` to `eop_len` bytes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_context_new(text: *const u8, len: usize, eop: *const u8, eop_len: usize, tides: i32) -> *mut Context {
    let read = |p, n| String::from_utf8_lossy(unsafe { slice::from_raw_parts(p, n) });
    let earth = Utc::parse_tai_utc_dat(&read(text, len))
        .and_then(|utc| Ok(Earth { eop: Eop::parse_finals2000a(&read(eop, eop_len), &utc, tides != 0)?, utc }));
    earth.map_or(std::ptr::null_mut(), |earth| Box::into_raw(Box::new(Context { earth })))
}

/// # Safety
/// `ctx` must come from `orekit_rs_context_new` and not be used afterwards.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_context_free(ctx: *mut Context) { if !ctx.is_null() { drop(unsafe { Box::from_raw(ctx) }); } }

fn scale<'a>(ctx: &'a Context, id: i32, dut1: &'a dyn Fn(Epoch) -> f64) -> Option<Scale<'a>> {
    Some(match id {
        0 => Scale::Tai, 1 => Scale::Tt, 2 => Scale::Tdb, 3 => Scale::Tcg, 4 => Scale::Tcb, 5 => Scale::Gps,
        6 => Scale::Beidou, 7 => Scale::Utc(&ctx.earth.utc),
        8 => Scale::Ut1(&ctx.earth.utc, dut1), 9 => Scale::Gmst(&ctx.earth.utc, dut1),
        _ => return None,
    })
}

/// For `n` instants (seconds, attoseconds): writes the scale offset from TAI and the calendar reading,
/// 9 integers each: offset s, offset as, year, month, day, hour, minute, second s, second as.
/// # Safety
/// `epochs` must point to `2n` integers and `out` to `9n`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_to_calendar(ctx: &Context, id: i32, n: usize, epochs: *const i64, out: *mut i64) -> i32 {
    let dut1 = |d| ctx.earth.eop.at(d).ut1_utc;
    let Some(s) = scale(ctx, id, &dut1) else { return 1 };
    let (e, o) = unsafe { (slice::from_raw_parts(epochs, 2 * n), slice::from_raw_parts_mut(out, 9 * n)) };
    for (e, o) in e.chunks_exact(2).zip(o.chunks_exact_mut(9)) {
        let date = Epoch(TimeOffset { seconds: e[0], attos: e[1] });
        let (off, t) = (s.offset_from_tai(date), s.to_date_time(date));
        let d = t.date;
        o.copy_from_slice(&[off.seconds, off.attos, d.year as i64, d.month as i64, d.day as i64,
            t.hour as i64, t.minute as i64, t.second.seconds, t.second.attos]);
    }
    0
}

/// Inverse of `orekit_rs_to_calendar`: 7 integers in (year .. second as), 2 out per date.
/// # Safety
/// `cal` must point to `7n` integers and `out` to `2n`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_from_calendar(ctx: &Context, id: i32, n: usize, cal: *const i64, out: *mut i64) -> i32 {
    let dut1 = |d| ctx.earth.eop.at(d).ut1_utc;
    let Some(s) = scale(ctx, id, &dut1) else { return 1 };
    let (c, o) = unsafe { (slice::from_raw_parts(cal, 7 * n), slice::from_raw_parts_mut(out, 2 * n)) };
    for (c, o) in c.chunks_exact(7).zip(o.chunks_exact_mut(2)) {
        let Some(date) = Date::new(c[0] as i32, c[1] as i32, c[2] as i32) else { return 2 };
        let t = DateTime { date, hour: c[3] as i32, minute: c[4] as i32, second: TimeOffset { seconds: c[5], attos: c[6] } };
        let e = s.to_epoch(&t).0;
        o.copy_from_slice(&[e.seconds, e.attos]);
    }
    0
}

/// Makes element sets for `n` states in TEME. The lines (138 bytes each) are those of a template before and the result after; `states` holds
/// positions and velocities before, and mean motion, e, i, argument of perigee, node and mean anomaly after. Returns how many failed: their
/// numbers become NaN and their lines blank.
/// # Safety
/// All pointers must point to `n` items.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_tles_from_states(ctx: &Context, n: usize, epochs: *const Epoch, lines: *mut [u8; 138], states: *mut [f64; 6]) -> i64 {
    let (epochs, lines, states) = unsafe { (slice::from_raw_parts(epochs, n), slice::from_raw_parts_mut(lines, n), slice::from_raw_parts_mut(states, n)) };
    let utc = &ctx.earth.utc;
    let mut failed = 0;
    for ((&epoch, text), state) in epochs.iter().zip(lines).zip(states) {
        let [x, y, z, vx, vy, vz] = *state;
        let made = std::str::from_utf8(text).ok().filter(|s| s.is_ascii()).and_then(|s| {
            let template = Tle::parse(&s[..69], &s[69..], utc).ok()?;
            let t = Tle::from_state(&template, epoch, Vector3::new(x, y, z), Vector3::new(vx, vy, vz), utc, Tle::SEARCH).ok()?;
            Some((t.lines(s)?.concat(), [t.mean_motion, t.e, t.i, t.pa, t.raan, t.mean_anomaly]))
        });
        match made {
            Some((s, e)) => { text.copy_from_slice(s.as_bytes()); *state = e; }
            None => { *text = [b' '; 138]; *state = [f64::NAN; 6]; failed += 1; }
        }
    }
    failed
}

/// Parses `n` element sets, each given as 138 ASCII bytes (both 69-character lines), and prepares their models.
/// On failure returns null and writes the index of the bad set to `bad`.
/// # Safety
/// `lines` must point to `138n` bytes, `bad` to one integer.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_tles_new(ctx: &Context, n: usize, lines: *const u8, bad: *mut i64) -> *mut Vec<Sgp4> {
    let bytes = unsafe { slice::from_raw_parts(lines, 138 * n) };
    let mut models = Vec::with_capacity(n);
    for (k, b) in bytes.chunks_exact(138).enumerate() {
        let parsed = std::str::from_utf8(b).ok().filter(|s| s.is_ascii()).and_then(|s| Tle::parse(&s[..69], &s[69..], &ctx.earth.utc).ok());
        match parsed {
            Some(t) => models.push(Sgp4::new(t)),
            None => { unsafe { *bad = k as i64 }; return std::ptr::null_mut(); }
        }
    }
    Box::into_raw(Box::new(models))
}

/// What was read of every element set: number of the satellite, mean motion with its two derivatives, e, i, argument of perigee, node, mean anomaly,
/// B*, number of the set and revolution.
/// # Safety
/// `out` must point to an item for each element set.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_tles_fields(tles: &Vec<Sgp4>, out: *mut [f64; 12]) {
    let out = unsafe { slice::from_raw_parts_mut(out, tles.len()) };
    for (o, t) in out.iter_mut().zip(tles.iter().map(Sgp4::tle)) {
        *o = [f64::from(t.satellite), t.mean_motion, t.mean_motion_dot, t.mean_motion_ddot, t.e, t.i, t.pa, t.raan, t.mean_anomaly, t.bstar,
            f64::from(t.element_number), f64::from(t.revolution)];
    }
}

/// # Safety
/// `tles` must come from `orekit_rs_tles_new` and not be used afterwards.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_tles_free(tles: *mut Vec<Sgp4>) { if !tles.is_null() { drop(unsafe { Box::from_raw(tles) }); } }

/// Propagates every element set to every date; writes 6 doubles per point (TEME, m and m/s), dates varying
/// fastest. Points where the model breaks down are NaN; their count is returned.
/// # Safety
/// `epochs` must point to `2 * dates` integers and `out` to `6 * tles.len() * dates` doubles.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_tles_propagate(tles: &Vec<Sgp4>, dates: usize, epochs: *const Epoch, out: *mut f64, threads: i32) -> i64 {
    let (e, o) = unsafe { (slice::from_raw_parts(epochs, dates), slice::from_raw_parts_mut(out, 6 * dates * tles.len())) };
    propagate_grid(tles, e, o, threads.max(1) as usize) as i64
}

/// Changes of frame at `n` dates: q0..q3 and the angular velocity. `change`: 0 GCRF to ITRF, 1 ITRF to GCRF,
/// 2 TEME to GCRF, 3 TEME to ITRF. Returns 0, or -1 for an unknown change.
/// # Safety
/// `epochs` must point to `n` dates and `out` to `7n` doubles.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_transforms(ctx: &Context, change: i32, n: usize, epochs: *const Epoch, out: *mut [f64; 7], threads: i32) -> i32 {
    let Some(change) = Change::from_id(change) else { return -1 };
    let (e, o) = unsafe { (slice::from_raw_parts(epochs, n), slice::from_raw_parts_mut(out, n)) };
    map_dates(e, o, threads.max(1) as usize, |d| {
        let Spin { rotation: q, rate: w } = change.at(&ctx.earth, d, None);
        [q.q0, q.q1, q.q2, q.q3, w.x, w.y, w.z]
    });
    0
}

/// Applies the changes of frame from `orekit_rs_transforms` to `rows` rows of `n` states, in place; column `i`
/// uses transform `i`, so that many satellites share the work done for each date.
/// # Safety
/// `transforms` must point to `7n` doubles and `states` to `rows * n` groups of 6 doubles.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_apply_transforms(n: usize, transforms: *const [f64; 7], rows: usize, states: *mut [f64; 6], threads: i32) {
    let (t, s) = unsafe { (slice::from_raw_parts(transforms, n), slice::from_raw_parts_mut(states, rows * n)) };
    if s.is_empty() { return; }
    let run = |rows: &mut [[f64; 6]]| for row in rows.chunks_mut(n) {
        for (s, t) in row.iter_mut().zip(t) {
            let t = Spin { rotation: Rotation::new(t[0], t[1], t[2], t[3]), rate: Vector3::new(t[4], t[5], t[6]) };
            let (p, v) = t.position_velocity(Vector3::new(s[0], s[1], s[2]), Vector3::new(s[3], s[4], s[5]));
            *s = [p.x, p.y, p.z, v.x, v.y, v.z];
        }
    };
    if threads <= 1 || rows == 1 { return run(s); }
    std::thread::scope(|scope| for part in s.chunks_mut(rows.div_ceil(threads as usize) * n) { scope.spawn(|| run(part)); });
}

/// Builds a gravity field from normalized coefficients: `cs` holds C, S for each order m = 0..=order and,
/// within it, each degree n = max(2, m)..=degree.
/// # Safety
/// `cs` must point to that many pairs of doubles.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_gravity_new(degree: usize, order: usize, ae: f64, mu: f64, cs: *const [f64; 2]) -> *mut Gravity {
    let mut start = Vec::with_capacity(order + 1);
    let mut total = 0;
    for m in 0..=order { start.push(total); total += (degree + 1).saturating_sub(m.max(2)); }
    let cs = unsafe { slice::from_raw_parts(cs, total) };
    Box::into_raw(Box::new(Gravity::new(degree, order, ae, mu, |n, m| cs[start[m] + n - m.max(2)])))
}

/// # Safety
/// `gravity` must come from `orekit_rs_gravity_new` and not be used afterwards.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_gravity_free(gravity: *mut Gravity) { if !gravity.is_null() { drop(unsafe { Box::from_raw(gravity) }); } }

/// Non-central accelerations at `n` Earth-fixed positions.
/// # Safety
/// `positions` and `out` must each point to `3n` doubles.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_gravity_acceleration(gravity: &Gravity, n: usize, positions: *const [f64; 3], out: *mut [f64; 3]) {
    let (p, o) = unsafe { (slice::from_raw_parts(positions, n), slice::from_raw_parts_mut(out, n)) };
    let mut work = GravityWork::default();
    for (p, o) in p.iter().zip(o) {
        let a = gravity.acceleration(Vector3::new(p[0], p[1], p[2]), &mut work);
        *o = [a.x, a.y, a.z];
    }
}

/// Reads a JPL ephemeris for the bodies in `bodies` (bit i for body i, in the order of `bodies::Body`) between
/// two dates. Returns null if the file is unsuitable.
/// # Safety
/// `bytes` must point to `len` bytes and `span` to two dates.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_ephemeris_new(bytes: *const u8, len: usize, bodies: i32, span: *const [Epoch; 2]) -> *mut Ephemeris {
    let (bytes, [a, b]) = unsafe { (slice::from_raw_parts(bytes, len), *span) };
    let bodies: Vec<Body> = Body::ALL.into_iter().filter(|&b| bodies >> b as i32 & 1 != 0).collect();
    Ephemeris::parse(bytes, &bodies, Some((a, b))).map_or(std::ptr::null_mut(), |e| Box::into_raw(Box::new(e)))
}

/// # Safety
/// `ephemeris` must come from `orekit_rs_ephemeris_new` and not be used afterwards.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_ephemeris_free(ephemeris: *mut Ephemeris) { if !ephemeris.is_null() { drop(unsafe { Box::from_raw(ephemeris) }); } }

/// Position and velocity of a body in GCRF at `n` dates; returns its gravitational coefficient.
/// # Safety
/// `epochs` must point to `n` dates and `out` to `6n` doubles.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_ephemeris_states(ephemeris: &Ephemeris, body: i32, n: usize, epochs: *const Epoch, out: *mut [f64; 6]) -> f64 {
    let Some(&body) = usize::try_from(body).ok().and_then(|b| Body::ALL.get(b)) else { return f64::NAN };
    let (e, o) = unsafe { (slice::from_raw_parts(epochs, n), slice::from_raw_parts_mut(out, n)) };
    for (&e, o) in e.iter().zip(o) {
        let (p, v) = ephemeris.position_velocity(body, Moment::new(e));
        *o = [p.x, p.y, p.z, v.x, v.y, v.z];
    }
    ephemeris.gm(body)
}

/// One satellite to propagate; `state` (x, y, z, vx, vy, vz, mass in GCRF) is replaced by the result.
/// Sunlight pushes it if `area` (m^2) is not zero.
#[repr(C)]
pub struct Job { start: Epoch, end: Epoch, state: [f64; 7], absolute: [f64; 7], relative: [f64; 7], area: f64, reflection: f64,
    /// The same for drag: area and drag coefficient.
    drag_area: f64, drag_coefficient: f64 }

/// What the satellites of a batch have in common.
#[repr(C)]
pub struct Settings<'a> {
    /// Null for no gravity field.
    gravity: Option<&'a Gravity>,
    /// Null if neither the bodies, sunlight nor Harris-Priester drag are wanted.
    ephemeris: Option<&'a Ephemeris>,
    /// Selects NRLMSISE-00 for drag; null for Harris-Priester.
    weather: Option<&'a SpaceWeather>,
    mu: f64,
    /// Earth radius and flattening, for its shadow and for drag.
    radius: f64, flattening: f64,
    min_step: f64, max_step: f64,
    /// Exponent of the Harris-Priester day-night bulge.
    bulge: f64,
    /// Attracting bodies, bit i for body i.
    bodies: i32,
    relativity: i32,
    /// Interpolate precession-nutation instead of matching Orekit bit for bit.
    fast: i32,
    threads: i32,
    /// Null for no tides; solid tides need an ephemeris with the Sun and the Moon.
    tides: Option<&'a TideModels>,
    /// What to integrate, and the kind of angle in it: see `Variables::from_ids`. The tolerances apply to these.
    variables: i32, angle: i32,
    /// The states given and returned are these variables too, instead of Cartesian.
    elements: i32,
    /// The less common forces on every satellite of the batch, see `ffi::forces`; none if `forces_length` is 0.
    forces: *const i64, forces_length: usize,
    /// Null for states in GCRF around the Earth.
    place: Option<&'a tree::Place<'a>>,
}

/// As `SETTINGS` in RustPropagation.java.
const _: () = assert!(size_of::<Settings>() == 136);

// what it points to is only read
unsafe impl Sync for Settings<'_> {}

fn atmosphere<'a>(weather: Option<&'a SpaceWeather>, ephemeris: Option<&'a Ephemeris>, exponent: f64) -> Option<Atmosphere<'a>> {
    weather.map(|w| Atmosphere::Nrlmsise00(Activities::Measured(w))).or(ephemeris.map(|ephemeris| Atmosphere::HarrisPriester { ephemeris, exponent }))
}

/// Propagates `n` satellites with Dormand-Prince 8(5,3) steps. With `dates` > 0, `out` gets the 7 state values of
/// each satellite at each of these dates, which must go from the start towards the end of every job; dates beyond a
/// job's span are NaN. States that fail become NaN too. Returns the number of failures, or -1 for unknown variables;
/// `calls`, if not null, gets the total number of force evaluations.
/// # Safety
/// `jobs` must point to `n` jobs, `epochs` to `dates` dates and `out` to `n * dates` states.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_propagate(ctx: &Context, set: &Settings, n: usize, jobs: *mut Job, dates: usize, epochs: *const Epoch,
    out: *mut [f64; 7], calls: *mut i64) -> i64 {
    unsafe { propagate_batch(ctx, set, n, jobs, dates, epochs, out, calls, &[], None, None) }
}

/// The earliest and latest date of all jobs.
fn span(jobs: &[Job]) -> Option<(Epoch, Epoch)> {
    jobs.iter().flat_map(|j| [j.start, j.end]).fold(None, |s, d| Some(s.map_or((d, d), |(a, b): (Epoch, Epoch)| (a.min(d), b.max(d)))))
}

fn part(y: &[f64; 7], from: usize) -> Vector3 { Vector3::new(y[from], y[from + 1], y[from + 2]) }

impl Settings<'_> {
    /// The bodies that attract, in the order of their forces.
    fn attracting(&self) -> impl Iterator<Item = Body> { let bits = self.bodies; Body::ALL.into_iter().filter(move |&b| bits >> b as i32 & 1 != 0) }
}

/// What the forces on all satellites of a batch have in common.
struct Shared<'a> { ctx: &'a Context, set: &'a Settings<'a>, grid: Option<NutationGrid>, bodies: Vec<(Body, f64)>, light: Option<&'a Ephemeris>, atmosphere: Option<Atmosphere<'a>> }

impl<'a> Shared<'a> {
    /// `None` if the tides lack an ephemeris.
    fn new(ctx: &'a Context, set: &'a Settings<'a>, jobs: &[Job], more: &[forces::Own]) -> Option<Self> {
        if set.ephemeris.is_none() && set.tides.is_some_and(TideModels::needs_ephemeris) { return None; }
        let light = set.ephemeris.filter(|_| jobs.iter().any(|j| j.area != 0.0));
        let atmosphere = atmosphere(set.weather, set.ephemeris, set.bulge).filter(|_| jobs.iter().any(|j| j.drag_area != 0.0));
        // the first step size trial may look a little outside the span; that falls back to the exact series
        let grid = span(jobs).filter(|_| set.fast != 0 && (set.gravity.is_some() || light.is_some() || atmosphere.is_some() || set.tides.is_some() || more.iter().any(|o| o.more.turns()))).map(|(a, b)| NutationGrid::new(a, b));
        let bodies = set.ephemeris.map_or(Vec::new(), |e| set.attracting().map(|b| (b, e.gm(b))).collect());
        Some(Self { ctx, set, grid, bodies, light, atmosphere })
    }

    fn forces<'b>(&'b self, job: &Job, maneuvers: Option<&'b Maneuvers<'b>>) -> Forces<'b> {
        let Self { ctx, set, .. } = *self;
        let ellipsoid = Ellipsoid { radius: set.radius, flattening: set.flattening };
        Forces { mu: set.mu, gravity: set.gravity.map(|g| (g, &ctx.earth)), grid: self.grid.as_ref(),
            bodies: set.ephemeris.map(|e| (e, self.bodies.as_slice())), relativity: set.relativity != 0, central: Central::default(),
            sunlight: self.light.filter(|_| job.area != 0.0).map(|e|
                (Sunlight { area: job.area, reflection: job.reflection, factor: 1.0, radius: set.radius, flattening: set.flattening }, e, &ctx.earth)),
            drag: self.atmosphere.filter(|_| job.drag_area != 0.0).map(|atmosphere|
                Drag { atmosphere, earth: &ctx.earth, ellipsoid, area: job.drag_area, coefficient: job.drag_coefficient, factor: 1.0 }),
            tides: set.tides.map(|t| t.with(&ctx.earth, set.ephemeris)), more: None, maneuvers,
            from_earth: set.place.and_then(tree::Place::from_earth), seen: set.place.map(tree::Place::seen) }
    }

    /// The same with the less common forces and the own values of the parameters.
    fn with<'b>(&'b self, job: &Job, maneuvers: Option<&'b Maneuvers<'b>>, own: Option<&'b forces::Own<'b>>) -> Forces<'b> {
        let forces = self.forces(job, maneuvers);
        match own { Some(o) => o.with(forces), None => forces }
    }

    /// For a propagation, see [`forces::Own::alone`].
    fn alone<'b>(&'b self, job: &Job, maneuvers: Option<&'b Maneuvers<'b>>, own: Option<&'b forces::Own<'b>>) -> Forces<'b> {
        let forces = self.forces(job, maneuvers);
        match own { Some(o) => o.alone(forces), None => forces }
    }
}

/// The above, with the manoeuvres of each satellite unless `maneuvers` is empty, and with derivatives and detectors looking for events if wanted. Returns -4 if the less common
/// forces are not understood, and -5 if Orekit has no derivatives of one of them, or loses those of a satellite where an engine starts or stops.
#[allow(clippy::too_many_arguments)]
unsafe fn propagate_batch(ctx: &Context, set: &Settings, n: usize, jobs: *mut Job, dates: usize, epochs: *const Epoch, out: *mut [f64; 7],
    calls: *mut i64, maneuvers: &[Maneuvers], derivatives: Option<partials::Derivatives>, watch: Option<&events::Watched>) -> i64 {
    let Some(variables) = Variables::from_ids(set.variables, set.angle) else { return -1 };
    let jobs = unsafe { slice::from_raw_parts_mut(jobs, n) };
    let (wanted, out): (&[Epoch], &mut [[f64; 7]]) = if dates == 0 { (&[], &mut []) } else {
        unsafe { (slice::from_raw_parts(epochs, dates), slice::from_raw_parts_mut(out, n * dates)) }
    };
    let Some(more) = (unsafe { forces::read(ctx, set, n) }) else { return -4 };
    let elsewhere = set.place.is_some_and(|place| !more.is_empty() || jobs.iter().any(|j| j.area != 0.0)
        || maneuvers.iter().any(|m| !m.differentiable(&place.seen())));
    if derivatives.is_some() && (elsewhere || more.iter().any(|o| !o.more.differentiable())) { return -5; }
    let Some(shared) = Shared::new(ctx, set, jobs, &more) else {
        out.fill([f64::NAN; 7]);
        for j in jobs { j.state = [f64::NAN; 7]; }
        return n as i64;
    };
    let rows: Vec<&mut [[f64; 7]]> = if dates == 0 { jobs.iter().map(|_| &mut [][..]).collect() } else { out.chunks_mut(dates).collect() };
    let given = derivatives.as_ref().and_then(|d| d.given);
    let (parameters, tangents) = partials::Derivatives::split(derivatives, n);
    let next = std::sync::Mutex::new(jobs.iter_mut().zip(rows).zip(tangents).enumerate());
    let refused = std::sync::atomic::AtomicBool::new(false);
    let work = || {
        let (mut failed, mut total) = (0, 0);
        loop {
            // taken one at a time, because satellites need very different numbers of steps
            let Some((i, ((job, row), tangents))) = next.lock().unwrap().next() else { return (failed, total) };
            row.fill([f64::NAN; 7]);
            let usual = shared.alone(job, maneuvers.get(i), more.get(i));
            let named = more.get(i).and_then(|o| o.named(&usual));
            let forces = match &named { Some(n) => n.forces(), None => usual };
            let steps = Steps { min: set.min_step, max: set.max_step, absolute: job.absolute, relative: job.relative };
            let first = if set.elements != 0 { Some(job.state) } else { variables.from_cartesian(&job.state, set.mu) };
            // the orbit at the start has the central attraction of the settings, and those that follow that of the forces
            let back = |y: &[f64; 7]| if set.elements != 0 { *y } else { variables.to_cartesian(y, forces.mu).unwrap_or([f64::NAN; 7]) };
            let result = first.ok_or(Failure::Singular)
                .and_then(|y| {
                    let output = |i: usize, y: &[f64; 7]| row[i] = back(y);
                    if let (Some(p), Some(given)) = (parameters, given) {
                        let jacobian = if set.elements != 0 { variables.jacobian(&y, set.mu) } else { variables.jacobian_from_cartesian(part(&job.state, 0), part(&job.state, 3), set.mu) };
                        let first = jacobian.and_then(|j| given.of(i, &j, p.len())).ok_or(Failure::Singular)?;
                        return partials::propagate_from(&forces, variables, job.start, &y, &first, p, job.end, &steps, wanted, tangents, output);
                    }
                    if let Some(p) = parameters {
                        let first = if p.contains(&Parameter::Epoch) { IDENTITY } else {
                            let [x, y0, z, vx, vy, vz, _] = job.state;
                            let jacobian = if set.elements != 0 { variables.jacobian(&y, set.mu) }
                                else { variables.jacobian_from_cartesian(Vector3::new(x, y0, z), Vector3::new(vx, vy, vz), set.mu) };
                            jacobian.and_then(|j| inverse(&j, f64::MIN_POSITIVE)).ok_or(Failure::Singular)?
                        };
                        let run = |watching: Option<&mut _>| partials::propagate(&forces, variables, job.start, &y, &first, p, job.end, &steps, wanted, tangents, output, watching);
                        return match watch { Some(watch) => watch.follow(i, job.start, run), None => run(None) };
                    }
                    let Some(watch) = watch else { return propagate(&forces, variables, job.start, &y, job.end, &steps, wanted, output) };
                    watch.follow(i, job.start, |watching| propagate_watching(&forces, variables, job.start, &y, job.end, &steps, wanted, output, watching))
                });
            // Orekit refuses what cannot be differentiated also where no time passes
            let same = job.start == job.end && (given.is_none() || result.is_ok());
            match result {
                _ if same => {}
                Ok(o) => { job.state = back(&o.y); total += o.calls as i64; }
                Err(e) => {
                    if let Failure::NoDerivatives = e { refused.store(true, std::sync::atomic::Ordering::Relaxed); }
                    (job.state, failed) = ([f64::NAN; 7], failed + 1);
                    row.fill([f64::NAN; 7]);
                }
            }
        }
    };
    let (failed, total) = std::thread::scope(|s| {
        let others: Vec<_> = (1..set.threads.max(1)).map(|_| s.spawn(work)).collect();
        others.into_iter().fold(work(), |a, j| { let b = j.join().unwrap(); (a.0 + b.0, a.1 + b.1) })
    });
    if !calls.is_null() { unsafe { *calls = total }; }
    // an engine may meet a detector without derivatives on the way
    if refused.into_inner() { -5 } else { failed }
}

/// Converts an anomaly from kind `from` to kind `to` (0 mean, 1 eccentric, 2 true) for `n` eccentricities.
/// # Safety
/// `e`, `anomaly` and `out` must each point to `n` doubles.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_anomaly(from: i32, to: i32, n: usize, e: *const f64, anomaly: *const f64, out: *mut f64) -> i32 {
    let (Some(from), Some(to)) = (Anomaly::from_id(from), Anomaly::from_id(to)) else { return 1 };
    let (e, anomaly, out) = unsafe { (slice::from_raw_parts(e, n), slice::from_raw_parts(anomaly, n), slice::from_raw_parts_mut(out, n)) };
    for i in 0..n { out[i] = convert_anomaly(from, anomaly[i], e[i], to); }
    0
}

/// Converts `n` states (x, y, z, vx, vy, vz) to Keplerian elements (a, e, i, argument of perigee, node, anomaly of
/// the given kind), or back if `to_states` is not zero.
/// # Safety
/// `input` and `out` must each point to `6n` doubles.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_kepler_convert(to_states: i32, kind: i32, mu: f64, n: usize, input: *const [f64; 6], out: *mut [f64; 6]) -> i32 {
    let Some(kind) = Anomaly::from_id(kind) else { return 1 };
    let (input, out) = unsafe { (slice::from_raw_parts(input, n), slice::from_raw_parts_mut(out, n)) };
    for (x, o) in input.iter().zip(out) {
        *o = if to_states != 0 {
            let (p, v) = Keplerian::new(*x, kind).position_velocity(mu);
            [p.x, p.y, p.z, v.x, v.y, v.z]
        } else {
            Keplerian::from_state(Vector3::new(x[0], x[1], x[2]), Vector3::new(x[3], x[4], x[5]), mu, kind).map_or([f64::NAN; 6], |k| k.elements())
        };
    }
    0
}

/// Two-body motion of `n` orbits, given as Keplerian elements with mean anomaly at `starts`, at `m` dates.
/// Writes x, y, z, vx, vy, vz per orbit and date.
/// # Safety
/// `elements` must point to `n` sets of elements, `starts` to `n` dates, `dates` to `m` dates and `out` to
/// `6 * n * m` doubles.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_kepler_propagate(mu: f64, n: usize, elements: *const [f64; 6], starts: *const Epoch, m: usize,
    dates: *const Epoch, out: *mut [f64; 6], threads: i32) {
    let (elements, starts, dates) = unsafe { (slice::from_raw_parts(elements, n), slice::from_raw_parts(starts, n), slice::from_raw_parts(dates, m)) };
    let orbits: Vec<(Epoch, Keplerian)> = starts.iter().zip(elements).map(|(&d, &e)| (d, Keplerian::new(e, Anomaly::Mean))).collect();
    propagate_kepler(&orbits, mu, dates, unsafe { slice::from_raw_parts_mut(out, n * m) }, threads.max(1) as usize);
}

fn gravity_file(format: i32, text: &[u8], degree: usize, order: usize, options: i32, how: Option<&mut Reading>) -> Result<GravityFile, String> {
    let formats = [GravityFormat::Icgem, GravityFormat::Shm, GravityFormat::Grgs, GravityFormat::Egm, GravityFormat::EgmWgs84, GravityFormat::Sha];
    let read = if options & 2 != 0 { GravityFile::read_plain } else { GravityFile::read };
    read(*formats.get(format as usize).ok_or("unknown format")?, text, degree, order, options & 1 != 0, how.unwrap_or(&mut Reading::strict()))
}

/// Reads a gravity field file, `format`, `options` and `how` as below, to keep its coefficients without normalization and how they change with time. Null after an error, which is copied to `message`.
/// # Safety
/// `text` must point to `len` bytes and `message` to `room`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_varying_gravity_new(format: i32, text: *const u8, len: usize, degree: usize, order: usize, message: *mut u8, room: usize, message_len: &mut usize, options: i32, how: Option<&mut Reading>) -> *mut Arc<GravityFile> {
    match gravity_file(format, unsafe { slice::from_raw_parts(text, len) }, degree, order, options | 2, how) {
        Ok(file) => Box::into_raw(Box::new(Arc::new(file))),
        Err(e) => { *message_len = unsafe { ephemeris::copy_text(&e, message, room) }.min(room); std::ptr::null_mut() }
    }
}

/// # Safety
/// `file` must come from `orekit_rs_varying_gravity_new` and not be used afterwards.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_varying_gravity_free(file: *mut Arc<GravityFile>) { if !file.is_null() { drop(unsafe { Box::from_raw(file) }); } }

/// Reads a gravity field file; `format` is 0: ICGEM, 1: SHM, 2: GRGS, 3: EGM, 4: EGM with the constants of WGS 84, 5: SHA. `size` holds the wanted degree and order and gets those found; `constants` gets
/// the reference radius and mu; of the bits of `options` the first one lets coefficients be zero that the file does not have, which are an error without it, and the second one gives them without normalization; the file is read as `how` says if that is not null; `cs` gets (C, S) at `date`, by order and then degree from max(2, order), and must have
/// room for the wanted size. Returns 0, or 1 after an error, which is copied to `message`.
/// # Safety
/// `text` must point to `len` bytes, `message` to `room`, `size` to 2 integers, `constants` to 2 doubles and `cs` to
/// `2 * (degree + 1) * (order + 1)` doubles.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_gravity_read(format: i32, text: *const u8, len: usize, date: &Epoch, size: *mut i64, constants: *mut f64, cs: *mut f64,
        message: *mut u8, room: usize, message_len: &mut usize, options: i32, how: Option<&mut Reading>) -> i32 {
    let (text, size, constants) = unsafe { (slice::from_raw_parts(text, len), slice::from_raw_parts_mut(size, 2), slice::from_raw_parts_mut(constants, 2)) };
    let cs = unsafe { slice::from_raw_parts_mut(cs, 2 * (size[0] as usize + 1) * (size[1] as usize + 1)) };
    let (degree, order) = (size[0] as usize, size[1] as usize);
    let (file, at) = match gravity_file(format, text, degree, order, options, how).and_then(|f| { let at = f.at(*date)?; Ok((f, at)) }) {
        Ok(read) => read,
        Err(e) => { *message_len = unsafe { ephemeris::copy_text(&e, message, room) }.min(room); return 1; }
    };
    size.copy_from_slice(&[file.degree as i64, file.order as i64]);
    constants.copy_from_slice(&[file.radius, file.mu]);
    let terms = (0..=file.order).flat_map(|m| (m.max(2)..=file.degree).map(move |n| (n, m)));
    for (o, (n, m)) in cs.chunks_exact_mut(2).zip(terms) { o.copy_from_slice(&at(n, m)); }
    0
}

/// Reads a CSSI space weather file; null if it cannot be read.
/// # Safety
/// `text` must point to `len` bytes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_weather_new(ctx: &Context, text: *const u8, len: usize, how: Option<&mut Reading>) -> *mut SpaceWeather {
    let text = String::from_utf8_lossy(unsafe { slice::from_raw_parts(text, len) });
    SpaceWeather::read(&text, &ctx.earth.utc, how.unwrap_or(&mut Reading::strict())).map_or(std::ptr::null_mut(), |w| Box::into_raw(Box::new(w)))
}

/// # Safety
/// `weather` must come from `orekit_rs_weather_new` and not be used afterwards.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_weather_free(weather: *mut SpaceWeather) { if !weather.is_null() { drop(unsafe { Box::from_raw(weather) }); } }

/// Air density at `n` dates and Earth-fixed positions: NRLMSISE-00 if there is space weather, else Harris-Priester.
/// NaN where the model does not apply. Returns 1 if both sources are null.
/// # Safety
/// `epochs` must point to `n` dates, `positions` to `n` positions and `out` to `n` doubles.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_density(ctx: &Context, weather: Option<&SpaceWeather>, ephemeris: Option<&Ephemeris>, bulge: f64,
    radius: f64, flattening: f64, n: usize, epochs: *const Epoch, positions: *const Vector3, out: *mut f64) -> i32 {
    let Some(atmosphere) = atmosphere(weather, ephemeris, bulge) else { return 1 };
    let (epochs, positions, out) = unsafe { (slice::from_raw_parts(epochs, n), slice::from_raw_parts(positions, n), slice::from_raw_parts_mut(out, n)) };
    let ellipsoid = Ellipsoid { radius, flattening };
    let mut seasons = Seasons::default();
    for i in 0..n {
        // only Harris-Priester looks at the Sun
        let spin = if weather.is_some() { Spin { rotation: Rotation::IDENTITY, rate: Vector3::ZERO } } else { ctx.earth.gcrf_to_itrf(epochs[i], None) };
        out[i] = atmosphere.density(&ctx.earth, &ellipsoid, epochs[i], positions[i], &spin, &mut seasons);
    }
    0
}

/// Converts `n` Earth-fixed positions (m) to latitude, longitude (rad) and altitude (m), or back if `back` is not zero.
/// # Safety
/// `input` and `out` must each point to `3n` doubles.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_geodetic(radius: f64, flattening: f64, back: i32, n: usize, input: *const [f64; 3], out: *mut [f64; 3]) {
    let (input, out) = unsafe { (slice::from_raw_parts(input, n), slice::from_raw_parts_mut(out, n)) };
    let earth = Ellipsoid { radius, flattening };
    for (&[x, y, z], o) in input.iter().zip(out) {
        *o = if back != 0 {
            let p = earth.position(&Geodetic { latitude: x, longitude: y, altitude: z });
            [p.x, p.y, p.z]
        } else {
            let g = earth.geodetic(Vector3::new(x, y, z));
            [g.latitude, g.longitude, g.altitude]
        };
    }
}

/// Solves `n` Lambert problems. Each is x1, y1, z1, x2, y2, z2 (m) and the time of flight (s). Each gets
/// `2 * revolutions + 1` slots of start and end velocity: the direct transfer, then the low and high path for every
/// number of full revolutions. Slots without a solution are NaN. Returns the number of solutions.
/// # Safety
/// `problems` must point to `n` problems and `out` to `n * (2 * revolutions + 1)` slots.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_lambert(mu: f64, posigrade: i32, revolutions: u32, n: usize, problems: *const [f64; 7], out: *mut [f64; 6], threads: i32) -> i64 {
    let slots = 2 * revolutions as usize + 1;
    let (problems, out) = unsafe { (slice::from_raw_parts(problems, n), slice::from_raw_parts_mut(out, n * slots)) };
    let run = |problems: &[[f64; 7]], out: &mut [[f64; 6]]| {
        out.fill([f64::NAN; 6]);
        let mut found = 0;
        for (p, out) in problems.iter().zip(out.chunks_exact_mut(slots)) {
            let Some(l) = Lambert::new(mu, posigrade != 0, Vector3::new(p[0], p[1], p[2]), Vector3::new(p[3], p[4], p[5]), p[6]) else { continue };
            let more = (1..=revolutions.min(l.max_revolutions())).flat_map(|k| l.with_revolutions(k));
            for (o, t) in out.iter_mut().zip(std::iter::once(l.direct()).chain(more)) {
                let Some(t) = t else { continue };
                *o = [t.start.x, t.start.y, t.start.z, t.end.x, t.end.y, t.end.z];
                found += 1;
            }
        }
        found
    };
    let size = n.div_ceil(threads.max(1) as usize).max(1);
    std::thread::scope(|scope| {
        let parts: Vec<_> = problems.chunks(size).zip(out.chunks_mut(size * slots)).map(|(p, o)| scope.spawn(move || run(p, o))).collect();
        parts.into_iter().map(|part| part.join().unwrap()).sum()
    })
}

/// Reads an SP3 file; null if it cannot be read.
/// # Safety
/// `text` must point to `len` bytes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_sp3_new(ctx: &Context, text: *const u8, len: usize) -> *mut Sp3 {
    let text = String::from_utf8_lossy(unsafe { slice::from_raw_parts(text, len) });
    Sp3::parse(&text, &ctx.earth.utc).map_or(std::ptr::null_mut(), |f| Box::into_raw(Box::new(f)))
}

/// # Safety
/// `file` must come from `orekit_rs_sp3_new` and not be used afterwards.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_sp3_free(file: *mut Sp3) { if !file.is_null() { drop(unsafe { Box::from_raw(file) }); } }

/// Joins files that follow each other; null if they do not fit.
/// # Safety
/// `files` must point to `n` files. Free the new one with `orekit_rs_sp3_free`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_sp3_splice(n: usize, files: *const &Sp3) -> *mut Sp3 {
    Sp3::splice(unsafe { slice::from_raw_parts(files, n) }).map_or(std::ptr::null_mut(), |f| Box::into_raw(Box::new(f)))
}

/// The file as text, or an error, to be read with `orekit_rs_ccsds_text_length` and `orekit_rs_ccsds_text_take`.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_sp3_write(ctx: &Context, file: &Sp3) -> *mut ccsds::Text { Box::into_raw(Box::new(file.write(&ctx.earth.utc))) }

/// Number of satellites; `ids`, if not null, gets 3 characters for each, padded with spaces.
/// # Safety
/// `ids` must be null or point to room for all satellites.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_sp3_satellites(file: &Sp3, ids: *mut [u8; 3]) -> usize {
    if !ids.is_null() {
        for (i, s) in file.satellites.iter().enumerate() {
            let mut id = [b' '; 3];
            for (o, b) in id.iter_mut().zip(s.id.bytes()) { *o = b; }
            unsafe { *ids.add(i) = id };
        }
    }
    file.satellites.len()
}

/// States of one satellite at `n` dates, interpolated through `samples` points; NaN where there is no data.
/// # Safety
/// `epochs` must point to `n` dates and `out` to `n` states.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_sp3_states(file: &Sp3, satellite: usize, samples: usize, n: usize, epochs: *const Epoch, out: *mut Sp3State) {
    let (epochs, out) = unsafe { (slice::from_raw_parts(epochs, n), slice::from_raw_parts_mut(out, n)) };
    const NONE: Sp3State = Sp3State { position: [f64::NAN; 3], clock: f64::NAN, velocity: [f64::NAN; 3], clock_rate: f64::NAN, acceleration: [f64::NAN; 3] };
    for (o, &e) in out.iter_mut().zip(epochs) { *o = file.state(satellite, e, samples).unwrap_or(NONE); }
}
