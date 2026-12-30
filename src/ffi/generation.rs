//! Simulated measurements.
use super::events::Watcher;
use super::measurements::{some, Effects, Measurement};
use super::{Context, Job, Settings, Shared};
use crate::displacement::Displacement;
use crate::ellipsoid::Ellipsoid;
use crate::estimation::Quantity;
use crate::measurements::generation::{self, generate, Condition, Mover, Noise, Rhythm, Selector, Series, Sight, Unmade};
use crate::measurements::{Correction, Kind, Link, OneWay, Terms};
use crate::propagation::Steps;
use crate::random::{Correlated, Well};
use crate::time::{Epoch, Scale};
use super::slice;

/// A part of a measurement: of the satellite with the number `satellites[0]`, seen as `direct` tells as for [`super::estimation::Observed`], or 2 for what it measures of a signal of the second one. The dates and states in `item` are not used,
/// but the state of a sender on a known orbit. `noise` is the number of its noise, or -1.
#[repr(C)]
pub struct Part { satellites: [i32; 2], direct: i32, noise: i32, item: Measurement }

/// Measurements every `step` seconds, or `size` times and again after each `period` if that is not zero, aligned with the time scale `align` or not if it is -1. Only while a `detector` that looks at a `satellite`, if not -1, gives
/// a `positive` or else a negative number. They consist of `count` parts from the one with the number `first`.
#[repr(C)]
pub struct Plan { step: f64, period: f64, size: i32, align: i32, detector: i32, satellite: i32, positive: i32, first: u32, count: u32, unused: i32 }

/// Noise of `size` values, whose mean and covariance by rows are in `numbers`, from the source of random numbers with a number. Variances up to `small` that are left count as none.
#[repr(C)]
pub struct Noisy { source: usize, size: usize, small: f64, numbers: *const f64 }

/// `seeds` has the seed of each source of random numbers.
#[repr(C)]
pub struct Plans { count: usize, items: *const Plan, parts: usize, part: *const Part, effects: Effects, noises: usize, noise: *const Noisy, sources: usize, seeds: *const i64 }

const WIDEST: usize = 8;

/// The number of the plan, how many values there are from here on, and these. Those for which there is no room are in the next rows.
#[repr(C)]
pub struct Row { plan: i64, date: Epoch, count: i64, values: [f64; WIDEST] }

unsafe fn sight<'a>(p: &Part, n: usize, mu: f64, earth: Ellipsoid, moves: &'a [Displacement<'a>]) -> Option<Sight<'a>> {
    let number = |i: usize| usize::try_from(p.satellites[i]).ok().filter(|&k| k < n);
    let kind = || p.item.near(0.0).kind(earth, moves);
    let quantity = match p.direct {
        0 => Quantity::FromStation(kind()?, p.item.observer(earth, moves)),
        1 => if let Kind::OneWay(kind) = kind()? { Quantity::FromSatellite(kind, p.item.sender(mu), earth) } else { return None },
        2 => {
            let Kind::OneWay(kind) = kind()? else { return None };
            return Some(Sight::Two([number(0)?, number(1)?], if kind == OneWay::Range { Link::Range { two_way: p.item.two_way() } } else { Link::OneWay(kind) }));
        }
        3 => Quantity::Position,
        6 => Quantity::PositionVelocity,
        _ => return None,
    };
    Some(Sight::One(number(0)?, quantity))
}

/// The measurements of `n` satellites by all plans between the start and the end of the first job, in the order of time. The detectors in `watcher` belong to the plans. Writes the number of rows to `count` and returns them, to be freed with
/// `orekit_rs_generated_free`; or null, and then `count` is -1 if a satellite cannot be propagated, -2 if a detector cannot be used, -3 if a signal cannot be followed or Orekit confuses satellites, -4 if something is not understood, and -5 if a plan would never end.
/// # Safety
/// The pointers must point to as many items as are counted, `jobs` and `clocks` to `n`.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_generate(ctx: &Context, set: &Settings, n: usize, jobs: *const Job, clocks: *const Terms, watcher: &Watcher, plans: &Plans, count: &mut i64) -> *mut Row {
    let made = unsafe { rows(ctx, set, slice::from_raw_parts(jobs, n), slice::from_raw_parts(clocks, n), watcher, plans) };
    match made {
        Ok(rows) => { *count = rows.len() as i64; Box::into_raw(rows.into_boxed_slice()) as *mut Row }
        Err(code) => { *count = code; std::ptr::null_mut() }
    }
}

unsafe fn rows(ctx: &Context, set: &Settings, jobs: &[Job], clocks: &[Terms], watcher: &Watcher, plans: &Plans) -> Result<Vec<Row>, i64> {
    const UNKNOWN: i64 = -4;
    let Some(first) = jobs.first() else { return Ok(Vec::new()) };
    let earth = Ellipsoid { radius: set.radius, flattening: set.flattening };
    let orbits = unsafe { watcher.others.orbits() };
    let (detectors, scene) = unsafe { watcher.read(&ctx.earth, &None, &orbits) }.ok_or(UNKNOWN)?;
    let effects = unsafe { plans.effects.parts() }.ok_or(UNKNOWN)?;
    let all = unsafe { plans.effects.all(&effects) }.ok_or(UNKNOWN)?;
    let (items, parts) = unsafe { (slice::from_raw_parts(plans.items, plans.count), slice::from_raw_parts(plans.part, plans.parts)) };
    let seeds = if plans.sources == 0 { &[] } else { unsafe { slice::from_raw_parts(plans.seeds, plans.sources) } };
    let noises = if plans.noises == 0 { &[] } else { unsafe { slice::from_raw_parts(plans.noise, plans.noises) } };
    let noises = noises.iter().map(|n| {
        let (mean, covariance) = unsafe { slice::from_raw_parts(n.numbers, n.size * (n.size + 1)) }.split_at(n.size);
        Some((Correlated::new(mean, covariance, n.small)?, Some(n.source).filter(|&s| s < seeds.len())?))
    }).collect::<Option<Vec<_>>>().ok_or(UNKNOWN)?;
    let mut sources: Vec<_> = seeds.iter().map(|&s| Well::new(s)).collect();
    let dut1 = |date: Epoch| ctx.earth.eop.at(date).ut1_utc;
    let series = items.iter().map(|p| {
        let align: Option<Scale> = if p.align < 0 { None } else { Some(super::scale(ctx, p.align, &dut1)?) };
        let rhythm = if p.period == 0.0 { Rhythm::Steady(p.step) } else { Rhythm::Bursts { size: p.size, step: p.step, period: p.period } };
        let condition = match usize::try_from(p.detector) {
            Ok(d) => Some(Condition { satellite: usize::try_from(p.satellite).ok().filter(|&s| s < jobs.len())?, detector: detectors.get(d)?.clone(), positive: p.positive != 0 }),
            Err(_) => None,
        };
        let parts = parts.get(p.first as usize..(p.first + p.count) as usize)?.iter().map(|part| {
            let sight = unsafe { sight(part, jobs.len(), set.mu, earth, &all.moves) }?;
            let noise = if let Ok(i) = usize::try_from(part.noise) { Some(noises.get(i).filter(|n| n.0.size() == sight.width())?) } else { None };
            Some(generation::Part { sight, corrections: some(&all.corrections, part.item.effects), noise: noise.map(|(errors, source)| Noise { errors, source: *source }) })
        }).collect::<Option<Vec<_>>>()?;
        // the velocity in it is that at one date
        if parts.iter().flat_map(|p| p.corrections).any(|c| matches!(c, Correction::Aberration { .. })) { return None; }
        Some(Series { selector: Selector::new(rhythm, align), parts, condition })
    }).collect::<Option<Vec<_>>>().ok_or(UNKNOWN)?;
    let shared = Shared::new(ctx, set, jobs, &[]).ok_or(UNKNOWN)?;
    let movers: Vec<Mover> = jobs.iter().zip(clocks).map(|(j, &clock)| Mover { forces: shared.forces(j, None), start: j.start, state: j.state,
        steps: Steps { min: set.min_step, max: set.max_step, absolute: j.absolute, relative: j.relative }, clock: clock.into() }).collect();
    let made = generate(&ctx.earth, &scene, &movers, series, first.start, first.end, &mut |k| sources[k].next_normal()).map_err(|e| match e { Unmade::Propagation(..) => -1, Unmade::Detector => -2, Unmade::Measurement(_) => -3, Unmade::Endless(_) => -5 })?;
    Ok(made.into_iter().flat_map(|g| (0..g.values.len()).step_by(WIDEST).map(move |k| {
        let rest = &g.values[k..];
        Row { plan: g.series as i64, date: g.date, count: rest.len() as i64, values: std::array::from_fn(|i| rest.get(i).copied().unwrap_or(f64::NAN)) }
    })).collect())
}

/// # Safety
/// `rows` and `count` must come from one call of `orekit_rs_generate` and not be used afterwards.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_generated_free(rows: *mut Row, count: usize) { if !rows.is_null() { drop(unsafe { Box::from_raw(std::ptr::slice_from_raw_parts_mut(rows, count)) }); } }
