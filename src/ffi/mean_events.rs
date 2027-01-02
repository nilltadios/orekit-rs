//! Mean elements with events on the way and with other equations beside them.
use super::dsst::{Job, Settings, Shared};
use super::errors::{forget, note};
use super::events::{grids, hand_over, EventRow, Reader, Watcher};
use super::Context;
use crate::dsst::{propagate_watching, propagate_with_equations, State, Watched};
use crate::events::{Detector, Effect, Scene, Search, Watching};
use crate::propagation::{Failure, Steps};
use crate::time::Epoch;
use super::slice;

/// Gets the number of a satellite, a date, the mean elements with the mass and the numbers that follow them; writes as many: see [`crate::dsst::Equations`].
type Rates = extern "C" fn(i64, &Epoch, *const f64, *mut f64);

/// How many numbers other equations can integrate.
const MOST: usize = 8;

/// Equations for `count` numbers of each satellite, up to [`MOST`], which `state` holds at the start and gets at the end, and `sampled` at the dates between.
#[repr(C)]
pub struct Beside { rates: Rates, count: usize, state: *mut f64, sampled: *mut f64 }

/// Propagates mean elements like `orekit_rs_propagate_mean` while the detectors in `watcher` look for events. Its list holds them for one satellite after the other, as for
/// `orekit_rs_flights_run`. The end of a job becomes the date where it ended. Returns the events by satellite, to be freed with `orekit_rs_events_free`; null if something is
/// not understood or cannot be used here. The last event of a satellite that fails says that it does.
/// # Safety
/// As for `orekit_rs_propagate_mean` and `orekit_rs_events_find`; `beside` must point to `count` numbers for each satellite, and for each date.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_propagate_mean_events(ctx: &Context, set: &Settings, n: usize, jobs: *mut Job, m: usize, dates: *const Epoch, out: *mut State,
    watcher: &Watcher, beside: Option<&Beside>, count: &mut i64) -> *mut EventRow {
    let (jobs, dates, out) = unsafe { (slice::from_raw_parts_mut(jobs, n), slice::from_raw_parts(dates, m), slice::from_raw_parts_mut(out, n * m)) };
    forget();
    out.fill([f64::NAN; 7]);
    // detectors watch mean elements in GCRF only
    if set.place.is_some() { return std::ptr::null_mut(); }
    let all = || jobs.iter().flat_map(|j| [j.start, j.end]);
    let (Some(first), Some(last)) = (all().min(), all().max()) else { return hand_over(Vec::new(), count) };
    let orbits = unsafe { watcher.others.orbits() };
    let Some((code, scene)) = (unsafe { watcher.scene(&ctx.earth, &None, &orbits) }) else { return std::ptr::null_mut() };
    let mut reader = Reader::new(code, scene.ellipsoid).with(scene.ephemeris);
    let lists: Option<Vec<(Vec<Detector>, Vec<Option<Effect>>)>> = (0..n).map(|_| Some(reader.list(|r| Some((r.detector()?, r.effect(scene.ellipsoid)?)))?.into_iter().unzip())).collect();
    let Some(lists) = lists.filter(|_| reader.at_end()) else { return std::ptr::null_mut() };
    if beside.is_some_and(|b| b.count > MOST) || lists.iter().any(|l| Watching::new(&scene, None, &l.0).is_err()) { return std::ptr::null_mut(); }
    let watched = lists.iter().map(|l| l.0.len()).sum::<usize>();
    let tables = grids(watched > 0 && Search::quick(&ctx.earth, 30 * watched, last.since(first)), first, last);
    let rough = tables.as_ref().map(|g| Scene { grids: Some(g), ..scene });
    let (kinds, shared) = (set.kinds(), unsafe { Shared::new(ctx, set) });
    let mut rows = Vec::new();
    for (i, (job, (detectors, effects))) in jobs.iter_mut().zip(&lists).enumerate() {
        if job.start == job.end { continue; }
        let row = &mut out[i * m..][..m];
        let steps = Steps { min: set.min_step, max: set.max_step, absolute: job.absolute, relative: job.relative };
        let (done, found) = shared.with(job, |forces| {
            let mut watching = Watching::new(&scene, rough.as_ref(), detectors).expect("checked above");
            let on_the_way = Watched { watching: &mut watching, effects };
            let done = match beside {
                None => propagate_watching(forces, kinds, job.start, &job.state, job.end, &steps, dates, |k, y| row[k] = *y, on_the_way),
                Some(b) => {
                    let own = |all: *mut f64, k: usize| unsafe { slice::from_raw_parts_mut(all.add(k * b.count), b.count) };
                    let split = |y: &[f64; 7 + MOST]| -> State { std::array::from_fn(|i| y[i]) };
                    let mut y = [0.0; 7 + MOST];
                    y[..7].copy_from_slice(&job.state);
                    y[7..][..b.count].copy_from_slice(own(b.state, i));
                    let mut rates = |date: Epoch, y: &[f64; 7 + MOST]| { let mut r = [0.0; 7 + MOST]; (b.rates)(i as i64, &date, y.as_ptr(), r.as_mut_ptr()); r };
                    propagate_with_equations(forces, &mut rates, kinds, job.start, &y, job.end, &steps, dates, |k, y| {
                        row[k] = split(y);
                        own(b.sampled, i * m + k).copy_from_slice(&y[7..][..b.count]);
                    }, Some(on_the_way)).map(|(date, y)| {
                        own(b.state, i).copy_from_slice(&y[7..][..b.count]);
                        (date, split(&y))
                    })
                }
            };
            (done, watching.found)
        });
        let event = |detector, date, change| EventRow { satellite: i as i64, detector, date, change };
        // also those before a failure
        rows.extend(found.iter().map(|&(k, date, change)| event(k as i64, date, change as i64)));
        match done {
            Ok(end) => (job.end, job.state) = end,
            Err(failure) => {
                let since = match &failure { Failure::NotANumber(t) | Failure::Unnoticed(t) | Failure::Event(t, _) if !t.is_nan() => *t, _ => 0.0 };
                rows.push(event(0, job.start.shifted(since), -1));
                note(i, failure);
                job.state = [f64::NAN; 7];
                row.fill([f64::NAN; 7]);
            }
        }
    }
    hand_over(rows, count)
}
