//! Fitting an orbit model to the states of another.
use super::dsst;
use super::errors::keep;
use super::interpolation::{list, Row};
use super::events::{Reader, Watcher};
use super::flights::read_watches;
use super::maneuvers::{collect, Maneuver};
use super::parameters::Out;
use super::tree::Growing;
use super::{forces, Context, Job, Settings, Shared};
use crate::analytical::Zonal;
use crate::conversion::{fit_tle, mean_elements, sample_dates, with_derivatives, Fit, Integrator, Model, Place, Request, Theory, Unknowns, UNREACHED};
use crate::dsst::Kind;
use crate::ellipsoid::Ellipsoid;
use crate::errors::{Error, Hipparchus, Message, Orekit, Part};
use crate::time::Epoch;
use crate::tle::Tle;

/// The first guess of an orbit at a date, and how to look for a better one.
#[repr(C)]
pub struct Wanted {
    start: Epoch, orbit: Row, mass: f64, scale: f64, m2: f64,
    /// Error of the position allowed in a step of an integrator (m).
    tolerance: f64,
    threshold: f64, iterations: i32, only_positions: i32,
    /// Which elements are not looked for, bit i for element i.
    fixed: i64,
    /// Names of the other parameters to look for, as a list of texts for a `Reader`.
    free: *const i64, free_length: usize,
}

/// Where a result goes: its numbers, and how many there is room for.
#[repr(C)]
pub struct Room { out: *mut i64, room: usize }

impl Room { unsafe fn give(&self, out: &Out) -> i64 { unsafe { out.give(self.out, self.room) } } }

impl Wanted {
    fn request(&self) -> Request { Request { threshold: self.threshold, iterations: self.iterations.max(0) as usize, only_positions: self.only_positions != 0 } }

    /// # Safety
    /// `places` must point to `n` places.
    unsafe fn fit(&self, model: &Model, n: usize, places: *const Place, room: &Room) -> i64 {
        let mut names = Reader::new(unsafe { list(self.free, self.free_length) }, Ellipsoid { radius: 1.0, flattening: 0.0 });
        let Some(names) = names.list(|c| c.text()).filter(|_| names.at_end()) else { return -2 };
        let free: Vec<&str> = names.iter().map(String::as_str).collect();
        let orbit = match self.orbit.made() { Ok(orbit) => orbit, Err(e) => return unsafe { room.give(&report(&Err(e))) } };
        let unknowns = Unknowns { start: self.start, orbit, mass: self.mass, scale: self.scale, elements: std::array::from_fn(|i| self.fixed >> i & 1 == 0), free: &free };
        let fit = unknowns.fit(model, unsafe { list(places, n) }, self.request());
        unsafe { room.give(&report(&fit)) }
    }
}

/// 0, how many values there are, they, the root mean square of the residuals, the number of evaluations, and the parameters with how many they are; or why there is no fit (`code`).
fn report(fit: &Result<Fit, Error>) -> Out {
    let mut out = Out::default();
    match fit {
        Ok(fit) => {
            out.int(0);
            out.int(fit.values.len() as i64);
            for x in fit.values.iter().copied().chain([fit.rms, fit.evaluations as f64]) { out.double(x); }
            out.int(fit.parameters.len() as i64);
            for d in &fit.parameters { out.driver(d); }
        }
        Err(e) => { out.int(code(e)); keep(e.clone()); }
    }
    out
}

/// 1 if a model does not reach the places, 2 after too many iterations, 3 if the search does not end well for another reason, 4 for the name of a parameter that the model does not have, 5 if the coordinates are not Cartesian,
/// 6 for places that the integration of derivatives does not reach, 7 for dates of a burn that do not go together. The error is kept.
pub(super) fn code(e: &Error) -> i64 {
    let all: [(Message, i64); 8] = [(Hipparchus::MaxCountExceeded.into(), 2), (Hipparchus::UnableToPerformQrDecompositionOnJacobian.into(), 3), (Hipparchus::TooSmallCostRelativeTolerance.into(), 3),
        (Hipparchus::TooSmallParametersRelativeTolerance.into(), 3), (Hipparchus::TooSmallOrthogonalityTolerance.into(), 3), (Orekit::UnsupportedParameterName.into(), 4), (Orekit::OrbitTypeNotAllowed.into(), 5), (Orekit::InconsistentSelection.into(), 7)];
    if matches!(e.parts(), [Part::Text(text)] if text == UNREACHED) { return 6; }
    all.iter().find(|(message, _)| e.is(*message)).map_or(1, |x| x.1)
}

/// Fits two-body motion if `kind` is 0, Brouwer-Lyddane if 1, else Eckstein-Hechler. `field` may be null for the first. If `watcher` is not null, its list has impulses for one satellite as for `orekit_rs_flights_run`.
/// This and the next functions return how many numbers `report` has, of which `out` gets as many as there is room for, or -1 for a wrong field, -2 for names that cannot be read and -5 for unknown manoeuvres.
/// # Safety
/// `places` must point to `n` places, and what is in `watcher` to what the numbers next to it say.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_fit_analytical(ctx: &Context, kind: i32, field: Option<&[f64; 7]>, watcher: Option<&Watcher>, wanted: &Wanted, n: usize, places: *const Place, out: &Room) -> i64 {
    let model = match (kind, field) {
        (0, _) => Model::Keplerian,
        (_, None) => return -1,
        (_, Some(&[radius, mu, c @ ..])) => {
            let field = Zonal { radius, mu, c };
            if kind == 1 { Model::BrouwerLyddane(field, wanted.m2) } else { Model::EcksteinHechler(field) }
        }
    };
    let Some(watcher) = watcher else { return unsafe { wanted.fit(&model, n, places, out) } };
    let (orbits, exact) = (unsafe { watcher.others.orbits() }, None);
    let Some((code, scene)) = (unsafe { watcher.scene(&ctx.earth, &exact, &orbits) }) else { return -5 };
    let Some((impulses, _)) = read_watches(1, code, &scene) else { return -5 };
    unsafe { wanted.fit(&Model::Impelled(&model, &scene, &impulses), n, places, out) }
}

/// Fits mean elements with the forces of a semi-analytical propagation, for which `job` only gives the areas and coefficients.
/// # Safety
/// `places` must point to `n` places, and `set` to fields as for `orekit_rs_propagate_mean`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_fit_mean(ctx: &Context, set: &dsst::Settings, job: &dsst::Job, wanted: &Wanted, n: usize, places: *const Place, out: &Room) -> i64 {
    let shared = unsafe { dsst::Shared::new(ctx, set) };
    let kinds = [set.from_osculating, set.to_osculating].map(|o| if o != 0 { Kind::Osculating } else { Kind::Mean });
    let integrator = Integrator { min_step: set.min_step, max_step: set.max_step, tolerance: wanted.tolerance };
    shared.given(job, |forces| unsafe { wanted.fit(&Model::Dsst(forces, kinds, integrator), n, places, out) })
}

/// Fits an orbit with the forces of a numerical propagation. If `integrated` is not zero, the derivatives are integrated too. -4 if the less common forces are not understood, -5 for unknown manoeuvres.
/// If `watcher` is not null, its detectors set off impulses, as for `orekit_rs_events_find`.
/// # Safety
/// `places` must point to `n` places, `maneuvers` to `count` manoeuvres of satellite 0, and `set.forces` as for a propagation.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_fit_numerical(ctx: &Context, set: &Settings, job: &Job, count: usize, maneuvers: *const Maneuver, watcher: Option<&Watcher>, integrated: i32, wanted: &Wanted, n: usize, places: *const Place, out: &Room) -> i64 {
    let Some(more) = (unsafe { forces::read(ctx, set, 1) }) else { return -4 };
    let Some(shared) = Shared::new(ctx, set, std::slice::from_ref(job), &more) else { return -1 };
    let Some(plan) = collect(ctx, set, 1, unsafe { list(maneuvers, count) }) else { return -5 };
    let forces = shared.with(job, plan.first(), more.first());
    let integrator = Integrator { min_step: set.min_step, max_step: set.max_step, tolerance: wanted.tolerance };
    let Some(watcher) = watcher else { return unsafe { wanted.fit(&Model::Numerical(&forces, integrator, integrated != 0), n, places, out) } };
    let (orbits, exact) = (unsafe { watcher.others.orbits() }, None);
    let Some((detectors, scene)) = (unsafe { watcher.read_in(set.place, &ctx.earth, &exact, &orbits) }) else { return -5 };
    unsafe { wanted.fit(&Model::Watched(&forces, integrator, integrated != 0, &scene, &detectors), n, places, out) }
}

/// Turns places in one frame of a tree into those in another.
/// # Safety
/// `places` must point to `n` places.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_fit_places_from(tree: &Growing, own: i32, other: i32, n: usize, places: *mut Place) {
    let frame = |i: i32| usize::try_from(i).ok().and_then(|i| tree.frames.get(i).copied());
    let (Some(own), Some(other)) = (frame(own), frame(other)) else { return };
    for p in unsafe { super::slice::from_raw_parts_mut(places, n) } { *p = p.seen_from(&tree.tree, own, other); }
}

/// How many dates `sample_dates` gives, of which `dates` gets as many as there is room for, or -1 if there is no end of them.
/// # Safety
/// `dates` must point to room for that many.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_fit_sample_dates(start: &Epoch, span: f64, points: i32, room: usize, dates: *mut Epoch) -> i64 {
    let Some(all) = sample_dates(*start, span, points) else { return -1 };
    for (i, &d) in all.iter().take(room).enumerate() { unsafe { dates.add(i).write(d); } }
    all.len() as i64
}

/// Fits two-line elements, given as 138 ASCII bytes, to places in TEME; also their drag term if `bstar` is not zero, which
/// is then the seventh value. -1 if they cannot be read.
/// # Safety
/// `lines` must point to 138 bytes, `places` to `n` places.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_fit_tle(ctx: &Context, lines: &[u8; 138], bstar: i32, threshold: f64, iterations: i32, only_positions: i32, n: usize, places: *const Place, out: &Room) -> i64 {
    let template = std::str::from_utf8(lines).ok().filter(|s| s.is_ascii()).and_then(|s| Tle::parse(&s[..69], &s[69..], &ctx.earth.utc).ok());
    let Some(template) = template else { return -1 };
    let request = Request { threshold, iterations: iterations.max(0) as usize, only_positions: only_positions != 0 };
    unsafe { out.give(&report(&fit_tle(&template, bstar != 0, list(places, n), request).map(|f| f.1))) }
}

/// Mean position and velocity by least squares, the root mean square of the residuals and the number of iterations, with Brouwer-Lyddane
/// if `kind` is 1, Eckstein-Hechler if it is 2, DSST if it is 3, else SGP4; result as above. `numbers` has, for the first two, the reference radius, the attraction and the coefficients of degree 2 to 6.
/// `set` and `job` are for DSST, of the job only the mass and the areas and coefficients count; it must have no values of its own.
/// # Safety
/// `set` must have fields as for `orekit_rs_propagate_mean`.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_mean_by_least_squares(ctx: &Context, kind: i32, numbers: &[f64; 7], set: Option<&dsst::Settings>, job: Option<&dsst::Job>, osculating: &Place, threshold: f64, iterations: i32,
    out: &mut [f64; 8]) -> i32 {
    *out = [f64::NAN; 8];
    let shared = set.map(|s| unsafe { dsst::Shared::new(ctx, s) });
    let Some(theory) = theory(ctx, kind, numbers, &shared, job) else { return -1 };
    match mean_elements(&theory, osculating, threshold, iterations.max(0) as usize) {
        Ok(m) => { *out = [m.position.x, m.position.y, m.position.z, m.velocity.x, m.velocity.y, m.velocity.z, m.rms, m.iterations as f64]; 0 }
        Err(e) => { let code = code(&e); keep(e); if code == 1 { 1 } else { 2 } }
    }
}

/// Osculating position and velocity by one of these theories, each number with its derivatives with respect to the mean position and velocity after it, or not numbers.
/// # Safety
/// `set` must have fields as for `orekit_rs_propagate_mean`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_osculating_with_derivatives(ctx: &Context, kind: i32, numbers: &[f64; 7], set: Option<&dsst::Settings>, job: Option<&dsst::Job>, mean: &Place, out: &mut [[f64; 7]; 6]) -> i32 {
    let shared = set.map(|s| unsafe { dsst::Shared::new(ctx, s) });
    let Some(theory) = theory(ctx, kind, numbers, &shared, job) else { return -1 };
    *out = with_derivatives(&theory, mean).unwrap_or_else(|e| { keep(e); [[f64::NAN; 7]; 6] });
    0
}

fn theory<'a>(ctx: &'a Context, kind: i32, &[radius, mu, c @ ..]: &[f64; 7], shared: &'a Option<dsst::Shared<'a>>, job: Option<&'a dsst::Job>) -> Option<Theory<'a>> {
    let field = Zonal { radius, mu, c };
    Some(match (kind, shared, job) {
        (1, ..) => Theory::BrouwerLyddane(field),
        (2, ..) => Theory::EcksteinHechler(field),
        (3, Some(shared), Some(job)) if !job.has_values() => Theory::Dsst(shared.forces(job), job.state[6]),
        (3, ..) => return None,
        _ => Theory::Sgp4(&ctx.earth.utc),
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ffi::{ccsds, events, gnss_files, orekit_rs_context_free, reading, streams, tessellation, tree};

    #[test]
    fn ffi_handles_null_frees_and_empty_or_invalid_fit_places() {
        unsafe {
            orekit_rs_context_free(std::ptr::null_mut());
            reading::orekit_rs_reading_free(std::ptr::null_mut());
            events::orekit_rs_events_free(std::ptr::null_mut(), -1);
            gnss_files::orekit_rs_text_free(std::ptr::null_mut(), 0);
            ccsds::orekit_rs_ccsds_text_take(std::ptr::null_mut(), std::ptr::null_mut());
            tessellation::orekit_rs_numbers_take(std::ptr::null_mut(), std::ptr::null_mut());
            assert!(streams::orekit_rs_stream_close(std::ptr::null_mut()).is_null());
            let utc = crate::time::Utc::parse_tai_utc_dat(" 1972 JAN  1 =JD 2441317.5  TAI-UTC=  10.0       S + (MJD - 41317.) X 0.0      S").unwrap();
            let earth = crate::frames::Earth { utc, eop: crate::frames::Eop::EMPTY };
            let ctx = Context { earth };
            let growing = tree::orekit_rs_tree_new(&ctx);
            orekit_rs_fit_places_from(&*growing, 0, 0, 0, std::ptr::null_mut());
            orekit_rs_fit_places_from(&*growing, -1, 999, 0, std::ptr::null_mut());
            tree::orekit_rs_tree_free(growing);
        }
    }
}
