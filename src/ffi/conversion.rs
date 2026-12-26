//! Fitting an orbit model to the states of another.
use super::dsst;
use super::interpolation::{list, Row};
use super::{Context, Job, Settings, Shared};
use crate::analytical::Zonal;
use crate::conversion::{fit_tle, mean_elements, with_derivatives, Fit, Integrator, Model, Place, Request, Theory, Unfit, Unknowns};
use crate::dsst::Kind;
use crate::time::Epoch;
use crate::tle::Tle;

/// The first guess of an orbit at a date, and how to look for a better one.
#[repr(C)]
pub struct Wanted {
    start: Epoch, orbit: Row, mass: f64, scale: f64, m2: f64,
    /// Error of the position allowed in a step of an integrator (m).
    tolerance: f64,
    threshold: f64, iterations: i32, only_positions: i32,
    /// Whether M2 and the attraction are to be found too.
    free_m2: i32, free_mu: i32,
}

impl Wanted {
    fn request(&self) -> Request { Request { threshold: self.threshold, iterations: self.iterations.max(0) as usize, only_positions: self.only_positions != 0 } }

    /// # Safety
    /// `places` must point to `n` places.
    unsafe fn fit(&self, model: &Model, n: usize, places: *const Place, out: &mut Found) -> i32 {
        let Some(orbit) = self.orbit.orbit() else { return failed(Unfit::NoOrbit, out) };
        let unknowns = Unknowns { start: self.start, orbit, mass: self.mass, scale: self.scale, m2: self.free_m2 != 0, mu: self.free_mu != 0 };
        report(unknowns.fit(model, unsafe { list(places, n) }, self.request()), out)
    }
}

/// Six elements and at most two other parameters, the root mean square of the residuals and the number of evaluations.
type Found = [f64; 10];

fn report(fit: Result<Fit, Unfit>, out: &mut Found) -> i32 {
    match fit {
        Ok(fit) => {
            *out = [f64::NAN; 10];
            for (out, x) in out.iter_mut().zip(fit.values) { *out = x; }
            (out[8], out[9]) = (fit.rms, fit.evaluations as f64);
            0
        }
        Err(e) => failed(e, out),
    }
}

/// 1 if a model does not reach the places, 2 if the search does not end well.
fn failed(e: Unfit, out: &mut Found) -> i32 {
    *out = [f64::NAN; 10];
    if e == Unfit::NoOrbit { 1 } else { 2 }
}

/// Fits two-body motion if `kind` is 0, Brouwer-Lyddane if 1, else Eckstein-Hechler. `field` may be null for the first.
/// The result of this and the next functions is 0, or why there is no fit (`failed`), or -1 for a wrong field.
/// # Safety
/// `places` must point to `n` places.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_fit_analytical(kind: i32, field: Option<&[f64; 7]>, wanted: &Wanted, n: usize, places: *const Place, out: &mut Found) -> i32 {
    let model = match (kind, field) {
        (0, _) => Model::Keplerian,
        (_, None) => return -1,
        (_, Some(&[radius, mu, c @ ..])) => {
            let field = Zonal { radius, mu, c };
            if kind == 1 { Model::BrouwerLyddane(field, wanted.m2) } else { Model::EcksteinHechler(field) }
        }
    };
    unsafe { wanted.fit(&model, n, places, out) }
}

/// Fits mean elements with the forces of a semi-analytical propagation, for which `job` only gives the areas and coefficients.
/// # Safety
/// `places` must point to `n` places, and `set` to fields as for `orekit_rs_propagate_mean`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_fit_mean(ctx: &Context, set: &dsst::Settings, job: &dsst::Job, wanted: &Wanted, n: usize, places: *const Place, out: &mut Found) -> i32 {
    if set.place.is_some() { return -1; }
    let shared = unsafe { dsst::Shared::new(ctx, set) };
    let kinds = [set.from_osculating, set.to_osculating].map(|o| if o != 0 { Kind::Osculating } else { Kind::Mean });
    let integrator = Integrator { min_step: set.min_step, max_step: set.max_step, tolerance: wanted.tolerance };
    shared.with(job, |forces| unsafe { wanted.fit(&Model::Dsst(forces, kinds, integrator), n, places, out) })
}

/// Fits an orbit with the forces of a numerical propagation. If `integrated` is not zero, the derivatives are integrated too.
/// # Safety
/// `places` must point to `n` places.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_fit_numerical(ctx: &Context, set: &Settings, job: &Job, integrated: i32, wanted: &Wanted, n: usize, places: *const Place, out: &mut Found) -> i32 {
    let Some(shared) = Shared::new(ctx, set, std::slice::from_ref(job), &[]) else { return -1 };
    let integrator = Integrator { min_step: set.min_step, max_step: set.max_step, tolerance: wanted.tolerance };
    unsafe { wanted.fit(&Model::Numerical(&shared.forces(job, None), integrator, integrated != 0), n, places, out) }
}

/// Fits two-line elements, given as 138 ASCII bytes, to places in TEME; also their drag term if `bstar` is not zero, which
/// is then the seventh value. -1 if they cannot be read.
/// # Safety
/// `lines` must point to 138 bytes, `places` to `n` places.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_fit_tle(ctx: &Context, lines: &[u8; 138], bstar: i32, threshold: f64, iterations: i32, only_positions: i32, n: usize, places: *const Place, out: &mut Found) -> i32 {
    let template = std::str::from_utf8(lines).ok().filter(|s| s.is_ascii()).and_then(|s| Tle::parse(&s[..69], &s[69..], &ctx.earth.utc).ok());
    let Some(template) = template else { return -1 };
    let request = Request { threshold, iterations: iterations.max(0) as usize, only_positions: only_positions != 0 };
    report(fit_tle(&template, bstar != 0, unsafe { list(places, n) }, request).map(|f| f.1), out)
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
        Err(e) => if e == Unfit::NoOrbit { 1 } else { 2 },
    }
}

/// Osculating position and velocity by one of these theories, each number with its derivatives with respect to the mean position and velocity after it, or not numbers.
/// # Safety
/// `set` must have fields as for `orekit_rs_propagate_mean`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_osculating_with_derivatives(ctx: &Context, kind: i32, numbers: &[f64; 7], set: Option<&dsst::Settings>, job: Option<&dsst::Job>, mean: &Place, out: &mut [[f64; 7]; 6]) -> i32 {
    let shared = set.map(|s| unsafe { dsst::Shared::new(ctx, s) });
    let Some(theory) = theory(ctx, kind, numbers, &shared, job) else { return -1 };
    *out = with_derivatives(&theory, mean).unwrap_or([[f64::NAN; 7]; 6]);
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
