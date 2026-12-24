//! Propagation with derivatives. A parameter is given by a number: -1 the date of the start, 0 central attraction, 1 drag coefficient, 2 reflection
//! coefficient, 3 and up the thrust of burn 0 and up of each satellite, -2 the factor of all drag and -3 that of the pressure of light, -4 the coefficient of absorption,
//! -10 and down the attraction of body 0 and up, and 2^30 + 2^16 i + k parameter k of the less common force i of each satellite.
use super::maneuvers::{collect, Maneuver};
use super::{propagate_batch, Context, Job, Settings};
use crate::math::matrix::Matrix6;
use crate::bodies::Body;
use crate::events::Watching;
use crate::propagation::{propagate_watching_with_partials, Failure, Forces, Outcome, Parameter, State, Steps, Tangent, Variables};
use crate::time::Epoch;
use std::slice;

const MOST: usize = 16;

/// What to differentiate for, and where to put it: for each satellite, the derivatives at its end and then those at each
/// date, each as a matrix of 36 values by rows and 6 values for each parameter.
pub(super) struct Derivatives<'a> { parameters: &'a [Parameter], out: &'a mut [f64] }

impl<'a> Derivatives<'a> {
    pub(super) fn parameters(&self) -> &'a [Parameter] { self.parameters }

    /// # Safety
    /// `tangents` must point to `n * (dates + 1) * (36 + 6 * parameters.len())` doubles.
    pub(super) unsafe fn new(parameters: &'a [Parameter], n: usize, dates: usize, tangents: *mut f64) -> Self {
        let out = unsafe { slice::from_raw_parts_mut(tangents, n * (dates + 1) * (36 + 6 * parameters.len())) };
        out.fill(f64::NAN);
        Self { parameters, out }
    }

    /// The part of each of `n` satellites.
    pub(super) fn split(all: Option<Self>, n: usize) -> (Option<&'a [Parameter]>, Vec<&'a mut [f64]>) {
        let Some(Self { parameters, out }) = all else { return (None, (0..n).map(|_| &mut [][..]).collect()) };
        let each = (out.len() / n.max(1)).max(1);
        (Some(parameters), out.chunks_exact_mut(each).collect())
    }
}

/// Parameters by their numbers; `None` for unknown ones or too many.
/// # Safety
/// `parameters` must point to `count` numbers.
pub(super) unsafe fn read(count: usize, parameters: *const i32) -> Option<Vec<Parameter>> {
    if count > MOST { return None; }
    unsafe { slice::from_raw_parts(parameters, count) }.iter().map(|&p| parameter(p)).collect()
}

pub(super) fn parameter(p: i32) -> Option<Parameter> {
    const OWN: usize = 1 << 30;
    Some(match p {
        -1 => Parameter::Epoch,
        0 => Parameter::CentralAttraction,
        1 => Parameter::DragCoefficient,
        2 => Parameter::ReflectionCoefficient,
        -2 => Parameter::DragFactor,
        -3 => Parameter::LightFactor,
        -4 => Parameter::Absorption,
        ..-4 => Parameter::Attraction(*Body::ALL.get(usize::try_from(-10 - p).ok()?)?),
        _ => { let p = p as usize; if p >= OWN { Parameter::Own { force: (p - OWN) >> 16, k: p & 0xffff } } else { Parameter::Thrust(p - 3) } }
    })
}

#[allow(clippy::too_many_arguments)]
pub(super) fn propagate<'a>(forces: &'a Forces<'a>, variables: Variables, start: Epoch, state: &State, first: &Matrix6, parameters: &'a [Parameter], end: Epoch, steps: &Steps<7>,
    wanted: &[Epoch], tangents: &mut [f64], mut output: impl FnMut(usize, &State), watching: Option<&mut Watching<'a>>) -> Result<Outcome<7>, Failure> {
    let size = 36 + 6 * parameters.len();
    let (last, sampled) = tangents.split_at_mut(size);
    let put = |out: &mut [f64], t: Tangent| {
        out[..36].copy_from_slice(t.matrix().as_flattened());
        for (k, out) in out[36..].chunks_exact_mut(6).enumerate() { out.copy_from_slice(&t.column(k)); }
    };
    let result = propagate_watching_with_partials(forces, variables, start, state, first, parameters, end, steps, wanted,
        |i, y, t| { output(i, y); put(&mut sampled[size * i..][..size], t); }, |_, t| put(last, t), watching);
    if result.is_err() { tangents.fill(f64::NAN); }
    result
}

/// The same as `orekit_rs_propagate_maneuvers`, with derivatives of the variables that are integrated with respect to their
/// starting values and to `count` parameters. For each satellite, `tangents` gets those at its end and at each date: a matrix of 36 values by rows, then
/// 6 values for each parameter. With the date of the start among the parameters, they are those of the Cartesian state instead. Returns -3 for an unknown parameter or more than 16.
/// # Safety
/// As for `orekit_rs_propagate_maneuvers`; `parameters` must point to `count` numbers and `tangents` to
/// `n * (dates + 1) * (36 + 6 * count)` doubles.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_propagate_partials(ctx: &Context, set: &Settings, n: usize, jobs: *mut Job, dates: usize, epochs: *const Epoch,
    out: *mut [f64; 7], calls: *mut i64, maneuver_count: usize, maneuvers: *const Maneuver, count: usize, parameters: *const i32, tangents: *mut f64) -> i64 {
    let Some(parameters) = (unsafe { read(count, parameters) }) else { return -3 };
    let Some(all) = collect(ctx, set, n, unsafe { slice::from_raw_parts(maneuvers, maneuver_count) }) else { return -2 };
    let derivatives = unsafe { Derivatives::new(&parameters, n, dates, tangents) };
    unsafe { propagate_batch(ctx, set, n, jobs, dates, epochs, out, calls, &all, Some(derivatives), None) }
}
