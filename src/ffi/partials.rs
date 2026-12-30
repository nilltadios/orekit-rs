//! Propagation with derivatives. A parameter is given by a number: -1 the date of the start, 0 central attraction, 1 drag coefficient, 2 reflection
//! coefficient, 3 and up the thrust of burn 0 and up of each satellite, -2 the factor of all drag and -3 that of the pressure of light, -4 the coefficient of absorption,
//! -10 and down the attraction of body 0 and up, and 2^30 + 2^16 i + k parameter k of the less common force i of each satellite. -2^30 + 4 i + k is the start (k = 0), stop,
//! middle or duration (3) of burn i, and -2^29 + 4 i + k that of the less common force i.
use super::maneuvers::{collect, Maneuver};
use super::{propagate_batch, Context, Job, Settings};
use crate::math::matrix::Matrix6;
use crate::bodies::Body;
use crate::events::{Limit, Watching};
use crate::propagation::{propagate_from_partials, propagate_watching_with_partials, Beginning, Burner, Failure, Forces, Outcome, Parameter, MOST_PARAMETERS, State, Steps, Tangent, Variables};
use crate::time::Epoch;
use super::slice;

/// What to differentiate for, and where to put it: for each satellite, the derivatives at its end and then those at each
/// date, each as a matrix of 36 values by rows and 6 values for each parameter.
pub(super) struct Derivatives<'a> { parameters: &'a [Parameter], out: &'a mut [f64],
    /// Those at the start, unless they are the usual ones.
    pub given: Option<Given<'a>> }

/// Derivatives at the start of each satellite: a matrix by rows, and a column for each parameter.
#[derive(Clone, Copy)]
pub(super) struct Given<'a> { with_mass: bool, matrices: Option<&'a [f64]>, columns: Option<&'a [f64]> }

impl Given<'_> {
    /// Those of satellite `i`, where the variables have this Jacobian.
    pub fn of(&self, i: usize, jacobian: &Matrix6, count: usize) -> Option<Beginning> {
        let d = 6 + self.with_mass as usize;
        let part = |all: &Option<&'_ [f64]>, size: usize| all.map(|a| a[size * i..][..size].to_vec());
        Beginning::new(jacobian, self.with_mass, part(&self.matrices, d * d).as_deref(), count, part(&self.columns, d * count).as_deref())
    }
}

impl<'a> Derivatives<'a> {
    /// # Safety
    /// `tangents` must point to `n * (dates + 1) * (36 + 6 * parameters.len())` doubles.
    pub(super) unsafe fn new(parameters: &'a [Parameter], n: usize, dates: usize, tangents: *mut f64) -> Self {
        let out = unsafe { slice::from_raw_parts_mut(tangents, n * (dates + 1) * (36 + 6 * parameters.len())) };
        out.fill(f64::NAN);
        Self { parameters, out, given: None }
    }

    /// The part of each of `n` satellites.
    pub(super) fn split(all: Option<Self>, n: usize) -> (Option<&'a [Parameter]>, Vec<&'a mut [f64]>) {
        let Some(Self { parameters, out, .. }) = all else { return (None, (0..n).map(|_| &mut [][..]).collect()) };
        let each = (out.len() / n.max(1)).max(1);
        (Some(parameters), out.chunks_exact_mut(each).collect())
    }
}

/// Parameters by their numbers; `None` for unknown ones or too many.
/// # Safety
/// `parameters` must point to `count` numbers.
pub(super) unsafe fn read(count: usize, parameters: *const i32) -> Option<Vec<Parameter>> {
    if count > MOST_PARAMETERS { return None; }
    unsafe { slice::from_raw_parts(parameters, count) }.iter().map(|&p| parameter(p)).collect()
}

const OWN: usize = 1 << 30;
const FLOWS: usize = 1 << 29;
const BURNS: i32 = -1 << 30;
const ENGINES: i32 = -1 << 29;

pub(super) fn parameter(p: i32) -> Option<Parameter> {
    let timing = |k: i32, burner: fn(usize) -> Burner| Parameter::Timing(burner(k as usize / 4), Limit::ALL[k as usize % 4]);
    Some(match p {
        -1 => Parameter::Epoch,
        0 => Parameter::CentralAttraction,
        1 => Parameter::DragCoefficient,
        2 => Parameter::ReflectionCoefficient,
        -2 => Parameter::DragFactor,
        -3 => Parameter::LightFactor,
        -4 => Parameter::Absorption,
        ..BURNS => return None,
        BURNS..ENGINES => timing(p - BURNS, Burner::Burn),
        ENGINES..-100_000 => timing(p - ENGINES, Burner::Engine),
        ..-4 => Parameter::Attraction(*Body::ALL.get(usize::try_from(-10 - p).ok()?)?),
        _ => { let p = p as usize; if p >= OWN { Parameter::Own { force: (p - OWN) >> 16, k: p & 0xffff } } else if p >= FLOWS { Parameter::Flow(p - FLOWS) } else { Parameter::Thrust(p - 3) } }
    })
}

/// The number of a parameter that forces can have; `i32::MIN` for others.
pub(super) fn number(p: Parameter) -> i32 {
    match p {
        Parameter::CentralAttraction => 0,
        Parameter::DragCoefficient => 1,
        Parameter::ReflectionCoefficient => 2,
        Parameter::Thrust(i) => 3 + i as i32,
        Parameter::Flow(i) => (FLOWS + i) as i32,
        Parameter::Timing(Burner::Burn(i), limit) => BURNS + 4 * i as i32 + limit as i32,
        Parameter::Timing(Burner::Engine(i), limit) => ENGINES + 4 * i as i32 + limit as i32,
        Parameter::DragFactor => -2,
        Parameter::LightFactor => -3,
        Parameter::Absorption => -4,
        Parameter::Attraction(body) => -10 - body as i32,
        Parameter::Own { force, k } => (1 << 30 | force << 16 | k) as i32,
        _ => i32::MIN,
    }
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
/// 6 values for each parameter. With the date of the start among the parameters, they are those of the Cartesian state instead. Returns -3 for an unknown parameter or more than 64.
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

/// The same as [`propagate`] from any derivatives at the start.
#[allow(clippy::too_many_arguments)]
pub(super) fn propagate_from(forces: &Forces, variables: Variables, start: Epoch, state: &State, first: &Beginning, parameters: &[Parameter], end: Epoch, steps: &Steps<7>,
    wanted: &[Epoch], tangents: &mut [f64], mut output: impl FnMut(usize, &State)) -> Result<Outcome<7>, Failure> {
    let size = tangents.len() / (wanted.len() + 1);
    let (last, sampled) = tangents.split_at_mut(size);
    let result = propagate_from_partials(forces, variables, start, state, first, parameters, end, steps, wanted,
        |i, y, t| { output(i, y); sampled[size * i..][..size].copy_from_slice(t); }, |_, t| last.copy_from_slice(t));
    if result.is_err() { tangents.fill(f64::NAN); }
    result
}

/// The same as `orekit_rs_propagate_partials` from any derivatives at the start, for at most 64 parameters, which may include when an engine burns, but not the date of the start. If `with_mass` is
/// not zero, the mass is the seventh variable, in the matrices and in the columns: `d` is then 7, or else 6. For each satellite, `matrices` has a matrix by rows and `columns` one column for each
/// parameter; if they are null, the matrices are the identity and the columns zero. `tangents` gets `d * d` values and then `d` for each parameter.
/// # Safety
/// As for `orekit_rs_propagate_maneuvers`; `parameters` must point to `count` numbers, `matrices` and `columns`, if not null, to `n * d * d` and `n * d * count` doubles, and `tangents` to
/// `n * (dates + 1) * (d * d + d * count)` doubles.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_propagate_from_partials(ctx: &Context, set: &Settings, n: usize, jobs: *mut Job, dates: usize, epochs: *const Epoch,
    out: *mut [f64; 7], calls: *mut i64, maneuver_count: usize, maneuvers: *const Maneuver, count: usize, parameters: *const i32, with_mass: i32, matrices: *const f64, columns: *const f64, tangents: *mut f64) -> i64 {
    if count > MOST_PARAMETERS { return -3; }
    let Some(parameters) = unsafe { slice::from_raw_parts(parameters, count) }.iter().map(|&p| parameter(p)).collect::<Option<Vec<_>>>() else { return -3 };
    if parameters.contains(&Parameter::Epoch) { return -3; }
    let Some(all) = collect(ctx, set, n, unsafe { slice::from_raw_parts(maneuvers, maneuver_count) }) else { return -2 };
    let d = if with_mass != 0 { 7 } else { 6 };
    let read = |from: *const f64, size: usize| (!from.is_null()).then(|| unsafe { slice::from_raw_parts(from, n * size) });
    let given = Given { with_mass: with_mass != 0, matrices: read(matrices, d * d), columns: read(columns, d * count) };
    let tangents = unsafe { slice::from_raw_parts_mut(tangents, n * (dates + 1) * d * (d + count)) };
    tangents.fill(f64::NAN);
    let derivatives = Derivatives { parameters: &parameters, out: tangents, given: Some(given) };
    unsafe { propagate_batch(ctx, set, n, jobs, dates, epochs, out, calls, &all, Some(derivatives), None) }
}
