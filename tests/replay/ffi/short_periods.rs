//! Factors of the short-period terms of averaged motion with their names, and osculating and mean states with derivatives, for the Java side.
use super::dsst::{grid, Field, Job, Settings, Shared};
use super::fields::{for_kind, Numbers, Results, Row};
use super::field_forces::averaged;
use super::field_tree::field_tree;
use super::tree::Growing;
use super::Context;
use crate::bodies::{Body, Center, Ephemeris};
use crate::coordinates::{FieldRotation, FieldTurn, Triple};
use crate::dsst::term::Term;
use crate::dsst::{short_period_coefficients, Grid, Kind};
use crate::frames::Tree;
use crate::math::Rotation;
use crate::orbits::field::{FieldElements, FieldOrbit};
use crate::propagation::field::{mean_state, osculating_state, AlongFrame, Celestial, Control, Extra, FieldAttitude, FieldPath, FieldState, MeanForce, Method, Numerical};
use crate::propagation::Variables;
use crate::time::{Epoch, FieldEpoch};
use super::slice;

/// Room for the names and the factors of one satellite.
const TEXT: usize = 65536;
const MOST: usize = 1200;

/// How many characters (0) and factors (1) there is room for.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_short_period_room(what: i32) -> usize { [TEXT, MOST].get(what as usize).copied().unwrap_or(0) }

fn put<T: Row>(all: &[(String, [T; 6])], text: &mut [u8], out: &mut [f64]) -> i64 {
    let names = all.iter().map(|a| a.0.as_str()).collect::<Vec<_>>().join("\n");
    text[..names.len()].copy_from_slice(names.as_bytes());
    for ((_, x), out) in all.iter().zip(out.chunks_exact_mut(6 * T::SIZE)) { Results(out).all(*x); }
    all.len() as i64
}

/// The factors at a date for some dates with their mean elements. Returns how many there are, or -1 without an orbit.
/// # Safety
/// `points` must point to `n` dates with their elements, `text` and `out` to as much as there is room for.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_short_periods(ctx: &Context, set: &Settings, job: &Job, n: usize, points: *const (Epoch, [f64; 7]), date: &Epoch, text: *mut u8, out: *mut f64) -> i64 {
    let points = unsafe { slice::from_raw_parts(points, n) };
    let found = unsafe { Shared::new(ctx, set) }.with(job, |forces| short_period_coefficients(forces, points, *date));
    let (text, out) = unsafe { (slice::from_raw_parts_mut(text, TEXT), slice::from_raw_parts_mut(out, 6 * MOST)) };
    found.map_or(-1, |all| put(&all, text, out))
}

/// Given for a state: what the date is shifted by, elements and mass.
const GIVEN: usize = 8;

/// For one state on an orbit in GCRF with the attraction `mu` the elements and their rates after it was taken as mean elements and made osculating, and after it was taken as osculating and made mean ones; then the
/// factors `span` seconds later on a propagation from it, with their names, where `steps` says how many dates of a step have some, as in the settings of plain mean elements. `forces` are 0 for zonal, 1 for zonal about the axis of the frame, 2 for tesseral harmonics, 3 for the square of J2, 4 for the Sun and 5 for the
/// Moon. `variables` and `angle` say what elements the orbit has. Returns how many factors there are, or -1.
/// # Safety
/// `forces` must point to `n` numbers, `x` to 8 numbers of the kind, `states` to 24, `text` and `out` to as much as there is room for.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_field_short_periods(growing: &mut Growing, ephemeris: &'static Ephemeris, ground: i32, field: &Field, rate: f64, mu: f64, kind: i32, n: usize, forces: *const i32, variables: i32, angle: i32,
        date: &Epoch, span: f64, steps: i32, x: *const f64, states: *mut f64, text: *mut u8, out: *mut f64) -> i64 {
    let bodies = [Center::Sun, Center::Moon].map(|b| growing.tree.body(ephemeris, Celestial::above(b)));
    let Some(&ground) = growing.frames.get(ground as usize) else { return -1 };
    let field = unsafe { field.harmonics() };
    let forces = unsafe { slice::from_raw_parts(forces, n) };
    let Some(variables) = Variables::from_ids(variables, angle) else { return -1 };
    let text = unsafe { slice::from_raw_parts_mut(text, TEXT) };
    let body = |k: usize, b: Body| MeanForce::Body(Celestial { ephemeris, center: b.into(), frame: bodies[k] }, ephemeris.gm(b));
    let acting = || forces.iter().map(|f| match f {
        0 => MeanForce::Zonal(&field, Some(ground)), 1 => MeanForce::Zonal(&field, None), 2 => MeanForce::Tesseral(&field, ground, rate), 3 => MeanForce::J2Squared(&field), 4 => body(0, Body::Sun), _ => body(1, Body::Moon),
    }).collect::<Vec<_>>();
    unsafe { for_all(growing, kind, &acting, mu, variables, (*date, span, grid(steps)), x, states, text, out) }
}

/// The same with drag or sunlight alone, which is the only one of the less common forces of the settings. Returns -2 if it is not understood.
/// # Safety
/// As for [`orekit_rs_field_short_periods`].
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_field_averaged_push(ctx: &'static Context, set: &'static crate::ffi::Settings<'static>, growing: &mut Growing, ephemeris: &'static Ephemeris, ground: i32, mu: f64, kind: i32, variables: i32, angle: i32,
        date: &Epoch, span: f64, steps: i32, x: *const f64, states: *mut f64, text: *mut u8, out: *mut f64) -> i64 {
    let Some(force) = averaged(ctx, set, growing, ephemeris, ground) else { return -2 };
    let Some(variables) = Variables::from_ids(variables, angle) else { return -1 };
    unsafe { for_all(growing, kind, &|| vec![force()], mu, variables, (*date, span, grid(steps)), x, states, slice::from_raw_parts_mut(text, TEXT), out) }
}

#[allow(clippy::too_many_arguments)]
unsafe fn for_all<'a>(growing: &'a Growing, kind: i32, acting: &dyn Fn() -> Vec<MeanForce<'a>>, mu: f64, variables: Variables, (date, span, grid): (Epoch, f64, Grid), x: *const f64, states: *mut f64, text: &mut [u8], out: *mut f64) -> i64 {
    #[allow(clippy::too_many_arguments)]
    unsafe fn one<'a, T: Row + Term>(growing: &'a Growing, acting: &dyn Fn() -> Vec<MeanForce<'a>>, mu: f64, variables: Variables, (date, span, grid): (Epoch, f64, Grid), x: *const f64, states: *mut f64, text: &mut [u8], out: *mut f64) -> i64 {
        let tree = field_tree::<T>(growing);
        let (mut x, mut r) = (Numbers(unsafe { slice::from_raw_parts(x, GIVEN * T::SIZE) }), Results(unsafe { slice::from_raw_parts_mut(states, 24 * T::SIZE) }));
        let at = FieldEpoch::from(date).shifted_by(x.next::<T>());
        let (values, mass) = (x.some(), x.next());
        let still = FieldAttitude { frame: Tree::GCRF, stamped: FieldTurn { rotation: FieldRotation::fixed(Rotation::IDENTITY), rate: Triple::ZERO, acceleration: Triple::ZERO }.at(at) };
        let state = FieldOrbit::new(FieldElements { variables, values }, at, T::from(mu)).and_then(|o| FieldState::new(tree.plain(), FieldPath::Orbit(o, Tree::GCRF), still, mass).ok());
        let mut describe = |state: Option<FieldState<T>>| match state.as_ref().map(|s| &s.path) { Some(FieldPath::Orbit(o, _)) => { r.all(o.values); r.all(o.rates); } _ => r.nothing::<T>(12) };
        describe(state.as_ref().and_then(|s| osculating_state(&tree, &AlongFrame(Tree::GCRF), s, acting()).ok()));
        describe(state.as_ref().and_then(|s| mean_state(&tree, &AlongFrame(Tree::GCRF), s, acting()).ok()));
        r.end();
        let last = state.and_then(|state| {
            let control = Control { min: 100.0, max: 432000.0, absolute: vec![1.0, 1e-7, 1e-7, 1e-7, 1e-7, 1e-7, 1e-3], relative: vec![1e-12; 7], first: None };
            let mut model = Numerical::averaged(&tree, Method::DormandPrince853(control), AlongFrame(Tree::GCRF), state, acting(), [Kind::Mean, Kind::Osculating]).ok()?;
            model.select_coefficients(Some(Vec::new()));
            model.set_grid(grid);
            model.propagate(&at.shifted(span)).ok()
        });
        let Some(last) = last else { return -1 };
        let all: Vec<_> = last.extra.iter().filter_map(|(name, x)| if let Extra::Numbers(x) = x { Some((name.to_string(), *x.first_chunk()?)) } else { None }).collect();
        put(&all, text, unsafe { slice::from_raw_parts_mut(out, 6 * MOST * T::SIZE) })
    }
    // numbers of Orekit without derivatives round in another way than its own classes for these do
    if kind == 0 { return unsafe { one::<crate::math::plain::Plain>(growing, acting, mu, variables, (date, span, grid), x, states, text, out) }; }
    unsafe { for_kind!(kind, one(growing, acting, mu, variables, (date, span, grid), x, states, text, out)) }
}
