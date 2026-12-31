//! The adjoint equations with derivatives for the Java side.
use super::field_frames::epoch;
use super::field_tree::field_tree;
use super::fields::{for_kind, Numbers, Results, Row};
use super::tree::Growing;
use crate::control::field::{FieldEquations, FieldTerm};
use crate::control::Cost;
use crate::propagation::field::AtOrigin;
use crate::time::FieldEpoch;
use super::slice;

/// `kind` 0 is the attraction of the origin, 1 that of the origin of a frame, 2 the same less its attraction on the origin, 3 the second zonal harmonic of a body with a frame, and 4 the frame of the state seen from an inertial one.
#[repr(C)]
pub struct Pull { kind: i32, frame: i32, gm: f64, radius: f64, j2: f64 }

/// Position, velocity, mass, their adjoint variables, flow, thrust, weight, and what the date is shifted by.
const GIVEN: usize = 18;
/// Acceleration by the engine and rate of the mass, rates of the adjoint variables, the Hamiltonian, the running cost and two functions that change their sign with the control.
const RESULTS: usize = 4 + 7 + 2 + 2;

/// The control for `n` items in one frame, with costs in the order of [`Cost`]. What there is not is not a number.
/// # Safety
/// `pulls` must point to `terms` items, and the other arrays to `n`, with 18 numbers for each given and 15 results.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_field_control(tree: &Growing, kind: i32, cost: i32, frame: i32, terms: usize, pulls: *const Pull, n: usize, x: *const f64, dates: *const [i64; 2], out: *mut f64) {
    unsafe fn all<T: Row>(growing: &Growing, cost: i32, frame: i32, pulls: &[Pull], n: usize, x: *const f64, dates: *const [i64; 2], out: *mut f64) {
        let (x, dates, out) = unsafe { (slice::from_raw_parts(x, n * GIVEN * T::SIZE), slice::from_raw_parts(dates, n), slice::from_raw_parts_mut(out, n * RESULTS * T::SIZE)) };
        let tree = field_tree::<T>(growing);
        let bodies: Vec<AtOrigin> = pulls.iter().map(|p| AtOrigin(growing.frames[p.frame as usize])).collect();
        let terms: Vec<FieldTerm<T>> = pulls.iter().zip(&bodies).map(|(&Pull { kind, gm, radius, j2, .. }, body)| match kind {
            0 => FieldTerm::Kepler(gm),
            1 => FieldTerm::Single { body, gm },
            2 => FieldTerm::Third { body, gm },
            3 => FieldTerm::J2 { axes: body.0, gm, radius, j2 },
            _ => FieldTerm::Inertial(body.0),
        }).collect();
        for ((x, date), out) in x.chunks_exact(GIVEN * T::SIZE).zip(dates).zip(out.chunks_exact_mut(RESULTS * T::SIZE)) {
            let (mut x, mut r) = (Numbers(x), Results(out));
            let (state, mass, adjoint): (_, T, _) = ([x.vector(), x.vector()], x.next(), [x.vector(), x.vector()]);
            let (by_mass, flow, thrust, weight): (T, T, T, T) = (x.next(), x.next(), x.next(), x.next());
            let cost = match cost {
                0 => Cost::Duration { thrust }, 1 => Cost::EnergyWithoutMass, 2 => Cost::Energy, 3 => Cost::BoundedEnergy { thrust },
                4 => Cost::Fuel { thrust }, 5 => Cost::QuadraticFuel { thrust, weight }, _ => Cost::BarrierFuel { thrust, weight },
            };
            let equations = FieldEquations { tree: &tree, frame: growing.frames[frame as usize], terms: &terms, cost, flow };
            match equations.control(&FieldEpoch::from(epoch(*date)).shifted_by(x.next()), state, mass, adjoint, by_mass) {
                Ok(c) => {
                    r.vector(c.thrust);
                    for v in [c.mass].into_iter().chain(c.rates).chain([c.hamiltonian, c.cost]) { r.put(v); }
                    for i in 0..2 { match c.switches.get(i) { Some(v) => r.put(*v), None => r.nothing::<T>(1) } }
                }
                Err(_) => r.nothing::<T>(RESULTS),
            }
            r.end();
        }
    }
    let pulls = unsafe { slice::from_raw_parts(pulls, terms) };
    unsafe { for_kind!(kind, all(tree, cost, frame, pulls, n, x, dates, out)) }
}
