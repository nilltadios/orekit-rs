//! The adjoint equations with derivatives for the Java side.
use super::field_frames::epoch;
use super::field_tree::field_tree;
use super::fields::{for_kind, Numbers, Results, Row};
use super::tree::Growing;
use crate::control::field::{FieldEquations, FieldTerm};
use crate::control::own::{pull, Acceleration};
use crate::control::Cost;
use crate::coordinates::Triple;
use crate::math::scalar::Scalar;
use crate::propagation::field::AtOrigin;
use crate::time::{Epoch, FieldEpoch};
use super::slice;

/// `kind` 0 is the attraction of the origin, 1 that of the origin of a frame, 2 the same less its attraction on the origin, 3 the second zonal harmonic of a body with a frame, 4 the frame of the state seen from an inertial one, and 5 [`Dragged`].
#[repr(C)]
pub struct Pull { kind: i32, frame: i32, gm: f64, radius: f64, j2: f64 }

/// An acceleration as a user may write one: an attraction that swings with the date, and a resistance that is less farther out.
struct Dragged { gm: f64, radius: f64 }

impl Acceleration for Dragged {
    fn at<T: Scalar>(&self, date: &FieldEpoch<T>, p: Triple<T>, v: Triple<T>) -> Triple<T> {
        let (r, swing) = (p.norm(), (date.since_epoch(Epoch::J2000) * 1e-4).cos() * 0.1 + 1.0);
        p.scale((r * r * r).inverse() * -self.gm * swing) + v.scale((r / -self.radius).exp() * v.norm() * -1e-9)
    }
}

/// The part of [`Dragged`] in the adjoint equations for plain numbers: for each item six rates and the Hamiltonian.
/// # Safety
/// `dates` must point to `n` dates, `x` to 12 numbers for each of them, state and adjoint variables, and `out` to 7.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_own_pull(gm: f64, radius: f64, n: usize, dates: *const [i64; 2], x: *const [[f64; 6]; 2], out: *mut [f64; 7]) {
    let (dates, x, out) = unsafe { (slice::from_raw_parts(dates, n), slice::from_raw_parts(x, n), slice::from_raw_parts_mut(out, n)) };
    for ((date, [y, adjoint]), out) in dates.iter().zip(x).zip(out) {
        let ([a, b, c, d, e, f], hamiltonian) = pull(&Dragged { gm, radius }, epoch(*date), y, adjoint);
        *out = [a, b, c, d, e, f, hamiltonian];
    }
}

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
        let own: Vec<Dragged> = pulls.iter().map(|p| Dragged { gm: p.gm, radius: p.radius }).collect();
        let terms: Vec<FieldTerm<T>> = pulls.iter().zip(&bodies).zip(&own).map(|((&Pull { kind, gm, radius, j2, .. }, body), own)| match kind {
            0 => FieldTerm::Kepler(gm),
            1 => FieldTerm::Single { body, gm },
            2 => FieldTerm::Third { body, gm },
            3 => FieldTerm::J2 { axes: body.0, gm, radius, j2 },
            4 => FieldTerm::Inertial(body.0),
            _ => FieldTerm::Own(own),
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
