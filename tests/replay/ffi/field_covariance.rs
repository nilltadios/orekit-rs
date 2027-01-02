//! Covariances with derivatives between frames of a tree and at other dates, for the Java side.
use super::field_frames::epoch;
use super::field_spacecraft::{read, CHOICES, GIVEN};
use super::field_tree::field_tree;
use super::fields::{for_kind, Numbers, Results, Row};
use super::tree::Growing;
use crate::covariance::{field_change_frame, field_shifted, Reference};
use crate::lof::Lof;
use crate::propagation::field::FieldPath;
use crate::propagation::Variables;
use super::slice;

const RESULTS: usize = 2 + 2 * 36;

/// None for numbers that nothing has. What a covariance is about, from the number of a frame or -1, that of a local orbital frame, the set of elements and the kind of angle.
fn reference(growing: &Growing, [frame, lof, set, angle]: [i32; 4]) -> Option<Reference> {
    match usize::try_from(frame) {
        Ok(frame) => Some(Reference::Frame(*growing.frames.get(frame)?, Variables::from_ids(set, angle)?)),
        Err(_) => Lof::ALL.get(lof as usize).map(|&lof| Reference::Local(lof)),
    }
}

/// `n` covariances, each in another frame and after a time in its own. `x` has for each a state, 36 numbers and the time, `dates` those of path and attitude, `about` what it is about and what it
/// should be about, in four numbers each. The results are what it is about then, the covariance there and the shifted one.
/// # Safety
/// The arrays must have as many items as said, with as many numbers in each as `orekit_rs_field_spacecraft_count` says for states.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_field_covariance_frames(tree: &Growing, kind: i32, n: usize, x: *const f64, dates: *const [[i64; 2]; 2], choices: *const [i32; CHOICES], about: *const [[i32; 4]; 2], out: *mut f64) {
    #[allow(clippy::too_many_arguments)]
    unsafe fn all<T: Row>(growing: &Growing, n: usize, x: *const f64, dates: *const [[i64; 2]; 2], choices: *const [i32; CHOICES], about: *const [[i32; 4]; 2], out: *mut f64) {
        let (given, results) = ((GIVEN + 37) * T::SIZE, RESULTS * T::SIZE);
        let (x, dates, choices, about) = unsafe { (slice::from_raw_parts(x, n * given), slice::from_raw_parts(dates, n), slice::from_raw_parts(choices, n), slice::from_raw_parts(about, n)) };
        let tree = field_tree::<T>(growing);
        for (i, out) in unsafe { slice::from_raw_parts_mut(out, n * results) }.chunks_exact_mut(results).enumerate() {
            let (mut x, mut r) = (Numbers(&x[i * given..][..given]), Results(out));
            let state = read::<T>(growing, &mut x, dates[i].map(epoch), &choices[i]);
            let covariance: [[T; 6]; 6] = std::array::from_fn(|_| x.some());
            let dt: T = x.next();
            let (Some(from), Some(to)) = about[i].map(|about| reference(growing, about)).into() else { r.unknown(); continue };
            let orbit = state.as_ref().and_then(|state| match &state.path { FieldPath::Orbit(orbit, frame) => Some((orbit, *frame)), FieldPath::Free(_) => None });
            match orbit.and_then(|(orbit, home)| field_change_frame(&tree, &covariance, orbit, home, from, to)) {
                Some((matrix, about)) => {
                    let code = match about {
                        Reference::Frame(frame, variables) => [growing.frames.iter().position(|&f| f == frame).expect("a known frame") as f64, f64::from(u8::from(variables == Variables::Cartesian))],
                        Reference::Local(_) => [-1.0, 1.0],
                    };
                    r.all(code.map(T::from));
                    matrix.into_iter().for_each(|row| r.all(row));
                }
                None => r.nothing::<T>(2 + 36),
            }
            match orbit.and_then(|(orbit, home)| field_shifted(&tree, &covariance, orbit, home, from, dt)) {
                Some(matrix) => matrix.into_iter().for_each(|row| r.all(row)),
                None => r.nothing::<T>(36),
            }
            r.end();
        }
    }
    unsafe { for_kind!(kind, all(tree, n, x, dates, choices, about, out)) }
}
