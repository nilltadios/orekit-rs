//! Two-line elements with derivatives and their text, for the Java side.
use super::field_tree::field_tree;
use super::fields::{for_kind, Numbers, Results, Row};
use super::tree::Growing;
use super::Context;
use crate::coordinates::FieldPlace;
use crate::errors::Error;
use crate::frames::Frame;
use crate::orbits::field::FieldOrbit;
use crate::propagation::field::FieldPath;
use crate::propagation::Variables;
use crate::time::{Epoch, FieldEpoch, Utc};
use crate::tle::{FieldTle, Tle};
use super::slice;

/// Given for each satellite: how much later than its lines and mean motion, eccentricity, inclination, argument of perigee, node, mean anomaly and drag term; then how much later than a date, position and velocity.
const GIVEN: usize = 15;
/// Mean motion of the lines, semi-major axes by the lines and by the elements, then the elements found for the state and the number of its turn.
const RESULTS: usize = 11;

const LINES: usize = 138;

fn write(lines: Result<[String; 2], Error>, out: &mut [u8]) { if let Ok(lines) = lines { out.copy_from_slice(lines.concat().as_bytes()); } else { out.fill(0); } }

/// For `n` satellites the results above, and both lines for the elements and for the state, or zeros. `teme` is the frame of the states.
/// # Safety
/// `lines` must point to 138 characters for each, `dates` to `n` dates, `x` to 15 numbers of the kind for each, `out` to 11 and `text` to 276 characters.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_field_tles(ctx: &Context, tree: &Growing, teme: i32, kind: i32, n: usize, lines: *const [u8; LINES], dates: *const Epoch, x: *const f64, out: *mut f64, text: *mut u8) {
    #[allow(clippy::too_many_arguments)]
    unsafe fn all<T: Row>(utc: &Utc, growing: &Growing, teme: Frame, n: usize, lines: *const [u8; LINES], dates: *const Epoch, x: *const f64, out: *mut f64, text: *mut u8) {
        let (lines, dates, x) = unsafe { (slice::from_raw_parts(lines, n), slice::from_raw_parts(dates, n), slice::from_raw_parts(x, n * GIVEN * T::SIZE)) };
        let (out, text) = unsafe { (slice::from_raw_parts_mut(out, n * RESULTS * T::SIZE), slice::from_raw_parts_mut(text, n * 2 * LINES)) };
        let tree = field_tree::<T>(growing);
        for (i, (out, text)) in out.chunks_exact_mut(RESULTS * T::SIZE).zip(text.chunks_exact_mut(2 * LINES)).enumerate() {
            let date = dates[i];
            let (mut x, mut r) = (Numbers(&x[i * GIVEN * T::SIZE..][..GIVEN * T::SIZE]), Results(out));
            let (first, second) = std::str::from_utf8(&lines[i]).expect("plain characters").split_at(LINES / 2);
            let given = Tle::parse(first, second, utc).expect("good lines");
            let read = FieldTle::<T>::parse(first, second, utc).expect("good lines");
            r.put(read.mean_motion);
            r.put(read.semi_major_axis());
            let at = FieldEpoch::from(given.epoch).shifted_by(x.next::<T>());
            let [mean_motion, e, i, pa, raan, mean_anomaly, bstar] = x.some();
            let elements = FieldTle { at, mean_motion, e, i, pa, raan, mean_anomaly, bstar }.normalized();
            r.put(elements.semi_major_axis());
            let (one, two) = text.split_at_mut(LINES);
            write(elements.lines(&given, given.revolution, first, utc), one);
            let at = FieldEpoch::from(date).shifted_by(x.next::<T>());
            let place = FieldPlace::new(x.vector(), x.vector());
            let found = FieldOrbit::from_place(Variables::Cartesian, place, at, T::from(crate::tle::MU)).ok().and_then(|orbit| {
                FieldTle::from_osculating(&tree, teme, &FieldPath::Orbit(orbit, teme), T::from(given.bstar)).ok()
            });
            match found {
                Some(tle) => {
                    let turns = tle.revolution(&given);
                    r.all([tle.mean_motion, tle.e, tle.i, tle.pa, tle.raan, tle.mean_anomaly, tle.bstar, T::from(f64::from(turns))]);
                    write(tle.lines(&given, turns, first, utc), two);
                }
                None => { r.nothing::<T>(RESULTS - 3); two.fill(0); }
            }
            r.end();
        }
    }
    let teme = tree.frames[teme as usize];
    unsafe { for_kind!(kind, all(&ctx.earth.utc, tree, teme, n, lines, dates, x, out, text)) }
}

/// Whether two lines of 69 characters, or of as many as said, have the form of two-line elements: 1 or 0, or -1 if one of the sums at the end is wrong.
/// # Safety
/// `text` must point to `first + second` characters.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_tle_format(text: *const u8, first: usize, second: usize) -> i32 {
    let Ok(text) = std::str::from_utf8(unsafe { slice::from_raw_parts(text, first + second) }) else { return 0 };
    let (one, two) = text.split_at(first);
    Tle::is_format_ok(one, two).map_or(-1, i32::from)
}
