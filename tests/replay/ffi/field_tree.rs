//! Trees of frames at dates with derivatives, for the Java side.
use super::field_frames::{epoch, put_change};
use super::fields::{for_kind, Numbers, Results, Row};
use super::tree::{Growing, Moving};
use super::Context;
use super::bodies::{center, frame, FrameOf};
use crate::bodies::Ephemeris;
use crate::coordinates::{FieldPlace, FieldTurn, Triple};
use crate::frames::{FieldKinematicTransform, FieldProvider, FieldStaticTransform, FieldTransform, FieldTree, Frame, FrameError, FullTransform};
use crate::math::field_roots::{solve, surround};
use crate::math::roots::Accuracy;
use crate::math::scalar::Scalar;
use crate::propagation::field::{ShortSeries, Whereabouts};
use crate::time::{Epoch, FieldEpoch};
use super::slice;

/// Numbers of a change of frame.
const CHANGE: usize = 19;

/// The counterpart of `Coasting` for plain dates: one change that goes on, or one for each detail.
pub(super) struct Coasting { from: Epoch, changes: Vec<FullTransform> }

impl Coasting {
    fn at<T: Scalar>(&self, detail: usize, date: &FieldEpoch<T>) -> FieldTransform<T> {
        FieldTransform::fixed(self.changes.get(detail).unwrap_or(&self.changes[0])).shifted_by(date.since_epoch(self.from))
    }
}

impl<T: Scalar> FieldProvider<T> for Coasting {
    fn full(&self, _: &FieldTree<'_, T>, date: &FieldEpoch<T>) -> Result<FieldTransform<T>, FrameError> { Ok(self.at(0, date)) }
    fn kinematic(&self, _: &FieldTree<'_, T>, date: &FieldEpoch<T>) -> Result<FieldKinematicTransform<T>, FrameError> { Ok(self.at(1, date).kinematic()) }
    fn fixed(&self, _: &FieldTree<'_, T>, date: &FieldEpoch<T>) -> Result<FieldStaticTransform<T>, FrameError> { Ok(self.at(2, date).at_rest()) }
}

/// The tree for one kind of numbers, where the frames of the user know what they do.
pub(super) fn field_tree<T: Scalar>(growing: &Growing) -> FieldTree<'_, T> {
    let mut tree = FieldTree::new(&growing.tree);
    for (frame, provider) in given(growing) { tree.give(frame, provider); }
    tree
}

/// The frames of the user that move, and how.
pub(super) fn given(growing: &Growing) -> impl Iterator<Item = (Frame, Coasting)> {
    growing.moving.iter().filter_map(|(what, from, changes)| {
        let frame = match *what { Moving::Frame(frame) => frame, Moving::Orphan(orphan) => growing.tree.frame_of(orphan).ok()? };
        Some((frame, Coasting { from: *from, changes: changes.clone() }))
    })
}

fn one<T: Scalar>(tree: &FieldTree<'_, T>, what: i32, from: Frame, to: Frame, date: &FieldEpoch<T>) -> Result<FieldTransform<T>, FrameError> {
    let at_rest = |t: FieldStaticTransform<T>| FieldTransform { place: FieldPlace::new(t.translation, Triple::ZERO), turn: FieldTurn::still(t.rotation) };
    let kinematic = |t: FieldKinematicTransform<T>| FieldTransform { place: FieldPlace::new(t.translation, t.velocity), turn: FieldTurn::uniform(t.rotation, t.rate) };
    match what {
        0 => tree.transform(from, to, date).map(at_rest),
        1 => tree.transform(from, to, date).map(kinematic),
        2 => tree.transform(from, to, date),
        3 => tree.step(to, date).map(at_rest),
        4 => tree.step(to, date).map(kinematic),
        _ => tree.step(to, date),
    }
}

/// `n` changes of frame, one after the other with one memory. Each is asked for by what it is (0 for positions only, 1 with velocities, 2 with accelerations too, and 3
/// more for the step to the second frame from the one above it) and the numbers of two frames. The dates have what they are shifted by. Where there is an error, the
/// numbers are none.
/// # Safety
/// `asked`, `dates` and `shifts` must point to `n` items, `out` to 19 numbers for each.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_field_tree_changes(tree: &Growing, kind: i32, n: usize, asked: *const [i32; 3], dates: *const [i64; 2], shifts: *const f64, out: *mut f64) {
    unsafe fn all<T: Row>(growing: &Growing, n: usize, asked: *const [i32; 3], dates: *const [i64; 2], shifts: *const f64, out: *mut f64) {
        let (asked, dates, shifts) = unsafe { (slice::from_raw_parts(asked, n), slice::from_raw_parts(dates, n), slice::from_raw_parts(shifts, n * T::SIZE)) };
        let tree = field_tree::<T>(growing);
        for (((&[what, from, to], &date), shift), out) in asked.iter().zip(dates).zip(shifts.chunks_exact(T::SIZE)).zip(unsafe { slice::from_raw_parts_mut(out, n * CHANGE * T::SIZE) }.chunks_exact_mut(CHANGE * T::SIZE)) {
            let date = FieldEpoch::from(epoch(date)).shifted_by(T::read(shift));
            let mut r = Results(out);
            match one(&tree, what, growing.frames[from as usize], growing.frames[to as usize], &date) { Ok(t) => put_change(&mut r, t), Err(_) => r.nothing::<T>(CHANGE) }
            r.end();
        }
    }
    unsafe { for_kind!(kind, all(tree, n, asked, dates, shifts, out)) }
}

/// Numbers for a body: its position, its velocity, and both with its acceleration, each as Orekit gives it alone.
const PLACE: usize = 15;

/// Numbers of a change of frame (0) and of a body (1).
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_field_tree_count(what: i32) -> usize { [CHANGE, PLACE].get(what as usize).copied().unwrap_or(0) }

/// Places of bodies in the frames of others at dates with derivatives, for `n` dates; none where the ephemeris ends. Returns -1 for something unknown.
/// # Safety
/// `centers` and `frames` must point to `n` items, `dates` and `shifts` as for [`orekit_rs_field_tree_changes`], `out` to 15 numbers for each.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_field_body_places(ephemeris: &Ephemeris, kind: i32, n: usize, centers: *const i32, frames: *const FrameOf, dates: *const [i64; 2], shifts: *const f64, out: *mut f64) -> i32 {
    unsafe fn all<T: Row>(e: &Ephemeris, n: usize, asked: &[(crate::bodies::Center, crate::bodies::BodyFrame)], dates: *const [i64; 2], shifts: *const f64, out: *mut f64) {
        let (dates, shifts) = unsafe { (slice::from_raw_parts(dates, n), slice::from_raw_parts(shifts, n * T::SIZE)) };
        for (((&(center, frame), &date), shift), out) in asked.iter().zip(dates).zip(shifts.chunks_exact(T::SIZE)).zip(unsafe { slice::from_raw_parts_mut(out, n * PLACE * T::SIZE) }.chunks_exact_mut(PLACE * T::SIZE)) {
            let date = FieldEpoch::from(epoch(date)).shifted_by(T::read(shift));
            let mut r = Results(out);
            match (e.field_position_in(center, frame, &date), e.field_velocity_in(center, frame, &date), e.field_state_in(center, frame, &date)) {
                (Some(p), Some(v), Some(s)) => for u in [p, v, s.position, s.velocity, s.acceleration] { for c in u.0 { r.put(c); } },
                _ => r.nothing::<T>(PLACE)
            }
            r.end();
        }
    }
    let (centers, frames) = unsafe { (slice::from_raw_parts(centers, n), slice::from_raw_parts(frames, n)) };
    let Some(asked) = centers.iter().zip(frames).map(|(&c, &f)| Some((center(c)?, frame(ephemeris, f)?))).collect::<Option<Vec<_>>>() else { return -1 };
    unsafe { for_kind!(kind, all(ephemeris, n, &asked, dates, shifts, out)) }
    0
}

/// The Sun or the Moon (0) by a short series at `n` dates: the position in a frame of the tree, and the position, velocity and acceleration in another one. `frames` has that of EME2000 and these two.
/// # Safety
/// `suns` must point to `n` items, `dates` and `shifts` as for [`orekit_rs_field_tree_changes`], `out` to 12 numbers for each.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_field_short_series(ctx: &Context, growing: &Growing, kind: i32, n: usize, suns: *const i32, frames: &[i32; 3], dates: *const [i64; 2], shifts: *const f64, out: *mut f64) {
    #[allow(clippy::too_many_arguments)]
    unsafe fn all<T: Row>(ctx: &Context, growing: &Growing, n: usize, suns: *const i32, frames: &[i32; 3], dates: *const [i64; 2], shifts: *const f64, out: *mut f64) {
        let (suns, dates, shifts) = unsafe { (slice::from_raw_parts(suns, n), slice::from_raw_parts(dates, n), slice::from_raw_parts(shifts, n * T::SIZE)) };
        let (tree, [eme2000, to, other]) = (field_tree::<T>(growing), frames.map(|f| growing.frames[f as usize]));
        for (((&sun, &date), shift), out) in suns.iter().zip(dates).zip(shifts.chunks_exact(T::SIZE)).zip(unsafe { slice::from_raw_parts_mut(out, n * 12 * T::SIZE) }.chunks_exact_mut(12 * T::SIZE)) {
            let date = FieldEpoch::from(epoch(date)).shifted_by(T::read(shift));
            let series = ShortSeries { sun: sun != 0, utc: &ctx.earth.utc, eme2000 };
            let mut r = Results(out);
            match (series.position_at(&tree, &date, to), series.stamped_at(&tree, &date, other)) { (Ok(p), Ok(s)) => { r.vector(p); r.place(s.place); } _ => r.nothing::<T>(12) }
            r.end();
        }
    }
    unsafe { for_kind!(kind, all(ctx, growing, n, suns, frames, dates, shifts, out)) }
}

/// Four coefficients, start, two limits, step and growth of the steps; the ends of the interval, the root between the limits and the one in that interval.
const SEARCH: [usize; 2] = [9, 4];

/// How many numbers are taken (`what` 0) and given (1) for each item by [`orekit_rs_field_searches`].
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_field_search_count(what: i32) -> usize { SEARCH.get(what as usize).copied().unwrap_or(0) }

/// Zeros of `n` functions: polynomials of third order (`shape` 0), their third powers (1), or what levels off far from the zero (2). `accuracy` has the absolute and the
/// relative one and that of the function, `limits` the shape and the most steps.
/// # Safety
/// The arrays must have `n` items, with as many numbers in each as [`orekit_rs_field_search_count`] says.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_field_searches(kind: i32, n: usize, x: *const f64, accuracy: *const [f64; 3], limits: *const [i32; 2], out: *mut f64) {
    unsafe fn all<T: Row>(n: usize, x: *const f64, accuracy: *const [f64; 3], limits: *const [i32; 2], out: *mut f64) {
        let [given, results] = SEARCH.map(|size| size * T::SIZE);
        let (x, accuracy, limits) = unsafe { (slice::from_raw_parts(x, n * given), slice::from_raw_parts(accuracy, n), slice::from_raw_parts(limits, n)) };
        for (i, out) in unsafe { slice::from_raw_parts_mut(out, n * results) }.chunks_exact_mut(results).enumerate() {
            let [c0, c1, c2, c3, start, lower, upper, step, growth]: [T; 9] = Numbers(&x[i * given..][..given]).some();
            let ([absolute, relative, value], [shape, most]) = (accuracy[i], limits[i]);
            let f = |x: T| {
                let y = ((c3 * x + c2) * x + c1) * x + c0;
                match shape { 0 => y, 1 => y * y * y, _ => y / (y * y + 1.0) }
            };
            let root = |ends| solve(f, ends, Accuracy { absolute, relative, value }, most as u32);
            let around = surround(f, start, [lower, upper], [step, growth], most as u32);
            let mut r = Results(out);
            match around { Some(ends) => r.all(ends), None => r.nothing::<T>(2) }
            for found in [root([lower, upper]), around.and_then(root)] { match found { Some(x) => r.put(x), None => r.nothing::<T>(1) } }
            r.end();
        }
    }
    unsafe { for_kind!(kind, all(n, x, accuracy, limits, out)) }
}
