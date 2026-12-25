//! Trees of frames at dates with derivatives, for the Java side.
use super::field_frames::{epoch, put_change};
use super::fields::{for_kind, Results, Row};
use super::tree::{Growing, Moving};
use crate::coordinates::{FieldPlace, FieldTurn, Triple};
use crate::frames::{FieldKinematicTransform, FieldProvider, FieldStaticTransform, FieldTransform, FieldTree, Frame, FrameError, FullTransform};
use crate::math::scalar::Scalar;
use crate::time::{Epoch, FieldEpoch};
use std::slice;

/// Numbers of a change of frame.
const CHANGE: usize = 19;

/// The counterpart of `Coasting` for plain dates: one change that goes on, or one for each detail.
struct Coasting { from: Epoch, changes: Vec<FullTransform> }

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
    for (what, from, changes) in &growing.moving {
        let frame = match *what { Moving::Frame(frame) => Some(frame), Moving::Orphan(orphan) => growing.tree.frame_of(orphan).ok() };
        if let Some(frame) = frame { tree.give(frame, Coasting { from: *from, changes: changes.clone() }); }
    }
    tree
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
