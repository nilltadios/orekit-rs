//! The tree of frames for the C interface. Frames are numbers, 0 for GCRF. A change of frame has [`SIZE`] numbers: quaternion, angular
//! velocity and acceleration, translation, its velocity and its acceleration; what the wanted detail leaves out is zero.
use super::bodies::{frame, read, write, FrameOf, SIZE};
use super::Context;
use crate::bodies::Ephemeris;
use crate::ccsds::Motion;
use crate::frames::{Conventions, EarthFrame, Frame, FrameError, FullTransform, Hanging, Orphan, Provider, StaticTransform, Transform, Tree};
use crate::math::Vector3;
use crate::time::Epoch;
use std::slice;

/// The data of the frames are borrowed, so they must outlive the tree.
pub struct Growing { tree: Tree<'static>, frames: Vec<Frame>, orphans: Vec<Orphan>, error: String }

impl Growing {
    fn give(&mut self, frame: Frame) -> i32 {
        let known = self.frames.iter().position(|&f| f == frame);
        known.unwrap_or_else(|| { self.frames.push(frame); self.frames.len() - 1 }) as i32
    }
    fn answer(&mut self, result: Result<Frame, FrameError>) -> i32 {
        match result { Ok(frame) => self.give(frame), Err(e) => self.fail(e) }
    }
    fn fail(&mut self, e: FrameError) -> i32 { self.error = e.to_string(); -1 }
    fn done(&mut self, result: Result<(), FrameError>) -> i32 { result.map_or_else(|e| self.fail(e), |()| 0) }
}

/// Changes of frame that go on with constant accelerations from a date, one for each detail.
struct Coasting { from: Epoch, changes: [FullTransform; 3] }

impl Provider for Coasting {
    fn full(&self, _: &Tree<'_>, date: Epoch) -> FullTransform { self.changes[0].shifted(date.since(self.from)) }
    fn kinematic(&self, _: &Tree<'_>, date: Epoch) -> Transform { self.changes[1].shifted(date.since(self.from)).into() }
    fn fixed(&self, _: &Tree<'_>, date: Epoch) -> StaticTransform { self.changes[2].shifted(date.since(self.from)).into() }
}

unsafe fn text<'a>(p: *const u8, n: usize) -> &'a str { std::str::from_utf8(unsafe { slice::from_raw_parts(p, n) }).unwrap_or("?") }

/// A tree with GCRF only, with the leap seconds of a context.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_tree_new(ctx: &Context) -> *mut Growing {
    Box::into_raw(Box::new(Growing { tree: Tree::new(&ctx.earth.utc), frames: vec![Tree::GCRF], orphans: Vec::new(), error: String::new() }))
}

/// # Safety
/// `tree` must come from `orekit_rs_tree_new` and not be used afterwards.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_tree_free(tree: *mut Growing) { drop(unsafe { Box::from_raw(tree) }); }

/// A frame of the Earth with the data of a context, by the number of [`EarthFrame::from_id`]. Returns -1 for an unknown one.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_tree_earth(tree: &mut Growing, ctx: &'static Context, frame: i32) -> i32 {
    let Some(frame) = EarthFrame::from_id(frame) else { return -1 };
    let frame = tree.tree.earth(&ctx.earth, frame);
    tree.give(frame)
}

/// The same without corrections, for an edition of the conventions; TEME if there is none.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_tree_uncorrected(tree: &mut Growing, year: i32, frame: i32) -> i32 {
    let frame = match Conventions::from_year(year) {
        None => tree.tree.teme(),
        Some(conventions) => { let Some(frame) = EarthFrame::from_id(frame) else { return -1 }; tree.tree.uncorrected(conventions, frame) }
    };
    tree.give(frame)
}

/// A frame of a body, see [`FrameOf`]. Returns -1 for an unknown one.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_tree_body(tree: &mut Growing, ephemeris: &'static Ephemeris, of: &FrameOf) -> i32 {
    let Some(frame) = frame(ephemeris, *of) else { return -1 };
    let frame = tree.tree.body(ephemeris, frame);
    tree.give(frame)
}

/// How a frame hangs: by one change that stays the same, by one that goes on from a date with constant accelerations (`changes` is 1), or by three of
/// these, one for each detail beginning with the fullest.
unsafe fn hanging(from: *const Epoch, changes: i32, numbers: *const [f64; SIZE]) -> Hanging<'static> {
    let numbers = unsafe { slice::from_raw_parts(numbers, changes as usize) };
    let first = read(&numbers[0]);
    match (unsafe { from.as_ref() }, numbers) {
        (None, _) => first.into(),
        (Some(&from), [_, kinematic, fixed]) => Hanging::by(Coasting { from, changes: [first, read(kinematic), read(fixed)] }),
        (Some(&from), _) => Hanging::by(move |date: Epoch| first.shifted(date.since(from))),
    }
}

/// Hangs a frame below another one, see [`hanging`].
/// # Safety
/// `name` must point to `len` bytes, `from` to nothing or a date, and `numbers` to `changes` changes of frame.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_tree_hang(tree: &mut Growing, parent: i32, name: *const u8, len: usize, inertial: i32, from: *const Epoch, changes: i32, numbers: *const [f64; SIZE]) -> i32 {
    let frame = tree.tree.hang(tree.frames[parent as usize], unsafe { hanging(from, changes, numbers) }, unsafe { text(name, len) }, inertial != 0);
    tree.give(frame)
}

/// Replaces the transform of a frame, so that at a date the change between two others is the given one. Returns -1 after an error.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_tree_update(tree: &mut Growing, frame: i32, from: i32, to: i32, change: &[f64; SIZE], date: &Epoch) -> i32 {
    let [frame, from, to] = [frame, from, to].map(|i| tree.frames[i as usize]);
    let result = tree.tree.update(frame, from, to, read(change), *date);
    tree.done(result)
}

/// A frame that stays where another one is at a date.
/// # Safety
/// `name` must point to `len` bytes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_tree_frozen(tree: &mut Growing, frame: i32, reference: i32, date: &Epoch, name: *const u8, len: usize) -> i32 {
    let [frame, reference] = [frame, reference].map(|i| tree.frames[i as usize]);
    let frame = tree.tree.frozen(frame, reference, *date, unsafe { text(name, len) });
    tree.give(frame)
}

/// Gives a frame a peer, or none for -1, and returns the one it has then.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_tree_peer(tree: &mut Growing, frame: i32, peer: i32, most: usize) -> i32 {
    let frame = tree.frames[frame as usize];
    tree.tree.set_peer(frame, usize::try_from(peer).ok().map(|i| (tree.frames[i], most)));
    tree.tree.peer(frame).map_or(-1, |p| tree.give(p))
}

/// Makes a frame that hangs nowhere yet; such frames have numbers of their own.
/// # Safety
/// `name` must point to `len` bytes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_tree_orphan(tree: &mut Growing, name: *const u8, len: usize) -> i32 {
    let orphan = tree.tree.orphan(unsafe { text(name, len) });
    tree.orphans.push(orphan);
    tree.orphans.len() as i32 - 1
}

/// Hangs an orphan below another one or, if `attach` is not zero, below a frame. Returns -1 after an error.
/// # Safety
/// See [`hanging`].
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_tree_adopt(tree: &mut Growing, parent: i32, attach: i32, child: i32, inertial: i32, from: *const Epoch, changes: i32, numbers: *const [f64; SIZE]) -> i32 {
    let (child, parent, inertial, hanging) = (tree.orphans[child as usize], parent as usize, inertial != 0, unsafe { hanging(from, changes, numbers) });
    let result = if attach != 0 { tree.tree.attach(child, tree.frames[parent], hanging, inertial) } else { tree.tree.adopt(tree.orphans[parent], child, hanging, inertial) };
    tree.done(result)
}

/// The frame that an orphan became, or -1 after an error.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_tree_frame_of(tree: &mut Growing, orphan: i32) -> i32 { let frame = tree.tree.frame_of(tree.orphans[orphan as usize]); tree.answer(frame) }

/// The parent of a frame, or -1; whether it is inertial goes to the first of `about`, its depth to the second and the length of its name to the third.
/// # Safety
/// `name` must point to `room` bytes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_tree_about(tree: &mut Growing, frame: i32, about: &mut [i32; 3], name: *mut u8, room: usize) -> i32 {
    let frame = tree.frames[frame as usize];
    let len = unsafe { super::ephemeris::copy_text(tree.tree.name(frame), name, room) };
    *about = [tree.tree.is_inertial(frame) as i32, tree.tree.depth(frame) as i32, len as i32];
    let parent = tree.tree.parent(frame);
    parent.map_or(-1, |p| tree.give(p))
}

/// The frame some levels above, or -1 after an error.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_tree_ancestor(tree: &mut Growing, frame: i32, levels: usize) -> i32 { let up = tree.tree.ancestor(tree.frames[frame as usize], levels); tree.answer(up) }

/// The nearest frame above two others, or one of them, and in the second number whether the first is below the second.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_tree_common(tree: &mut Growing, a: i32, b: i32, below: &mut i32) -> i32 {
    let [a, b] = [a, b].map(|i| tree.frames[i as usize]);
    *below = tree.tree.is_below(a, b) as i32;
    let common = tree.tree.common(a, b);
    tree.give(common)
}

/// The text of the last error; returns its length.
/// # Safety
/// `out` must point to `room` bytes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_tree_error(tree: &Growing, out: *mut u8, room: usize) -> usize { unsafe { super::ephemeris::copy_text(&tree.error, out, room) } }

/// Changes of frame at `n` dates: `detail` is 0 for positions only, 1 with velocities, 2 with accelerations too.
/// # Safety
/// `epochs` must point to `n` dates and `out` to `n` changes of frame.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_tree_transforms(tree: &Growing, detail: i32, from: i32, to: i32, n: usize, epochs: *const Epoch, out: *mut [f64; SIZE]) {
    let (e, o) = unsafe { (slice::from_raw_parts(epochs, n), slice::from_raw_parts_mut(out, n)) };
    let ([from, to], tree) = ([from, to].map(|i| tree.frames[i as usize]), &tree.tree);
    for (&date, o) in e.iter().zip(o) { write(o, at_detail(tree, detail, from, to, date)); }
}

fn at_detail(tree: &Tree<'_>, detail: i32, from: Frame, to: Frame, date: Epoch) -> FullTransform {
    match detail {
        0 => tree.transform::<StaticTransform>(from, to, date).into(),
        1 => {
            let t: Transform = tree.transform(from, to, date);
            FullTransform { translation: t.translation, velocity: t.velocity, acceleration: Vector3::ZERO, turn: Motion::uniform(t.spin.rotation, t.spin.rate) }
        }
        _ => tree.transform(from, to, date),
    }
}
