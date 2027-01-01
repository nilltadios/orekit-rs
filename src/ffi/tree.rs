//! The tree of frames for the C interface. Frames are numbers, 0 for GCRF. A change of frame has [`SIZE`] numbers: quaternion, angular
//! velocity and acceleration, translation, its velocity and its acceleration; what the wanted detail leaves out is zero.
use super::bodies::{center, frame, read, write, FrameOf, SIZE};
use super::interpolation::{Row, NO_ROW};
use super::errors::said;
use super::Context;
use crate::bodies::Ephemeris;
use crate::ccsds::Motion;
use crate::ellipsoid::{Ellipsoid, Geodetic};
use crate::errors::{Error, Orekit};
use crate::frames::{on_elements, on_orbit, Conditions, Conventions, EarthFrame, Frame, FullTransform, Grid, Hanging, Interpolating, Mover, Orphan, Path, Provider, Shifting, StaticTransform, Transform, Tree};
use crate::ground::Tracking;
use crate::lof::Lof;
use crate::math::Vector3;
use crate::propagation::{Places, Seen};
use crate::time::Epoch;
use crate::tle::Sgp4;
use std::fmt::Display;
use super::slice;

/// The data of the frames are borrowed, so they must outlive the tree.
pub struct Growing {
    pub(super) tree: Tree<'static>,
    pub(super) frames: Vec<Frame>,
    orphans: Vec<Orphan>,
    error: String,
    /// What goes on with constant accelerations, from which date, and its changes then.
    pub(super) moving: Vec<(Moving, Epoch, Vec<FullTransform>)>,
}

/// A frame, or what may become one.
pub(super) enum Moving { Frame(Frame), Orphan(Orphan) }

impl Growing {
    fn give(&mut self, frame: Frame) -> i32 {
        let known = self.frames.iter().position(|&f| f == frame);
        known.unwrap_or_else(|| { self.frames.push(frame); self.frames.len() - 1 }) as i32
    }
    pub(super) fn answer(&mut self, result: Result<Frame, impl Display>) -> i32 {
        match result { Ok(frame) => self.give(frame), Err(e) => self.fail(e) }
    }
    /// The same with an error that is kept as well.
    pub(super) fn found(&mut self, result: Result<Frame, Error>) -> i32 {
        match result { Ok(frame) => self.give(frame), Err(e) => self.refuse(e) }
    }
    pub(super) fn fail(&mut self, e: impl Display) -> i32 { self.error = e.to_string(); -1 }
    pub(super) fn refuse(&mut self, e: Error) -> i32 { let text = said(e); self.fail(text) }
    pub(super) fn done(&mut self, result: Result<(), impl Display>) -> i32 { result.map_or_else(|e| self.fail(e), |()| 0) }
}

/// Changes of frame that go on with constant accelerations from a date, one for each detail.
struct Coasting { from: Epoch, changes: [FullTransform; 3] }

impl Provider for Coasting {
    fn full(&self, _: &Tree<'_>, date: Epoch) -> FullTransform { self.changes[0].shifted(date.since(self.from)) }
    fn kinematic(&self, _: &Tree<'_>, date: Epoch) -> Transform { self.changes[1].shifted(date.since(self.from)).into() }
    fn fixed(&self, _: &Tree<'_>, date: Epoch) -> StaticTransform { self.changes[2].shifted(date.since(self.from)).into() }
}

pub(super) unsafe fn text<'a>(p: *const u8, n: usize) -> &'a str { std::str::from_utf8(unsafe { slice::from_raw_parts(p, n) }).unwrap_or("?") }

/// Where states are propagated: in which frame of a tree, and which others matter there.
pub struct Place<'a> { tree: &'a Growing, places: Places<'a>, from_earth: Option<f64> }

impl<'a> Place<'a> {
    pub(super) fn seen(&self) -> Seen<'_> { Seen::among(&self.tree.tree, self.places) }
    pub(super) fn parts(&self) -> (&'a Tree<'a>, Places<'a>) { (&self.tree.tree, self.places) }
    pub(super) fn from_earth(&self) -> Option<f64> { self.from_earth }
    pub(super) fn frame(&self, i: i64) -> Option<Frame> { self.tree.frames.get(usize::try_from(i).ok()?).copied() }
}

/// Makes a place for propagations from frames of a tree: that of the states, that in which attitude laws are given, and the one that is fixed to the
/// central body, or -1 for the Earth with the data of the context. `ephemeris` may be null. `from_earth` is the gravitational coefficient of the Earth if it attracts
/// the satellites without being the central body, and not positive otherwise.
/// # Safety
/// The tree and the ephemeris must outlive the place, and no frames may be added while it is used.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_place_new(tree: *mut Growing, ephemeris: Option<&'static Ephemeris>, frame: i32, laws: i32, ground: i32, from_earth: f64) -> *mut Place<'static> {
    let growing = unsafe { &mut *tree };
    let [frame, laws] = [frame, laws].map(|i| growing.frames[i as usize]);
    let places = Places::new(&mut growing.tree, frame, ephemeris).with_laws(laws);
    let places = match usize::try_from(ground) { Ok(i) => places.around(growing.frames[i]), Err(_) => places };
    Box::into_raw(Box::new(Place { tree: unsafe { &*tree }, places, from_earth: (from_earth > 0.0).then_some(from_earth) }))
}

/// # Safety
/// `place` must come from `orekit_rs_place_new` and not be used afterwards.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_place_free(place: *mut Place) { if !place.is_null() { drop(unsafe { Box::from_raw(place) }); } }

/// A tree with GCRF only, with the leap seconds of a context.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_tree_new(ctx: &Context) -> *mut Growing {
    Box::into_raw(Box::new(Growing { tree: Tree::new(&ctx.earth.utc), frames: vec![Tree::GCRF], orphans: Vec::new(), error: String::new(), moving: Vec::new() }))
}

/// # Safety
/// `tree` must come from `orekit_rs_tree_new` and not be used afterwards.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_tree_free(tree: *mut Growing) { if !tree.is_null() { drop(unsafe { Box::from_raw(tree) }); } }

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

/// What [`hanging`] goes on from, if it moves.
unsafe fn coasting(from: *const Epoch, changes: i32, numbers: *const [f64; SIZE]) -> Option<(Epoch, Vec<FullTransform>)> {
    unsafe { from.as_ref().map(|&from| (from, slice::from_raw_parts(numbers, changes as usize).iter().map(read).collect())) }
}

/// Hangs a frame below another one, see [`hanging`].
/// # Safety
/// `name` must point to `len` bytes, `from` to nothing or a date, and `numbers` to `changes` changes of frame.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_tree_hang(tree: &mut Growing, parent: i32, name: *const u8, len: usize, inertial: i32, from: *const Epoch, changes: i32, numbers: *const [f64; SIZE]) -> i32 {
    let frame = tree.tree.hang(tree.frames[parent as usize], unsafe { hanging(from, changes, numbers) }, unsafe { text(name, len) }, inertial != 0);
    tree.moving.extend(unsafe { coasting(from, changes, numbers) }.map(|(from, changes)| (Moving::Frame(frame), from, changes)));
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
    if result.is_ok() { tree.moving.extend(unsafe { coasting(from, changes, numbers) }.map(|(from, changes)| (Moving::Orphan(child), from, changes))); }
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

/// A frame at a station on an ellipsoid; `place` is latitude, longitude and altitude.
/// # Safety
/// `name` must point to `len` bytes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_tree_station(tree: &mut Growing, parent: i32, shape: &Ellipsoid, place: &[f64; 3], name: *const u8, len: usize) -> i32 {
    let frame = tree.tree.standing(tree.frames[parent as usize], *shape, Geodetic::normalized(place[0], place[1], place[2]), unsafe { text(name, len) });
    tree.give(frame)
}

/// Azimuth, elevation, distance and its rate of states given in some frame, seen from a station at `n` dates.
/// # Safety
/// `epochs` must point to `n` dates, `states` to `n` positions and velocities and `out` to `n` results.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_tree_looks(tree: &Growing, station: i32, from: i32, n: usize, epochs: *const Epoch, states: *const [Vector3; 2], out: *mut [f64; 4]) {
    let (e, s, o) = unsafe { (slice::from_raw_parts(epochs, n), slice::from_raw_parts(states, n), slice::from_raw_parts_mut(out, n)) };
    let ([station, from], tree) = ([station, from].map(|i| tree.frames[i as usize]), &tree.tree);
    for ((&date, &[p, v]), o) in e.iter().zip(s).zip(o) {
        let Tracking { azimuth, elevation, range } = tree.tracking(station, from, date, p);
        *o = [azimuth, elevation, range, tree.range_rate(station, from, date, p, v)];
    }
}

/// What first orbits need of `n` observations: the direction to the satellite in the frame `to`, by angles in the frame `of` (azimuth and elevation if `at_station` is not 0, otherwise right ascension and declination), and
/// the position, velocity and acceleration of the origin of the frame `observer`, first the position on its own.
/// # Safety
/// `epochs` must point to `n` dates, `angles` to `n` pairs and `out` to `n` times five vectors.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_tree_sights(tree: &Growing, of: i32, observer: i32, to: i32, at_station: i32, n: usize, epochs: *const Epoch, angles: *const [f64; 2], out: *mut [Vector3; 5]) {
    let (e, a, o) = unsafe { (slice::from_raw_parts(epochs, n), slice::from_raw_parts(angles, n), slice::from_raw_parts_mut(out, n)) };
    let ([of, observer, to], tree) = ([of, observer, to].map(|i| tree.frames[i as usize]), &tree.tree);
    for ((&date, &angles), o) in e.iter().zip(a).zip(o) {
        let [p, v, a] = tree.state(observer, to, date, [Vector3::ZERO; 3]);
        *o = [tree.line_of_sight(of, to, date, angles, at_station != 0), tree.position(observer, to, date, Vector3::ZERO), p, v, a];
    }
}

/// A frame at something that moves in the frame `source`: the satellite of `tle`, one on an orbit that starts at `date`, or else the origin of `source`.
/// `what` is 0 for the local orbital frame with these axes, 1 for one with the axes of the parent. 2 is a frame with the origin of the
/// parent and the axes of `source`. Returns -1 for something unknown.
/// # Safety
/// `axes` and `name` must point to `axes_len` and `len` bytes; `tle` must outlive the tree.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_tree_mover(tree: &mut Growing, parent: i32, what: i32, axes: *const u8, axes_len: usize, source: i32, orbit: *const Row, tle: *const Vec<Sgp4>,
        date: &Epoch, name: *const u8, len: usize, inertial: i32) -> i32 {
    let ([parent, source], name, inertial) = ([parent, source].map(|i| tree.frames[i as usize]), unsafe { text(name, len) }, inertial != 0);
    let Growing { tree: t, .. } = tree;
    let axes = Lof::from_name(unsafe { text(axes, axes_len) });
    fn hang(tree: &mut Tree<'static>, parent: Frame, axes: Option<Lof>, inertial: Option<bool>, mover: Mover<impl Path + Send + Sync + 'static>, name: &str) -> Option<Frame> {
        Some(match inertial { None => tree.orbital(parent, axes?, mover, name), Some(inertial) => tree.centered(parent, mover, name, inertial) })
    }
    let centered = (what != 0).then_some(inertial);
    let frame = match (unsafe { orbit.as_ref() }, unsafe { tle.as_ref() }) {
        _ if what == 2 => Some(t.turned(parent, source, name, inertial)),
        (Some(row), _) => row.orbit().and_then(|orbit| hang(t, parent, axes, centered, on_orbit(source, orbit, *date), name)),
        (_, Some(tles)) => hang(t, parent, axes, centered, on_elements(source, tles[0].clone()), name),
        _ => hang(t, parent, axes, centered, Mover::origin(source), name),
    };
    frame.map_or(-1, |f| tree.give(f))
}

/// A frame that hangs as another one does, through interpolation if `points` is not 0, and continued from fewer dates if `shifting` is not 0; for `conditions` and
/// `grid` see `orekit_rs_interpolated_transforms`. Returns -1 if this cannot be done.
/// # Safety
/// `name` must point to `len` bytes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_tree_like(tree: &mut Growing, parent: i32, of: i32, shifting: i32, points: usize, conditions: &[i32; 2], grid: &[f64; 4], name: *const u8, len: usize, inertial: i32) -> i32 {
    let [parent, of] = [parent, of].map(|i| tree.frames[i as usize]);
    let hanging = if points == 0 { Hanging::by(of) } else {
        let ([step, series, span, gap], [translation, rotation]) = (*grid, conditions.map(|c| c.max(0) as usize));
        let Some(between) = Interpolating::new(points, Conditions { translation, rotation }, Grid { step, series: series as usize, span, gap }) else { return -1 };
        if shifting != 0 { Hanging::shifted(of, Shifting::new(between)) } else { Hanging::interpolated(of, between) }
    };
    let frame = tree.tree.hang(parent, hanging, unsafe { text(name, len) }, inertial != 0);
    tree.give(frame)
}

/// A frame at a Lagrange point with its motion. Returns -1 for other frames.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_tree_lagrange(tree: &mut Growing, ephemeris: &'static Ephemeris, of: &FrameOf) -> i32 {
    let frame = frame(ephemeris, *of).and_then(|f| tree.tree.lagrange(ephemeris, f));
    frame.map_or(-1, |f| tree.give(f))
}

/// The center of mass of two bodies. Returns -1 for unknown ones.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_tree_barycenter(tree: &mut Growing, ephemeris: &'static Ephemeris, primary: i32, secondary: i32) -> i32 {
    let (Some(primary), Some(secondary)) = (center(primary), center(secondary)) else { return -1 };
    let frame = tree.tree.barycenter(ephemeris, primary, secondary);
    tree.give(frame)
}

/// Brings `n` things from one frame to another. `what` is 0 for positions, 1 for these with velocities, 2 with accelerations too, 3 for attitudes: a quaternion, the
/// angular velocity and the angular acceleration.
/// # Safety
/// `epochs` must point to `n` dates, `given` and `out` to `n` times ten doubles.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_tree_states(tree: &Growing, what: i32, from: i32, to: i32, n: usize, epochs: *const Epoch, given: *const [f64; 10], out: *mut [f64; 10]) {
    let (e, g, o) = unsafe { (slice::from_raw_parts(epochs, n), slice::from_raw_parts(given, n), slice::from_raw_parts_mut(out, n)) };
    let ([from, to], tree) = ([from, to].map(|i| tree.frames[i as usize]), &tree.tree);
    for ((&date, g), o) in e.iter().zip(g).zip(o) {
        let [p, v, a] = [0, 3, 6].map(|i| Vector3::new(g[i], g[i + 1], g[i + 2]));
        let mut put = |vectors: &[Vector3]| for (o, v) in o.chunks_exact_mut(3).zip(vectors) { o.copy_from_slice(&[v.x, v.y, v.z]); };
        match what {
            0 => put(&[tree.position(from, to, date, p)]),
            1 => { let (p, v) = tree.position_velocity(from, to, date, p, v); put(&[p, v]) }
            2 => put(&tree.state(from, to, date, [p, v, a])),
            _ => *o = tree.attitude(Motion::from_slice(g), from, to, date).to_array(),
        }
    }
}

/// Brings an orbit from one frame to another. Returns -1 after an error.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_tree_orbit(tree: &mut Growing, from: i32, to: i32, date: &Epoch, row: &Row, out: &mut Row) -> i32 {
    *out = NO_ROW;
    let [from, to] = [from, to].map(|i| tree.frames[i as usize]);
    let result = row.orbit().ok_or_else(|| Error::from(Orekit::UndefinedOrbit)).and_then(|orbit| tree.tree.orbit(&orbit, from, to, *date)).map(|orbit| *out = Row::of(&orbit));
    tree.done(result)
}
