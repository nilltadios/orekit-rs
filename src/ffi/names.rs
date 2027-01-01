//! The frames that messages name for the C interface, and what messages give in them. Frames are the numbers of a tree, see `super::tree`; functions that
//! return one of them, or 0 if all went well, return -1 after an error, whose text the tree keeps.
use super::bodies::{write, SIZE};
use super::ccsds::ellipsoid;
use super::covariance::{representation, Kind};
use super::ephemeris::{copy_text, Kind as EphemerisKind};
use super::interpolation::Row;
use super::tree::{text, Growing};
use super::Context;
use crate::bodies::Ephemeris;
use crate::ccsds::{frame_text, uppercase, Center, File, FrameKind, FrameName, Names};
use crate::covariance::{change_frame, Reference, Representation};
use crate::ephemeris::{Placed, Points, Sources};
use crate::errors::Error;
use crate::frames::{Earth, Frame};
use crate::math::matrix::Matrix6;
use crate::math::Vector3;
use crate::sp3::Sp3;
use crate::time::Epoch;
use super::slice;

const KINDS: [FrameKind; 3] = [FrameKind::Celestial, FrameKind::Orbit, FrameKind::Spacecraft];

/// A text; the empty one stands for nothing.
unsafe fn given<'a>(p: *const u8, n: usize) -> Option<&'a str> { Some(unsafe { text(p, n) }).filter(|t| !t.is_empty()) }

fn named(name: &str) -> FrameName { FrameName::read(name.into(), &KINDS) }

/// Earth orientation data and ephemeris may be null, and must outlive the tree otherwise.
/// # Safety
/// Both must be null or point to what they say.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_names_new(ctx: *const Context, ephemeris: *const Ephemeris) -> *mut Names<'static> {
    let (ctx, ephemeris) = unsafe { (ctx.as_ref(), ephemeris.as_ref()) };
    Box::into_raw(Box::new(Names::new(ctx.map(|c| &c.earth), ephemeris)))
}

/// # Safety
/// `names` must come from `orekit_rs_names_new` and not be used afterwards.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_names_free(names: *mut Names<'static>) { if !names.is_null() { drop(unsafe { Box::from_raw(names) }); } }

/// The frame of a name as in a file, around a center if `around` is not 0. The bits of `allowed` stand for celestial, orbital and spacecraft frames.
/// # Safety
/// `center` and `name` must point to as many bytes as said.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_names_frame(names: &mut Names<'static>, tree: &mut Growing, around: i32, center: *const u8, center_len: usize, name: *const u8, len: usize, allowed: i32) -> i32 {
    let allowed: Vec<FrameKind> = KINDS.into_iter().enumerate().filter(|(i, _)| allowed >> i & 1 != 0).map(|k| k.1).collect();
    let (center, name) = unsafe { (given(center, center_len).map(|c| Center::new(&uppercase(c))), given(name, len).map(|n| FrameName::read(frame_text(n), &allowed))) };
    let frame = if around == 0 { names.frame(&mut tree.tree, name.as_ref()) } else { names.centered(&mut tree.tree, center.as_ref(), name.as_ref()) };
    tree.found(frame)
}

/// The name for messages of a frame (`what` is 0) or of its center (1); returns its length, or -1 if there is none.
/// # Safety
/// `out` must point to `room` bytes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_names_text(names: &Names<'static>, tree: &Growing, frame: i32, what: i32, out: *mut u8, room: usize) -> i64 {
    let frame = tree.frames[frame as usize];
    let found = if what == 0 { names.name_of(&tree.tree, frame) } else { Some(names.center_of(&tree.tree, frame)) };
    found.map_or(-1, |t| unsafe { copy_text(&t, out, room) as i64 })
}

/// The change between two frames given by names over an inertial one, in which `state` is given.
/// # Safety
/// `from` and `to` must point to as many bytes as said.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_names_transform(names: &Names<'static>, tree: &mut Growing, from: *const u8, from_len: usize, to: *const u8, to_len: usize, pivot: i32, date: &Epoch,
    state: &[Vector3; 3], out: &mut [f64; SIZE]) -> i32 {
    let (from, to) = unsafe { (named(text(from, from_len)), named(text(to, to_len))) };
    let pivot = tree.frames[pivot as usize];
    let change = names.transform(&mut tree.tree, [&from, &to], pivot, *date, || *state).map(|t| write(out, t));
    change.map_or_else(|e| tree.refuse(e), |()| 0)
}

/// Of part `i` of a message, the frame of the states (`what` is 0): of a segment of an OPM, OMM or OEM, a trajectory of an OCM or an object of a CDM; or else that of the
/// covariance (1), number `j` in the segment of an OEM; of the attitudes (2), of the manoeuvres of an OCM or the observations of a TDM (3), or of the size (4).
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_names_message(names: &mut Names<'static>, tree: &mut Growing, file: &File, what: i32, i: usize, j: usize) -> i32 {
    let frame = if what == 0 { states(names, tree, file, i) } else {
        let name = match what { 1 => covariance_frame(file, i, j), 2 => outer(file, i), _ => other_frame(file, what, i) };
        names.frame(&mut tree.tree, name.as_ref())
    };
    tree.found(frame)
}

fn states(names: &mut Names<'static>, tree: &mut Growing, file: &File, i: usize) -> Result<Frame, Error> {
    let metadata = match file {
        File::Opm(m) => m.segments.get(i).map(|s| &s.metadata),
        File::Omm(m) => m.segments.get(i).map(|s| &s.metadata),
        File::Ocm(m) => m.trajectories.get(i).map(|h| &h.metadata),
        File::Cdm(m) => m.objects.get(i).map(|o| &o.metadata),
        File::Oem(m) if i < m.metadata.len() => return m.frame(names, &mut tree.tree, i),
        _ => None,
    };
    names.states(&mut tree.tree, metadata.ok_or_else(|| Error::unchecked("no such part"))?)
}

fn covariance_frame(file: &File, i: usize, j: usize) -> Option<FrameName> {
    match file {
        File::Opm(m) => m.segments.get(i)?.covariance_frame().cloned(),
        File::Omm(m) => m.segments.get(i)?.covariance_frame().cloned(),
        File::Oem(m) => m.metadata.get(i)?.covariance_frame(j),
        File::Ocm(m) => m.covariances.get(i)?.metadata.frame("COV_REF_FRAME").cloned(),
        File::Cdm(m) => m.objects.get(i)?.metadata.frame("ALT_COV_REF_FRAME").cloned(),
        _ => None,
    }
}

fn other_frame(file: &File, what: i32, i: usize) -> Option<FrameName> {
    let (block, key) = match (file, what) {
        (File::Ocm(m), 3) => (&m.maneuvers.get(i)?.metadata, "MAN_REF_FRAME"),
        (File::Tdm(m), 3) => (&m.segments.get(i)?.metadata, "REFERENCE_FRAME"),
        // without a name, Orekit has a frame called "null"
        (File::Ocm(m), _) => return Some(m.physical.as_ref()?.frame("OEB_PARENT_FRAME").cloned().unwrap_or_else(|| named("null"))),
        _ => return None,
    };
    block.frame(key).cloned()
}

fn outer(file: &File, i: usize) -> Option<FrameName> {
    match file { File::Aem(m) => m.segments.get(i)?.outer(), File::Apm(m) => m.segments.get(i)?.outer(), File::Acm(m) => m.outer(i), _ => None }.cloned()
}

/// Brings the covariance number `j` of part `i` of an OPM, OMM or OEM from the frame of the message to another one: the frame `to`, or, if that is -1, the local orbital
/// frame of `axes`. The orbit is given in the frame `home` at the date.
/// # Safety
/// `axes` must hold a name.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_names_covariance(names: &Names<'static>, tree: &mut Growing, file: &File, i: usize, j: usize, date: &Epoch, orbit: &Row, home: i32, to: i32, axes: &Kind,
    out: &mut Matrix6) -> i32 {
    let matrix = match file {
        File::Opm(m) => m.segments.get(i).and_then(|s| s.covariance()),
        File::Omm(m) => m.segments.get(i).and_then(|s| s.covariance()),
        File::Oem(m) => m.metadata.get(i).and_then(|m| m.covariances.get(j)).map(|c| c.matrix),
        _ => None,
    };
    let (Some(matrix), Some(name), Some(orbit), Some(to)) = (matrix, covariance_frame(file, i, j), orbit.orbit(), unsafe { reference(tree, to, axes) }) else { return tree.fail("no such covariance") };
    let home = tree.frames[home as usize];
    match names.reference(&mut tree.tree, &name) {
        Err(e) => tree.refuse(e),
        Ok(from) => match change_frame(&tree.tree, &matrix, *date, &orbit, home, from, to) { Some((c, _)) => { *out = c; 0 } None => tree.fail("the covariance cannot be converted") },
    }
}

unsafe fn reference(tree: &Growing, frame: i32, kind: &Kind) -> Option<Reference> {
    Some(match unsafe { representation(kind) }? {
        Representation::Local(axes) => Reference::Local(axes),
        Representation::Inertial(variables) => Reference::Frame(*tree.frames.get(frame as usize)?, variables),
    })
}

/// Brings `n` covariances from one frame, or local orbital frame, to another, each with its date and with its orbit in the frame `home`. Whether they are Cartesian afterwards goes
/// to `cartesian`. Those that cannot be converted become NaN.
/// # Safety
/// `dates`, `orbits` and `covariances` must point to `n` items.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_tree_covariances(tree: &mut Growing, n: usize, dates: *const Epoch, orbits: *const Row, home: i32, from: i32, about: &Kind, to: i32, wanted: &Kind,
    covariances: *mut Matrix6, cartesian: &mut i32) -> i32 {
    let (dates, orbits, all) = unsafe { (slice::from_raw_parts(dates, n), slice::from_raw_parts(orbits, n), slice::from_raw_parts_mut(covariances, n)) };
    let (Some(from), Some(to)) = (unsafe { reference(tree, from, about) }, unsafe { reference(tree, to, wanted) }) else { return tree.fail("unknown frame") };
    let home = tree.frames[home as usize];
    for ((c, orbit), &date) in all.iter_mut().zip(orbits).zip(dates) {
        let changed = orbit.orbit().and_then(|orbit| change_frame(&tree.tree, c, date, &orbit, home, from, to));
        *cartesian = changed.is_none_or(|(_, r)| matches!(r, Reference::Local(_) | Reference::Frame(_, crate::propagation::Variables::Cartesian))) as i32;
        *c = changed.map_or([[f64::NAN; 6]; 6], |c| c.0);
    }
    0
}

/// The orbit of segment `i` of an OPM or OMM, from the elements or, with `cartesian`, from position and velocity. Returns its frame.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_names_orbit(names: &mut Names<'static>, tree: &mut Growing, file: &File, i: usize, cartesian: i32, out: &mut Row) -> i32 {
    let (segments, mu) = match file { File::Opm(m) => (&m.segments, m.mu), File::Omm(m) => (&m.segments, m.mu), _ => return tree.fail("no orbit") };
    let Some(segment) = segments.get(i) else { return tree.fail("no such segment") };
    let frame = segment.orbit(names, &mut tree.tree, cartesian != 0, mu).map(|(orbit, frame)| { *out = Row::of(&orbit); frame });
    tree.found(frame)
}

/// The attitude of a satellite of an AEM, or that of an ACM, at `n` dates in a frame of the tree, or with `part` that of one block or segment, the only one of an APM.
/// `states` gives the motion of the satellite in this frame for each date. `out` gets a quaternion, the angular velocity and the angular acceleration, NaN outside of the data.
/// # Safety
/// `satellite` must point to `len` bytes; `dates`, `states` and `out` to `n` items.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_names_attitudes(names: &Names<'static>, tree: &mut Growing, file: &File, part: i32, satellite: *const u8, len: usize, to: i32, n: usize, dates: *const Epoch,
    states: *const [Vector3; 3], out: *mut [f64; 10]) -> i32 {
    let (dates, states, out) = unsafe { (slice::from_raw_parts(dates, n), slice::from_raw_parts(states, n), slice::from_raw_parts_mut(out, n)) };
    let (part, to) = (usize::try_from(part).ok(), tree.frames[to as usize]);
    let satellite = unsafe { text(satellite, len) };
    for ((o, &date), state) in out.iter_mut().zip(dates).zip(states) {
        let found = match file {
            File::Aem(m) => match part { Some(i) => m.segments.get(i).ok_or_else(|| Error::unchecked("no such segment")), None => m.used(satellite, date) }.and_then(|s| Ok((s.outer(), s.at(date)?))),
            File::Acm(m) => part.map_or_else(|| m.used(date), Ok).and_then(|i| Ok((m.outer(i), m.attitude_of(i, date)?))),
            File::Apm(m) => m.segments.get(part.unwrap_or(0)).ok_or_else(|| Error::unchecked("no such segment")).and_then(|s| Ok((s.outer(), Some(s.motion()?)))),
            _ => Err(Error::refused("no attitudes")),
        };
        *o = match found {
            Err(e) => return tree.refuse(e),
            Ok((Some(outer), Some(motion))) => match names.attitude(&mut tree.tree, outer, motion, to, date, || *state) { Ok(m) => m.to_array(), Err(e) => return tree.refuse(e) },
            Ok(_) => [f64::NAN; 10],
        };
    }
    0
}

/// States of an OEM or OCM in a frame of the tree at `n` dates, see [`give`]: those of a satellite, or, with `alone`, of one segment or trajectory. Radius and flattening are for geodetic coordinates in an OCM, or NaN.
/// # Safety
/// `dates` and `out` must point to `n` items.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_names_states(names: &mut Names<'static>, tree: &mut Growing, file: &File, alone: i32, i: usize, mu: f64, radius: f64, flattening: f64, to: i32, what: i32, n: usize, dates: *const Epoch,
    out: *mut [Vector3; 3]) -> i32 {
    match file {
        File::Oem(oem) => {
            let track = match if alone != 0 { oem.file.only(i) } else { oem.file.track(i) } { Ok(t) => t, Err(e) => return tree.refuse(e) };
            let placed = track.placed(&mut tree.tree, |tree, i| oem.frames(names, tree, i), mu);
            unsafe { give(tree, placed, to, what, n, dates, out) }
        }
        File::Ocm(ocm) => {
            // of a trajectory alone, only that one is there
            let (only, first) = if alone != 0 { (Some(i), i) } else { (None, 0) };
            let orbits = match ocm.orbits(ellipsoid(radius, flattening), only) { Ok(o) => o, Err(e) => return tree.refuse(e) };
            let track = match if alone != 0 { orbits.only(0) } else { orbits.track(0) } { Ok(t) => t, Err(e) => return tree.refuse(e) };
            let placed = track.placed(&mut tree.tree, |tree, i| ocm.frames(names, tree, first + i), mu);
            unsafe { give(tree, placed, to, what, n, dates, out) }
        }
        _ => tree.fail("neither an OEM nor an OCM"),
    }
}

/// What the frames of an ephemeris file are made of.
unsafe fn sources<R>(n: usize, contexts: *const &'static Context, ephemeris: *const Ephemeris, ask: impl FnOnce(Sources<'_, 'static>) -> R) -> R {
    let earths: Vec<&Earth> = unsafe { slice::from_raw_parts(contexts, n) }.iter().map(|c| &c.earth).collect();
    ask(Sources { earths: &earths, ephemeris: unsafe { ephemeris.as_ref() } })
}

/// The frame of a segment of an ephemeris file in a tree, with those of `n` contexts whose conventions it needs; the ephemeris may be null where the Sun is not needed. All must outlive
/// the tree.
/// # Safety
/// `ephemeris` must be null or point to one, and `contexts` to `n` of them.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_ephemeris_file_frame(file: &EphemerisKind, tree: &mut Growing, n: usize, contexts: *const &'static Context, ephemeris: *const Ephemeris, segment: usize) -> i32 {
    let frame = unsafe { sources(n, contexts, ephemeris, |from| file.file().frames(&mut tree.tree, from, segment)) };
    tree.found(frame.map(|f| f[0]))
}

/// States of an ephemeris file in a frame of the tree, as `orekit_rs_names_states`.
/// # Safety
/// As `orekit_rs_ephemeris_file_frame`; `dates` and `out` must point to `count` items.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_ephemeris_file_placed(file: &EphemerisKind, tree: &mut Growing, n: usize, contexts: *const &'static Context, ephemeris: *const Ephemeris, alone: i32, i: usize,
    mu: f64, to: i32, what: i32, count: usize, dates: *const Epoch, out: *mut [Vector3; 3]) -> i32 {
    // the satellite of a CPF is its segment
    let (alone, file) = (alone != 0 || matches!(file, EphemerisKind::Cpf(_)), file.file());
    let track = match if alone { file.only(i) } else { file.track(i) } { Ok(t) => t, Err(e) => return tree.refuse(e) };
    let placed = unsafe { sources(n, contexts, ephemeris, |from| track.placed(&mut tree.tree, |tree, i| file.frames(tree, from, i), mu)) };
    unsafe { give(tree, placed, to, what, count, dates, out) }
}

/// The frame that an SP3 file names, see `orekit_rs_ephemeris_file_frame`.
/// # Safety
/// `contexts` must point to `n` of them, which must outlive the tree.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_sp3_frame(file: &Sp3, tree: &mut Growing, n: usize, contexts: *const &'static Context) -> i32 {
    let frame = unsafe { sources(n, contexts, std::ptr::null(), |from| file.place(&mut tree.tree, from)) };
    tree.found(frame)
}

/// States of a satellite of an SP3 file, given in the frame `from`, as `orekit_rs_names_states`.
/// # Safety
/// `dates` and `out` must point to `n` items.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_sp3_placed(file: &Sp3, tree: &mut Growing, from: i32, satellite: usize, samples: usize, mu: f64, to: i32, what: i32, n: usize, dates: *const Epoch,
    out: *mut [Vector3; 3]) -> i32 {
    let placed = file.placed(&tree.tree, tree.frames[from as usize], satellite, samples, mu);
    unsafe { give(tree, placed, to, what, n, dates, out) }
}

/// Nine numbers for each date, NaN outside of the data: `what` is 0 for position, velocity and acceleration, 1 for the position alone, 2 for the velocity alone, 3 for the orbit in the
/// inertial frame above that of the segment, whatever `to` is.
unsafe fn give<P: Points>(tree: &mut Growing, placed: Result<Placed<P>, Error>, to: i32, what: i32, n: usize, dates: *const Epoch, out: *mut [Vector3; 3]) -> i32 {
    const NOTHING: Vector3 = Vector3::new(f64::NAN, f64::NAN, f64::NAN);
    let (dates, out) = unsafe { (slice::from_raw_parts(dates, n), slice::from_raw_parts_mut(out, n)) };
    let placed = match placed { Ok(p) => p, Err(e) => return tree.refuse(e) };
    let (to, t) = (tree.frames[to as usize], &tree.tree);
    for (o, &date) in out.iter_mut().zip(dates) {
        let found = match what {
            0 => placed.state(t, to, date).map(|s| s.map(|[x, y, z]| Vector3::new(x, y, z))),
            1 => placed.position(t, to, date).map(|p| [p, NOTHING, NOTHING]),
            2 => placed.velocity(t, to, date).map(|v| [NOTHING, v, NOTHING]),
            _ => placed.orbit(t, date).and_then(|(o, _)| Ok([o.position, o.velocity, o.acceleration()?])),
        };
        *o = found.unwrap_or_else(|e| { super::errors::keep(e); [NOTHING; 3] });
    }
    0
}

/// The file in another frame of the tree, from the frame `from` in which it is, for whose name see [`crate::sp3::frame_name`]: `year` is that of the realization of ITRF, 0 for GCRF, 1 for EME2000. Null for
/// an unknown realization. Free it with `orekit_rs_sp3_free`.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_sp3_moved(file: &Sp3, tree: &Growing, from: i32, to: i32, year: i32) -> *mut Sp3 {
    let name = match year {
        0 => "GCRF".into(), 1 => "EME2K".into(),
        year => match crate::frames::ItrfVersion::from_year(year % 100) { Ok(v) => crate::sp3::frame_name(v), Err(_) => return std::ptr::null_mut() },
    };
    Box::into_raw(Box::new(file.in_frame(&tree.tree, tree.frames[from as usize], tree.frames[to as usize], &name)))
}

/// Offset, rate and acceleration of the clock of a satellite at `n` dates, interpolated through some points, not numbers where there is none.
/// # Safety
/// `dates` and `out` must point to `n` items.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_sp3_clocks(file: &Sp3, satellite: usize, points: usize, n: usize, dates: *const Epoch, out: *mut [f64; 3]) {
    let clock = file.clock(satellite, points);
    for (&date, out) in unsafe { slice::from_raw_parts(dates, n).iter().zip(slice::from_raw_parts_mut(out, n)) } {
        *out = clock.as_ref().and_then(|c| c.offset(&date.into()).ok()).map_or([f64::NAN; 3], |o| [o.bias, o.rate, o.acceleration]);
    }
}

/// What the header says, and the name and the text that a file of the NSGF gets, as text between bars.
/// # Safety
/// `name` and `text` must point to as many bytes as said.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_sp3_header(file: Option<&Sp3>, name: *const u8, name_len: usize, text: *const u8, len: usize) -> *mut super::ccsds::Text {
    let mut out = super::crd::Lines::default();
    if let Some(file) = file {
        let h = file.header();
        out.line("header").text(h.version).text(&h.data_used).text(&h.orbit_type).whole(&[h.orbit_type() as i32]).text(&h.agency).whole(&[h.week]).number(&[h.seconds_of_week]).whole(&[h.mjd])
            .number(&[h.day_fraction, file.interval]).whole(&[h.epochs]).date(h.first).text(h.kind).text(&h.time_system).number(&h.bases).text(&file.frame).text(file.has_velocity());
        for c in &h.comments { out.line("comment").text(c); }
        for (i, s) in file.satellites.iter().enumerate() { out.line("satellite").text(&s.id).number(&[file.accuracy(i)]); }
    }
    let [name, text] = [(name, name_len), (text, len)].map(|(p, n)| String::from_utf8_lossy(unsafe { slice::from_raw_parts(p, n) }));
    if let Some((name, text)) = crate::sp3::nsgf_v00(&name, &text) { out.line("filtered").text(name).text(text); }
    Box::into_raw(Box::new(Ok(out.0)))
}
