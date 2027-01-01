//! Covariances of orbits in the frames of a tree.
use super::covariance::{representation, Kind};
use super::errors::{forget, note};
use super::interpolation::{between, orbits as read, Row, Use, NO_ROW};
use super::tree::Growing;
use crate::collision::Plane;
use crate::errors::Error;
use crate::covariance::{change_frame, change_type, follow_in, shifted, AlongField, AnyLocal, Dated, Encounter, LocalFrame, Propagated, Reference, Representation, Side, Tabulated};
use crate::frames::Frame;
use crate::lof::Lof;
use crate::magnetic::Field;
use crate::math::matrix::Matrix6;
use crate::math::Vector3;
use crate::orbits::Anomaly;
use crate::propagation::Variables;
use crate::time::Epoch;
use super::slice;

/// What a covariance is about. If `other` is 0 that is `kind`, in the frame number `frame` of a tree if it is no local orbital frame. 1 and 2 stand for the frames of an encounter
/// with an object at `state`, by the planes of Orekit's `DefaultEncounterLOF` and `ValsecchiEncounterFrame`, and 3 to 8 for the frame along the magnetic field `field`
/// with the sides of [`Side`], for positions in the frame `inertial` and with the Earth's frame `ground`.
#[repr(C)]
pub struct About { kind: Kind, frame: i32, other: i32, state: [Vector3; 2], field: *const Field, inertial: i32, ground: i32 }

pub(super) enum Held<'a> { Frame(Frame, Variables), Type(Lof), Encounter(Encounter), Along(AlongField<'a>) }

impl About {
    /// `None` for unknown numbers or names.
    /// # Safety
    /// The name must have the length that is given, and `field` point to a field if it is needed.
    pub(super) unsafe fn hold(&self, tree: &Growing) -> Option<Held<'_>> {
        const SIDES: [Side; 6] = [Side::Position, Side::Velocity, Side::Momentum, Side::Center, Side::Backward, Side::Down];
        let frame = |i: i32| tree.frames.get(usize::try_from(i).ok()?).copied();
        Some(match self.other {
            0 => match unsafe { representation(&self.kind) }? {
                Representation::Inertial(variables) => Held::Frame(frame(self.frame)?, variables),
                Representation::Local(axes) => Held::Type(axes),
            },
            1 | 2 => Held::Encounter(Encounter { plane: if self.other == 1 { Plane::Default } else { Plane::Valsecchi }, other: self.state }),
            i => {
                let side = *SIDES.get(usize::try_from(i).ok()?.checked_sub(3)?)?;
                Held::Along(AlongField { field: unsafe { self.field.as_ref() }?, side, inertial: frame(self.inertial)?, ground: frame(self.ground)? })
            }
        })
    }
}

impl Held<'_> {
    pub(super) fn reference(&self) -> Reference<AnyLocal<'_>> {
        let other = |frame| Reference::Local(AnyLocal::Other(frame));
        match self {
            Self::Frame(frame, variables) => Reference::Frame(*frame, *variables),
            Self::Type(axes) => Reference::Local(AnyLocal::Type(*axes)),
            Self::Encounter(frame) => other(frame as &dyn LocalFrame),
            Self::Along(frame) => other(frame),
        }
    }
}

/// The numbers of [`Variables::from_ids`], or -1 twice in a local orbital frame.
fn ids<L>(tree: &Growing, about: &Reference<L>) -> [i32; 3] {
    let Reference::Frame(frame, variables) = about else { return [-1; 3] };
    let set = match variables { Variables::Cartesian => 0, Variables::Keplerian(_) => 1, Variables::Circular(_) => 2, Variables::Equinoctial(_) => 3 };
    [set, variables.angle().map_or(0, |kind| match kind { Anomaly::Mean => 0, Anomaly::Eccentric => 1, Anomaly::True => 2 }), tree.frames.iter().position(|f| f == frame).map_or(-2, |i| i as i32)]
}

/// Brings `n` covariances about `from`, each with its date and with its orbit in the frame `home`, to the frame of `to` if `what` is 0, to the variables of `to` if it is 1, or if it
/// is 2 to the date `dt` seconds later. Local orbital frames other than those of a name are the same only if `from` and `to` are one pointer. What the results are about goes to
/// `about`: the variables, the kind of angle and the frame, or -1 in a local orbital frame. Those that Orekit refuses become NaN, and their errors are noted. Returns -1 for unknown numbers or names.
/// # Safety
/// `dates`, `orbits`, `covariances` and `about` must point to `n` items, `from` and `to` to what they say.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_orbit_covariances(tree: &Growing, n: usize, dates: *const Epoch, orbits: *const Row, home: i32, what: i32, dt: f64, from: *const About, to: *const About,
    covariances: *mut Matrix6, about: *mut [i32; 3]) -> i32 {
    let (dates, orbits) = unsafe { (slice::from_raw_parts(dates, n), slice::from_raw_parts(orbits, n)) };
    let (all, abouts) = unsafe { (slice::from_raw_parts_mut(covariances, n), slice::from_raw_parts_mut(about, n)) };
    let (Some(given), Some(wanted), Some(&home)) = (unsafe { (*from).hold(tree) }, unsafe { (*to).hold(tree) }, tree.frames.get(home as usize)) else { return -1 };
    let before = given.reference();
    let after = if std::ptr::eq(from, to) { before } else { wanted.reference() };
    forget();
    for (i, (((c, row), &date), about)) in all.iter_mut().zip(orbits).zip(dates).zip(abouts).enumerate() {
        let changed = row.made().and_then(|orbit| match what {
            0 => change_frame(&tree.tree, c, date, &orbit, home, before, after),
            1 => {
                let Reference::Frame(_, variables) = after else { return Err(Error::refused("variables of a local orbital frame")) };
                let result = match before { Reference::Frame(frame, _) => Reference::Frame(frame, variables), local => local };
                Ok((change_type(&tree.tree, c, &orbit, before, variables)?, result))
            }
            _ => Ok((shifted(&tree.tree, c, date, &orbit, home, before, dt)?, before)),
        });
        (*c, *about) = changed.map_err(|e| note(i, e)).map_or(([[f64::NAN; 6]; 6], [-2; 3]), |(c, r)| (c, ids(tree, &r)));
    }
    0
}

/// The covariance `first` about `about` at the start of a propagation, whose first orbit is `start`, at `n` later or earlier dates, with the orbits there and the state transition matrices from the start,
/// which are about the variables `set` and `angle`. All orbits are given in the frame `frame`. Results as from [`orekit_rs_orbit_covariances`].
/// # Safety
/// `dates`, `orbits`, `transitions`, `out` and `kinds` must point to `n` items, `about` to what it says.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_propagated_covariances(tree: &Growing, frame: i32, date: &Epoch, start: &Row, set: i32, angle: i32, about: &About, first: &Matrix6, n: usize, dates: *const Epoch,
    orbits: *const Row, transitions: *const Matrix6, out: *mut Matrix6, kinds: *mut [i32; 3]) -> i32 {
    let (dates, orbits, transitions) = unsafe { (slice::from_raw_parts(dates, n), slice::from_raw_parts(orbits, n), slice::from_raw_parts(transitions, n)) };
    let (out, kinds) = unsafe { (slice::from_raw_parts_mut(out, n), slice::from_raw_parts_mut(kinds, n)) };
    let (Some(given), Some(variables), Some(&frame)) = (unsafe { about.hold(tree) }, Variables::from_ids(set, angle), tree.frames.get(frame as usize)) else { return -1 };
    let start = start.made().and_then(|orbit| Propagated::new(&tree.tree, first, given.reference(), *date, &orbit, frame, variables));
    forget();
    for (i, ((((row, transition), &date), out), kind)) in orbits.iter().zip(transitions).zip(dates).zip(out).zip(kinds).enumerate() {
        let found = start.as_ref().map_err(Error::clone).and_then(|start| start.at(&tree.tree, transition, date, &row.made()?)).map_err(|e| note(i, e));
        (*out, *kind) = found.map_or(([[f64::NAN; 6]; 6], [-2; 3]), |(c, r)| (c, ids(tree, &r)));
    }
    0
}

/// Interpolates between `n` orbits in the frame `frame` and covariances about `from`, at `m` dates. The orbits there are given in the frame `orbits_in` and the covariances about `to`; for `step`, `nodes` and
/// `orbit` see `orekit_rs_interpolate_covariances`. Returns -1 for unknown numbers or names, and orbits that Orekit refuses.
/// # Safety
/// `dates`, `rows` and `covariances` must point to `n` items, `at`, `orbits_out`, `out` and `kinds` to `m`, `from` and `to` to what they say.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_between_covariances(tree: &Growing, n: usize, dates: *const Epoch, rows: *const Row, frame: i32, covariances: *const Matrix6, from: &About, orbits_in: i32, to: &About,
    step: i32, nodes: &Use, orbit: &Use, m: usize, at: *const Epoch, orbits_out: *mut Row, out: *mut Matrix6, kinds: *mut [i32; 3]) -> i32 {
    let (Some(interpolator), Some(from), Some(to), Some(orbits)) = (between(step, nodes, orbit), unsafe { from.hold(tree) }, unsafe { to.hold(tree) }, unsafe { read(rows, n) }) else { return -1 };
    let [frame, orbits_in] = [frame, orbits_in].map(|i| tree.frames[i as usize]);
    let (dates, covariances, at) = unsafe { (slice::from_raw_parts(dates, n), slice::from_raw_parts(covariances, n), slice::from_raw_parts(at, m)) };
    let given = Tabulated { dates, orbits: &orbits, frame, covariances, about: from.reference() };
    forget();
    for (i, &date) in at.iter().enumerate() {
        let found = interpolator.at_in(&tree.tree, &given, date, orbits_in, to.reference()).map_err(|e| note(i, e));
        let (row, c, kind) = found.map_or((NO_ROW, [[f64::NAN; 6]; 6], [-2; 3]), |(o, c, r)| (Row::of(&o), c, ids(tree, &r)));
        unsafe { orbits_out.add(i).write(row); out.add(i).write(c); kinds.add(i).write(kind); }
    }
    0
}

/// Moves the covariance at the first of `n` orbits, each in its frame, to the others, one after the other, with two-body motion, as `orekit_rs_map_covariances`. Returns how many are known, the others not being
/// numbers, or -1 for bad arguments.
/// # Safety
/// All pointers must hold `n` values, `about` what it says; the first covariance is given.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_follow_covariances(tree: &Growing, n: usize, dates: *const Epoch, rows: *const Row, frames: *const i32, about: &About, covariances: *mut Matrix6, kinds: *mut [i32; 3]) -> i64 {
    let (Some(about), Some(orbits)) = (unsafe { about.hold(tree) }, unsafe { read(rows, n) }) else { return -1 };
    if n == 0 { return 0; }
    let (dates, frames) = unsafe { (slice::from_raw_parts(dates, n), slice::from_raw_parts(frames, n)) };
    let (all, kinds) = unsafe { (slice::from_raw_parts_mut(covariances, n), slice::from_raw_parts_mut(kinds, n)) };
    let orbits: Vec<_> = orbits.iter().zip(dates).zip(frames).map(|((orbit, &date), &i)| Dated { date, frame: tree.frames[i as usize], orbit }).collect();
    let about = about.reference();
    all[1..].fill([[f64::NAN; 6]; 6]);
    kinds.fill([-2; 3]);
    kinds[0] = ids(tree, &about);
    let (first, mut known) = (all[0], 1);
    forget();
    let done = follow_in(&tree.tree, &first, about, &orbits, |c, about| {
        (all[known], kinds[known]) = (c, ids(tree, &about));
        known += 1;
    });
    if let Err(e) = done { note(known, e); }
    known as i64
}
