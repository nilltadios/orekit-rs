//! Attitude laws in any frame of a tree. They arrive as a list of integers, see [`Reader`].
use super::attitudes::lof;
use super::bodies::center;
use super::errors::{forget, note};
use super::events::Reader;
use super::field_tree::{field_tree, given};
use super::gnss_attitudes::block;
use super::fields::{for_kind, Numbers, Results, Row};
use super::interpolation::Row as State;
use super::tree::Growing;
use crate::attitude::{Aligned, Blending, Direction, Event, FieldSky, Following, Framed, Ground, Look, Mark, Motion, Moving, Relative, Relay, Sky, Switching, Table, Target, TorqueFree, Transition};
use crate::bodies::Ephemeris;
use crate::dsst::{Kind, Term};
use crate::ellipsoid::Ellipsoid;
use crate::gnss::attitude::Steering;
use crate::frames::{on_orbit, Frame, Mover, Tree};
use crate::math::{Convention, Rotation, Vector3};
use crate::coordinates::{FieldAbsolute, FieldPlace};
use crate::orbits::field::FieldOrbit;
use crate::orbits::Orbit;
use crate::orbits::Anomaly;
use crate::errors::Error;
use crate::propagation::field::{Along, Analytical, AtOrigin, Control, Detector, FieldLaw, FieldPath, FieldState, Interval, Measure, Method, Numerical, Step, StepHandler, Whereabouts};
use crate::propagation::{Action, Variables};
use crate::time::{Dated, Epoch, FieldEpoch};
use super::slice;
use std::sync::{Arc, Mutex, PoisonError};

/// What the laws are read with.
pub(super) struct Laws<'r> { tree: &'r mut Tree<'static>, frames: &'r [Frame], ephemeris: Option<&'static Ephemeris>, pub(super) refused: Option<Error>,
    /// Whether that law is inside something of the user, where nobody else can see it.
    hidden: bool }

fn number(c: &mut Reader) -> Option<i32> { i32::try_from(c.int()?).ok() }
fn size(c: &mut Reader) -> Option<usize> { usize::try_from(c.int()?).ok() }
fn rotation(c: &mut Reader) -> Option<Rotation> { Some(Rotation::new(c.double()?, c.double()?, c.double()?, c.double()?)) }
fn motion(c: &mut Reader) -> Option<Motion> { Some(Motion { rotation: rotation(c)?, rate: c.vector()?, acceleration: c.vector()? }) }
fn ellipsoid(c: &mut Reader) -> Option<Ellipsoid> { Some(Ellipsoid { radius: c.double()?, flattening: c.double()? }) }

/// Goes on from a date with constant acceleration (`AbsolutePVCoordinates`).
fn coasting(start: Epoch, [p, v, a]: [Vector3; 3]) -> impl Fn(Epoch) -> [Vector3; 3] + Send + Sync + 'static {
    move |date| {
        let dt = date.since(start);
        [Vector3::combine([1.0, dt, 0.5 * dt * dt], [p, v, a]), Vector3::combine([1.0, dt], [v, a]), a]
    }
}

impl<'r> Laws<'r> {
    pub(super) fn new(growing: &'r mut Growing, ephemeris: Option<&'static Ephemeris>) -> Self { Self { tree: &mut growing.tree, frames: &growing.frames, ephemeris, refused: None, hidden: false } }

    pub(super) fn frame(&self, c: &mut Reader) -> Option<Frame> { self.frames.get(size(c)?).copied() }

    /// 0 a body or barycenter of the ephemeris, 1 something with constant acceleration.
    fn mark(&mut self, c: &mut Reader) -> Option<Mark> {
        Some(match c.int()? {
            0 => Mark::body(self.tree, self.ephemeris?, center(number(c)?)?),
            1 => Mark::moving(Mover { frame: self.frame(c)?, path: coasting(c.date()?, [c.vector()?, c.vector()?, c.vector()?]) }),
            _ => return None,
        })
    }

    /// 0 to 2 towards a point, the centre or the nadir, 3 where an axis of another law looks, 4 and 5 another one of these with yaw compensation or steering.
    fn ground(&mut self, c: &mut Reader) -> Option<Ground> {
        let (kind, inertial) = (c.int()?, self.frame(c)?);
        Some(match kind {
            0..=2 => {
                let body = self.frame(c)?;
                Ground::Looking { inertial, body, target: match kind { 0 => Target::Point(c.vector()?), 1 => Target::Centre(ellipsoid(c)?), _ => Target::Nadir(ellipsoid(c)?) } }
            }
            3 => Ground::Sight { inertial, body: self.frame(c)?, ellipsoid: ellipsoid(c)?, by: Box::new(self.law(c)?), axis: c.vector()? },
            4 => Ground::Compensated { inertial, base: Box::new(self.ground(c)?) },
            5 => Ground::Steered { inertial, base: Box::new(self.ground(c)?), sun: self.mark(c)?, phasing: c.vector()? },
            _ => return None,
        })
    }

    /// A direction by its number in `Direction::ALL`, or -1 for a point on the ground.
    fn look(&mut self, c: &mut Reader) -> Option<Look> {
        Some(match c.int()? { -1 => Look::Point(c.vector()?), i => Look::At(*Direction::ALL.get(usize::try_from(i).ok()?)?) })
    }

    /// The laws in the order of the `match`.
    /// Remembers the first law that Orekit refuses to make, as it makes them in the order in which they are read.
    pub(super) fn law(&mut self, c: &mut Reader) -> Option<Framed> {
        let law = self.any(c)?;
        if self.refused.is_none() { self.refused = law.check(self.tree).err(); }
        Some(law)
    }

    /// The same for a law inside something of the user.
    fn inner(&mut self, c: &mut Reader) -> Option<Framed> {
        let before = self.refused.is_some();
        let law = self.law(c)?;
        self.hidden |= !before && self.refused.is_some();
        Some(law)
    }

    fn any(&mut self, c: &mut Reader) -> Option<Framed> {
        Some(match c.int()? {
            0 => Framed::Along(self.frame(c)?),
            1 => { let frame = self.frame(c)?; Framed::fixed(self.tree, frame, rotation(c)?) }
            2 => Framed::Turning(self.frame(c)?, c.date()?, motion(c)?),
            3 => Framed::Local { inertial: self.frame(c)?, axes: lof(number(c)?, number(c)?)?, offset: rotation(c)? },
            4 => Framed::Spinning { base: Box::new(self.law(c)?), start: c.date()?, axis: c.vector()?, rate: c.double()? },
            5 => self.ground(c)?.into(),
            6 => Framed::Celestial { frame: self.frame(c)?, body: self.mark(c)?, sky: c.vector()?, pointing: c.vector()?, phasing: c.vector()? },
            7 => Framed::Aligned(Box::new(Aligned { inertial: self.frame(c)?, ground: self.frame(c)?, ellipsoid: ellipsoid(c)?, axes: [c.vector()?, c.vector()?],
                looks: [self.look(c)?, self.look(c)?], sun: self.mark(c)? })),
            8 => {
                let table = Table::new(c.list(|c| Some((c.date()?, motion(c)?)))?, size(c)?, size(c)?).ok()?;
                Framed::Table(table, match c.int()? {
                    0 => Relative::To(self.frame(c)?),
                    1 => Relative::ToLocal(self.frame(c)?, lof(number(c)?, number(c)?)?),
                    // something of the user that remembers how often it was asked: it turns a little each time, and may fail at one of them or at a date
                    3 => {
                        let (last, at, base, turned) = (number(c)?, c.date()?, self.inner(c)?, Mutex::new(0));
                        Relative::Own(Arc::new(move |sky, satellite, date, to, offset| {
                            let angle = { let mut turned = turned.lock().unwrap_or_else(PoisonError::into_inner); *turned += 1; if *turned == last || last < 0 && date.since(at).abs() < 1e-9 { return Err(Error::told("the law has no attitude this time")); } 1e-8 * f64::from(*turned) };
                            let turn = Motion::still(Rotation::from_axis_angle(Vector3::PLUS_K, angle, Convention::VectorOperator));
                            Ok(offset.after(turn).after(base.motion(sky, satellite, date, to)?))
                        }))
                    }
                    // the same without a memory, relative to another law
                    _ => {
                        let base = self.inner(c)?;
                        Relative::Own(Arc::new(move |sky, satellite, date, to, offset| Ok(offset.after(base.motion(sky, satellite, date, to)?))))
                    }
                })
            }
            9 => { let n = size(c)?; Framed::joined((0..n).map(|_| Some((c.date()?, self.law(c)?))).collect::<Option<_>>()?) }
            10 => {
                let (frame, start, motion) = (self.frame(c)?, c.date()?, motion(c)?);
                let mut axis = || Some((c.double()?, c.vector()?));
                let free = TorqueFree::new(start, motion, [axis()?, axis()?, axis()?]);
                // the first law that is refused counts
                if self.refused.is_none() { self.refused = free.as_ref().err().cloned(); }
                Framed::Free(frame, free.ok()?)
            }
            11 => Framed::Frozen(Box::new(self.law(c)?)),
            12 => Framed::Modified(Box::new(self.law(c)?)),
            // 13 are laws that follow each other
            14 => Framed::Navigation { inertial: self.frame(c)?, sun: self.mark(c)?, steering: Arc::new(Mutex::new(Steering::new(block(number(c)?, c.double()?, c.double()?)?))) },
            _ => return None,
        })
    }

    /// A law that follows others when something happens: the laws, the first of them, the direction and what happens. All other laws stand alone.
    fn all(&mut self, c: &mut Reader) -> Option<(Framed, Vec<Happening>)> {
        if c.peek()? != 13 { return Some((self.law(c)?, Vec::new())); }
        c.int()?;
        let n = size(c)?;
        let laws = (0..n).map(|_| self.law(c)).collect::<Option<_>>()?;
        let switching = Switching::new(laws, size(c)?, c.flag()?).ok()?;
        let n = size(c)?;
        Some((Framed::Switching(switching), (0..n).map(|_| self.happening(c)).collect::<Option<_>>()?))
    }

    /// The date, the frame of the state, the laws before and after, the accuracy, and for a transition its duration, what it matches at both ends (0 for attitudes of the user, which here
    /// go on from the first end) and another path.
    fn happening(&mut self, c: &mut Reader) -> Option<Happening> {
        let (date, frame, laws, threshold) = (c.date()?, self.frame(c)?, [size(c)?, size(c)?], c.double()?);
        let transition = if c.flag()? {
            let duration = c.double()?;
            let blend = match size(c)? {
                0 => Blending::Own(Arc::new(|sky, _, [(start, a), _], from, date, to| Ok(sky.turned(a, from, to, start)?.shifted(date.since(start))))),
                n => Blending::Conditions(n),
            };
            Some(Transition { duration, blend, path: if c.flag()? { let Mark::Moving(path) = self.mark(c)? else { return None }; Some(path) } else { None } })
        } else { None };
        Some(Happening { date, frame, laws, threshold, transition })
    }
}

struct Happening { date: Epoch, frame: Frame, laws: [usize; 2], threshold: f64, transition: Option<Transition> }

impl Happening {
    /// Tells the law what happens to the satellite, whose attitude is that by the law itself. `at` gives the satellite as it goes on from a state at a date.
    fn tell(&self, law: Framed, sky: &Sky<'_>, satellite: &Moving<'_>, at: &dyn Fn(Epoch) -> Option<Box<Moving<'static>>>) -> Result<Framed, Error> {
        let other = || Error::refused("only laws that follow each other change");
        let [past, future] = self.laws;
        let Some(transition) = &self.transition else {
            let Framed::Switching(mut line) = law else { return Err(other()) };
            line.change(self.date, past, future);
            return Ok(Framed::Switching(line));
        };
        let attitude = (law.date(self.date), law.motion(sky, satellite, self.date, self.frame)?);
        let Framed::Switching(mut line) = law else { return Err(other()) };
        let there = at(self.date).ok_or_else(|| Error::refused("no satellite at the date of a transition"))?;
        line.turn(sky, &*there, &Event { date: self.date, frame: self.frame, attitude, threshold: self.threshold }, past, future, transition)?;
        Ok(Framed::Switching(line))
    }
}

/// What `n` questions to a law give: each asks with `wants` 0 for the attitude with its rates, 1 for its rotation alone, and for laws that look at the ground 2 for
/// what they look at as it moves, 3 for its position alone and 4 for the yaw angle of a compensation, then with the number of a frame. The answers have ten numbers after one that is 0 where there is
/// none; `dated` gets the dates of the attitudes. The satellite is on `orbit` from the date `start` on, or with constant acceleration `coast` if that is not null, in the
/// frame `source`; with neither it is at the origin of the latter. Returns 1 if the law cannot be made, with the text of the error unless that was only
/// understood here, 2 if a question cannot be put.
/// # Safety
/// `code` must point to `len` numbers, `asked`, `dates`, `out` and `dated` to `n` items each.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_framed_attitudes(growing: &mut Growing, ephemeris: Option<&'static Ephemeris>, code: *const i64, len: usize, source: i32, start: &Epoch, orbit: *const State,
        coast: *const [Vector3; 3], n: usize, asked: *const [i32; 2], dates: *const Epoch, out: *mut [f64; 11], dated: *mut Epoch) -> i32 {
    let (asked, dates, out, dated) = unsafe { (slice::from_raw_parts(asked, n), slice::from_raw_parts(dates, n), slice::from_raw_parts_mut(out, n), slice::from_raw_parts_mut(dated, n)) };
    let mut code = Reader::new(unsafe { slice::from_raw_parts(code, len) }, Ellipsoid::WGS84);
    let mut laws = Laws::new(growing, ephemeris);
    let law = laws.all(&mut code);
    let hidden = laws.hidden;
    if let Some(e) = laws.refused {
        // the law as a whole must be refused too
        if !hidden && law.is_some_and(|l| l.0.check(&growing.tree).is_ok()) { growing.fail("a law with a part that is refused"); } else { growing.fail(e); }
        return 1;
    }
    let Some((mut law, happenings)) = law.filter(|_| code.at_end()) else { growing.fail("no such law"); return 1 };
    if let Err(e) = law.check(&growing.tree) { growing.fail(e); return 1; }
    let frame = growing.frames[source as usize];
    let (orbit, coast) = (unsafe { orbit.as_ref() }.map(State::orbit), unsafe { coast.as_ref() });
    let satellite: Box<Moving<'_>> = match (&orbit, coast) {
        (Some(Some(orbit)), _) => Box::new(on_orbit(frame, *orbit, *start)),
        (Some(None), _) => { growing.fail("no such orbit"); return 1 }
        (_, Some(coast)) => Box::new(Mover { frame, path: coasting(*start, *coast) }),
        _ => Box::new(Mover::origin(frame)),
    };
    // a transition begins with a state of its own, whose way can be rounded otherwise
    let at = |date: Epoch| -> Option<Box<Moving<'static>>> {
        Some(match (&orbit, coast) {
            (Some(orbit), _) => Box::new(on_orbit(frame, orbit.as_ref()?.shifted(date.since(*start)).ok()?, date)),
            (_, Some(coast)) => Box::new(Mover { frame, path: coasting(date, coasting(*start, *coast)(date)) }),
            _ => Box::new(Mover::origin(frame)),
        })
    };
    let mut sky = Sky::new(&growing.tree);
    if let Some(ephemeris) = ephemeris { sky = sky.with(ephemeris); }
    for (frame, provider) in given(growing) { sky.give(frame, provider); }
    for happening in &happenings {
        match happening.tell(law, &sky, &satellite, &at) { Ok(next) => law = next, Err(e) => { drop(sky); growing.fail(e); return 1; } }
    }
    forget();
    for (i, (((&[wants, to], &date), out), dated)) in asked.iter().zip(dates).zip(out).zip(dated).enumerate() {
        let to = growing.frames[to as usize];
        let mut put = |numbers: Result<Vec<f64>, Error>| {
            *out = [0.0; 11];
            match numbers { Ok(numbers) => { out[0] = 1.0; out[1..=numbers.len()].copy_from_slice(&numbers); } Err(why) => note(i, why) }
        };
        let vectors = |v: &[Vector3]| v.iter().flat_map(|v| [v.x, v.y, v.z]).collect::<Vec<_>>();
        *dated = law.date(date);
        match (wants, &law) {
            (0, law) => put(law.motion(&sky, &satellite, date, to).map(|m| m.to_array().to_vec())),
            (1, law) => put(law.rotation(&sky, &satellite, date, to).map(|q| vec![q.q0, q.q1, q.q2, q.q3])),
            (2, Framed::Ground(law)) => put(law.target(&sky, &satellite, date, to).map(|s| vectors(&[s.position, s.velocity, s.acceleration]))),
            (4, Framed::Ground(law)) => put(law.yaw(&sky, &satellite, date, to).map(|yaw| vec![yaw])),
            (_, Framed::Ground(law)) => put(law.target_place(&sky, &satellite, date, to).map(|p| vectors(&[p]))),
            _ => return 2,
        }
    }
    0
}

/// Numbers of an answer with derivatives: a quaternion, a rate and an acceleration, or position, velocity and acceleration, or only the first of these, then how far the date of an attitude is
/// from the one that was asked for (s); what is not given is not a number.
const FIELD_ANSWER: usize = 11;

/// What [`orekit_rs_framed_attitudes`] gives, at dates with derivatives and for a satellite that starts at `start` with a `place` with derivatives: on an orbit in the frame `source` (`moves` 1), with
/// constant acceleration (2), or always at the origin of this frame (0). The dates are shifted by numbers with derivatives. Returns 1 if the law cannot be made, 3 if a transition fails.
/// # Safety
/// `code` must point to `len` numbers, `asked` and `dates` to `n` items, `place` to 9 numbers of the kind, `shifts` to one and `out` to 11 for each item. The satellite without derivatives, for the
/// transitions, is that of [`orekit_rs_framed_attitudes`].
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_framed_field_attitudes(growing: &mut Growing, ephemeris: Option<&'static Ephemeris>, kind: i32, code: *const i64, len: usize, source: i32, start: &Epoch, moves: i32,
        mu: f64, place: *const f64, n: usize, asked: *const [i32; 2], dates: *const Epoch, shifts: *const f64, out: *mut f64) -> i32 {
    let mut code = Reader::new(unsafe { slice::from_raw_parts(code, len) }, Ellipsoid::WGS84);
    let mut laws = Laws::new(growing, ephemeris);
    let law = laws.all(&mut code);
    let refused = laws.refused.is_some();
    let Some((law, happenings)) = law.filter(|l| !refused && code.at_end() && l.0.check(&growing.tree).is_ok()) else { growing.fail("no such law"); return 1 };
    #[allow(clippy::too_many_arguments)]
    unsafe fn all<T: Row>(growing: &Growing, ephemeris: Option<&'static Ephemeris>, mut law: Framed, happenings: &[Happening], source: i32, start: Epoch, moves: i32, mu: f64, place: *const f64,
            n: usize, asked: *const [i32; 2], dates: *const Epoch, shifts: *const f64, out: *mut f64) -> i32 {
        let (asked, dates) = unsafe { (slice::from_raw_parts(asked, n), slice::from_raw_parts(dates, n)) };
        let (shifts, out) = unsafe { (slice::from_raw_parts(shifts, n * T::SIZE), slice::from_raw_parts_mut(out, n * FIELD_ANSWER * T::SIZE)) };
        let place: FieldPlace<T> = Numbers(unsafe { slice::from_raw_parts(place, 9 * T::SIZE) }).place();
        let frame = growing.frames[source as usize];
        let path: Box<dyn Whereabouts<T>> = match moves {
            0 => Box::new(AtOrigin(frame)),
            1 => match FieldOrbit::from_place(Variables::Cartesian, FieldPlace::new(place.position, place.velocity), start.into(), T::from(mu)) { Ok(orbit) => Box::new(FieldPath::Orbit(orbit, frame)), Err(_) => return 1 },
            _ => Box::new(FieldPath::Free(FieldAbsolute { frame, stamped: place.at(start.into()) })),
        };
        let [p, v, a] = place.plain();
        let coast = coasting(start, [p, v, a]);
        let at = |date: Epoch| -> Option<Box<Moving<'static>>> {
            Some(match moves {
                0 => Box::new(Mover::origin(frame)),
                1 => Box::new(on_orbit(frame, Orbit::from_motion(Variables::Cartesian, p, v, Vector3::ZERO, mu).ok()?.shifted(date.since(start)).ok()?, date)),
                _ => Box::new(Mover { frame, path: coasting(date, coast(date)) }),
            })
        };
        if !happenings.is_empty() {
            let mut sky = Sky::new(&growing.tree);
            if let Some(ephemeris) = ephemeris { sky = sky.with(ephemeris); }
            for (frame, provider) in given(growing) { sky.give(frame, provider); }
            let Some(satellite) = at(start) else { return 3 };
            for happening in happenings { let Ok(next) = happening.tell(law, &sky, &satellite, &at) else { return 3 }; law = next; }
        }
        let tree = field_tree::<T>(growing);
        let mut sky = FieldSky::new(&growing.tree);
        if let Some(ephemeris) = ephemeris { sky = sky.with(ephemeris); }
        for (frame, provider) in given(growing) { sky.give(frame, provider); }
        for (i, out) in out.chunks_exact_mut(FIELD_ANSWER * T::SIZE).enumerate() {
            let ([wants, to], at) = (asked[i], FieldEpoch::from(dates[i]).shifted_by(T::read(&shifts[i * T::SIZE..])));
            let to = growing.frames[to as usize];
            let mut r = Results(out);
            let missing = match (wants, &law) {
                (0, law) => law.field_attitude(&tree, &sky, &*path, &at, to).map(|a| { let s = a.stamped; r.all(s.turn.rotation.0); r.vector(s.turn.rate); r.vector(s.turn.acceleration); r.put(s.at.since(&at)); 0 }),
                (1, law) => law.field_rotation(&tree, &sky, &*path, &at, to).map(|q| { r.all(q.0); 7 }),
                (2, Framed::Ground(law)) => law.field_target(&tree, &sky, &*path, &at, to).map(|p| { r.vector(p.position); r.vector(p.velocity); r.vector(p.acceleration); 2 }),
                (4, Framed::Ground(law)) => law.field_yaw(&tree, &sky, &*path, &at, to).map(|yaw| { r.put(yaw); 10 }),
                (_, Framed::Ground(law)) => law.field_target_place(&tree, &sky, &*path, &at, to).map(|p| { r.vector(p); 8 }),
                _ => Ok(FIELD_ANSWER),
            };
            r.nothing::<T>(missing.unwrap_or(FIELD_ANSWER));
            r.end();
        }
        0
    }
    unsafe { for_kind!(kind, all(growing, ephemeris, law, &happenings, source, *start, moves, mu, place, n, asked, dates, shifts, out)) }
}

/// An event at which one law gives way to another: the numbers of both; whether it counts where the function increases (1), decreases (2) or either (3); what looks for it: a date (0), a node in GCRF (1) or an apsis (2);
/// what a transition matches at its ends, or 0 if there is none; and what comes after it: nothing (0), the end (1) or a new start (2). Then the length of the transition (s), the accuracy (s), the interval between checks (s),
/// and how long after the start the date is (s).
#[repr(C)]
#[derive(Clone, Copy)]
pub struct Change { laws: [i32; 2], when: i32, what: i32, conditions: i32, then: i32, duration: f64, threshold: f64, interval: f64, after: f64 }

/// Attitudes on propagations with derivatives, one after the other from a `place` (position and velocity) in the frame `source`, by laws that follow each other when something is found. `code` has the laws as a sequence to
/// which nothing has happened. `how` is 0 for two-body motion by formula, for its integration 1 with coordinates and 2 with elements, and 3 for that of mean elements (DSST). Each of `legs` goes to so long after the start (s); of the `m` times asked for in
/// it (s after the start) those that it passes give a row with position, rotation, rate and acceleration, and its end gives one more, unless the leg fails. Returns 1 if the laws cannot be made.
/// # Safety
/// `code` must point to `len` numbers, `changes` to `n`, `place` to 6 of the kind, `legs` to `k`, `times` to `m` for each and `out` to 13 of the kind for each time and each end.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_relayed_attitudes(growing: &mut Growing, ephemeris: Option<&'static Ephemeris>, kind: i32, code: *const i64, len: usize, source: i32, start: &Epoch, mu: f64, how: i32, place: *const f64,
        n: usize, changes: *const Change, k: usize, legs: *const f64, m: usize, times: *const f64, out: *mut f64) -> i32 {
    let mut code = Reader::new(unsafe { slice::from_raw_parts(code, len) }, Ellipsoid::WGS84);
    let mut laws = Laws::new(growing, ephemeris);
    let law = laws.all(&mut code);
    let refused = laws.refused.is_some();
    let Some((Framed::Switching(line), _)) = law.filter(|l| !refused && code.at_end() && l.0.check(&growing.tree).is_ok()) else { growing.fail("no such law"); return 1 };
    #[allow(clippy::too_many_arguments)]
    unsafe fn all<T: Row + Term>(growing: &Growing, ephemeris: Option<&'static Ephemeris>, laws: &[Framed], source: i32, start: Epoch, mu: f64, how: i32, place: *const f64, changes: &[Change], legs: &[f64], m: usize, times: *const f64, out: *mut f64) -> i32 {
        const ROW: usize = 13;
        let out = unsafe { slice::from_raw_parts_mut(out, legs.len() * (m + 1) * ROW * T::SIZE) };
        out.fill(f64::NAN);
        let times = unsafe { slice::from_raw_parts(times, legs.len() * m) };
        let (mut sky, mut plain) = (FieldSky::new(&growing.tree), Sky::new(&growing.tree));
        if let Some(e) = ephemeris { (sky, plain) = (sky.with(e), plain.with(e)); }
        for (frame, provider) in given(growing) { sky.give(frame, provider); }
        for (frame, provider) in given(growing) { plain.give(frame, provider); }
        let relays = changes.iter().map(|&c| Relay {
            detector: Box::new(move || Detector { interval: Interval::Constant(c.interval), threshold: T::from(c.threshold), ..Detector::new(match c.what { 0 => Measure::date(start.shifted(c.after)), 1 => Measure::node(Tree::GCRF), _ => Measure::apside() }) }),
            laws: c.laws.map(|k| k as usize), increasing: c.when & 1 != 0, decreasing: c.when & 2 != 0,
            transition: (c.conditions > 0).then(|| Transition { duration: c.duration, blend: Blending::Conditions(c.conditions as usize), path: None }),
            then: [Action::Continue, Action::Stop, Action::ResetDerivatives][c.then as usize],
        }).collect();
        let Ok(law) = Following::new(laws.to_vec(), 0, relays, sky, plain) else { return 1 };
        let tree = field_tree::<T>(growing);
        let mut x = Numbers(unsafe { slice::from_raw_parts(place, 6 * T::SIZE) });
        let (place, frame) = (FieldPlace::new(x.vector::<T>(), x.vector()), growing.frames[source as usize]);
        let variables = if how >= 2 { Variables::Equinoctial(Anomaly::Mean) } else { Variables::Cartesian };
        let orbit = FieldOrbit::from_place(Variables::Cartesian, place, start.into(), T::from(mu));
        let Ok(orbit) = (if how >= 2 { orbit.and_then(|o| o.convert(variables)) } else { orbit }) else { return 0 };
        let put = |s: &FieldState<T>, row: &mut [f64]| {
            let (mut r, turn) = (Results(row), s.attitude.stamped.turn);
            match s.path.position() { Ok(p) => r.vector(p), Err(_) => r.nothing::<T>(3) }
            r.all(turn.rotation.0); r.vector(turn.rate); r.vector(turn.acceleration);
        };
        let mut follow = |go: &mut dyn FnMut(&FieldEpoch<T>, Along<'_, T>) -> Result<FieldState<T>, Error>| for (i, (&leg, part)) in legs.iter().zip(out.chunks_exact_mut((m + 1) * ROW * T::SIZE)).enumerate() {
            let (rows, end) = part.split_at_mut(m * ROW * T::SIZE);
            let mut seer = Passing { wanted: &times[i * m..][..m], start, put: &put, rows };
            match go(&start.shifted(leg).into(), Along { steps: Some(&mut seer), events: None }) { Ok(s) => put(&s, end), Err(_) => { part.fill(f64::NAN); break } }
        };
        if how == 0 {
            let Ok(mut p) = Analytical::kepler_with(&tree, orbit, frame, law, T::from(mu), T::from(1000.0)) else { return 0 };
            follow(&mut |to, along| p.go(to, along));
        } else {
            let path = FieldPath::Orbit(orbit, frame);
            let Ok(first) = law.attitude(&tree, &path, &start.into(), frame).and_then(|a| FieldState::new(&growing.tree, path, a, T::from(1000.0))) else { return 0 };
            let absolute = if how >= 2 { vec![1e-2, 1e-9, 1e-9, 1e-9, 1e-9, 1e-9, 1e-3] } else { vec![1e-2, 1e-2, 1e-2, 1e-5, 1e-5, 1e-5, 1e-3] };
            let control = Control { min: 0.01, max: 300.0, first: None, absolute, relative: vec![0.0; 7] };
            let mut p = if how == 3 {
                let Ok(p) = Numerical::averaged(&tree, Method::DormandPrince853(control), law, first, Vec::new(), [Kind::Mean; 2]) else { return 0 };
                p
            } else {
                let mut p = Numerical::new(&tree, Method::DormandPrince853(control), law, first);
                p.set_variables(Some(variables));
                p
            };
            follow(&mut |to, along| p.go(to, along));
        }
        0
    }
    let (changes, legs) = unsafe { (slice::from_raw_parts(changes, n), slice::from_raw_parts(legs, k)) };
    unsafe { for_kind!(kind, all(growing, ephemeris, line.laws(), source, *start, mu, how, place, changes, legs, m, times, out)) }
}

/// Writes down the states at some times that a step passes.
struct Passing<'a, T> { wanted: &'a [f64], start: Epoch, put: &'a dyn Fn(&FieldState<T>, &mut [f64]), rows: &'a mut [f64] }

impl<T: Row> StepHandler<T> for Passing<'_, T> {
    fn step(&mut self, step: &dyn Step<T>) -> Result<(), Error> {
        let (a, b) = (step.previous()?.at().date, step.current()?.at().date);
        for (&t, row) in self.wanted.iter().zip(self.rows.chunks_exact_mut(13 * T::SIZE)) {
            let date = self.start.shifted(t);
            if a.min(b) <= date && date <= a.max(b) { (self.put)(&step.at(&date.into())?, row); }
        }
        Ok(())
    }
}
