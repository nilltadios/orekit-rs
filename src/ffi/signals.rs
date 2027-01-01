//! How long signals travel, for the Java side.
use super::field_frames::epoch;
use super::field_tree::field_tree;
use super::fields::{for_kind, Numbers, Results, Row};
use super::errors::{forget, note};
use super::tree::Growing;
use crate::attitude::State;
use crate::coordinates::{FieldAbsolute, FieldPlace, Triple};
use crate::frames::{Frame, FieldTree, Tree};
use crate::math::Vector3;
use crate::orbits::field::FieldOrbit;
use crate::orbits::{Anomaly, Orbit};
use crate::math::scalar::{Derivative1, Derivative2};
use crate::errors::Error;
use crate::propagation::field::{place_by_date, velocity_by_date, AtOrigin, AtRest, FieldPath, Whereabouts};
use crate::propagation::Variables;
use crate::signal::{Close, Digits, FieldPoint, Point, Travel, Warm};
use crate::time::{Epoch, FieldEpoch};
use super::slice;

/// What is asked: 0 the way from the first mover to the point, 1 from the point to it, 2 by the first one from the second, 3 from the second to the point and to the first one. Then whether there are guesses,
/// whether the model starts warm, for each mover what it is (0 a point, 1 a motion with constant acceleration, 2 an orbit) and its frame, and the frame and the set and angle of orbits.
const CHOICES: usize = 10;
/// Plain numbers of each of the two movers: position, velocity and acceleration at the date.
const MOVER: usize = 9;
/// What the date is shifted by, the position, and what the two guesses are shifted by.
const GIVEN: usize = 6;
/// Delays, and the other end if one is asked for: how much later, and where.
const RESULTS: usize = 6;
const MU: f64 = 3.986004415e14;

/// How many choices (0), numbers for a mover (1), given numbers (2) and results (3) there are.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_signal_count(what: i32) -> usize { [CHOICES, MOVER, GIVEN, RESULTS][what as usize] }

/// Something that moves.
struct Moves { what: i32, frame: Frame, state: State, orbit: Result<Orbit, Error>, date: Epoch }

/// The orbit made again from its elements of another kind.
fn given_as(kind: Variables, orbit: &Orbit) -> Result<Orbit, Error> {
    let other = orbit.convert(kind)?;
    let mut values = other.values;
    if let Some(angle) = kind.angle() { values[5] = other.angle_alone(angle)?; }
    Orbit::new(kind, values, MU)
}

impl Moves {
    fn new(what: i32, frame: Frame, x: &[f64; MOVER], [set, angle]: [i32; 2], date: Epoch) -> Self {
        let v = |i: usize| Vector3::new(x[i], x[i + 1], x[i + 2]);
        let state = State { position: v(0), velocity: v(3), acceleration: v(6) };
        let kind = Variables::from_ids(set, angle).unwrap_or(Variables::Keplerian(Anomaly::Mean));
        Self { what, frame, state, orbit: Orbit::from_motion(Variables::Cartesian, v(0), v(3), Vector3::ZERO, MU).and_then(|o| given_as(kind, &o)), date }
    }
    /// An error only where Kepler's equation has no solution: Orekit goes on with a position that is not a number.
    fn position(&self, tree: &Tree, to: Frame, date: Epoch) -> Result<Vector3, Error> {
        let p = match self.what {
            0 => self.state.position,
            1 => { let (dt, s) = (date.since(self.date), &self.state); if dt == 0.0 { s.position } else { Vector3::combine([1.0, dt, 0.5 * dt * dt], [s.position, s.velocity, s.acceleration]) } }
            _ => self.orbit.as_ref().map_err(Error::clone)?.position_after(date.since(self.date))?,
        };
        Ok(if self.frame == to { p } else { tree.position(self.frame, to, date, p) })
    }
    fn field_position<T: Row>(&self, tree: &FieldTree<'_, T>, to: Frame, date: &FieldEpoch<T>) -> Result<Triple<T>, Error> {
        match self.what {
            0 => AtRest { frame: self.frame, position: self.state.position }.position_at(tree, date, to),
            1 => {
                let State { position, velocity, acceleration } = self.state;
                let [position, velocity, acceleration] = [position, velocity, acceleration].map(Triple::fixed);
                // Orekit does not change the frame here
                Ok(FieldAbsolute { frame: self.frame, stamped: FieldPlace { position, velocity, acceleration }.at(self.date.into()) }.position_at(date))
            }
            _ => tree.orbit_position_at(&FieldOrbit::fixed(self.orbit.as_ref().map_err(Error::clone)?, self.date)?, self.frame, date, to),
        }
    }

    fn somewhere<T: Row>(&self, tree: &FieldTree<'_, T>, to: Frame, date: &FieldEpoch<T>) -> Result<Triple<T>, Error> { if self.what == 3 { AtOrigin(self.frame).position_at(tree, date, to) } else { self.field_position(tree, to, date) } }

    fn field_motion<T: Row>(&self, tree: &FieldTree<'_, T>, to: Frame, at: &FieldEpoch<T>) -> Result<(Triple<T>, FieldPlace<T>), Error> {
        let State { position, velocity, acceleration } = self.state;
        let who: Box<dyn Whereabouts<T>> = match self.what {
            0 => Box::new(AtRest { frame: self.frame, position }),
            1 => Box::new(FieldPath::Free(FieldAbsolute { frame: self.frame, stamped: FieldPlace::fixed([position, velocity, acceleration]).at(self.date.into()) })),
            2 => Box::new(FieldPath::Orbit(FieldOrbit::fixed(self.orbit.as_ref().map_err(Error::clone)?, self.date)?, self.frame)),
            _ => Box::new(AtOrigin(self.frame)),
        };
        Ok((who.velocity_at(tree, at, to)?, who.stamped_at(tree, at, to)?.place))
    }

    /// The velocity alone, then position, velocity and acceleration.
    fn motion(&self, tree: &Tree, to: Frame, at: Epoch) -> Result<[Vector3; 4], Error> {
        let State { position: p, velocity: v, acceleration: a } = self.state;
        let zero = Vector3::ZERO;
        let (velocity, place) = match self.what {
            0 => (tree.position_velocity(self.frame, to, at, p, zero).1, [p, zero, zero]),
            1 => {
                let dt = at.since(self.date);
                let place = [Vector3::combine([1.0, dt, 0.5 * dt * dt], [p, v, a]), Vector3::combine([1.0, dt], [v, a]), a];
                (tree.state(self.frame, to, at, place)[1], place)
            }
            2 => {
                // in the centre Orekit divides zero by zero at another date, and looks in vain for the anomaly of an ellipse
                let orbit = self.orbit.as_ref().map_err(Error::clone)?;
                if orbit.variables == Variables::Cartesian && orbit.position == zero && at != self.date { return Err(crate::orbits::smooth::no_change(false)); }
                let now = orbit.shifted(at.since(self.date))?;
                (tree.orbit_velocity_at(orbit, self.date, self.frame, at, to)?, [now.position, now.velocity, now.acceleration()?])
            }
            _ => (tree.transform::<crate::frames::Transform>(self.frame, to, at).position_velocity(zero, zero).1, [zero; 3]),
        };
        let [p, v, a] = tree.state(self.frame, to, at, place);
        Ok([velocity, p, v, a])
    }
}

#[expect(clippy::too_many_arguments)]
fn plain<S: Close>(travel: Travel<S>, tree: &Tree, to: Frame, movers: [Moves; 2], [what, guessed]: [i32; 2], x: &[f64; GIVEN], date: Epoch, r: &mut Results) -> Result<(), Error> {
    let at = date.shifted(x[0]);
    let point = Point { date: at, position: Vector3::new(x[1], x[2], x[3]) };
    let guesses = [x[4], x[5]].map(|s| at.shifted(s));
    let [first, second] = movers.each_ref().map(|m| move |date: Epoch| m.position(tree, to, date));
    let guess = (guessed != 0).then_some(guesses[0]);
    let (delays, end) = match what {
        0 => (travel.from_emitter(first, &point, guess).map(|d| [d, f64::NAN]), guess.and_then(|g| travel.emission(first, &point, Some(g)).ok())),
        1 => (travel.to_receiver(first, &point, guess).map(|d| [d, f64::NAN]), guess.and_then(|g| travel.reception(first, &point, g).ok())),
        2 => (travel.by_relay(first, second, &point, (guessed != 0).then_some(guesses)), None),
        _ => (travel.to_two(first, second, &point, (guessed != 0).then_some(guesses)), None),
    };
    match &delays { Ok(d) => r.all(*d), Err(_) => r.nothing::<f64>(2) }
    match end { Some(p) => { r.put(p.date.since(at)); r.all([p.position.x, p.position.y, p.position.z]); } None => r.nothing::<f64>(4) }
    delays.map(|_| ())
}

#[expect(clippy::too_many_arguments)]
fn field<T: Row, S: Close>(travel: Travel<S>, tree: &FieldTree<'_, T>, to: Frame, movers: [Moves; 2], [what, guessed]: [i32; 2], x: &[f64], date: Epoch, r: &mut Results) -> Result<(), Error> {
    let mut x = Numbers(x);
    let at = FieldEpoch::from(date).shifted_by(x.next::<T>());
    let point = FieldPoint { date: at, position: x.vector::<T>() };
    let guesses = [x.next::<T>(), x.next()].map(|s| at.shifted_by(s));
    let [first, second] = movers.each_ref().map(|m| move |date: &FieldEpoch<T>| m.field_position(tree, to, date));
    let guess = (guessed != 0).then_some(&guesses[0]);
    let nothing = T::from(f64::NAN);
    let (delays, end) = match what {
        0 => (travel.field_from_emitter(first, &point, guess).map(|d| [d, nothing]), guess.and_then(|g| travel.field_emission(first, &point, Some(g)).ok())),
        1 => (travel.field_to_receiver(first, &point, guess).map(|d| [d, nothing]), guess.and_then(|g| travel.field_reception(first, &point, g).ok())),
        2 => (travel.field_by_relay(first, second, &point, (guessed != 0).then_some(guesses)), None),
        _ => (travel.field_to_two(first, second, &point, (guessed != 0).then_some(guesses)), None),
    };
    match &delays { Ok(d) => r.all(*d), Err(_) => r.nothing::<T>(2) }
    match end { Some(p) => { r.put(p.date.since(&at)); r.vector(p.position); } None => r.nothing::<T>(4) }
    delays.map(|_| ())
}

/// `n` signals between things that move in frames of a tree. `kind` is that of the numbers, or -1 for plain ones as Orekit has them without derivatives.
/// # Safety
/// The arrays must have as many items as said, with as many numbers in each as [`orekit_rs_signal_count`] says. Why an item has no delays is noted at its place.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_signals(tree: &Growing, kind: i32, n: usize, choices: *const [i32; CHOICES], dates: *const [i64; 2], movers: *const [[f64; MOVER]; 2], x: *const f64, out: *mut f64) {
    #[allow(clippy::too_many_arguments)]
    unsafe fn all<T: Row>(growing: &Growing, bare: bool, n: usize, choices: *const [i32; CHOICES], dates: *const [i64; 2], movers: *const [[f64; MOVER]; 2], x: *const f64, out: *mut f64) {
        let (given, results) = (GIVEN * T::SIZE, RESULTS * T::SIZE);
        let (choices, dates, movers, x) = unsafe { (slice::from_raw_parts(choices, n), slice::from_raw_parts(dates, n), slice::from_raw_parts(movers, n), slice::from_raw_parts(x, n * given)) };
        let tree = field_tree::<T>(growing);
        for (i, out) in unsafe { slice::from_raw_parts_mut(out, n * results) }.chunks_exact_mut(results).enumerate() {
            let ([what, guessed, warm, a, in_a, b, in_b, to, set, angle], date, x) = (choices[i], epoch(dates[i]), &x[i * given..][..given]);
            let frame = |k: i32| growing.frames[k as usize];
            let two = [(a, in_a), (b, in_b)].map(|(what, k)| (what, frame(k)));
            let two = [0, 1].map(|k| Moves::new(two[k].0, two[k].1, &movers[i][k], [set, angle], date));
            let mut r = Results(out);
            // without an orbit there is nothing that moves
            if let Some(why) = two[..if what < 2 { 1 } else { 2 }].iter().filter(|m| m.what == 2).find_map(|m| m.orbit.as_ref().err()) { note(i, why.clone()); r.nothing::<T>(RESULTS); r.end(); continue; }
            let found = match (bare, warm != 0) {
                (true, false) => plain(Travel(Digits), &growing.tree, frame(to), two, [what, guessed], x.first_chunk().expect("plain numbers"), date, &mut r),
                (true, true) => plain(Travel(Warm(Digits)), &growing.tree, frame(to), two, [what, guessed], x.first_chunk().expect("plain numbers"), date, &mut r),
                (false, false) => field(Travel(Digits), &tree, frame(to), two, [what, guessed], x, date, &mut r),
                (false, true) => field(Travel(Warm(Digits)), &tree, frame(to), two, [what, guessed], x, date, &mut r),
            };
            if let Err(why) = found { note(i, why); }
            r.end();
        }
    }
    forget();
    unsafe { for_kind!(kind.max(0), all(tree, kind < 0, n, choices, dates, movers, x, out)) }
}

/// Numbers for each mover: its velocity and its place, then the same found from positions alone.
const MOTION: usize = 2 * (3 + 9);

/// Where the first mover of each item is at its date shifted by a number, and how fast it moves, in the frame that is asked for: a point at rest (0), a motion with constant acceleration (1), an orbit (2) or the origin of
/// its frame (3). What comes from positions alone is given for the first four kinds of numbers. `kind` is -1 for plain numbers as Orekit has them without derivatives.
/// # Safety
/// As for [`orekit_rs_signals`], with 24 numbers of the kind for each item in `out`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_motions(tree: &Growing, kind: i32, n: usize, choices: *const [i32; CHOICES], dates: *const [i64; 2], movers: *const [[f64; MOVER]; 2], x: *const f64, out: *mut f64) {
    type ByDate<T> = fn(&Growing, &Moves, Frame, &FieldEpoch<T>, &mut Results);
    fn by_date<T: Row>(growing: &Growing, m: &Moves, to: Frame, at: &FieldEpoch<T>, r: &mut Results) where Derivative1<T>: Row, Derivative2<T>: Row {
        let (first, second) = (field_tree(growing), field_tree(growing));
        match velocity_by_date(|at| m.somewhere(&first, to, at), at) { Ok(v) => r.vector(v), Err(_) => r.nothing::<T>(3) }
        match place_by_date(|at| m.somewhere(&second, to, at), at) { Ok(p) => r.place(p.place), Err(_) => r.nothing::<T>(9) }
    }
    #[allow(clippy::too_many_arguments)]
    unsafe fn all<T: Row>(growing: &Growing, by_date: Option<ByDate<T>>, bare: bool, n: usize, choices: *const [i32; CHOICES], dates: *const [i64; 2], movers: *const [[f64; MOVER]; 2], x: *const f64, out: *mut f64) {
        let (choices, dates, movers, x) = unsafe { (slice::from_raw_parts(choices, n), slice::from_raw_parts(dates, n), slice::from_raw_parts(movers, n), slice::from_raw_parts(x, n * GIVEN * T::SIZE)) };
        let tree = field_tree::<T>(growing);
        for (i, out) in unsafe { slice::from_raw_parts_mut(out, n * MOTION * T::SIZE) }.chunks_exact_mut(MOTION * T::SIZE).enumerate() {
            let ([_, _, _, what, frame, _, _, to, set, angle], date) = (choices[i], epoch(dates[i]));
            let to = growing.frames[to as usize];
            let m = Moves::new(what, growing.frames[frame as usize], &movers[i][0], [set, angle], date);
            let mut r = Results(out);
            let shift: T = Numbers(&x[i * GIVEN * T::SIZE..]).next();
            if bare {
                match m.motion(&growing.tree, to, date.shifted(shift.value())) { Ok(v) => for v in v { r.all([v.x, v.y, v.z]); }, Err(why) => { note(i, why); r.nothing::<T>(12) } }
            } else {
                let at = FieldEpoch::from(date).shifted_by(shift);
                match m.field_motion(&tree, to, &at) { Ok((v, place)) => { r.vector(v); r.place(place); } Err(why) => { note(i, why); r.nothing::<T>(12) } }
            }
            let at = FieldEpoch::from(date).shifted_by(shift);
            match by_date { Some(f) => f(growing, &m, to, &at, &mut r), None => r.nothing::<T>(12) }
            r.end();
        }
    }
    forget();
    macro_rules! run { ($t:ty, $f:expr) => { unsafe { all::<$t>(tree, $f, kind < 0, n, choices, dates, movers, x, out) } } }
    match kind {
        -1 => run!(f64, Some(by_date::<f64>)),
        0 => run!(crate::math::plain::Plain, Some(by_date::<crate::math::plain::Plain>)),
        3 => run!(crate::math::gradient::Gradient<6>, Some(by_date::<crate::math::gradient::Gradient<6>>)),
        _ => unsafe { for_kind!(kind, all(tree, None, false, n, choices, dates, movers, x, out)) },
    }
}
