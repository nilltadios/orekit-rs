//! How long signals travel, for the Java side.
use super::field_frames::epoch;
use super::field_tree::field_tree;
use super::fields::{for_kind, Numbers, Results, Row};
use super::tree::Growing;
use crate::attitude::State;
use crate::coordinates::{FieldAbsolute, FieldPlace};
use crate::frames::{on_orbit, Frame, FieldTree, Tree};
use crate::math::Vector3;
use crate::orbits::field::FieldOrbit;
use crate::orbits::{Anomaly, Orbit};
use crate::propagation::Variables;
use crate::signal::{Close, Digits, FieldPoint, Point, Travel, Warm};
use crate::time::{Epoch, FieldEpoch};
use std::slice;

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
struct Moves { what: i32, frame: Frame, state: State, orbit: Option<Orbit>, date: Epoch }

/// The orbit made again from its elements of another kind.
fn given_as(kind: Variables, orbit: &Orbit) -> Option<Orbit> {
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
    fn position(&self, tree: &Tree, to: Frame, date: Epoch) -> Option<Vector3> {
        let p = match self.what {
            0 => self.state.position,
            1 => { let (dt, s) = (date.since(self.date), &self.state); if dt == 0.0 { s.position } else { Vector3::combine([1.0, dt, 0.5 * dt * dt], [s.position, s.velocity, s.acceleration]) } }
            _ => crate::frames::Path::position(&on_orbit(self.frame, self.orbit?, self.date).path, date),
        };
        Some(if self.frame == to { p } else { tree.position(self.frame, to, date, p) }).filter(|p| !p.x.is_nan())
    }
    fn field_position<T: Row>(&self, tree: &FieldTree<'_, T>, to: Frame, date: &FieldEpoch<T>) -> Option<crate::coordinates::Triple<T>> {
        match self.what {
            0 if self.frame == to => Some(crate::coordinates::Triple::fixed(self.state.position)),
            0 => Some(tree.transform::<crate::frames::FieldStaticTransform<T>>(self.frame, to, date).ok()?.position_fixed(self.state.position)),
            1 => {
                let State { position, velocity, acceleration } = self.state;
                let [position, velocity, acceleration] = [position, velocity, acceleration].map(crate::coordinates::Triple::fixed);
                // Orekit does not change the frame here
                Some(FieldAbsolute { frame: self.frame, stamped: FieldPlace { position, velocity, acceleration }.at(self.date.into()) }.position_at(date))
            }
            _ => tree.orbit_position_at(&FieldOrbit::fixed(&self.orbit?, self.date.into())?, self.frame, date, to).ok(),
        }
    }
}

fn plain<S: Close>(travel: Travel<S>, tree: &Tree, to: Frame, movers: [Moves; 2], [what, guessed]: [i32; 2], x: &[f64; GIVEN], date: Epoch, r: &mut Results) {
    let at = date.shifted(x[0]);
    let point = Point { date: at, position: Vector3::new(x[1], x[2], x[3]) };
    let guesses = [x[4], x[5]].map(|s| at.shifted(s));
    let [first, second] = movers.each_ref().map(|m| move |date: Epoch| m.position(tree, to, date));
    let guess = (guessed != 0).then_some(guesses[0]);
    let (delays, end) = match what {
        0 => (travel.from_emitter(first, &point, guess).map(|d| [d, f64::NAN]), guess.and_then(|g| travel.emission(first, &point, Some(g)))),
        1 => (travel.to_receiver(first, &point, guess).map(|d| [d, f64::NAN]), guess.and_then(|g| travel.reception(first, &point, g))),
        2 => (travel.by_relay(first, second, &point, (guessed != 0).then_some(guesses)), None),
        _ => (travel.to_two(first, second, &point, (guessed != 0).then_some(guesses)), None),
    };
    match delays { Some(d) => r.all(d), None => r.nothing::<f64>(2) }
    match end { Some(p) => { r.put(p.date.since(at)); r.all([p.position.x, p.position.y, p.position.z]); } None => r.nothing::<f64>(4) }
}

fn field<T: Row, S: Close>(travel: Travel<S>, tree: &FieldTree<'_, T>, to: Frame, movers: [Moves; 2], [what, guessed]: [i32; 2], x: &[f64], date: Epoch, r: &mut Results) {
    let mut x = Numbers(x);
    let at = FieldEpoch::from(date).shifted_by(x.next::<T>());
    let point = FieldPoint { date: at, position: x.vector::<T>() };
    let guesses = [x.next::<T>(), x.next()].map(|s| at.shifted_by(s));
    let [first, second] = movers.each_ref().map(|m| move |date: &FieldEpoch<T>| m.field_position(tree, to, date));
    let guess = (guessed != 0).then_some(&guesses[0]);
    let nothing = T::from(f64::NAN);
    let (delays, end) = match what {
        0 => (travel.field_from_emitter(first, &point, guess).map(|d| [d, nothing]), guess.and_then(|g| travel.field_emission(first, &point, Some(g)))),
        1 => (travel.field_to_receiver(first, &point, guess).map(|d| [d, nothing]), guess.and_then(|g| travel.field_reception(first, &point, g))),
        2 => (travel.field_by_relay(first, second, &point, (guessed != 0).then_some(guesses)), None),
        _ => (travel.field_to_two(first, second, &point, (guessed != 0).then_some(guesses)), None),
    };
    match delays { Some(d) => r.all(d), None => r.nothing::<T>(2) }
    match end { Some(p) => { r.put(p.date.since(&at)); r.vector(p.position); } None => r.nothing::<T>(4) }
}

/// `n` signals between things that move in frames of a tree. `kind` is that of the numbers, or -1 for plain ones as Orekit has them without derivatives.
/// # Safety
/// The arrays must have as many items as said, with as many numbers in each as [`orekit_rs_signal_count`] says.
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
            if two[..if what < 2 { 1 } else { 2 }].iter().any(|m| m.what == 2 && m.orbit.is_none()) { r.nothing::<T>(RESULTS); r.end(); continue; }
            match (bare, warm != 0) {
                (true, false) => plain(Travel(Digits), &growing.tree, frame(to), two, [what, guessed], x.first_chunk().expect("plain numbers"), date, &mut r),
                (true, true) => plain(Travel(Warm(Digits)), &growing.tree, frame(to), two, [what, guessed], x.first_chunk().expect("plain numbers"), date, &mut r),
                (false, false) => field(Travel(Digits), &tree, frame(to), two, [what, guessed], x, date, &mut r),
                (false, true) => field(Travel(Warm(Digits)), &tree, frame(to), two, [what, guessed], x, date, &mut r),
            }
            r.end();
        }
    }
    unsafe { for_kind!(kind.max(0), all(tree, kind < 0, n, choices, dates, movers, x, out)) }
}
