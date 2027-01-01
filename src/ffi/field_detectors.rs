//! Detectors with derivatives, for the Java side. Each is built by a list of steps: measures, and what is made of the last of them, such as filters.
use super::errors::forget;
use super::field_frames::epoch;
use super::field_propagators::{Log, Watcher};
use super::field_spacecraft::{read, CHOICES, GIVEN};
use super::field_tree::field_tree;
use super::fields::{for_kind, Numbers, Row};
use super::tree::Growing;
use crate::bodies::{Center, Ephemeris};
use crate::ellipsoid::Ellipsoid;
use crate::events::{Apside, Driven, Limit, Mask, Refraction};
use crate::frames::FieldTree;
use crate::math::scalar::Derivative1;
use crate::math::Vector3;
use crate::errors::Own;
use crate::propagation::field::{Along, Analytical, Answer, AtOrigin, Celestial, Detector, Events, EventsLogger, FieldDates, FieldPath, FieldState, Ground, Interval, Live, Measure, Occultation, Rates, Whereabouts, };
use crate::time::{Dated, FieldEpoch};
use std::cell::RefCell;
use super::slice;

/// One step of building detectors.
#[repr(C)]
pub struct Node {
    what: i32,
    /// The frame in which a body or a plane is fixed, or that of a station.
    frame: i32,
    /// Who else is there: the Sun, the Moon, another satellite, or from 10 on the origin of a frame. For steps that take detectors how many, or which way.
    who: [i32; 2],
    /// The rule for the longest interval, and the most evaluations.
    check: [i32; 2],
    f: [f64; 10], g: [f64; 4],
    dates: [[i64; 2]; 2],
}

/// Detectors and what they watch.
#[repr(C)]
pub struct Case {
    /// The states and the last one, which is that of another satellite.
    states: i32, nodes: i32, detectors: i32,
    /// The frames in which the ephemeris gives the Sun and the Moon.
    bodies: [i32; 2],
    /// Before which state detectors hear of a change of the motion, or above 100 after how many states each time, then in the other direction; whether time runs forward at first.
    restart: i32, forward: i32, logged: i32,
    from: [i64; 2], target: [i64; 2],
    x: *const f64, dates: *const [[i64; 2]; 2], choices: *const [i32; CHOICES],
    node: *const Node, plan: *const [i32; 5],
}

/// What detectors refer to.
struct Things<'g, T: Row> { rates: Rates<'g, T>, bodies: [Celestial<'g>; 2], origins: Vec<AtOrigin>, other: FieldPath<T> }

impl<T: Row> Things<'_, T> {
    fn who(&self, k: i32) -> &dyn Whereabouts<T> { match k { 0 | 1 => &self.bodies[k as usize], 2 => &self.other, _ => &self.origins[k as usize - 10] } }
    fn moving(&self, k: i32) -> &dyn Whereabouts<Derivative1<T::Part>> { match k { 0 | 1 => &self.bodies[k as usize], _ => &self.origins[k as usize - 10] } }
}

fn interval<T: Row>(node: &Node, growing: &Growing) -> Interval<'static, T> {
    let [a, b, c, _] = node.g;
    match node.check[0] {
        0 => a.into(),
        1 => Interval::Period { limit: a, share: b },
        2 => { let [from, to] = node.dates.map(epoch); Interval::dates(&[from, to, from.shifted(c)]) }
        3 => Interval::Apside(Apside::Either),
        4 => Interval::Apside(Apside::Periapsis),
        5 => Interval::Apside(Apside::Apoapsis),
        _ => Interval::Elevation { station: growing.frames[node.frame as usize], lower: a, upper: b, fine: c },
    }
}

fn detectors<'d, T: Row>(nodes: &[Node], x: &mut Numbers, from: crate::time::Epoch, growing: &Growing, things: &'d Things<'_, T>) -> Vec<Detector<'d, T>> {
    let mut made: Vec<Detector<'d, T>> = Vec::new();
    for node in nodes {
        let [c, c2, c3, threshold]: [T; 4] = x.some();
        let (f, [who, other]) = (node.f, node.who);
        let frame = growing.frames[node.frame as usize];
        let ground = Ground { shape: Ellipsoid { radius: f[6], flattening: f[7] }, frame };
        let air = || (f[8] > 0.0).then(|| Refraction::new(f[8], f[9]));
        let mut inner = |change: &dyn Fn(Measure<'d, T>) -> Measure<'d, T>| { let d = made.pop().expect("a detector"); Detector { measure: change(d.measure), ..d } };
        let measure = match node.what {
            0 => Measure::apside(),
            1 => Measure::node(frame),
            2 => Measure::plane(frame, Vector3::new(f[0], f[1], f[2])),
            3 => Measure::altitude(ground, c),
            4 => Measure::latitude(ground, f[0]),
            5 => Measure::longitude(ground, f[0]),
            6 => Measure::longitude_crossing(ground, f[0]),
            7 => Measure::latitude_range(ground, f[0], f[1]),
            8 => Measure::longitude_range(ground, f[0], f[1]),
            9 => Measure::latitude_rate(&things.rates, ground),
            10 => Measure::longitude_rate(&things.rates, ground),
            11 => Measure::date(epoch(node.dates[0])),
            12 => { let [from, to] = node.dates.map(epoch); Measure::between(from, to) }
            13 => Measure::elevation(frame, f[0], air()),
            14 => Measure::masked(frame, Mask::new(&[0, 2, 4, 6].map(|i| [f[i], f[i + 1]])).expect("a mask"), air()),
            15 => Measure::elevation_rate(&things.rates, frame),
            16 => Measure::night(frame, things.who(who), c, air()),
            17 => Measure::eclipse(Occultation { light: things.who(who), radius: f[0], by: ground }, other == 1, c),
            18 => Measure::cylinder(things.who(who), c),
            19 => Measure::beta(things.who(who), frame, c),
            20 => Measure::separation(things.who(who), things.who(other), c),
            21 => Measure::separation_rate(&things.rates, things.moving(who), things.moving(other)),
            22 => Measure::distance(things.who(who), c),
            23 => Measure::approach(things.who(who)),
            24 => Measure::Dates(FieldDates::new(&[c, c2, c3].map(|c| FieldEpoch::from(from).shifted_by(c)), f[0]).expect("dates that are not too close")),
            25 => {
                let [start, stop] = node.dates.map(epoch);
                let mut span = Driven::new(start, stop);
                span.set(Limit::Start, f[0]);
                span.set(Limit::Stop, f[1]);
                Measure::driven(&span)
            }
            30 => { let d = inner(&|m| !m); made.push(d); continue }
            31 | 32 => {
                let parts = made.split_off(made.len() - who as usize);
                made.push(Detector::combine(parts, if node.what == 31 { Measure::All } else { Measure::Any }));
                continue
            }
            33 => { let d = inner(&|m| m.shifted(c, c2, who == 1)); made.push(d); continue }
            34 => { let d = inner(&|m| m.slope(who == 1)); made.push(d); continue }
            _ => {
                let limit = f[0];
                let d = inner(&|m| m.only_if(move |_, s, g| Ok(match who {
                    0 => g.value().abs() < limit,
                    1 => s.path.position()?.0[2].value() > 0.0,
                    _ => s.at().since_epoch(from).value() < c.value(),
                })));
                made.push(d);
                continue
            }
        };
        made.push(Detector { measure, interval: interval(node, growing), threshold, max_calls: node.check[1] as u32 });
    }
    made
}

/// Values and longest intervals at one state after the other, or what a handler hears during a propagation from the first one.
fn watch<T: Row>(tree: &FieldTree<'_, T>, growing: &Growing, ephemeris: &'static Ephemeris, propagate: bool, case: &Case) -> Vec<T> {
    let some = |n: i32| n as usize;
    let log = Log { rows: RefCell::default(), growing, from: epoch(case.from), in_order: true };
    let size = (some(case.states) * GIVEN + 4 * some(case.nodes) + some(case.detectors) + 1) * T::SIZE;
    let mut x = Numbers(unsafe { slice::from_raw_parts(case.x, size) });
    let (dates, choices) = unsafe { (slice::from_raw_parts(case.dates, some(case.states)), slice::from_raw_parts(case.choices, some(case.states))) };
    let states: Vec<Option<FieldState<T>>> = dates.iter().zip(choices).map(|(d, c)| read(growing, &mut x, d.map(epoch), c)).collect();
    let Some(Some(other)) = states.last() else { return vec![T::from(-5.0)] };
    let body = |center, k: usize| Celestial { ephemeris, center, frame: growing.frames[some(case.bodies[k])] };
    let things = Things { rates: field_tree(growing), bodies: [body(Center::Sun, 0), body(Center::Moon, 1)], origins: growing.frames.iter().map(|&f| AtOrigin(f)).collect(), other: other.path.clone() };
    let detectors = detectors(unsafe { slice::from_raw_parts(case.node, some(case.nodes)) }, &mut x, log.from, growing, &things);
    let amounts: Vec<T> = detectors.iter().map(|_| x.next()).collect();
    let target = FieldEpoch::from(epoch(case.target)).shifted_by(x.next());
    if !propagate {
        for d in &detectors {
            let mut live = Live::new(&d.measure, case.forward == 1);
            let mut forward = case.forward == 1;
            for (k, state) in states[..states.len() - 1].iter().enumerate() {
                let turned = case.restart > 100 && k > 0 && k % some(case.restart - 100) == 0;
                forward ^= turned;
                let Some(state) = state else { log.mark(-6.0); continue };
                if turned || k == some(case.restart) { live.restart(forward); }
                log.all([live.value(tree, state).unwrap_or(T::from(f64::NAN))]);
                log.mark(d.interval.at(tree, state, forward).unwrap_or(f64::NAN));
            }
            log.all([d.threshold]);
            log.mark(f64::from(d.max_calls));
        }
        return log.rows.take();
    }
    let Some(FieldPath::Orbit(orbit, frame)) = states[0].as_ref().map(|s| s.path.clone()) else { return vec![T::from(-6.0)] };
    let mut model = match Analytical::kepler(tree, orbit, frame) { Ok(model) => model, Err(_) => return vec![T::from(-7.0)] };
    let plans = unsafe { slice::from_raw_parts(case.plan, some(case.detectors)) }.to_vec();
    let mut watcher = Watcher { log: &log, kick: None, seen: vec![0; plans.len()], plans, amounts, states: &states };
    let mut logger = EventsLogger::new(&mut watcher);
    let end = model.go(&target, Along { steps: None, events: Some(Events { detectors: &detectors, handler: &mut logger }) });
    let events = std::mem::take(&mut logger.events);
    if case.logged == 1 {
        for e in &events {
            let _ = log.note(200.0 + e.detector as f64, &e.state);
            log.mark(if e.increasing { 1.0 } else { 0.0 });
            match &e.answer { Answer::Continue => log.mark(0.0), Answer::Stop => log.mark(1.0), Answer::Restart => log.mark(2.0), Answer::LookAgain => log.mark(4.0), Answer::Reset(new) => drop(log.note(3.0, new)) }
        }
    }
    if end.as_ref().is_err_and(|e| e.is(Own::Endless)) { log.mark(-8.0); return log.rows.take(); }
    log.whole(end.as_ref());
    log.rows.take()
}

/// Writes what was seen as far as there is room, and gives how many numbers there are.
/// # Safety
/// The arrays of the case must have as many items as it says, `out` room for `room` numbers.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_field_detectors(tree: &Growing, ephemeris: &'static Ephemeris, kind: i32, propagate: i32, case: &Case, room: usize, out: *mut f64) -> usize {
    unsafe fn run<T: Row>(growing: &Growing, ephemeris: &'static Ephemeris, propagate: bool, case: &Case, room: usize, out: *mut f64) -> usize {
        forget();
        let seen = watch(&field_tree::<T>(growing), growing, ephemeris, propagate, case);
        for (x, out) in seen.iter().zip(unsafe { slice::from_raw_parts_mut(out, room) }.chunks_exact_mut(T::SIZE)) { x.write(out); }
        seen.len() * T::SIZE
    }
    unsafe { for_kind!(kind, run(tree, ephemeris, propagate == 1, case, room, out)) }
}
