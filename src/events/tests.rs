use super::*;
use crate::attitude::Attitude;
use crate::frames::{Conventions, Earth, Eop, NutationGrid, TemeGrid};
use crate::math::Rotation;
use crate::orbits::{Elements, Keplerian};
use crate::propagation::{integrate, propagate_watching, Action, Event, Failure, Forces, Problem, Steps, Variables};
use crate::time::Utc;
use std::f64::consts::PI;

const MU: f64 = 3.986004415e14;
const WGS84: Ellipsoid = Ellipsoid { radius: 6378137.0, flattening: 1.0 / 298.257223563 };
const START: Epoch = Epoch::J2000;

fn earth() -> Earth {
    let utc = Utc::parse_tai_utc_dat(" 1999 JAN  1 =JD 2451179.5  TAI-UTC=  32.0       S + (MJD - 41317.) X 0.0      S").unwrap();
    Earth { utc, eop: Eop::uncorrected(Conventions::Iers2010) }
}
fn scene(earth: &Earth) -> Scene<'_> {
    Scene { earth, grids: None, ellipsoid: WGS84, ephemeris: None, others: Fleet::NONE, attitude: Attitude::Fixed(Rotation::IDENTITY), magnetic: [None; 2] }
}
fn orbit(mean: f64) -> Keplerian { Keplerian::new([7.0e6, 0.01, 1.0, 0.0, 0.3, mean], Anomaly::Mean) }
fn period() -> f64 { 2.0 * PI * (7.0e6f64.powi(3) / MU).sqrt() }

/// Events of satellites on the orbit above, the first at perigee and each half a turn after the one before.
fn find(detectors: &[Detector], n: usize, turns: f64, threads: usize) -> (Vec<Found>, Vec<Failed>) {
    let earth = earth();
    let orbits: Vec<_> = (0..n).map(|i| (START, orbit(0.1 + PI * i as f64))).collect();
    let search = Search { fleet: Fleet::Kepler { orbits: &orbits, mu: MU }, detectors, scene: scene(&earth), from: START, to: START.shifted(turns * period()), together: false };
    search.run(threads).unwrap()
}
fn perigee() -> Measure { Measure::Apside }
fn times(found: &[Found]) -> Vec<f64> { found.iter().map(|f| f.date.since(START)).collect() }

#[test]
fn a_zero_interval_at_perigee_repeats_the_check_date() {
    let earth = earth();
    let orbits = [(START, orbit(0.0))];
    let mut detector = Detector::new(perigee());
    detector.interval = Interval::Apside(Apside::Periapsis);
    detector.threshold = 1e-13;
    let search = Search { fleet: Fleet::Kepler { orbits: &orbits, mu: MU }, detectors: &[detector], scene: scene(&earth),
        from: START, to: START.shifted(-1e-10), together: true };
    let (found, failed) = search.run(1).unwrap();
    assert!(found.is_empty());
    assert_eq!(failed, [Failed { satellite: 0, detector: 0, date: START }]);
}

#[test]
fn apsides_fall_half_a_turn_apart() {
    let (found, failed) = find(&[Detector::new(perigee())], 1, 3.0, 1);
    assert!(failed.is_empty());
    let expected: Vec<f64> = (1..7).map(|k| (k as f64 * PI - 0.1) / (2.0 * PI) * period()).collect();
    assert_eq!(found.len(), 6);
    for ((t, x), f) in times(&found).iter().zip(&expected).zip(&found) {
        assert!((t - x).abs() < 1e-5, "{t} {x}");
        assert_eq!(f.change == Change::Increasing, ((t / period() * 2.0).round() as i64) % 2 == 0);
    }
}

#[test]
fn a_backward_search_finds_the_same_instants() {
    let there = times(&find(&[Detector::new(perigee())], 1, 3.0, 1).0);
    let earth = earth();
    let orbits = [(START, orbit(0.1))];
    let detectors = [Detector::new(perigee())];
    let back = Search { fleet: Fleet::Kepler { orbits: &orbits, mu: MU }, detectors: &detectors, scene: scene(&earth), from: START.shifted(3.0 * period()), to: START, together: true };
    let mut back = times(&back.run(1).unwrap().0);
    back.reverse();
    assert_eq!(there.len(), back.len());
    for (a, b) in there.iter().zip(&back) { assert!((a - b).abs() < 1e-5); }
}

#[test]
fn threads_change_nothing() {
    let detectors: Vec<Detector> = vec![Detector::new(perigee()), Detector::new(Measure::Node(Frame::Itrf)), Detector::new(Measure::Latitude(0.5)),
        Detector::new(Measure::Angle(Turn { angle: Angle::Latitude, kind: Anomaly::True, value: 1.0, threshold: 1e-6, max_calls: 100 }))];
    let one = find(&detectors, 5, 4.0, 1);
    assert!(one.0.len() > 100);
    for threads in [2, 7] { assert_eq!(find(&detectors, 5, 4.0, threads), one); }
}

#[test]
fn filters_keep_what_they_should() {
    let only = |increasing| Detector::new(Measure::Slope { of: Box::new(perigee()), increasing });
    let (all, up, down) = (find(&[Detector::new(perigee())], 1, 5.0, 1).0, find(&[only(true)], 1, 5.0, 1).0, find(&[only(false)], 1, 5.0, 1).0);
    assert_eq!((all.len(), up.len(), down.len()), (10, 5, 5));
    assert!(up.iter().all(|f| f.change == Change::Increasing) && down.iter().all(|f| f.change == Change::Decreasing));
    let late = Measure::Date(START.shifted(2.25 * period()));
    let enabled = find(&[Detector::new(Measure::Enabled { of: Box::new(perigee()), when: Box::new(late) })], 1, 5.0, 1).0;
    assert_eq!(enabled.len(), 6);
    let later = find(&[Detector::new(Measure::Shifted { of: Box::new(perigee()), increasing: 100.0, decreasing: 100.0, keep_date: true })], 1, 5.0, 1).0;
    // the first one comes from before the start, the last one of the others is now after the end
    assert_eq!(later.len(), 10);
    for (a, b) in times(&later)[1..].iter().zip(times(&all)) { assert!((a - b - 100.0).abs() < 1e-4, "{a} {b}"); }
}

#[test]
fn stopping_ends_only_that_propagation() {
    let detectors = [Detector { response: Response::StopIncreasing, ..Detector::new(perigee()) }, Detector::new(perigee())];
    let found = find(&detectors, 2, 5.0, 2).0;
    let of = |s, d| found.iter().filter(|f| (f.satellite, f.detector) == (s, d)).map(|f| f.change).collect::<Vec<_>>();
    assert_eq!(of(0, 0), [Change::Decreasing, Change::Increasing, Change::Stopped]);
    assert_eq!(of(1, 0), [Change::Increasing, Change::Stopped]);
    assert_eq!(of(0, 1).len(), 10);
}

#[test]
fn a_restart_does_not_change_the_propagations_after_it() {
    let node = Detector::new(Measure::Node(Frame::Gcrf));
    let restarting = Detector { response: Response::Restart, ..Detector::new(perigee()) };
    let alone = find(&[Detector::new(perigee()), node.clone()], 2, 20.0, 1).0;
    let found = find(&[restarting, node], 2, 20.0, 1).0;
    let of = |all: &[Found]| all.iter().filter(|f| f.detector == 1).copied().collect::<Vec<_>>();
    assert_eq!(of(&found).len(), 80);
    assert_eq!(of(&found), of(&alone));
}

#[test]
fn odd_input_does_not_panic() {
    let odd = [f64::NAN, f64::INFINITY, 0.0, -1.0];
    for x in odd {
        let measures = [Measure::Altitude(x), Measure::LongitudeCrossing(x), Measure::All(Vec::new()), Measure::Any(vec![Measure::Latitude(x)]),
            Measure::Distance(Object::Other(3), x), Measure::Beta { sun: Object::Body(crate::bodies::Body::Sun), frame: Frame::Moon, limit: x },
            Measure::Angle(Turn { angle: Angle::Anomaly, kind: Anomaly::Mean, value: x, threshold: x, max_calls: 0 }),
            Measure::Dates(Dates::new(&[START], x).unwrap())];
        for m in measures { find(&[Detector { max_calls: 5, ..Detector::new(m) }], 1, 0.2, 1); }
    }
    find(&[Detector::new(Measure::Slope { of: Box::new(Measure::Altitude(f64::NAN)), increasing: true })], 1, 0.1, 1);
    assert!(Polygon::regular(Vector3::ZERO, Vector3::ZERO, 0.3, 4, true).is_none());
    assert!(Polygon::regular(Vector3::PLUS_K, Vector3::PLUS_I, f64::NAN, 4, true).is_none());
    assert!(Dates::new(&[START, START.shifted(5.0)], 10.0).is_none());
}

#[test]
fn interpolated_frames_only_spare_work() {
    let (earth, from, to) = (earth(), START, START.shifted(period() * 6.0));
    let tables = (NutationGrid::new(from, to), TemeGrid::new(from, to));
    let scene = scene(&earth);
    let rough = Scene { grids: Some(&tables), ..scene };
    let forces = Forces { mu: MU, ..Forces::default() };
    let (p, v) = orbit(0.1).position_velocity(MU);
    let steps = Steps { min: 1e-3, max: 300.0, absolute: [1e-4, 1e-4, 1e-4, 1e-7, 1e-7, 1e-7, 1e-6], relative: [1e-12; 7] };
    let detectors: Vec<Detector> = [Measure::Node(Frame::Itrf), Measure::Latitude(0.5), Measure::Altitude(6.3e5), Measure::LongitudeCrossing(1.0), Measure::Longitude(-2.0),
        Measure::Slope { of: Box::new(Measure::Latitude(0.2)), increasing: false },
        Measure::Enabled { of: Box::new(Measure::Latitude(0.3)), when: Box::new(Measure::Longitude(0.0)) }].map(Detector::new).into();
    let [with, without] = [Some(&rough), None].map(|rough| {
        let mut watching = Watching::new(&scene, rough, &detectors).unwrap();
        propagate_watching(&forces, Variables::Cartesian, START, &[p.x, p.y, p.z, v.x, v.y, v.z, 100.0], to, &steps, &[], |_, _| {}, Some(&mut watching)).unwrap();
        watching.found
    });
    assert!(with.len() > 40);
    assert_eq!(with, without);
}

#[test]
fn a_value_that_the_error_leaves_out_may_be_no_number() {
    // the slope of the second value has no number after 5 s
    struct Beside<const CONTROLLED: usize>;
    impl<const CONTROLLED: usize> Problem<2> for Beside<CONTROLLED> {
        const CONTROLLED: usize = CONTROLLED;
        fn slope(&mut self, t: f64, _: &[f64; 2]) -> [f64; 2] { [1.0, if t > 5.0 { f64::NAN } else { 1.0 }] }
        fn every_point(&self) -> bool { true }
    }
    let steps = Steps { min: 1e-3, max: 1.0, absolute: [1.0; 2], relative: [1.0; 2] };
    let end = integrate(&mut Beside::<1>, &[0.0; 2], 10.0, &steps, &[], |_, _, _| {}).unwrap().y;
    assert!((end[0] - 10.0).abs() < 1e-12 && end[1].is_nan(), "{end:?}");
    assert!(matches!(integrate(&mut Beside::<2>, &[0.0; 2], 10.0, &steps, &[], |_, _, _| {}), Err(Failure::NotANumber(_))));
}

#[test]
fn a_function_that_is_always_zero_is_given_up() {
    struct Still;
    impl Problem<1> for Still {
        fn slope(&mut self, _: f64, _: &[f64; 1]) -> [f64; 1] { [0.0] }
        fn events(&self) -> Vec<Event> { vec![Event { max_check: 1.0, threshold: 1e-6, max_calls: 100, action: Action::Continue }] }
        fn switch(&mut self, _: usize, _: f64, _: &[f64; 1]) -> f64 { 0.0 }
    }
    let steps = Steps { min: 1e-3, max: 10.0, absolute: [1.0], relative: [1.0] };
    assert_eq!(integrate(&mut Still, &[1.0], 10.0, &steps, &[], |_, _, _| {}).unwrap_err(), Failure::Event(0.0));
}

#[test]
fn a_polygon_with_many_sides_is_a_circle() {
    let shape = Polygon::regular(Vector3::PLUS_K, Vector3::PLUS_I, 0.4, 500, false).unwrap();
    for (alpha, delta) in [(0.1, 1.5), (2.0, 1.2), (-1.0, 0.9)] {
        let offset = shape.offset(Vector3::from_angles(alpha, delta), 5.0);
        assert!((offset - (PI / 2.0 - delta - 0.4)).abs() < 1e-4, "{offset}");
    }
}

#[test]
fn numerical_propagation_finds_the_same_events_and_stops() {
    let earth = earth();
    let scene = scene(&earth);
    let forces = Forces { mu: MU, ..Forces::default() };
    let (p, v) = orbit(0.1).position_velocity(MU);
    let state = [p.x, p.y, p.z, v.x, v.y, v.z, 100.0];
    let steps = Steps { min: 1e-3, max: 300.0, absolute: [1e-4, 1e-4, 1e-4, 1e-7, 1e-7, 1e-7, 1e-6], relative: [1e-12; 7] };
    let expected = times(&find(&[Detector::new(perigee())], 1, 3.0, 1).0);
    for stop in [false, true] {
        let detectors = [Detector { response: if stop { Response::StopIncreasing } else { Response::Continue }, ..Detector::new(perigee()) }];
        let mut watching = Watching::new(&scene, None, &detectors).unwrap();
        let end = START.shifted(3.0 * period());
        let last = propagate_watching(&forces, Variables::Cartesian, START, &state, end, &steps, &[], |_, _| {}, Some(&mut watching)).unwrap();
        assert_eq!(watching.found.len(), if stop { 3 } else { 6 });
        for ((_, date, _), x) in watching.found.iter().zip(&expected).take(2) { assert!((date.since(START) - x).abs() < 1e-3); }
        if stop { assert!((last.t - expected[1]).abs() < 1e-3); }
    }
    let shifted = [Detector::new(Measure::Shifted { of: Box::new(perigee()), increasing: 1.0, decreasing: 1.0, keep_date: true })];
    assert!(Watching::new(&scene, None, &shifted).is_err());
}

#[test]
fn checks_from_perigee_depend_on_direction() {
    let earth = earth();
    let orbits = [(START, orbit(0.0))];
    let detectors = [Apside::Periapsis, Apside::Apoapsis, Apside::Either].map(|which|
        Detector { interval: Interval::Apside(which), ..Detector::new(perigee()) });
    let at = |dt: f64| Search { fleet: Fleet::Kepler { orbits: &orbits, mu: MU }, detectors: &detectors,
        scene: scene(&earth), from: START, to: START.shifted(dt), together: true }.sample().unwrap();
    let (forward, backward) = (at(1.0), at(-1.0));
    assert_eq!(forward[0][1], 2.0 * forward[1][1]);
    assert_eq!(forward[2][1], forward[1][1]);
    assert_eq!(backward[0][1], 0.0);
    assert_eq!(backward[1][1], forward[1][1]);
    assert_eq!(backward[2][1], 0.0);
}

#[test]
fn logging_keeps_occurrences_in_propagation_order() {
    let detectors = [Detector::new(perigee()), Detector { response: Response::Stop, ..Detector::new(perigee()) }];
    let (events, failures) = find(&detectors, 2, -2.0, 1);
    assert!(failures.is_empty());
    let mut log = EventsLogger::default();
    log.record(&events);
    let on_first = |e: &Found| e.satellite == 0 && e.detector == 0;
    assert_eq!(log.count(0, on_first), 4);
    assert_eq!(log.count(i32::MAX, |e| e.satellite == 1 && e.detector == 1), i32::MIN);
    assert_eq!(log.last(0, 0), events.iter().filter(|e| on_first(e)).map(|e| e.date).min());
    assert_eq!(log.events().len(), 10);
    log.clear();
    assert_eq!(log.last(0, 0), None);
}

#[test]
fn stopping_takes_priority_only_in_the_requested_direction() {
    let both = Response::together(&[Response::Restart, Response::StopIncreasing]);
    assert_eq!(both.to(true), Action::Stop);
    assert_eq!(both.to(false), Action::ResetDerivatives);
    assert_eq!(Response::together(&[both, Response::StopDecreasing]), Response::Stop);
    assert_eq!(Response::together(&[]), Response::Continue);
}

/// What is asked only where something else allows it needs all that this other thing needs.
#[test]
fn needs_of_measures_within_others() {
    let plain = || Box::new(Measure::Apside);
    let enabled = |of: fn() -> Measure| [Measure::Enabled { of: of().into(), when: plain() }, Measure::Enabled { of: plain(), when: of().into() }, Measure::Enabled { of: plain(), when: plain() }];
    let shifted = || Measure::Shifted { of: Measure::Apside.into(), increasing: 1.0, decreasing: 1.0, keep_date: false };
    let seen = || Measure::InView { object: Object::Body(crate::bodies::Body::Sun), radius: 0.0, wholly: true, field: Field::Circle { centre: Vector3::PLUS_K, half: 1.0, margin: 0.0 } };
    assert_eq!(enabled(|| Measure::LatitudeRate).map(|m| m.glides()), [true, true, false]);
    assert_eq!(enabled(shifted).map(|m| m.shifts()), [true, true, false]);
    assert_eq!(enabled(seen).map(|m| m.turns()), [true, true, false]);
}

#[test]
fn limits_of_intervals_and_dates() {
    for (limits, fine) in [([0, 1], true), ([2, 3], true), ([0, 2], false), ([0, 3], false), ([1, 2], false), ([1, 3], false)] {
        let mut interval = Driven::new(START, START.shifted(10.0));
        assert!(interval.select(Limit::ALL[limits[0]], true));
        assert_eq!(interval.select(Limit::ALL[limits[1]], true), fine, "{limits:?}");
    }
    // dates that are as far apart as allowed do not suffice, they have to be further
    let dates = |gap: f64| [[0.0, 10.0], [10.0, 0.0]].map(|d| Dates::new(&d.map(|t| START.shifted(t)), gap).is_some());
    assert_eq!([dates(9.0), dates(10.0)], [[true; 2], [false; 2]]);
}

/// As `EventDetectionSettings` of Orekit has them.
#[test]
fn usual_settings() {
    let detector = Detector::new(perigee());
    assert!(matches!(detector.interval, Interval::Constant(600.0)) && detector.threshold == 1.0e-6 && detector.max_calls == 100);
}
