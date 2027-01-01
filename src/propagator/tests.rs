use crate::errors::Orekit;
use super::{Along, Answer, Event, Events, Integrated, Path, Propagator, Recorder, State, World, never_there};
use crate::attitude::{Attitude, Law, Motion, Table};
use crate::ellipsoid::Ellipsoid;
use crate::events::{Detector, Effect, Fleet, Measure, Scene};
use crate::frames::{Conventions, Earth, EarthFrame, Eop, Tree};
use crate::math::Rotation;
use crate::orbits::{Anomaly, Orbit};
use crate::propagation::{Forces, Steps, Variables};
use crate::time::{Epoch, Utc};

/// Detectors that need no attitude hear nothing of a step at whose end the law has none, as in Orekit.
#[test]
fn events_of_a_step_that_ends_without_attitude() {
    const MU: f64 = 3.986004415e14;
    let utc = Utc::parse_tai_utc_dat(" 1972 JAN  1 =JD 2441317.5  TAI-UTC=  10.0       S + (MJD - 41317.) X 0.0      S\n").unwrap();
    let earth = Earth { utc: utc.clone(), eop: Eop::uncorrected(Conventions::Iers2010) };
    let mut tree = Tree::new(&utc);
    let world = World { ground: tree.earth(&earth, EarthFrame::Itrf), tree: &tree, earth: &earth, ephemeris: None };
    let (start, still) = (Epoch::J2000, Motion::still(Rotation::IDENTITY));
    let orbit = Orbit::new(Variables::Keplerian(Anomaly::Mean), [6.8e6, 1.0e-3, 0.9, 2.2, 3.6, 5.6], MU).unwrap();
    let steps = Steps { min: 1e-3, max: 300.0, absolute: [1.0; 7], relative: [1e-6; 7] };
    let scene = Scene { earth: &earth, grids: None, ellipsoid: Ellipsoid::WGS84, ephemeris: None, others: Fleet::NONE, attitude: Attitude::Fixed(Rotation::IDENTITY), magnetic: [None; 2] };
    let detectors: Vec<Detector> = (1..40).map(|k| Detector::new(Measure::Date(start.shifted(50.0 * f64::from(k))))).collect();
    let fly = |end: f64| {
        let law = Law::Table(Table::new(vec![(start, still), (start.shifted(end), still)], 2, 1).unwrap(), None);
        let mut satellite = Integrated::numerical(world, Forces { mu: MU, ..Forces::default() }, Variables::Cartesian, steps, law);
        satellite.reset(&State::new(start, Tree::GCRF, Path::Orbit(orbit), still, 1000.0)).unwrap();
        let (mut heard, mut ends) = (Vec::new(), Recorder::default());
        let mut handler = |event: &Event| { heard.push(event.state.date.since(start)); Ok(Answer::Continue) };
        let done = satellite.go(start.shifted(2000.0), Along { events: Some(Events { scene: &scene, detectors: &detectors, handler: &mut handler }), steps: Some(&mut ends), keep: false });
        (done.map(|_| ()), heard, ends)
    };
    let (done, all, ends) = fly(3000.0);
    assert!(done.is_ok() && all.len() == 39);
    let last = ends.states.iter().map(|s| s.date.since(start)).filter(|t| (t / 50.0 - (t / 50.0).round()).abs() > 1e-3 && *t < 1000.0).fold(0.0, f64::max);
    let (done, heard, _) = fly(1000.0);
    assert!(matches!(done, Err(ref why) if why.to_string().contains("attitude")), "{done:?}");
    assert_eq!(heard, all[..heard.len()]);
    assert!(last > 600.0 && heard.last().is_some_and(|&t| t < last) && all[heard.len()] > last && all[heard.len()] < 1000.0, "{heard:?} {last}");
}

/// Where the last step of a stored flight has no length, Orekit asks for ever for a state after it. Detectors still look at the way up to there.
#[test]
fn an_end_without_length_is_not_passed() {
    const MU: f64 = 3.986004415e14;
    let utc = Utc::parse_tai_utc_dat(" 1972 JAN  1 =JD 2441317.5  TAI-UTC=  10.0       S + (MJD - 41317.) X 0.0      S\n").unwrap();
    let earth = Earth { utc: utc.clone(), eop: Eop::uncorrected(Conventions::Iers2010) };
    let mut tree = Tree::new(&utc);
    let world = World { ground: tree.earth(&earth, EarthFrame::Itrf), tree: &tree, earth: &earth, ephemeris: None };
    let start = Epoch::J2000;
    let orbit = Orbit::new(Variables::Keplerian(Anomaly::Mean), [6.8e6, 1.0e-3, 0.9, 2.2, 3.6, 5.6], MU).unwrap();
    let steps = Steps { min: 1e-3, max: 300.0, absolute: [1.0; 7], relative: [1e-6; 7] };
    let scene = Scene { earth: &earth, grids: None, ellipsoid: Ellipsoid::WGS84, ephemeris: None, others: Fleet::NONE, attitude: Attitude::Fixed(Rotation::IDENTITY), magnetic: [None; 2] };
    let mut satellite = Integrated::numerical(world, Forces { mu: MU, ..Forces::default() }, Variables::Cartesian, steps, Law::Fixed(Rotation::IDENTITY));
    satellite.reset(&State::new(start, Tree::GCRF, Path::Orbit(orbit), Motion::still(Rotation::IDENTITY), 1000.0)).unwrap();
    let at = |seconds: f64| vec![Detector::new(Measure::Date(start.shifted(seconds)))];
    let (near, mut again) = (at(1000.0 - 1e-13), |_: &Event| Ok(Answer::Change(Effect::Restart)));
    satellite.go(start.shifted(1000.0), Along { events: Some(Events { scene: &scene, detectors: &near, handler: &mut again }), steps: None, keep: true }).unwrap();
    let mut way = satellite.ephemeris().unwrap();
    let mut heard = 0;
    let mut fly = |answer: Answer| {
        let (middle, mut handler) = (at(500.0), |_: &Event| { heard += 1; Ok(answer.clone()) });
        way.run(start, start.shifted(1000.5), Along { events: Some(Events { scene: &scene, detectors: &middle, handler: &mut handler }), steps: None, keep: false }).map(|s| s.date)
    };
    assert_eq!(fly(Answer::Stop), Ok(start.shifted(500.0)));
    assert_eq!(fly(Answer::Continue), Err(never_there(start.shifted(1000.5))));
    assert_eq!(heard, 2);
}
