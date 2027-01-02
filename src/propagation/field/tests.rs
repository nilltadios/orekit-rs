use super::*;
use crate::frames::{FieldTree, Tree};
use crate::math::gradient::Gradient;
use crate::orbits::field::{FieldElements, FieldOrbit};
use crate::orbits::Anomaly;
use crate::propagation::Variables;
use crate::time::{Dated, Epoch, FieldEpoch, Interpolation, Utc};

type N = Gradient<1>;

fn utc() -> Utc { Utc::parse_tai_utc_dat(" 1972 JAN  1 =JD 2441317.5  TAI-UTC=  10.0       S + (MJD - 41317.) X 0.0      S\n").unwrap() }

/// An orbit that depends on its major axis.
fn path() -> FieldPath<N> {
    let values = [N::variable(0, 7e6), 0.01.into(), 1.0.into(), 0.5.into(), 2.0.into(), 3.0.into()];
    FieldPath::Orbit(FieldOrbit::new(FieldElements { variables: Variables::Keplerian(Anomaly::Mean), values }, Epoch::J2000.into(), N::from(3.986004415e14)).unwrap(), Tree::GCRF)
}

#[test]
fn numbers_of_a_state_change_by_their_rates() {
    let (utc, dt) = (utc(), N::variable(0, 100.0));
    let plain = Tree::new(&utc);
    let mut state = FieldState::simple(&FieldTree::new(&plain), path()).unwrap().with("charge", vec![N::from(5.0), N::from(6.0)]).with_rate("charge", [N::from(0.25)]);
    state.mass_rate = N::from(-0.5);
    let later = state.shifted_by(dt).unwrap();
    assert_eq!((later.mass.v, later.mass.d[0]), (950.0, -0.5));
    let charge = later.numbers("charge").unwrap();
    assert_eq!((charge[0].v, charge[0].d[0], charge[1].v), (30.0, 0.25, 6.0));
    assert_eq!(later.numbers("spin").unwrap_err(), Error::Unknown("spin".into()));
    assert!(state.is_compatible(&later.with("spin", vec![dt])).is_err());
}

#[test]
fn an_attitude_must_be_for_the_date_of_the_path() {
    let utc = utc();
    let (plain, date) = (Tree::new(&utc), FieldEpoch::from(Epoch::J2000));
    let tree = FieldTree::new(&plain);
    let at = |seconds: f64| FieldState::new(&plain, path(), FieldAttitude::aligned(&tree, Tree::GCRF, &date.shifted(seconds), Tree::GCRF).unwrap(), N::from(10.0));
    assert!(at(5e-8).is_ok());
    assert_eq!(at(1.0).unwrap_err(), Error::Dates);
}

#[test]
fn states_between_two_others() {
    let utc = utc();
    let plain = Tree::new(&utc);
    let tree = FieldTree::new(&plain);
    let start = FieldState::simple(&tree, path()).unwrap();
    let samples: Vec<_> = (0..3).map(|k| start.shifted(60.0 * f64::from(k)).unwrap()).collect();
    let (wanted, rules) = (start.shifted(90.0).unwrap(), Interpolation { points: 2, threshold: 1e-3 });
    let got = Interpolator::new(rules, Tree::GCRF).state(&tree, &samples, &wanted.at()).unwrap();
    let apart = (got.path.position().unwrap() - wanted.path.position().unwrap()).norm();
    assert!(apart.v < 1e-3, "{apart:?}");
    assert_eq!(Interpolator::new(rules, Tree::GCRF).state(&tree, &samples, &start.at().shifted(500.0)).unwrap_err(), Error::Samples);
}

#[test]
fn the_date_of_an_event_has_no_derivatives_but_the_place_has() {
    let utc = utc();
    let plain = Tree::new(&utc);
    let tree = FieldTree::new(&plain);
    let FieldPath::Orbit(orbit, frame) = path() else { unreachable!() };
    let mut model = Analytical::kepler(&tree, orbit, frame).unwrap();
    let detectors = [Detector { measure: Measure::node(Tree::GCRF), interval: 600.0.into(), threshold: N::from(1e-6), max_calls: 100 }];
    let mut stop = |e: &Event<N>| Ok(if e.increasing { Answer::Stop } else { Answer::Continue });
    let mut logger = EventsLogger::new(&mut stop);
    let end = model.go(&FieldEpoch::from(Epoch::J2000).shifted(20000.0), Along { steps: None, events: Some(Events { detectors: &detectors, handler: &mut logger }) }).unwrap();
    let events: Vec<_> = logger.events.iter().map(|e| e.increasing).collect();
    assert!(events == [true] || events == [false, true], "{events:?}");
    assert!(end.at().has_zero_field());
    let z = end.path.position().unwrap().0[2];
    assert!(z.v.abs() < 0.02 && z.d[0] != 0.0, "{z:?}");
    assert_eq!(model.start(), end.at());
}

#[test]
fn known_states_cannot_be_changed() {
    let utc = utc();
    let plain = Tree::new(&utc);
    let tree = FieldTree::new(&plain);
    let start = FieldState::simple(&tree, path()).unwrap();
    let samples: Vec<_> = (0..4).map(|k| start.shifted(60.0 * f64::from(k)).unwrap()).collect();
    let how = Interpolator::new(Interpolation { points: 2, threshold: 1e-3 }, Tree::GCRF);
    let mut model = Analytical::stored(&tree, samples, how).unwrap();
    let mut seen = Recorder::default();
    let mut every = Every::new(N::from(30.0), Count(0));
    let target = start.at().shifted(100.0);
    let mut both = Handlers::new();
    both.add(&mut seen).and_then(|_| both.add(&mut every)).unwrap();
    model.go(&target, Along { steps: Some(&mut both), events: None }).unwrap();
    drop(both);
    // at 0, 30, 60 and 90 s
    assert_eq!((seen.states.len(), every.into_inner().0), (1, 4));
    assert_eq!(model.reset(&start).unwrap_err(), Error::Fixed);
}

struct Count(usize);
impl FixedStepHandler<N> for Count { fn step(&mut self, _: &FieldState<N>) -> Result<(), Error> { self.0 += 1; Ok(()) } }

#[test]
fn a_frame_without_an_orbit() { assert_eq!(Error::from(FrameError::NoOrbit), Error::Orbit); }
