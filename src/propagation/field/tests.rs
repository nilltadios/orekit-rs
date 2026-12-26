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
