//! Tables of attitudes, of states and of their covariances that have too few or too many rows, ephemerides one after the other, and theories and states with derivatives.
use super::Words;
use crate::analytical::Zonal;
use crate::attitude::{Motion, Table};
use crate::coordinates::FieldPlace;
use crate::covariance::{Interpolator as Between, Method, Representation};
use crate::errors::Error;
use crate::frames::{FullTransform, Tree};
use crate::interpolation::{Interpolator, Nodes};
use crate::math::{matrix, Rotation, Vector3};
use crate::orbits::field::{FieldElements, FieldOrbit};
use crate::orbits::{Anomaly, Orbit};
use crate::propagation::field::{BrouwerLyddane, EcksteinHechler, FieldAttitude, FieldPath, FieldState};
use crate::propagation::Variables;
use crate::stored::{Chain, Covariances};
use crate::time::{Epoch, Utc};

const MU: f64 = 3.986004415e14;

fn size(q: &mut Words) -> usize { usize::try_from(q.whole()).expect("a number of rows") }

fn dates(many: usize) -> Vec<Epoch> { (0..many).map(|i| Epoch::J2000.shifted(i as f64)).collect() }

pub(super) fn joined() -> Result<(), Error> { Chain::new([]).map(drop) }

pub(super) fn attitudes(mut q: Words) -> Result<(), Error> {
    let rows = dates(size(&mut q)).into_iter().map(|date| (date, Motion::uniform(Rotation::IDENTITY, Vector3::ZERO))).collect();
    Table::new(rows, size(&mut q), 1).map(drop)
}

pub(super) fn states(mut q: Words) -> Result<(), Error> {
    let (dates, points, matrices, nodes, threshold) = (dates(size(&mut q)), size(&mut q), size(&mut q), size(&mut q), q.number());
    let orbits: Result<Vec<Orbit>, Error> = (0..dates.len()).map(|i| {
        let i = i as f64;
        Orbit::from_motion(Variables::Cartesian, Vector3::new(7e6, 7e3 * i, 0.0), Vector3::new(-8.0 * i, 7.5e3, 0.0), Vector3::ZERO, MU)
    }).collect();
    let nodes_of = |points, derivatives| Nodes { points, threshold, derivatives };
    let about = Representation::Inertial(Variables::Cartesian);
    let covariances = (matrices > 0).then(|| Covariances {
        matrices: vec![matrix::IDENTITY; matrices], interpolator: Between { method: Method::Hermite, nodes: nodes_of(nodes, 0), orbit: nodes_of(nodes, 1) }, from: about, to: about,
    });
    let interpolator = Interpolator { threshold, path: nodes_of(points, 2), mass: None, attitude: None, extra: None };
    crate::stored::Table::new(&dates, &orbits?, &[], &[], interpolator, covariances).map(drop)
}

/// The mean orbit of Eckstein and Hechler, or of Brouwer and Lyddane.
pub(super) fn theory(mut q: Words) -> Result<(), Error> {
    let (first, mu, radius, c) = (q.whole() == 1, q.number(), q.number(), q.numbers());
    let orbit = FieldOrbit::<f64>::new(FieldElements { variables: Variables::Circular(Anomaly::True), values: q.numbers() }, Epoch::J2000.into(), mu)?;
    let field = Zonal { radius, mu, c };
    if first { EcksteinHechler::mean_of(&orbit, &field, 0.0) } else { BrouwerLyddane::mean_of(&orbit.convert(Variables::Keplerian(Anomaly::Eccentric))?, &field, 0.0) }.map(drop)
}

pub(super) fn state(mut q: Words, utc: &Utc) -> Result<(), Error> {
    let (late, other) = (q.number(), q.whole() == 1);
    let mut tree = Tree::new(utc);
    let second = tree.fixed(Tree::GCRF, FullTransform::IDENTITY, "other", true);
    let place = FieldPlace::fixed([Vector3::new(7e6, 0.0, 0.0), Vector3::new(0.0, 7.5e3, 0.0), Vector3::ZERO]);
    let orbit = FieldOrbit::<f64>::from_place(Variables::Cartesian, place, Epoch::J2000.into(), MU)?;
    let attitude = FieldAttitude::fixed(Epoch::J2000.shifted(late), if other { second } else { Tree::GCRF }, &Motion::uniform(Rotation::IDENTITY, Vector3::ZERO));
    FieldState::new(&tree, FieldPath::Orbit(orbit, Tree::GCRF), attitude, 1000.0).map(drop)
}
