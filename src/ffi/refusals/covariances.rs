//! Covariances that Orekit does not change to another frame, other variables or another date, and states between which it does not interpolate.
use super::Words;
use crate::covariance::{change_frame, change_type, field_change_frame, field_shifted, no_elements, shifted, Reference};
use crate::coordinates::FieldPlace;
use crate::errors::Error;
use crate::frames::{FieldTree, Frame, FullTransform, Tree};
use crate::interpolation::{Interpolator, Nodes, Path, States};
use crate::lof::Lof;
use crate::math::matrix::Matrix6;
use crate::math::Vector3;
use crate::orbits::field::FieldOrbit;
use crate::orbits::Orbit;
use crate::propagation::Variables;
use crate::time::{Epoch, Utc};

/// The frame that does not turn, or the one that is said to.
fn frame(q: &mut Words, turning: Frame) -> Frame { if q.whole() == 0 { Tree::GCRF } else { turning } }

fn reference(q: &mut Words, turning: Frame) -> Reference {
    if q.whole() == 1 { Reference::Local(Lof::ALL[q.whole() as usize]) } else { Reference::Frame(frame(q, turning), q.variables()) }
}

/// Several changes, one after the other.
pub(super) fn changed(mut q: Words, utc: &Utc, field: bool) -> Result<(), Error> {
    let mut tree = Tree::new(utc);
    let turning = tree.fixed(Tree::GCRF, FullTransform::IDENTITY, "turning", false);
    let (start, mu) = (Epoch::J2000, q.number());
    let (position, velocity, diagonal) = (q.vector(), q.vector(), q.numbers::<6>());
    let covariance: Matrix6 = std::array::from_fn(|i| std::array::from_fn(|j| if i == j { diagonal[i] } else { 0.0 }));
    let mut about = reference(&mut q, turning);
    if let Reference::Frame(at, variables) = about && at == turning && variables != Variables::Cartesian { return Err(no_elements(variables)); }
    if field {
        let tree = FieldTree::<f64>::new(&tree);
        let orbit = FieldOrbit::from_place(Variables::Cartesian, FieldPlace::fixed([position, velocity, Vector3::ZERO]), start.into(), mu)?;
        let mut covariance = covariance;
        for _ in 0..q.whole() {
            if q.whole() == 1 { covariance = field_shifted(&tree, &covariance, &orbit, Tree::GCRF, about, q.number())?; }
            else { (covariance, about) = field_change_frame(&tree, &covariance, &orbit, Tree::GCRF, about, reference(&mut q, turning))?; }
        }
        return Ok(());
    }
    let orbit = Orbit::from_motion(Variables::Cartesian, position, velocity, Vector3::ZERO, mu)?;
    let mut covariance = covariance;
    for _ in 0..q.whole() {
        match q.whole() {
            0 => (covariance, about) = change_frame(&tree, &covariance, start, &orbit, Tree::GCRF, about, reference(&mut q, turning))?,
            1 => covariance = shifted(&tree, &covariance, start, &orbit, Tree::GCRF, about, q.number())?,
            _ => {
                let variables = q.variables();
                covariance = change_type(&tree, &covariance, &orbit, about, variables)?;
                if let Reference::Frame(_, v) = &mut about { *v = variables; }
            }
        }
    }
    Ok(())
}

/// States at a date between, before or after some others.
pub(super) fn between(mut q: Words) -> Result<(), Error> {
    let (variables, path, threshold) = (q.variables(), Nodes { points: q.whole() as usize, threshold: q.number(), derivatives: 2 }, q.number());
    let mass = match q.whole() { 0 => None, points => Some(Nodes { points: points as usize, threshold: q.number(), derivatives: 0 }) };
    let start = Epoch::J2000;
    let (mut dates, mut orbits) = (Vec::new(), Vec::new());
    for _ in 0..q.whole() {
        let (dt, mu) = (q.number(), q.number());
        dates.push(start.shifted(dt));
        orbits.push(Orbit::from_motion(Variables::Cartesian, q.vector(), q.vector(), Vector3::ZERO, mu)?.convert(variables)?);
    }
    let states = States { dates: &dates, path: Path::Orbits(&orbits), masses: &vec![1000.0; dates.len()], attitudes: &[], extra: &[] };
    Interpolator { threshold, path, mass, attitude: None, extra: None }.state(&states, start.shifted(q.number()), &mut [])?;
    Ok(())
}
