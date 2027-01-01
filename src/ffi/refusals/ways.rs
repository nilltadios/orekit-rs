//! Ways around a target that Orekit refuses, or between whose places it finds none.
use super::Words;
use crate::coordinates::{FieldPlace, StampedPlace, Triple};
use crate::errors::Error;
use crate::lof::Lof;
use crate::math::Vector3;
use crate::orbits::field::{FieldElements, FieldOrbit};
use crate::orbits::{Anomaly, Elements};
use crate::propagation::Variables;
use crate::relative::field::{FieldClohessyWiltshireProvider, FieldYamanakaAnkersenProvider};
use crate::relative::field_maneuver::{convert_to_impulse_maneuver, forced_maneuvers, FieldCircularMotion, FieldLinearMotion, FieldNaturalCircumnavigation, FieldRelativeProviderKind, FieldTearDropMotion};
use crate::relative::{coelliptic, football, linear, maneuvers, Circle, State, Target, TearDrop, Theory};
use crate::time::Epoch;

const MU: f64 = 3.986004415e14;

/// A circle, a line or drops.
pub(super) fn path(mut q: Words, field: bool) -> Result<(), Error> {
    let (start, zero) = (Epoch::J2000, Vector3::ZERO);
    match (q.whole(), field) {
        (0, false) => {
            let [radius, period] = q.numbers();
            Circle { center: zero, radius, inclination: 0.1, node: 0.2, period, start: 0.3, points: q.whole(), revolutions: q.whole(), retrograde: false }.waypoints(start)?;
        }
        (0, true) => {
            let [radius, period] = q.numbers();
            FieldCircularMotion::new(start.into(), Triple([0.0; 3]), radius, 0.1, 0.2, period, q.whole(), q.whole(), 0.3, false)?.waypoints()?;
        }
        (1, false) => { let at = |date| State { date, position: zero, velocity: zero }; linear(at(start), at(start.shifted(100.0)), q.whole())?; }
        (1, true) => { let at = |date: Epoch| FieldPlace::ZERO.at(date.into()); FieldLinearMotion::<f64>::new(at(start), q.whole(), at(start.shifted(100.0)), Lof::ALL[2])?; }
        (_, false) => {
            let [turn, maneuver] = q.numbers();
            TearDrop { mean_motion: 1e-3, turn, maneuver, count: q.whole(), iterations: q.whole() as u32, tolerance: 1e-12 }.waypoints(start)?;
        }
        (_, true) => {
            let [turn, maneuver] = q.numbers();
            FieldTearDropMotion::new(1e-3, turn, maneuver, q.whole(), start.into())?.with_max_iterations(q.whole()).waypoints()?;
        }
    }
    Ok(())
}

/// Impulses along places near a target, and for numbers with derivatives also in an inertial frame.
pub(super) fn impulses(mut q: Words, field: bool) -> Result<(), Error> {
    let elements = q.numbers::<6>();
    let (circular, axes, other) = (q.whole() == 0, Lof::ALL[q.whole() as usize], Lof::ALL[q.whole() as usize]);
    let places: Vec<(f64, Vector3)> = (0..q.whole()).map(|_| (q.number(), q.vector())).collect();
    let (velocity, start) = (Vector3::new(1.0, 2.0, 3.0), Epoch::J2000);
    if !field {
        let target = Target::new(start, MU, 1, Anomaly::True, elements)?;
        let places: Vec<State> = places.iter().map(|&(dt, position)| State { date: start.shifted(dt), position, velocity: Vector3::ZERO }).collect();
        return maneuvers(if circular { Theory::ClohessyWiltshire } else { Theory::YamanakaAnkersen }, &target, &places, axes, velocity, other).map(|_| ());
    }
    let target = field_target(elements)?;
    let places: Vec<StampedPlace<f64>> = places.iter().map(|&(dt, position)| FieldPlace::new(position.into(), Triple::ZERO).at(start.shifted(dt).into())).collect();
    let mut provider = if circular { FieldRelativeProviderKind::ClohessyWiltshire(FieldClohessyWiltshireProvider::from_target(target.clone())) }
        else { FieldRelativeProviderKind::YamanakaAnkersen(FieldYamanakaAnkersenProvider::from_target(target.clone())) };
    let mut all = forced_maneuvers(velocity.into(), other, &target, &mut provider, &places, axes)?;
    let (turning, dates) = (q.whole() == 1, q.whole());
    if let Some(first) = all.first_mut() { first.trigger_dates = (0..dates).map(|i| start.shifted(i.into()).into()).collect(); }
    convert_to_impulse_maneuver(&all, if turning { "turning" } else { "GCRF" }, !turning, 0, &target, 300.0).map(|_| ())
}

fn field_target(values: [f64; 6]) -> Result<FieldOrbit<f64>, Error> { FieldOrbit::new(FieldElements { variables: Variables::Keplerian(Anomaly::True), values }, Epoch::J2000.into(), MU) }

/// Orbits that stay close to a target by themselves.
pub(super) fn around(mut q: Words, field: bool) -> Result<(), Error> {
    let (elements, kind, numbers) = (q.numbers::<6>(), q.whole(), q.numbers::<5>());
    if field {
        let target = field_target(elements)?;
        let [a, b, c, d, e] = numbers;
        return if kind == 0 { FieldNaturalCircumnavigation::cw(target, Epoch::J2000.shifted(c).into(), a, b) } else { FieldNaturalCircumnavigation::coelliptic(target, a, b, c, d, e) }.map(|_| ());
    }
    let target = Target::new(Epoch::J2000, MU, 1, Anomaly::True, elements)?;
    if kind == 0 { return football(&target, Epoch::J2000.shifted(numbers[2]), numbers[0], numbers[1]).map(|_| ()); }
    let crate::relative::Orbit::Keplerian(k) = target.orbit else { unreachable!() };
    coelliptic(&k, numbers).check()
}
