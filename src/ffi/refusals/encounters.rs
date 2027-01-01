//! Encounters of two satellites that Orekit refuses, or for which it does not find what is asked.
use super::Words;
use crate::collision::field::encounter::{FieldEncounterLof, FieldShortTermEncounter2D, FieldStateCovariance};
use crate::collision::field::{FieldIntegrator, IntegratorKind};
use crate::collision::{trapezoid, Method, Passage, Plane, Satellite};
use crate::coordinates::FieldPlace;
use crate::covariance::{Place, Representation};
use crate::errors::Error;
use crate::lof::Lof;
use crate::math::matrix::Matrix6;
use crate::math::Vector3;
use crate::orbits::field::FieldOrbit;
use crate::propagation::Variables;
use crate::time::{Epoch, FieldEpoch};

const METHODS: [Method; 6] = [Method::Alfano2005, Method::Alfriend1999, Method::Alfriend1999Max, Method::Chan1997, Method::Laas2015, Method::Patera2005];

/// What a covariance is about.
#[derive(Clone, Copy)]
enum About { Variables(Variables), Local(Lof), Encounter(Plane) }

struct Object { position: Vector3, velocity: Vector3, covariance: Matrix6, about: About }

impl Words<'_> {
    fn plane(&mut self) -> Plane { if self.whole() == 0 { Plane::Default } else { Plane::Valsecchi } }

    fn about(&mut self) -> About {
        match self.whole() {
            0 => About::Variables(self.variables()),
            1 => About::Local(Lof::ALL[self.whole() as usize]),
            _ => About::Encounter(self.plane()),
        }
    }

    /// The covariance by its diagonal and one element beside it, which may differ from the one across.
    fn object(&mut self) -> Object {
        let (position, velocity, diagonal, [beside, across]) = (self.vector(), self.vector(), self.numbers::<6>(), self.numbers());
        let mut covariance = [[0.0; 6]; 6];
        for i in 0..6 { covariance[i][i] = diagonal[i]; }
        (covariance[0][1], covariance[1][0]) = (beside, across);
        Object { position, velocity, covariance, about: self.about() }
    }
}

pub(super) fn plain(mut q: Words) -> Result<(), Error> {
    let (mu, radius, zero, plane, objects) = (q.number(), q.number(), q.number(), q.plane(), [q.object(), q.object()]);
    let satellites = objects.each_ref().map(|o| Satellite {
        place: Place { position: o.position, velocity: o.velocity, acceleration: Vector3::ZERO },
        covariance: &o.covariance,
        about: match o.about { About::Variables(v) => Representation::Inertial(v), About::Local(l) => Representation::Local(l), About::Encounter(_) => panic!("only with derivatives") },
    });
    ask(&Passage::new(mu, satellites, plane), radius, zero, q)
}

fn ask(passage: &Passage, radius: f64, zero: f64, mut q: Words) -> Result<(), Error> {
    match q.whole() {
        what @ 0..6 => { passage.encounter(radius, zero)?.probability(METHODS[what as usize])?; }
        6 => { passage.duration(radius)?; }
        7 => { passage.squared_distance(zero)?; }
        8 => { passage.projection()?; }
        _ => { passage.encounter(radius, zero)?.patera(|f| trapezoid(f, 64))?; }
    }
    Ok(())
}

/// The dates of the two orbits differ by some seconds.
pub(super) fn field(mut q: Words) -> Result<(), Error> {
    let (mu, radius, zero, plane, objects) = (q.number(), q.number(), q.number(), q.plane(), [q.object(), q.object()]);
    let first = FieldEpoch::from(Epoch::J2000);
    let (dates, tolerance) = ([first, first.shifted_by(q.number())], q.number());
    let orbit = |i: usize| FieldOrbit::from_place(Variables::Cartesian, FieldPlace::fixed([objects[i].position, objects[i].velocity, Vector3::ZERO]), dates[i], mu);
    let orbits = [orbit(0)?, orbit(1)?];
    let covariance = |i: usize| Ok::<_, Error>(match objects[i].about {
        About::Variables(v) => FieldStateCovariance::in_inertial(objects[i].covariance, dates[i], v),
        About::Local(l) => FieldStateCovariance::in_lof(objects[i].covariance, dates[i], l),
        About::Encounter(p) => FieldStateCovariance::in_encounter(objects[i].covariance, dates[i], FieldEncounterLof::new(p, orbits[1 - i].place()?)),
    });
    let e = FieldShortTermEncounter2D::new(orbits[0].clone(), covariance(0)?, orbits[1].clone(), covariance(1)?, radius, plane, tolerance)?;
    match q.whole() {
        what @ 0..6 => { e.probability(METHODS[what as usize], zero)?; }
        6 => { e.coppola_duration()?; }
        7 => { e.squared_mahalanobis_distance(zero)?; }
        8 => { e.projection_matrix_from_inertial()?; }
        9 => { e.miss_distance()?; }
        10 => { e.other_position_in_plane()?; }
        11 => {
            let kind = [IntegratorKind::Trapezoid, IntegratorKind::Simpson, IntegratorKind::MidPoint, IntegratorKind::Romberg][q.whole() as usize];
            let (fewest, most, evaluations) = (q.whole(), q.whole(), q.whole());
            e.patera_with(FieldIntegrator::new(kind, 1e-6, 1e-15, fewest, most)?, evaluations, zero)?;
        }
        12 => { let (passage, radius) = e.to_encounter()?; ask(&passage, radius, zero, q)?; }
        13 => { covariance(0)?.change_type(&orbits[0], q.variables())?; }
        14 => { covariance(0)?.change_frame_to_inertial(&orbits[0])?; }
        _ => { covariance(0)?.change_frame_to_lof(&orbits[0], Lof::ALL[q.whole() as usize])?; }
    }
    Ok(())
}
