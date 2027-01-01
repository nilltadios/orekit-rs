//! How large an impulse is: given, or found from the state when it happens, as in Orekit's package `control.heuristics`.
//!
//! What is found from the state lies in the plane of the orbit, and like Orekit's it is meant for a satellite whose axes are those of the inertial frame: the impulse is
//! taken in the satellite frame. It does not know the direction of time either, so that going backward does not undo it.
pub mod field;
use crate::analytical::partials::{brouwer_lyddane, eckstein_hechler, equinoctial_from_state, mean_elements, state, Circular, Equinoctial, Keplerian, State, Varying};
use crate::analytical::{above, Search, Zonal};
use crate::coordinates::FieldPlace;
use crate::dsst::{self, Averaged, Term};
use crate::errors::{Error, Hipparchus, Orekit};
use crate::frames::{Earth, FieldTree, Frame, Tree};
use crate::math::gradient::Triple;
use crate::math::scalar::{Derivative1, Scalar};
use crate::math::Vector3;
use crate::orbits::field::FieldOrbit;
use crate::orbits::smooth::{argument, no_argument, Origin};
use crate::orbits::Anomaly;
use crate::propagation::Variables;
use crate::time::{Epoch, FieldEpoch, Scale};
use crate::tle::{self, partials};

/// The change of velocity by an impulse (m/s). Those that are found from the state are no larger than `most`, which may be infinite.
#[derive(Clone, Copy, Debug)]
pub enum Aim {
    /// This vector, which a propagation backward undoes (`ImpulseProvider.of`).
    Fixed(Vector3),
    /// Along the velocity, for this osculating semi-major axis (`OsculatingSmaChangeImpulseProvider`).
    SemiMajorAxis { most: f64, wanted: f64 },
    /// The same for a mean semi-major axis (`MeanSmaChangeImpulseProvider`).
    MeanSemiMajorAxis { most: f64, wanted: f64, mean: Mean },
    /// For a circular orbit in the same plane (`CircularizingImpulseProvider`).
    Circular { most: f64 },
    /// The satellite itself goes on as before, though its propagation starts anew: instead this vector changes the velocity of the chaser with this number, in the axes of its theory
    /// (`RelativeManeuver`); see [`Escort`](crate::relative::Escort).
    Chaser { chaser: usize, delta_v: Vector3 },
}

impl From<Vector3> for Aim { fn from(delta_v: Vector3) -> Self { Self::Fixed(delta_v) } }

/// How mean elements are found from osculating ones: by a theory without drag, with steps of `damping` times the differences.
#[derive(Clone, Copy, Debug)]
pub struct Mean { pub theory: Theory, pub search: Search, pub damping: f64 }

#[derive(Clone, Copy, Debug)]
pub enum Theory { BrouwerLyddane(Zonal), EcksteinHechler(Zonal),
    /// That of two-line elements.
    Sgp4,
    /// That of mean elements (`DSSTTheory`) with the zonal terms of this field alone (`DSSTZonal`) and its axis along that of the frame.
    Dsst(Zonal) }

/// Where a satellite is when an impulse happens.
#[derive(Clone, Copy)]
pub(crate) struct Site<'a> {
    pub date: Epoch,
    /// The position alone, and together with the velocity, which Orekit does not round alike for all orbits.
    pub position: Vector3, pub motion: [Vector3; 2],
    /// The central attraction; `None` for a motion without an orbit.
    pub mu: Option<f64>,
    pub earth: &'a Earth,
    /// Whether the frame is TEME and not GCRF.
    pub in_teme: bool,
}

/// No longer than `most`, whose sign does not count.
fn limited(v: Vector3, most: f64) -> Vector3 { let most = most.abs(); if v.norm() > most { v.normalize().scale(most) } else { v } }

impl Aim {
    /// The change of velocity in the satellite frame, already undone if that is wanted.
    pub(crate) fn at(&self, site: &Site, forward: bool) -> Result<Vector3, Error> {
        match *self {
            Self::Fixed(delta_v) => Ok(if forward { delta_v } else { -delta_v }),
            Self::Chaser { .. } => Ok(Vector3::ZERO),
            Self::SemiMajorAxis { most, wanted } => Ok(limited(for_axis(site, wanted)?, most)),
            Self::MeanSemiMajorAxis { most, wanted, mean } => {
                let velocity = site.motion[1];
                let direction = unit(velocity)?;
                let guess = (for_axis(site, wanted)? + velocity).norm();
                let frames = Frames::new(site);
                let speed = newton(guess, |speed| Ok(mean.at_speed(speed, direction, site, &frames)? - wanted))?;
                Ok(limited(direction.scale(speed) - velocity, most))
            }
            Self::Circular { most } => {
                let speed = (site.orbits()? / site.position.norm()).sqrt();
                let [p, v] = site.motion;
                Ok(limited(unit(p.cross(v).cross(site.position))?.scale(speed) - v, most))
            }
        }
    }
}

/// An error for a vector without a direction.
fn unit(v: Vector3) -> Result<Vector3, Error> { if v.norm() == 0.0 { Err(Hipparchus::CannotNormalizeAZeroNormVector.into()) } else { Ok(v.normalize()) } }

impl Site<'_> {
    /// The central attraction of its orbit.
    fn orbits(&self) -> Result<f64, Error> { self.mu.ok_or_else(|| Orekit::UndefinedOrbit.into()) }
}

/// What leads to an osculating semi-major axis.
fn for_axis(site: &Site, wanted: f64) -> Result<Vector3, Error> {
    let (mu, v) = (site.orbits()?, site.motion[1]);
    let energy = -mu / (2.0 * wanted);
    let speed = (2.0 * (energy + mu / site.position.norm())).sqrt();
    Ok(unit(v)?.scale(speed - v.norm()))
}

/// Newton's method as in Hipparchus' `NewtonRaphsonSolver` with its usual accuracy.
fn newton(mut x: f64, f: impl Fn(Derivative1) -> Result<Derivative1, Error>) -> Result<f64, Error> {
    const ACCURACY: f64 = 1.0e-6;
    const MOST: i32 = 100;
    for _ in 0..MOST {
        let y = f(Derivative1::variable(x))?;
        let next = x - y.v / y.d;
        if (next - x).abs() <= ACCURACY { return Ok(next); }
        x = next;
    }
    Err(Error::new(Hipparchus::MaxCountExceeded, [MOST.into()]))
}

/// The frames that a theory needs.
struct Frames<'a> { tree: Tree<'a>, teme: Frame, own: Frame }

impl<'a> Frames<'a> {
    fn new(site: &Site<'a>) -> Self {
        let mut tree = Tree::new(&site.earth.utc);
        let teme = tree.teme();
        Self { tree, teme, own: if site.in_teme { teme } else { Tree::GCRF } }
    }
}

impl Mean {
    /// The usual way: Orekit's `FixedPointConverter`.
    pub fn new(theory: Theory) -> Self { Self { theory, search: Search { tolerance: 1.0e-12, limit: 100 }, damping: 1.0 } }

    /// The mean semi-major axis at the site with this speed (m/s) in the same direction, and how it changes with the speed.
    pub(crate) fn for_speed(&self, speed: f64, site: &Site) -> Result<[f64; 2], Error> {
        let a = self.at_speed(Derivative1::variable(speed), unit(site.motion[1])?, site, &Frames::new(site))?;
        Ok([a.v, a.d])
    }

    fn at_speed<T: Varying + Term>(&self, speed: T, direction: Vector3, site: &Site, frames: &Frames) -> Result<T, Error> {
        self.semi_major_axis([site.position.into(), Triple([direction.x, direction.y, direction.z].map(|x| speed * x))], site, frames)
    }

    /// The same for another position and velocity.
    fn semi_major_axis<T: Varying + Term>(&self, now: State<T>, site: &Site, frames: &Frames) -> Result<T, Error> {
        let Self { theory, search, damping } = *self;
        let mu = site.orbits()?;
        // before anything else, also for an orbit that is not closed
        above(semi_major_axis(now, mu).value(), theory.radius())?;
        match theory {
            Theory::BrouwerLyddane(field) => {
                let osculating = equinoctial_from_state(now, mu)?;
                let elements = |mean: &State<T>| brouwer_lyddane::Model::elements_for(Keplerian::from_state(*mean, mu), &field);
                let mean = mean_elements("Brouwer-Lyddane", now, osculating, field.radius, search, damping, elements, |x| state(x, mu))?;
                Ok(semi_major_axis(mean, mu))
            }
            Theory::EcksteinHechler(field) => {
                let osculating = equinoctial_from_state(now, mu)?;
                let elements = |mean: &Circular<T>| eckstein_hechler::Model::elements_for(*mean, &field);
                Ok(mean_elements("Eckstein-Hechler", Circular::from_state(now, mu)?, osculating, field.radius, search, damping, elements, Circular::from_equinoctial)?.a)
            }
            Theory::Dsst(field) => {
                let osculating = equinoctial_from_state(now, mu)?;
                // an eccentricity that is rounded to 1: Orekit goes on and finds no angle
                if osculating[1].value().powi(2) + osculating[2].value().powi(2) >= 1.0 { return Err(no_argument(Origin::Longitude)); }
                let harmonics = zonal(&field);
                let forces = dsst::Forces { mu: field.mu, zonal: Some(&harmonics), tesseral: None, j2_squared: None, earth: None, seen: None, grid: Default::default(), bodies: None, sunlight: None, drag: None, central: Default::default() };
                let [a, ex, ey, hx, hy, l] = osculating.map(T::value);
                let elements = |mean: &Equinoctial<T>| {
                    let mut averaged = Averaged::with(forces, site.date, &[a, ex, ey, hx, hy, l, 0.0]);
                    let [a, ex, ey, hx, hy, l] = averaged.osculating_by_zonal(site.date, *mean)?;
                    Ok([a, ex, ey, hx, hy, argument(Origin::Longitude, Anomaly::Mean, l, ex, ey, Anomaly::True)?])
                };
                // Orekit gives the mean orbit back as position and velocity, like the osculating one
                Ok(semi_major_axis(state(&mean_elements("DSST", osculating, osculating, theory.radius(), search, damping, elements, |x| *x)?, mu), mu))
            }
            Theory::Sgp4 => {
                let place = FieldPlace::new(now[0], now[1]);
                let orbit = FieldOrbit::from_place(Variables::Cartesian, place, FieldEpoch::from(site.date), T::from(mu))?;
                let there = FieldTree::new(&frames.tree).orbit_place(&orbit, frames.own, frames.teme)?.place;
                let epoch = Scale::Utc(&site.earth.utc).to_date_time(site.date);
                let osculating = Keplerian::from_state([there.position, there.velocity], tle::MU);
                Ok(partials::mean(osculating, f64::NEG_INFINITY, &epoch, search, damping)?.a)
            }
        }
    }
}

impl Theory {
    /// The smallest semi-major axis (m) for which Orekit looks for mean elements.
    fn radius(&self) -> f64 {
        match self { Self::BrouwerLyddane(field) | Self::EcksteinHechler(field) => field.radius, Self::Dsst(_) => 6378136.6, Self::Sgp4 => 6378135.0 }
    }
}

/// The field with the zonal terms of degree 2 to 6 alone.
fn zonal(field: &Zonal) -> dsst::Harmonics {
    let rows = |c: [f64; 7]| c.iter().map(|&c| { let mut row = vec![0.0; 7]; row[0] = c; row }).collect();
    let [c2, c3, c4, c5, c6] = field.c;
    dsst::Harmonics { mu: field.mu, radius: field.radius, degree: 6, order: 0, c: rows([1.0, 0.0, c2, c3, c4, c5, c6]), s: rows([0.0; 7]), varying: None }
}

fn semi_major_axis<T: Scalar>([p, v]: State<T>, mu: f64) -> T {
    let r = p.norm();
    r / (-r * v.norm_sq() / T::from(mu) + 2.0)
}
