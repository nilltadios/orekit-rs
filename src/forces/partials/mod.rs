//! Derivatives of the less common forces. They go through the same operations as Orekit's, which differ in places from those of the
//! accelerations themselves.
mod craft;
mod light;

use super::{Craft, Direction, Empirical, Engine, Force, Ground, Hull, Light, Place, Satellite, Shadow, Size, Surface, Thrust};
use crate::atmosphere::msis::Seasons;
use crate::bodies::Body;
use crate::events::Measure;
use crate::frames::dual::Timed;
use crate::lof::Number;
use crate::math::gradient::{Gradient, Real, Triple};
use crate::math::{Rotation, Vector3};
use crate::propagation::{air, pointing, Parameter, C2};
use crate::time::Epoch;
use std::f64::consts::{FRAC_PI_2, TAU};

/// A satellite whose position and velocity are the first six of `N` variables; the parameters of the propagation follow.
pub(crate) struct Varied<'a, const N: usize> {
    pub at: &'a Satellite,
    pub p: Triple<Gradient<N>>, pub v: Triple<Gradient<N>>,
    /// Leads from GCRF to the axes of the satellite.
    pub attitude: [Gradient<N>; 4],
    pub parameters: &'a [Parameter],
    /// The number of the force.
    pub force: usize,
    /// Whether Orekit has derivatives by the mass too, as in orbit determination.
    pub with_mass: bool,
}

impl<const N: usize> Varied<'_, N> {
    /// The value of a parameter, a variable if derivatives with respect to it are wanted.
    fn parameter(&self, parameter: Parameter, value: f64) -> Gradient<N> {
        self.parameters.iter().position(|&p| p == parameter).map_or(Gradient::constant(value), |j| Gradient::variable(6 + j, value))
    }
    fn mass(&self) -> Gradient<N> { self.parameter(Parameter::Mass, self.at.mass) }
    /// The same for parameter `k` of this force alone.
    fn own(&self, k: usize, value: f64) -> Gradient<N> { self.parameter(Parameter::Own { force: self.force, k }, value) }
}

fn plus<const N: usize>(x: Gradient<N>, c: f64) -> Gradient<N> { x + Gradient::constant(c) }

/// Multiplies by a constant matrix.
fn turned<const N: usize>(u: Triple<Gradient<N>>, turn: impl Fn(Vector3) -> Vector3) -> Triple<Gradient<N>> { Gradient::moved(u, &turn, &turn) }

/// A parameter of a force. Orbit determination counts it from `reference` in steps of `scale`, and keeps it between the limits.
#[derive(Clone, Copy, Debug)]
pub struct Adjustable { pub parameter: Parameter, pub value: f64, pub reference: f64, pub scale: f64, pub limits: [f64; 2] }

/// Small change of a coefficient of drag or light, or of a factor for them.
pub(crate) const COEFFICIENT: f64 = 0.125;

const ALL: [f64; 2] = [f64::NEG_INFINITY, f64::INFINITY];
const POSITIVE: [f64; 2] = [0.0, f64::INFINITY];

fn dial(parameter: Parameter, value: &mut f64, scale: f64, limits: [f64; 2]) -> (Adjustable, &mut f64) {
    (Adjustable { parameter, value: *value, reference: *value, scale, limits }, value)
}

/// The same for a value that Orekit takes from the user only after it has set the reference.
fn from(reference: f64, (a, value): (Adjustable, &mut f64)) -> (Adjustable, &mut f64) { (Adjustable { reference, ..a }, value) }

fn craft<'a>(c: &'a mut Craft) -> Vec<(Adjustable, &'a mut f64)> {
    use Parameter::{Absorption, LightFactor, ReflectionCoefficient};
    const SHARE: [f64; 2] = [0.0, 1.0];
    let (factor, surface) = match c { Craft::Sphere { factor, surface, .. } => (factor, Some(surface)), Craft::Panels(p) => (&mut p.factor, None) };
    let mut all = vec![from(1.0, dial(LightFactor, factor, COEFFICIENT, POSITIVE))];
    match surface {
        None => {}
        Some(Surface::Single { reflection }) => all.push(dial(ReflectionCoefficient, reflection, COEFFICIENT, ALL)),
        Some(Surface::Classical { absorption, specular } | Surface::Cnes95 { absorption, specular }) =>
            all.extend([dial(Absorption, absorption, COEFFICIENT, SHARE), dial(ReflectionCoefficient, specular, COEFFICIENT, SHARE)]),
    }
    all
}

impl Force<'_> {
    /// Acceleration with its derivatives; `None` if it does not depend on the variables. Only the derivatives are Orekit's.
    pub(crate) fn varied<const N: usize>(&self, x: &Varied<N>, ground: &Ground, seasons: &mut Seasons) -> Option<Triple<Gradient<N>>> {
        let earth = ground.spin.rotation;
        Some(match self {
            Self::LenseThirring { gm } => lense_thirring(x.parameter(Parameter::CentralAttraction, *gm), x, earth),
            Self::DeSitter { gm, ephemeris } => {
                let (turning, r3) = super::gravity::turning_of_earth(ephemeris, x.at.date);
                let gm = x.parameter(Parameter::Attraction(Body::Sun), *gm);
                Triple::from(turning).cross(x.v).scale(gm * -3.0 / Gradient::constant(r3 * C2))
            }
            Self::OnlyJ2 { gm, radius, j2 } => {
                let a = only_j2(turned(x.p, |u| earth.apply(u)), *gm, *radius, *j2);
                turned(a, |u| earth.apply_inverse(u))
            }
            Self::Falling(_) => return None,
            Self::Light(l) => l.varied(x, earth),
            Self::Rediffused(r) => r.varied(x),
            Self::Solar(s) => s.varied(x),
            Self::Empirical(e) => e.varied(x, earth),
            Self::Engine(e) => e.varied(x, earth),
            Self::Air { atmosphere, ellipsoid, hull, .. } => {
                let fixed = ground.spin.position(x.at.p);
                // Orekit takes the state for the variables only if there are at most 8, and differentiates the formulas of the air otherwise (F226 in docs/UPSTREAM-FINDINGS.md)
                let chosen: usize = hull.values().enumerate().map(|(span, h)| h.chosen(x, span)).sum();
                let rho = if 6 + chosen + x.with_mass as usize > 8 {
                    let place = Triple::<Gradient<3>>::variables(0, x.at.p).0;
                    air::widened(atmosphere.density_with_derivatives_in_gcrf(ground.earth, ellipsoid, x.at.date.into(), place, &ground.spin, seasons))
                } else {
                    air::density(|p| atmosphere.density(ground.earth, ellipsoid, x.at.date, p, &ground.spin, seasons), fixed, &ground.spin)
                };
                hull.at(x.at.date).varied(x, hull.number(x.at.date), rho, air::wind(fixed, x.at.v, &ground.spin))
            }
        })
    }
}

/// Whether a measure depends on the date alone.
fn of_dates(measure: &Measure) -> bool {
    match measure {
        Measure::Date(_) | Measure::Dates(_) | Measure::Between(..) | Measure::Night { .. } => true,
        Measure::Not(of) | Measure::Slope { of, .. } => of_dates(of),
        Measure::All(all) | Measure::Any(all) => all.iter().all(of_dates),
        _ => false,
    }
}

impl Force<'_> {
    /// How far a satellite is from the edge that gives event `k`, if that ends the pressure of light somewhere.
    pub(crate) fn edge(&self, k: usize, s: &Satellite, ground: &Ground) -> Option<Gradient<4>> {
        match self { Self::Light(l) => l.edge(k, s, &ground.spin), Self::Solar(e) => Some(e.edge(k, s)), _ => None }
    }

    /// Whether Orekit's derivatives of this force are known here. Not where its shadows turn with the Moon, nor for engines started by something
    /// else than dates.
    pub(crate) fn differentiable(&self) -> bool {
        match self {
            Self::Light(Light { shadow: Shadow::Limbs(all), .. }) => all.iter().all(|h| h.place != Place::Moon),
            Self::Engine(e) => e.detectors.iter().all(|d| of_dates(&d.measure)),
            _ => true,
        }
    }

    /// The parameters of force `number`, each once, in Orekit's order.
    pub fn adjustable(&self, number: usize) -> Vec<Adjustable> { self.clone().dials(number).into_iter().map(|d| d.0).collect() }

    /// Changes a parameter wherever it occurs.
    pub(crate) fn adjust(&mut self, number: usize, parameter: Parameter, value: f64) {
        for (a, place) in self.dials(number) { if a.parameter == parameter { *place = value; } }
    }

    /// The parameters and where they are.
    fn dials(&mut self, number: usize) -> Vec<(Adjustable, &mut f64)> {
        const ACCELERATION: f64 = 1.0 / (1 << 20) as f64;
        const THRUST: f64 = 0.03125;
        const ATTRACTION: f64 = (1_u64 << 32) as f64;
        // those of this force alone get their numbers at the end
        let own = Parameter::Own { force: number, k: 0 };
        let mut all = match self {
            Self::LenseThirring { gm } => return vec![dial(Parameter::CentralAttraction, gm, ATTRACTION, POSITIVE)],
            Self::DeSitter { gm, .. } => return vec![dial(Parameter::Attraction(Body::Sun), gm, ATTRACTION, POSITIVE)],
            Self::OnlyJ2 { .. } | Self::Falling(_) => return Vec::new(),
            Self::Light(l) => return craft(&mut l.craft),
            Self::Rediffused(r) => return craft(&mut r.craft),
            Self::Air { hull, .. } => return hull.values_mut().enumerate().flat_map(|(span, h)| {
                let [first, second] = Hull::parameters(number, span);
                let (factor, coefficient) = match h { Hull::Sphere { factor, coefficient, .. } => (factor, Some(coefficient)), Hull::Panels(p) => (&mut p.factor, None) };
                std::iter::once(from(1.0, dial(first, factor, COEFFICIENT, POSITIVE))).chain(coefficient.map(|c| dial(second, c, COEFFICIENT, ALL)))
            }).collect(),
            Self::Solar(s) => s.parameters_mut().into_iter().map(|v| from(0.0, dial(own, v, 1.0 / (1 << 22) as f64, ALL))).collect::<Vec<_>>(),
            Self::Empirical(e) => e.sizes.values_mut().flat_map(|size| match size {
                Size::Polynomial { parameters, .. } => parameters.iter_mut().map(|c| from(0.0, dial(own, c, ACCELERATION, ALL))).collect::<Vec<_>>(),
                Size::Harmonic { amplitude, phase, .. } => vec![from(0.0, dial(own, amplitude, ACCELERATION, ALL)), from(0.0, dial(own, phase, 1.0 / (1 << 23) as f64, [-TAU, TAU]))],
            }).collect(),
            Self::Engine(e) => match &mut e.thrust {
                Thrust::Basic { thrust, flow, .. } => vec![dial(own, thrust, THRUST, POSITIVE), dial(own, flow, 1.0 / 4096.0, [f64::NEG_INFINITY, 0.0])],
                Thrust::Scaled { factors: f, .. } => [&mut f.x, &mut f.y, &mut f.z].map(|f| from(1.0, dial(own, f, THRUST, ALL))).into(),
                Thrust::Spherical { thrust, alpha, delta, .. } => vec![dial(own, thrust, THRUST, POSITIVE), dial(own, alpha, 1.0, ALL), dial(own, delta, 1.0, [-FRAC_PI_2, FRAC_PI_2])],
                Thrust::Profile { .. } => Vec::new(),
            },
        };
        for (k, (a, _)) in all.iter_mut().enumerate() { a.parameter = Parameter::Own { force: number, k }; }
        all
    }
}

fn lense_thirring<const N: usize>(gm: Gradient<N>, x: &Varied<N>, earth: Rotation) -> Triple<Gradient<N>> {
    let j = Triple::from(earth.apply_inverse(Vector3::PLUS_K).scale(9.8e8));
    let (p, v) = (x.p, x.v);
    let r = p.norm();
    let r2 = r.square();
    Triple::combine([p.dot(j) * 3.0 / r2, Gradient::ONE], [p.cross(v), v.cross(j)]).scale(gm * 2.0 / (r2 * r * C2))
}

fn only_j2<const N: usize>(p: Triple<Gradient<N>>, gm: f64, radius: f64, j2: f64) -> Triple<Gradient<N>> {
    let r2 = p.norm_sq();
    let [x, y, z] = p.0;
    let five = z.square() * 5.0 / r2;
    let less = plus(five, -1.0);
    let factor = r2.under(radius * radius) * (j2 * gm * 3.0) / (r2 * r2.sqrt() * 2.0);
    Triple([x * less, y * less, z * plus(five, -3.0)]).scale(factor)
}

impl Size {
    /// `first` is the number of the first parameter.
    fn varied<const N: usize>(&self, date: Epoch, first: usize, x: &Varied<N>) -> Gradient<N> {
        match self {
            Self::Polynomial { reference, parameters } => {
                let dt = date.since(*reference);
                parameters.iter().enumerate().rev().fold(Gradient::ZERO, |sum, (i, &c)| sum + (sum * dt + x.own(first + i, c)))
            }
            Self::Harmonic { reference, omega, amplitude, phase } =>
                x.own(first, *amplitude) * plus(x.own(first + 1, *phase), date.since(*reference) * omega).sin_cos().0,
        }
    }

    /// How many parameters it has.
    fn count(&self) -> usize { match self { Self::Polynomial { parameters, .. } => parameters.len(), Self::Harmonic { .. } => 2 } }
}

impl Empirical {
    fn varied<const N: usize>(&self, x: &Varied<N>, earth: Rotation) -> Triple<Gradient<N>> {
        let direction = match &self.direction {
            Direction::Inertial(u) => Triple::from(*u),
            Direction::Satellite(u) => Triple::from(*u).rotate_back(x.attitude),
            Direction::Following(u, law) => Triple::from(*u).rotate_back(pointing::attitude(law, x.at.p, x.at.v, earth, false)),
        };
        let k = self.sizes.number(x.at.date);
        let first = self.sizes.values().take(k).map(Size::count).sum();
        direction.scale(self.sizes.at(x.at.date).varied(x.at.date, first, x))
    }
}

impl Engine {
    /// How fast the mass changes while it burns.
    pub(crate) fn flow_varied<const N: usize>(&self, x: &Varied<N>) -> Gradient<N> {
        match self.thrust {
            Thrust::Basic { flow, .. } => x.own(1, flow),
            Thrust::Spherical { flow, .. } => self.vector(x).norm() * flow,
            _ => Gradient::constant(self.flow(x.at.date)),
        }
    }

    fn vector<const N: usize>(&self, x: &Varied<N>) -> Triple<Gradient<N>> {
        match &self.thrust {
            Thrust::Basic { unit, thrust, .. } => Triple::from(*unit).scale(x.own(0, *thrust)),
            Thrust::Scaled { nominal: n, factors: f, .. } => Triple([x.own(0, f.x) * n.x, x.own(1, f.y) * n.y, x.own(2, f.z) * n.z]),
            Thrust::Spherical { thrust, alpha, delta, .. } => {
                let ((sa, ca), (sd, cd)) = (x.own(1, *alpha).sin_cos(), x.own(2, *delta).sin_cos());
                Triple([ca * cd, sa * cd, sd]).scale(x.own(0, *thrust))
            }
            Thrust::Profile { .. } => self.thrust.at(x.at.date).into(),
        }
    }

    fn varied<const N: usize>(&self, x: &Varied<N>, earth: Rotation) -> Triple<Gradient<N>> {
        let q = self.attitude.as_ref().map_or(x.attitude, |law| pointing::attitude(law, x.at.p, x.at.v, earth, false));
        let vector = self.vector(x);
        let norm = vector.norm();
        if norm.v == 0.0 { return vector.scale(x.mass().inverse()).rotate_back(q); }
        vector.normalize().rotate_back(q).scale(norm / x.mass())
    }
}
