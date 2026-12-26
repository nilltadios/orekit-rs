//! Derivatives of the less common forces. They go through the same operations as Orekit's, which differ in places from those of the
//! accelerations themselves.
mod craft;
mod light;

use super::drag::{DRAG_COEFFICIENT, DRAG_FACTOR};
use super::{Craft, Direction, Empirical, Engine, Force, Ground, Light, Place, Satellite, Shadow, Size, Surface, Thrust};
use crate::atmosphere::msis::Seasons;
use crate::bodies::Body;
use crate::events::Measure;
use crate::frames::dual::Timed;
use crate::lof::Number;
use crate::math::gradient::{Gradient, Real, Triple};
use crate::math::{Rotation, Vector3};
use crate::parameters::Driver;
use crate::propagation::{air, pointing, Parameter, C2};
use crate::time::Epoch;
use std::f64::consts::FRAC_PI_2;

/// A satellite whose position and velocity are the first six of `N` variables; the parameters of the propagation follow.
pub(crate) struct Varied<'a, const N: usize> {
    pub at: &'a Satellite<'a>,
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
    /// The same for parameter `k` of this force, or that of another force which `shared` has for it.
    fn own(&self, shared: &[(usize, Parameter)], k: usize, value: f64) -> Gradient<N> {
        self.parameter(shared.iter().find(|s| s.0 == k).map_or(Parameter::Own { force: self.force, k }, |s| s.1), value)
    }
}

fn plus<const N: usize>(x: Gradient<N>, c: f64) -> Gradient<N> { x + Gradient::constant(c) }

/// Multiplies by a constant matrix.
fn turned<const N: usize>(u: Triple<Gradient<N>>, turn: impl Fn(Vector3) -> Vector3) -> Triple<Gradient<N>> { Gradient::moved(u, &turn, &turn) }

/// A parameter of a force: what propagations and estimations call it, and its name and numbers.
#[derive(Clone, Debug)]
pub struct Adjustable { pub parameter: Parameter, pub driver: Driver }

/// Parameters with names, for a force that keeps them in a table. All but the usual ones get their numbers from [`More::new`](super::More::new).
pub(super) fn tabled(drivers: Vec<Driver>) -> Vec<Adjustable> {
    drivers.into_iter().map(|driver| Adjustable { parameter: match driver.name.as_str() {
        DRAG_FACTOR => Parameter::DragFactor,
        DRAG_COEFFICIENT => Parameter::DragCoefficient,
        _ => Parameter::Own { force: 0, k: 0 },
    }, driver }).collect()
}

/// Small change of a coefficient of drag or light, or of a factor for them.
pub(crate) const COEFFICIENT: f64 = 0.125;
/// Small change of a thrust (N).
pub(crate) const THRUST: f64 = 0.03125;
/// Small change of a flow of propellant (kg/s).
pub(crate) const FLOW: f64 = 1.0 / 4096.0;
/// A flow of propellant changes the mass, and can only make it less.
pub(crate) const FLOWS_OUT: [f64; 2] = [f64::NEG_INFINITY, 0.0];
/// Small change of the gravitational coefficient of a body (m3/s2).
pub(crate) const ATTRACTION: f64 = (1_u64 << 32) as f64;

pub(crate) const CENTRAL_ATTRACTION: &str = "central attraction coefficient";
pub(crate) const LIGHT_FACTOR: &str = "global radiation factor";
pub(crate) const REFLECTION: &str = "reflection coefficient";

const ALL: [f64; 2] = Driver::FREE;
const POSITIVE: [f64; 2] = Driver::POSITIVE;

/// A number of a force as a parameter.
fn dial<'a>(parameter: Parameter, name: &str, value: &'a mut f64, scale: f64, limits: [f64; 2]) -> (Adjustable, &'a mut f64) {
    (Adjustable { parameter, driver: Driver::of(name, *value, scale, limits) }, value)
}

/// The same for a value that Orekit takes from the user only after it has set the reference.
fn from(reference: f64, (mut a, value): (Adjustable, &mut f64)) -> (Adjustable, &mut f64) { a.driver.reference = reference; (a, value) }

fn craft<'a>(c: &'a mut Craft) -> Vec<(Adjustable, &'a mut f64)> {
    use Parameter::{Absorption, LightFactor, ReflectionCoefficient};
    const SHARE: [f64; 2] = [0.0, 1.0];
    let (factor, surface) = match c { Craft::Sphere { factor, surface, .. } => (factor, Some(surface)), Craft::Panels { factor, .. } => (factor, None) };
    let mut all = vec![from(1.0, dial(LightFactor, LIGHT_FACTOR, factor, COEFFICIENT, POSITIVE))];
    match surface {
        None => {}
        Some(Surface::Single { reflection }) => all.push(dial(ReflectionCoefficient, REFLECTION, reflection, COEFFICIENT, ALL)),
        Some(Surface::Classical { absorption, specular } | Surface::Cnes95 { absorption, specular }) =>
            all.extend([dial(Absorption, "absorption coefficient", absorption, COEFFICIENT, SHARE), dial(ReflectionCoefficient, REFLECTION, specular, COEFFICIENT, SHARE)]),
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
                let chosen = hull.parameters.iter().filter(|a| x.parameters.contains(&a.parameter)).count();
                let rho = if 6 + chosen + x.with_mass as usize > 8 {
                    let place = Triple::<Gradient<3>>::variables(0, x.at.p).0;
                    air::widened(atmosphere.density_with_derivatives_in_gcrf(ground.earth, ellipsoid, x.at.date.into(), place, &ground.spin, seasons))
                } else {
                    air::density(|p| atmosphere.density(ground.earth, ellipsoid, x.at.date, p, &ground.spin, seasons), fixed, &ground.spin)
                };
                let Some(shape) = hull.at(x.at.date) else { return Some(Triple([Gradient::constant(f64::NAN); 3])) };
                let part = |k: usize| x.parameter(hull.parameters[k].parameter, hull.value(k));
                shape.hull.varied(x, part(shape.factor), || part(shape.coefficient), rho, air::wind(fixed, x.at.v, &ground.spin))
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

    /// The parameters that the force keeps in a table; all others are single numbers of it.
    pub(super) fn table(&mut self) -> Option<&mut Vec<Adjustable>> {
        match self { Self::Air { hull, .. } => Some(&mut hull.parameters), Self::Empirical(e) => Some(&mut e.parameters), _ => None }
    }

    /// The parameters of force `number`, each once, in Orekit's order.
    pub fn adjustable(&self, number: usize) -> Vec<Adjustable> {
        match self {
            Self::Air { hull, .. } => hull.parameters.clone(),
            Self::Empirical(e) => e.parameters.clone(),
            _ => self.clone().dials(number).into_iter().map(|d| d.0).collect(),
        }
    }

    /// Changes a parameter wherever it occurs.
    pub(crate) fn adjust(&mut self, number: usize, parameter: Parameter, value: f64) {
        if let Some(table) = self.table() { for a in table { if a.parameter == parameter { a.driver.set(value); } } return; }
        for (a, place) in self.dials(number) { if a.parameter == parameter { *place = value; } }
    }

    /// Gives parameter `k` of force `number` the value of a driver, and also its selection if it is kept.
    pub(crate) fn put(&mut self, number: usize, k: usize, driver: &Driver) {
        if let Some(table) = self.table() { table[k].driver = driver.clone(); return; }
        if let Some((_, place)) = self.dials(number).into_iter().nth(k) { *place = driver.value(); }
    }

    /// Makes parameter `k` one that another force has too, for forces that can have the same names as others.
    pub(crate) fn share(&mut self, k: usize, parameter: Parameter) {
        if let Some(table) = self.table() { table[k].parameter = parameter; return; }
        match self { Self::Engine(e) => e.shared.push((k, parameter)), Self::Solar(s) => s.shared.push((k, parameter)), _ => {} }
    }

    /// The parameters that are numbers of the force, and where they are.
    fn dials(&mut self, number: usize) -> Vec<(Adjustable, &mut f64)> {
        // one of this force alone, unless another one has the same name
        let numbered = |shared: &[(usize, Parameter)], k: usize| shared.iter().find(|s| s.0 == k).map_or(Parameter::Own { force: number, k }, |s| s.1);
        let own = Parameter::Own { force: number, k: 0 };
        match self {
            Self::LenseThirring { gm } => vec![dial(Parameter::CentralAttraction, CENTRAL_ATTRACTION, gm, ATTRACTION, POSITIVE)],
            Self::DeSitter { gm, .. } => vec![dial(Parameter::Attraction(Body::Sun), "Sun attraction coefficient", gm, ATTRACTION, POSITIVE)],
            Self::OnlyJ2 { .. } | Self::Falling(_) | Self::Air { .. } | Self::Empirical(_) => Vec::new(),
            Self::Light(l) => craft(&mut l.craft),
            Self::Rediffused(r) => craft(&mut r.craft),
            // Orekit looks for all of them unless it is told not to
            Self::Solar(s) => {
                let (reference, names, shared) = (s.reference, s.names(), s.shared.clone());
                names.zip(s.parameters_mut()).enumerate().map(|(k, (name, v))| {
                    let (mut a, v) = from(reference, dial(numbered(&shared, k), &name, v, 1.0 / (1 << 22) as f64, ALL));
                    a.driver.selected = true;
                    (a, v)
                }).collect()
            }
            Self::Engine(Engine { thrust, name, shared, .. }) => {
                let called = |what: &str| name.as_ref().map_or(String::new(), |name| format!("{name}{what}"));
                let mut all = match thrust {
                    Thrust::Basic { thrust, flow, .. } => vec![dial(own, &called("thrust"), thrust, THRUST, POSITIVE), dial(own, &called("flow rate"), flow, FLOW, FLOWS_OUT)],
                    Thrust::Scaled { factors: f, .. } => [("TX", &mut f.x), ("TY", &mut f.y), ("TZ", &mut f.z)].map(|(axis, f)| from(1.0, dial(own, &called(&format!("{axis} scale factor")), f, THRUST, ALL))).into(),
                    Thrust::Spherical { thrust, alpha, delta, .. } => vec![dial(own, &called("thrust magnitude"), thrust, THRUST, POSITIVE), dial(own, &called("thrust alpha"), alpha, 1.0, ALL),
                        dial(own, &called("thrust declination"), delta, 1.0, [-FRAC_PI_2, FRAC_PI_2])],
                    Thrust::Profile { .. } => Vec::new(),
                };
                for (k, (a, _)) in all.iter_mut().enumerate() { a.parameter = numbered(shared, k); }
                all
            }
        }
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
    /// The size, given parameter `k` by `parameter(k)` for each `k` that it takes.
    fn varied<const N: usize>(&self, date: Epoch, takes: &[usize], parameter: impl Fn(usize) -> Gradient<N>) -> Gradient<N> {
        match self {
            Self::Polynomial { reference } => {
                let dt = date.since(*reference);
                takes.iter().rev().fold(Gradient::ZERO, |sum, &k| sum + (sum * dt + parameter(k)))
            }
            Self::Harmonic { reference, omega } => parameter(takes[0]) * plus(parameter(takes[1]), date.since(*reference) * omega).sin_cos().0,
        }
    }
}

impl Empirical {
    fn varied<const N: usize>(&self, x: &Varied<N>, earth: Rotation) -> Triple<Gradient<N>> {
        let direction = match &self.direction {
            Direction::Inertial(u) => Triple::from(*u),
            Direction::Satellite(u) => Triple::from(*u).rotate_back(x.attitude),
            Direction::Following(u, law) => Triple::from(*u).rotate_back(pointing::turning(law, x.at, earth, false)),
        };
        let (size, takes) = self.size(x.at.date);
        direction.scale(size.varied(x.at.date, takes, |k| x.parameter(self.parameters[k].parameter, self.parameters[k].driver.value())))
    }
}

impl Engine {
    /// Whether a parameter is one of its thrust, if it is force `number`.
    pub(crate) fn has(&self, number: usize, p: Parameter) -> bool { matches!(p, Parameter::Own { force, .. } if force == number) || self.shared.iter().any(|s| s.1 == p) }

    /// How fast the mass changes while it burns.
    pub(crate) fn flow_varied<const N: usize>(&self, x: &Varied<N>) -> Gradient<N> {
        match self.thrust {
            Thrust::Basic { flow, .. } => x.own(&self.shared, 1, flow),
            Thrust::Spherical { flow, .. } => self.vector(x).norm() * flow,
            _ => Gradient::constant(self.flow(x.at.date)),
        }
    }

    fn vector<const N: usize>(&self, x: &Varied<N>) -> Triple<Gradient<N>> {
        let own = |k: usize, value: f64| x.own(&self.shared, k, value);
        match &self.thrust {
            Thrust::Basic { unit, thrust, .. } => Triple::from(*unit).scale(own(0, *thrust)),
            Thrust::Scaled { nominal: n, factors: f, .. } => Triple([own(0, f.x) * n.x, own(1, f.y) * n.y, own(2, f.z) * n.z]),
            Thrust::Spherical { thrust, alpha, delta, .. } => {
                let ((sa, ca), (sd, cd)) = (own(1, *alpha).sin_cos(), own(2, *delta).sin_cos());
                Triple([ca * cd, sa * cd, sd]).scale(own(0, *thrust))
            }
            Thrust::Profile { .. } => self.thrust.at(x.at.date).into(),
        }
    }

    fn varied<const N: usize>(&self, x: &Varied<N>, earth: Rotation) -> Triple<Gradient<N>> {
        let q = self.attitude.as_ref().map_or(x.attitude, |law| pointing::turning(law, x.at, earth, false));
        let vector = self.vector(x);
        let norm = vector.norm();
        if norm.v == 0.0 { return vector.scale(x.mass().inverse()).rotate_back(q); }
        vector.normalize().rotate_back(q).scale(norm / x.mass())
    }
}
