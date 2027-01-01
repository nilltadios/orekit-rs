//! Orbits that also know how their elements change, as Orekit's `Orbit`: when forces other than the attraction of the
//! central body act, the rates of the elements hold their acceleration.
use super::smooth::{anomaly_on, argument, kepler_ahead, no_argument, no_change, no_hyperbola, Origin, Smooth};
use super::field::{FieldElements, FieldOrbit};
use super::{cartesian, mean_motion, no_angle, Anomaly, Circular, Elements, Equinoctial, Keplerian, Partials};
use crate::errors::{Error, Hipparchus, Orekit};
use crate::frames::dual::{Dual, Timed};
use crate::math::fast::{atan, pow, sin_cos, tan};
use crate::math::gradient::{Gradient, Real, Triple};
use crate::math::matrix::{least_squares, Matrix6, IDENTITY};
use crate::math::second::Second;
use crate::math::Vector3;
use crate::lof::{Axis, Number};
use crate::propagation::Variables;
use crate::time::{Epoch, TimeOffset};
use std::array::from_fn;
use std::f64::consts::PI;

/// An orbit at one date.
#[derive(Clone, Copy, Debug)]
pub struct Orbit {
    /// Attraction of the central body (m^3/s^2).
    pub mu: f64,
    pub variables: Variables,
    /// Position and velocity, or elements in the order of [`Elements::elements`].
    pub values: [f64; 6],
    /// The rates of the values.
    pub rates: [f64; 6],
    pub position: Vector3,
    pub velocity: Vector3,
    /// The acceleration, if the orbit was made from it.
    acceleration: Option<Vector3>,
    /// For Cartesian orbits made from equinoctial elements: ex, ey and the longitude argument, their rates and the kind of the longitude. Orekit goes back to elements from these.
    memory: Option<([f64; 3], [f64; 3], Anomaly)>,
    /// Whether other forces than the attraction of the central body act.
    pub forced: bool,
}

/// What the other sets of elements are computed from: equinoctial elements with the true longitude argument and their
/// rates, and the inclination.
pub(super) struct Common { pub values: [f64; 6], pub rates: [f64; 6], i: f64 }

fn split([a, b, c, d, e, f]: [f64; 6]) -> (Vector3, Vector3) { (Vector3::new(a, b, c), Vector3::new(d, e, f)) }

fn join(p: Vector3, v: Vector3) -> [f64; 6] { [p.x, p.y, p.z, v.x, v.y, v.z] }

/// Attraction of the central body.
fn central(p: Vector3, mu: f64) -> Vector3 { let r2 = p.norm_sq(); p.scale(-mu / (r2 * r2.sqrt())) }

/// Whether an acceleration differs from the attraction of the central body.
pub(super) fn is_forced(p: Vector3, a: Vector3, mu: f64) -> bool {
    let tolerance = mu * 1e-9;
    let scaled = a.scale(p.norm_sq());
    !(scaled.norm() < tolerance) && (scaled + p.normalize().scale(mu)).norm() > tolerance
}

/// Whether the satellite moves straight up or down or stands still, for which Orekit has no elements.
pub(crate) fn is_fall(p: Vector3, v: Vector3) -> bool { p.cross(v).norm_sq() == 0.0 }

impl Variables {
    /// The kind of angle; elements only.
    pub fn angle(self) -> Option<Anomaly> { match self { Self::Cartesian => None, Self::Keplerian(k) | Self::Circular(k) | Self::Equinoctial(k) => Some(k) } }

    /// The same variables with another kind of angle.
    pub fn with_angle(self, kind: Anomaly) -> Self {
        match self { Self::Cartesian => self, Self::Keplerian(_) => Self::Keplerian(kind), Self::Circular(_) => Self::Circular(kind), Self::Equinoctial(_) => Self::Equinoctial(kind) }
    }

    /// The name that Orekit gives the kind of orbit.
    pub fn name(self) -> &'static str { match self { Self::Cartesian => "CARTESIAN", Self::Keplerian(_) => "KEPLERIAN", Self::Circular(_) => "CIRCULAR", Self::Equinoctial(_) => "EQUINOCTIAL" } }

    fn same_set(self, other: Self) -> bool { std::mem::discriminant(&self) == std::mem::discriminant(&other) }
}

/// Converts the angle `x` of elements, with numbers that carry derivatives. That of an open orbit follows other equations, but only Keplerian elements have one.
fn turn<T: Smooth>(variables: Variables, open: bool, [e, ex, ey]: [T; 3], x: T, to: Anomaly) -> Result<T, Error> {
    match variables {
        Variables::Cartesian => Err(no_angle()),
        Variables::Keplerian(from) => anomaly_on(open, from, x, e, to),
        Variables::Circular(from) => argument(Origin::Latitude, from, x, ex, ey, to),
        Variables::Equinoctial(from) => argument(Origin::Longitude, from, x, ex, ey, to),
    }
}

/// The tangent of half the inclination, not a number for an equatorial orbit that goes backwards.
fn half_tan(i: f64) -> f64 { if (i - PI).abs() < 1.0e-10 { f64::NAN } else { tan(0.5 * i) } }

/// The rate of the angle in two-body motion.
fn kepler_rate(variables: Variables, y: &[f64; 6], mu: f64) -> f64 {
    let n = if let Variables::Keplerian(_) = variables { mean_motion(y[0], mu) } else { (mu / y[0]).sqrt() / y[0] };
    let (k, open) = match variables {
        Variables::Keplerian(kind) if kind != Anomaly::Mean => {
            let truth = Keplerian::new(*y, kind).angle(Anomaly::True);
            (1.0 + y[1] * sin_cos(truth).1, (1.0 - y[1] * y[1]).abs())
        }
        Variables::Circular(Anomaly::True) | Variables::Equinoctial(Anomaly::True) => {
            let (s, c) = sin_cos(y[5]);
            (1.0 + y[1] * c + y[2] * s, 1.0 - y[1] * y[1] - y[2] * y[2])
        }
        Variables::Circular(Anomaly::Eccentric) | Variables::Equinoctial(Anomaly::Eccentric) => {
            let (s, c) = sin_cos(y[5]);
            return n * (1.0 / (1.0 - y[1] * c - y[2] * s));
        }
        _ => return n,
    };
    if variables.angle() == Some(Anomaly::Eccentric) { n * k / open } else { n * k * k / (open * open.sqrt()) }
}

/// Calls a function with the elements of these variables as `$k`; Cartesian ones give `$cartesian`.
macro_rules! with_elements {
    ($variables:expr, $values:expr, $k:ident => $body:expr, $cartesian:expr) => {
        match $variables {
            Variables::Cartesian => $cartesian,
            Variables::Keplerian(kind) => { let $k = Keplerian::new($values, kind); $body }
            Variables::Circular(kind) => { let $k = Circular::new($values, kind); $body }
            Variables::Equinoctial(kind) => { let $k = Equinoctial::new($values, kind); $body }
        }
    };
}

impl Orbit {
    /// An orbit on which only the central body acts.
    pub fn new(variables: Variables, values: [f64; 6], mu: f64) -> Result<Self, Error> {
        if variables == Variables::Cartesian { let (p, v) = split(values); return Self::from_motion(variables, p, v, Vector3::ZERO, mu); }
        with_elements!(variables, values, k => k.check()?, ());
        // the anomaly of a hyperbola, which Orekit cannot always find
        if variables == Variables::Keplerian(Anomaly::Mean) && values[0] < 0.0 && values[1] > 1.0 && Keplerian::new(values, Anomaly::Mean).angle(Anomaly::True).is_nan() { return Err(no_hyperbola()); }
        Ok(Self::unseen(variables, values, mu))
    }
    /// The same even where there is none, for a law that may not look at it.
    pub(crate) fn unseen(variables: Variables, values: [f64; 6], mu: f64) -> Self { Self::accept(variables, values, from_fn(|i| if i == 5 { kepler_rate(variables, &values, mu) } else { 0.0 }), mu) }

    /// For Cartesian coordinates, the rates are the velocity and the acceleration.
    pub fn with_rates(variables: Variables, values: [f64; 6], rates: [f64; 6], mu: f64) -> Result<Self, Error> {
        if variables == Variables::Cartesian { let (p, v) = split(values); return Self::from_motion(variables, p, v, split(rates).1, mu); }
        with_elements!(variables, values, k => k.check()?, ());
        Ok(Self::accept(variables, values, rates, mu))
    }

    /// The orbit with these elements even where Orekit refuses to make one from them: it can still get there from other orbits.
    pub(crate) fn accept(variables: Variables, values: [f64; 6], rates: [f64; 6], mu: f64) -> Self {
        let (position, velocity) = with_elements!(variables, values, k => k.position_velocity(mu), split(values));
        let forced = rates[..5].iter().any(|&r| r != 0.0) || (rates[5] - kepler_rate(variables, &values, mu)).abs() > 1e-15;
        Self { mu, variables, values, rates, position, velocity, acceleration: None, memory: None, forced }
    }

    /// The orbit through a position and velocity with an acceleration, which if zero stands for the attraction of the
    /// central body. The kind of angle is the one Orekit then uses, whatever `variables` says.
    pub fn from_motion(variables: Variables, p: Vector3, v: Vector3, a: Vector3, mu: f64) -> Result<Self, Error> {
        // Orekit cannot find a direction from the center itself, but refuses it for elements that are closed first
        if p == Vector3::ZERO && matches!(variables, Variables::Cartesian | Variables::Keplerian(_)) && !(a.scale(p.norm_sq()).norm() < mu * 1e-9) { return Err(Hipparchus::CannotNormalizeAZeroNormVector.into()); }
        let forced = is_forced(p, a, mu);
        Self::through(variables, p, v, if a.norm_sq() == 0.0 { central(p, mu) } else { a }, forced, mu)
    }

    fn through(variables: Variables, position: Vector3, velocity: Vector3, a: Vector3, forced: bool, mu: f64) -> Result<Self, Error> {
        use Anomaly::{Eccentric, Mean, True};
        let (p, v) = (position, velocity);
        let variables = variables.with_angle(if let Variables::Keplerian(_) = variables { Eccentric } else { True });
        let values = match variables {
            Variables::Cartesian => join(p, v),
            Variables::Keplerian(kind) => Keplerian::from_state(p, v, mu, kind)?.elements(),
            Variables::Circular(kind) => Circular::from_state(p, v, mu, kind)?.elements(),
            Variables::Equinoctial(kind) => Equinoctial::from_state(p, v, mu, kind)?.elements(),
        };
        let mut rates = join(v, a);
        if let Some(angle) = variables.angle() {
            rates = from_fn(|i| if i == 5 { kepler_rate(variables, &values, mu) } else { 0.0 });
            if forced {
                let (mean, partials) = with_elements!(variables, values, k => (k.angle(Mean), k.jacobian(Mean, mu, p, v)), return Err(no_angle()));
                let r2 = p.norm_sq();
                let r3 = if let Variables::Equinoctial(_) = variables { pow(r2, 1.5) } else { r2.sqrt() * r2 };
                let extra = a - p.scale(-mu / r3);
                rates = from_fn(|i| {
                    let d = partials.velocity[i];
                    let x = if i == 5 { mean_motion(values[0], mu) + d.x * extra.x } else { d.x * extra.x };
                    x + d.y * extra.y + d.z * extra.z
                });
                let dual = |i: usize| Dual { v: values[i], d: rates[i] };
                let x = turn(variables.with_angle(Mean), values[0] < 0.0, [dual(1), dual(1), dual(2)], Dual { v: mean, d: rates[5] }, angle)?;
                // on a hyperbola, what is not a number never ends Orekit's iteration
                if variables.same_set(Variables::Keplerian(Mean)) && values[0] < 0.0 && x.v.is_nan() { return Err(no_hyperbola()); }
                rates[5] = x.d;
            }
        }
        Ok(Self { mu, variables, values, rates, position, velocity, acceleration: Some(a), memory: None, forced })
    }

    /// A Cartesian orbit that was made from equinoctial elements remembers these ex, ey and true longitude argument, and their rates.
    pub(crate) fn remembering(self, [values, rates]: [[f64; 3]; 2]) -> Self { Self { memory: Some((values, rates, Anomaly::True)), ..self } }

    /// Whether position, velocity and elements do not say everything about it: it has rates that are not those of two-body motion, or remembers the
    /// elements it was made from.
    pub(crate) fn is_more(&self) -> bool { self.forced || self.memory.is_some() }

    /// Whether Orekit can compute the position.
    fn has_place(&self) -> Result<(), Error> { if self.acceleration.is_some() { Ok(()) } else { self.converges() } }

    /// Whether Orekit's iteration from a mean argument ends.
    pub(crate) fn converges(&self) -> Result<(), Error> {
        match self.variables {
            Variables::Circular(Anomaly::Mean) if Circular::new(self.values, Anomaly::Mean).angle(Anomaly::Eccentric).is_nan() => Err(no_argument(Origin::Latitude)),
            Variables::Equinoctial(Anomaly::Mean) if Equinoctial::new(self.values, Anomaly::Mean).angle(Anomaly::Eccentric).is_nan() => Err(no_argument(Origin::Longitude)),
            // nor does it for the anomaly of a hyperbola that is no number
            Variables::Keplerian(Anomaly::Mean) if self.values[1] > 1.0 && self.position.x.is_nan() && Keplerian::new(self.values, Anomaly::Mean).angle(Anomaly::True).is_nan() => Err(no_hyperbola()),
            _ => Ok(()),
        }
    }

    /// The angle of the elements and its rate, for another kind; Cartesian coordinates have none.
    pub fn angle(&self, kind: Anomaly) -> Result<(f64, f64), Error> {
        let x = self.angle_alone(kind)?;
        if self.variables.angle() == Some(kind) { return Ok((x, self.rates[5])); }
        Ok((x, self.turned(kind)?.d))
    }

    /// The angle as it comes with its rate, which can have other last digits.
    pub(super) fn turned(&self, kind: Anomaly) -> Result<Dual, Error> {
        let dual = |i: usize| Dual { v: self.values[i], d: self.rates[i] };
        if self.variables.angle() == Some(kind) { return Ok(dual(5)); }
        turn(self.variables, self.values[0] < 0.0, [dual(1), dual(1), dual(2)], dual(5), kind)
    }

    pub(crate) fn angle_alone(&self, kind: Anomaly) -> Result<f64, Error> {
        let x = with_elements!(self.variables, self.values, k => k.angle(kind), return Err(no_angle()));
        if x.is_nan() && self.variables.angle() != Some(kind) { self.converges()?; }
        Ok(x)
    }

    /// Partial derivatives of the elements with this kind of angle with respect to position and velocity.
    fn partials(&self, kind: Anomaly) -> Result<Partials, Error> {
        self.has_place()?;
        Ok(with_elements!(self.variables, self.values, k => k.jacobian(kind, self.mu, self.position, self.velocity), return Err(no_angle())))
    }

    /// Derivatives of these variables with respect to position and velocity.
    pub(crate) fn jacobian(&self, variables: Variables) -> Result<Matrix6, Error> {
        let Some(kind) = variables.angle() else { return Ok(IDENTITY) };
        Ok(self.convert(variables)?.partials(kind)?.matrix())
    }

    /// Changes of the variables that belong to one of the position (m), and of the velocity for the same energy. Not where the derivatives do not exist.
    pub fn scales(&self, position: f64) -> Result<[f64; 6], Error> {
        let speed = self.mu * position / (self.velocity.norm() * self.position.norm_sq());
        let scales = self.jacobian(self.variables.with_angle(Anomaly::True))?.map(|[a, b, c, d, e, f]| {
            a.abs() * position + b.abs() * position + c.abs() * position + d.abs() * speed + e.abs() * speed + f.abs() * speed
        });
        if scales.iter().any(|s| s.is_nan()) { return Err(Error::new(Orekit::SingularJacobianForOrbitType, [self.variables.name().into()])); }
        Ok(scales)
    }

    /// Two-body mean motion (rad/s).
    pub fn mean_motion(&self) -> f64 { mean_motion(self.semi_major_axis(), self.mu) }

    pub(crate) fn semi_major_axis(&self) -> f64 {
        if self.variables != Variables::Cartesian { return self.values[0]; }
        let r = self.position.norm();
        r / (2.0 - r * self.velocity.norm_sq() / self.mu)
    }

    /// Semi-major axis (m), eccentricity and inclination (rad); there must be an orbital plane.
    pub fn shape(&self) -> Result<[f64; 3], Error> {
        let (a, y) = (self.semi_major_axis(), &self.values);
        let size = |x: f64, y: f64| (x * x + y * y).sqrt();
        Ok(match self.variables {
            Variables::Keplerian(_) => [a, y[1], y[2]],
            Variables::Circular(_) => [a, size(y[1], y[2]), y[3]],
            Variables::Equinoctial(_) => [a, size(y[1], y[2]), 2.0 * atan(size(y[3], y[4]))],
            Variables::Cartesian => {
                let (p, v, mu_a) = (self.position, self.velocity, self.mu * a);
                let momentum = p.cross(v);
                let e = if a > 0.0 { size(p.norm() * v.norm_sq() / self.mu - 1.0, p.dot(v) / mu_a.sqrt()) } else { (1.0 - momentum.norm_sq() / mu_a).sqrt() };
                if is_fall(p, v) { return Err(Hipparchus::ZeroNorm.into()); }
                [a, e, Vector3::PLUS_K.angle(momentum)]
            }
        })
    }

    /// Derivative of the two-body mean motion with respect to the semi-major axis.
    pub(crate) fn mean_motion_slope(&self) -> f64 { -1.5 * self.mean_motion() / self.semi_major_axis() }

    /// The acceleration (m/s^2) by other forces than the attraction of the central body.
    pub fn extra_acceleration(&self) -> Result<Vector3, Error> {
        if self.variables == Variables::Cartesian {
            let r = self.position.norm();
            return Ok(self.given_acceleration()? + self.position.scale(self.mu / (r * r * r)));
        }
        let rows = self.partials(Anomaly::Mean)?.matrix();
        let mut columns: Matrix6 = from_fn(|j| from_fn(|i| rows[i][j]));
        let mut y = self.rates;
        y[5] = self.angle(Anomaly::Mean)?.1 - mean_motion(self.values[0], self.mu);
        let mut x = [0.0; 6];
        if least_squares(&mut columns, &mut y, &mut x, 0.0) { return Ok(split(x).1); }
        // the derivatives do not exist for some circular and equatorial orbits: only a true zero stops Orekit, `x` holds the diagonal here
        if x.contains(&0.0) { Err(Hipparchus::SingularMatrix.into()) } else { Ok(Vector3::new(f64::NAN, f64::NAN, f64::NAN)) }
    }

    /// That of Cartesian coordinates.
    fn given_acceleration(&self) -> Result<Vector3, Error> { self.acceleration.ok_or_else(|| Error::unchecked("an orbit without acceleration")) }

    /// There is none for elements that are not numbers if the angle must be converted.
    pub fn acceleration(&self) -> Result<Vector3, Error> {
        if let Some(a) = self.acceleration { return Ok(a); }
        self.has_place()?;
        let central = central(self.position, self.mu);
        if self.forced { Ok(central + self.extra_acceleration()?) } else { Ok(central) }
    }

    /// The same orbit in other variables. The kind of angle is the one Orekit uses after a conversion.
    pub fn convert(&self, variables: Variables) -> Result<Self, Error> {
        if self.variables.same_set(variables) { return Ok(*self); }
        if let Variables::Cartesian | Variables::Keplerian(_) = variables {
            let orbit = Self::through(variables, self.position, self.velocity, self.acceleration()?, self.forced, self.mu)?;
            let (Variables::Cartesian, Variables::Equinoctial(kind)) = (variables, self.variables) else { return Ok(orbit) };
            // Orekit asks for the rate only later, and that may fail alone
            self.angle_alone(Anomaly::True)?;
            let part = |[_, x, y, _, _, l]: [f64; 6]| [x, y, l];
            return Ok(Self { memory: Some((part(self.values), part(self.rates), kind)), ..orbit });
        }
        if let (Variables::Circular(_), Variables::Cartesian) = (variables, self.variables) && is_fall(self.position, self.velocity) { return Err(Hipparchus::ZeroNorm.into()); }
        let Common { values: q, rates: d, i } = self.common()?;
        let variables = variables.with_angle(Anomaly::True);
        let (mut values, mut rates) = (q, d);
        if let Variables::Circular(kind) = variables {
            values = Circular::from_equinoctial(&Equinoctial::new(q, Anomaly::True), i, kind).elements();
            let h2 = q[3] * q[3] + q[4] * q[4];
            let h = h2.sqrt();
            let (s, c) = if h == 0.0 { sin_cos(values[4]) } else { (q[4] / h, q[3] / h) };
            let node = (q[3] * d[4] - q[4] * d[3]) / h2;
            let i_rate = 2.0 * (c * d[3] + s * d[4]) / (1.0 + h2);
            let (x, y) = (d[1] + q[2] * node, d[2] - q[1] * node);
            rates = [d[0], x * c + y * s, y * c - x * s, i_rate, node, d[5] - node];
        }
        if !self.forced {
            // the rates of the inclination vector are not numbers where it is not defined itself
            let backward = matches!(variables, Variables::Equinoctial(_)) && !matches!(self.variables, Variables::Cartesian) && half_tan(i).is_nan();
            rates = from_fn(|i| if i == 5 { kepler_rate(variables, &values, self.mu) } else if i > 2 && backward { f64::NAN } else { 0.0 });
        }
        Ok(Self::accept(variables, values, rates, self.mu))
    }

    /// Equinoctial elements with the true longitude argument.
    pub(crate) fn equinoctial(&self) -> Result<[f64; 6], Error> { self.common().map(|c| c.values) }

    /// Mean longitude argument.
    pub(crate) fn mean_longitude(&self) -> Result<f64, Error> {
        let y = &self.values;
        Ok(match self.variables {
            Variables::Cartesian => { let q = self.equinoctial()?; Equinoctial::new(q, Anomaly::True).angle(Anomaly::Mean) }
            Variables::Keplerian(_) => y[3] + y[4] + self.angle(Anomaly::Mean)?.0,
            Variables::Circular(_) => self.angle(Anomaly::Mean)?.0 + y[4],
            Variables::Equinoctial(_) => self.angle(Anomaly::Mean)?.0,
        })
    }

    /// The equinoctial elements that a Cartesian orbit was made from, as far as Orekit uses them again.
    pub(super) fn remembered(&self) -> Option<Self> {
        let (values, rates, kind) = self.memory?;
        let whole = |[x, y, l]: [f64; 3]| [0.0, x, y, 0.0, 0.0, l];
        Some(Self { variables: Variables::Equinoctial(kind), values: whole(values), rates: whole(rates), memory: None, ..*self })
    }

    pub(super) fn common(&self) -> Result<Common, Error> {
        let (y, d) = (self.values, self.rates);
        let zero = [0.0; 6];
        // Orekit asks for the rate only if there are other forces, and that may fail alone
        let (truth, truth_rate) = if self.variables == Variables::Cartesian { (0.0, 0.0) } else if self.forced { self.angle(Anomaly::True)? } else { (self.angle_alone(Anomaly::True)?, 0.0) };
        Ok(match self.variables {
            Variables::Equinoctial(_) => {
                let i = 2.0 * atan((y[3] * y[3] + y[4] * y[4]).sqrt());
                Common { values: [y[0], y[1], y[2], y[3], y[4], truth], rates: [d[0], d[1], d[2], d[3], d[4], truth_rate], i }
            }
            Variables::Keplerian(kind) => {
                let values = Equinoctial::from_keplerian(&Keplerian::new(y, kind), Anomaly::True).elements();
                let ((s, c), (sn, cn), turn) = (sin_cos(y[3] + y[4]), sin_cos(y[4]), d[3] + d[4]);
                let t = half_tan(y[2]);
                let rates = [d[0], d[1] * c - y[1] * s * turn, d[1] * s + y[1] * c * turn, 0.5 * (1.0 + t * t) * cn * d[2] - t * sn * d[4],
                    0.5 * (1.0 + t * t) * sn * d[2] + t * cn * d[4], turn + truth_rate];
                Common { values, rates, i: y[2] }
            }
            Variables::Circular(kind) => {
                let k = Circular::new(y, kind);
                let (s, c) = sin_cos(k.node);
                let values = Equinoctial { longitude: truth + k.node, ..k.equinoctial((s, c)) }.elements();
                let (x, z) = (d[1] - k.ey * d[4], d[2] + k.ex * d[4]);
                let t = half_tan(k.i);
                let rates = [d[0], x * c - z * s, z * c + x * s, 0.5 * c * (1.0 + t * t) * d[3] - s * t * d[4], 0.5 * s * (1.0 + t * t) * d[3] + c * t * d[4], truth_rate + d[4]];
                Common { values, rates, i: k.i }
            }
            Variables::Cartesian => {
                let (p, v) = (self.position, self.velocity);
                let mut values = Equinoctial::from_cartesian_orbit(p, v, self.mu, Anomaly::True)?.elements();
                let former = self.remembered();
                if let Some(former) = former { (values[1], values[2], values[5]) = (former.values[1], former.values[2], former.angle_alone(Anomaly::True)?); }
                let i = Vector3::PLUS_K.angle(p.cross(v));
                if !self.forced { return Ok(Common { values, rates: zero, i }); }
                let a = self.given_acceleration()?;
                let [ex, ey, longitude] = if let Some(former) = former { [former.rates[1], former.rates[2], former.angle(Anomaly::True)?.1] } else {
                    let d = Self::from_motion(Variables::Equinoctial(Anomaly::True), p, v, a, self.mu)?.rates;
                    [d[1], d[2], d[5]]
                };
                let [a, hx, hy] = cartesian_rates(p, v, a, self.mu);
                Common { values, rates: [a, ex, ey, hx, hy, longitude], i }
            }
        })
    }

    /// The orbit `dt` seconds later, if the acceleration by other forces stays the same.
    pub fn shifted(&self, dt: f64) -> Result<Self, Error> {
        // Orekit rounds the time to attoseconds, but not for Cartesian orbits. A negative time that rounds to none is -1 s and a
        // whole second of attoseconds then, which is not zero for it.
        if self.variables == Variables::Cartesian { return self.shifted_by(dt); }
        let t = TimeOffset::from_f64(dt);
        self.moved(t.to_f64(), t == TimeOffset::ZERO)
    }

    /// Whether Orekit can move the orbit to a date at all. One that is no number has no solution of Kepler's equation, for which only Keplerian elements do not look.
    pub(crate) fn moves_to(&self, date: Epoch) -> Result<(), Error> {
        if !date.0.is_nan() { return Ok(()); }
        Err(match self.variables {
            Variables::Keplerian(_) => return Ok(()),
            Variables::Cartesian => no_change(self.semi_major_axis() < 0.0),
            Variables::Circular(_) => no_argument(Origin::Latitude),
            Variables::Equinoctial(_) => no_argument(Origin::Longitude),
        })
    }

    /// The same without rounding the time, as Orekit does if it is exact.
    pub(crate) fn shifted_by(&self, dt: f64) -> Result<Self, Error> { self.moved(dt, dt == 0.0) }

    fn moved(&self, dt: f64, still: bool) -> Result<Self, Error> {
        let mu = self.mu;
        if still {
            // Orekit makes a new orbit, from the elements even if this one was not, and refuses hyperbolas then
            if let (Variables::Cartesian, Some(a)) = (self.variables, self.acceleration) { return Self::from_motion(self.variables, self.position, self.velocity, a, mu); }
            return Self::with_rates(self.variables, self.values, self.rates, mu);
        }
        let ahead = self.kepler_shifted(dt)?.with_kind_of(self)?;
        if !self.forced { return Ok(ahead); }
        ahead.has_place()?;
        let extra = self.extra_acceleration()?;
        let v = extra.scale(dt) + ahead.velocity;
        let p = extra.scale(dt * dt / 2.0) + ahead.position;
        let r2 = p.norm_sq();
        Self::from_motion(self.variables, p, v, extra + ahead.position.scale(-mu / (r2 * r2.sqrt())), mu)
    }

    /// The position `dt` seconds later. As in Orekit it exists even where there is no orbit like this one through it, and may be no number; there is none where Kepler's equation has no solution.
    pub(crate) fn position_after(&self, dt: f64) -> Result<Vector3, Error> {
        let reached = |orbit: &Self| -> Result<Vector3, Error> {
            if orbit.position.x.is_nan() && orbit.variables != Variables::Cartesian { orbit.angle_alone(Anomaly::Eccentric)?; }
            Ok(orbit.position)
        };
        if dt == 0.0 { return reached(self); }
        let ahead = reached(&self.kepler_shifted(dt)?)?;
        Ok(if self.forced { self.extra_acceleration()?.scale(dt * dt / 2.0) + ahead } else { ahead })
    }

    /// The position from the elements, which Orekit gives without the velocity even if the orbit was made from both.
    pub(crate) fn position_alone(&self) -> Vector3 {
        if self.variables == Variables::Cartesian { self.position } else { Self::accept(self.variables, self.values, self.rates, self.mu).position }
    }

    /// The orbit `dt` seconds later under the central attraction alone, with the mean angle.
    fn kepler_shifted(&self, dt: f64) -> Result<Self, Error> {
        if self.variables == Variables::Cartesian {
            let (p, v) = cartesian::shifted(self.position, self.velocity, self.mu, dt)?;
            return Self::from_motion(self.variables, p, v, Vector3::ZERO, self.mu);
        }
        let mut values = self.values;
        values[5] = self.angle(Anomaly::Mean)?.0 + mean_motion(self.values[0], self.mu) * dt;
        Self::new(self.variables.with_angle(Anomaly::Mean), values, self.mu)
    }

    /// An orbit with a mean angle, with the kind of angle of another one where `shiftedBy` keeps it: for circular orbits only. It is converted with its rate.
    fn with_kind_of(self, other: &Self) -> Result<Self, Error> {
        let Variables::Circular(kind) = other.variables else { return Ok(self) };
        let mut values = self.values;
        let constant = |i: usize| Dual::constant(values[i]);
        let x = turn(self.variables, false, [1, 1, 2].map(constant), Dual { v: values[5], d: self.rates[5] }, kind)?;
        values[5] = x.v;
        Ok(Self::accept(other.variables, values, [0.0, 0.0, 0.0, 0.0, 0.0, x.d], self.mu))
    }

    /// Derivatives of the orbit `dt` seconds later with respect to this one, both in its own variables, by automatic
    /// differentiation as in Orekit's `StateCovariance`. The rates of the elements stay the same.
    pub fn transition(&self, dt: f64) -> Result<Matrix6, Error> {
        if dt == 0.0 { return Ok(IDENTITY); }
        let y: [Gradient<6>; 6] = from_fn(|i| Gradient::variable(i, self.values[i]));
        let Some(kind) = self.variables.angle() else { return self.cartesian_transition(y, dt) };
        if self.forced { return self.forced_transition(y, kind, dt); }
        let size = if y[0].v.is_sign_negative() { -y[0] } else { y[0] };
        let n = (size.inverse() * self.mu).sqrt() / size;
        let (shape, open) = ([y[1], y[1], y[2]], y[1].v > 1.0);
        let mean = turn(self.variables, open, shape, y[5], Anomaly::Mean)? + n * dt;
        let mut rows = IDENTITY;
        rows[5] = turn(self.variables.with_angle(Anomaly::Mean), open, shape, mean, kind)?.d;
        Ok(rows)
    }

    /// The same for elements that change by other forces.
    #[cold]
    fn forced_transition(&self, values: [Gradient<6>; 6], kind: Anomaly, dt: f64) -> Result<Matrix6, Error> {
        let elements = FieldElements { variables: self.variables, values };
        let later = FieldOrbit::with_rates(elements, self.rates.map(Real::constant), Epoch::J2000.into(), Real::constant(self.mu))?.shifted(dt)?;
        let mut rows = later.values;
        rows[5] = later.angle(kind)?;
        Ok(rows.map(|x| x.d))
    }

    fn cartesian_transition(&self, y: [Gradient<6>; 6], dt: f64) -> Result<Matrix6, Error> {
        let (p, v) = (Triple([y[0], y[1], y[2]]), Triple([y[3], y[4], y[5]]));
        let (mut q, mut w) = kepler_ahead(p, v, Real::constant(self.mu), dt)?;
        if self.forced {
            let r = p.norm();
            let factor = <Gradient<6> as Real>::constant(self.mu) / (r.square() * r);
            let extra = Triple::from(self.given_acceleration()?) + p.scale(factor);
            w = extra.scale(Real::constant(dt)) + w;
            q = extra.scale(Real::constant(dt * dt / 2.0)) + q;
        }
        let ([a, b, c], [d, e, f]) = (q.0, w.0);
        Ok([a, b, c, d, e, f].map(|x| x.d))
    }
}

/// Rates of the semi-major axis and the inclination vector.
pub(super) fn cartesian_rates(p: Vector3, v: Vector3, a: Vector3, mu: f64) -> [f64; 3] {
    let (p, v) = (Axis(Second::vector(p, v, a)), Axis(Second::vector(v, a, Vector3::ZERO)));
    let constant = <Second as Timed>::constant;
    let square = |u: Axis<Second>| { let [x, y, z] = u.0; x.square() + y.square() + z.square() };
    let r = square(p).sqrt();
    let axis = r / -(r * square(v) * (1.0 / mu) - constant(2.0));
    let momentum = p.cross(v);
    let w = momentum.normalize().0;
    let above = w[2] + constant(1.0);
    let [hx, hy] = if w[0].v * w[0].v + w[1].v * w[1].v == 0.0 && w[2].v < 0.0 { [f64::NAN; 2] } else { [(-w[1] / above).d, (w[0] / above).d] };
    [axis.d, hx, hy]
}
