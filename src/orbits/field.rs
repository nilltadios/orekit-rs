//! Orbits with derivatives by whatever they depend on, as Orekit's `FieldOrbit` with its Cartesian, Keplerian, circular and equinoctial kinds. Like [`super::Orbit`] they
//! hold the rates of their elements, and with them the acceleration by other forces than the attraction of the central body.
//!
//! An orbit does not know its frame. What Orekit gives in a frame is here for the frame of the orbit; for others see [`FieldTree`](crate::frames::FieldTree) and its
//! functions `orbit`, `orbit_place`, `orbit_place_at`, `orbit_velocity` and `orbit_position_at`.
mod elements;
mod interpolation;
mod jacobian;
pub use elements::FieldElements;

use super::orbit::{is_forced, Orbit};
use super::{beyond_hyperbola, negative_eccentricity, no_angle, not_closed, wrong_conic, Anomaly};
use crate::coordinates::{second, FieldPlace, StampedPlace, Triple};
use crate::errors::{Error, Hipparchus, Orekit};
use crate::frames::heap::{apart, boxed_ok};
use crate::lof::Number;
use crate::math::field_lu::FieldLu;
use crate::math::scalar::{Derivative1, Scalar};
use crate::math::Vector3;
use crate::propagation::Variables;
use crate::time::{Epoch, FieldEpoch, TimeOffset};
use elements::{is_backward, join, north, turn};
use std::array::from_fn;
use std::f64::consts::{PI, TAU};
use std::sync::OnceLock;

/// An orbit at one date. Functions fail where Orekit throws an exception: if Kepler's equation cannot be solved, and for orbits that a set of elements
/// cannot describe.
#[derive(Clone, Debug)]
pub struct FieldOrbit<T> {
    /// Attraction of the central body (m^3/s^2).
    pub mu: T,
    pub at: FieldEpoch<T>,
    pub variables: Variables,
    /// Position and velocity, or elements in the order of [`super::Elements::elements`].
    pub values: [T; 6],
    /// The rates of the values.
    pub rates: [T; 6],
    /// Whether other forces than the attraction of the central body act.
    pub forced: bool,
    /// The coordinates, given or computed when they are first wanted.
    place: OnceLock<FieldPlace<T>>,
    /// Of a Cartesian orbit, the equinoctial one that it was made from or that was first wanted.
    equinoctial: OnceLock<Box<FieldOrbit<T>>>,
}

/// What an orbit has whatever its variables are. The components of the eccentricity vector are those of equinoctial elements.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Element { SemiMajorAxis, Eccentricity, Inclination, Ex, Ey, Hx, Hy, Longitude(Anomaly) }

/// The attraction of the central body.
fn central<T: Scalar>(p: Triple<T>, mu: T) -> Triple<T> { let r2 = p.norm_sq(); p.by((r2 * r2.sqrt()).inverse() * -mu) }

/// The angle `a` less whole turns, half a turn around a center at most.
pub(crate) fn normalize_angle<T: Scalar>(a: T, center: T) -> T { a - ((a + PI - center) / TAU).floor() * TAU }

/// What the transform from a frame to itself makes of a vector if the date has no derivatives: other signs of zeros.
fn unturned<T: Scalar>(v: Triple<T>) -> Triple<T> { (Triple::ZERO + v).rotate([T::ONE, T::ZERO, T::ZERO, T::ZERO]) }

/// The rate of the angle in two-body motion, for elements with an angle of this kind.
fn kepler_rate<T: Scalar>(elements: &FieldElements<T>, kind: Anomaly, mu: T) -> Result<T, Error> {
    let [a, ex, ey, ..] = elements.values;
    let keplerian = matches!(elements.variables, Variables::Keplerian(_));
    let size = if keplerian { a.abs() } else { a };
    let n = if let Variables::Equinoctial(_) = elements.variables { mu / size } else { size.inverse() * mu }.sqrt() / size;
    if kind == Anomaly::Mean { return Ok(n); }
    if keplerian {
        let k = ex * Scalar::cos(elements.angle(Anomaly::True)?) + 1.0;
        let open = (-ex.square() + 1.0).abs();
        return Ok(if kind == Anomaly::Eccentric { n * k / open } else { n * k * k / (open * open.sqrt()) });
    }
    let (s, c) = elements.angle(kind)?.sin_cos();
    if kind == Anomaly::Eccentric { return Ok(n * (-(ex * c + ey * s) + 1.0).inverse()); }
    let open = T::ONE - ex.square() - ey.square();
    let square = if let Variables::Circular(_) = elements.variables { n * (T::ONE + ex * c + ey * s).square() } else { let k = ex * c + 1.0 + ey * s; n * k * k };
    Ok(square / (open * open.sqrt()))
}

impl<T: Scalar> FieldOrbit<T> {
    /// An orbit on which only the central body acts.
    pub fn new(elements: FieldElements<T>, at: FieldEpoch<T>, mu: T) -> Result<Self, Error> {
        if elements.variables == Variables::Cartesian { let [p, v] = elements.motion(mu)?; return Self::from_place(elements.variables, FieldPlace::new(p, v), at, mu); }
        let mut rates = [T::ZERO; 6];
        rates[5] = kepler_rate(&elements, elements.variables.angle().ok_or_else(no_angle)?, mu)?;
        let orbit = Self::accept(elements, rates, false, at, mu);
        orbit.check()?;
        Ok(orbit)
    }

    /// The orbit with these rates of the elements. For Cartesian variables, they are the velocity and the acceleration, and only the latter counts.
    pub fn with_rates(elements: FieldElements<T>, rates: [T; 6], at: FieldEpoch<T>, mu: T) -> Result<Self, Error> {
        let Some(kind) = elements.variables.angle() else {
            let ([position, velocity], [.., x, y, z]) = (elements.motion(mu)?, rates);
            return Self::from_place(elements.variables, FieldPlace { position, velocity, acceleration: Triple([x, y, z]) }, at, mu);
        };
        Self::with_rates_as(elements, rates, kind, at, mu)
    }

    /// The same, for an orbit with another kind of angle than that of the elements, if these have one.
    pub fn with_rates_as(elements: FieldElements<T>, rates: [T; 6], kind: Anomaly, at: FieldEpoch<T>, mu: T) -> Result<Self, Error> {
        if elements.variables == Variables::Cartesian { return Self::with_rates(elements, rates, at, mu); }
        let given = Self::accept(elements, rates, false, at, mu);
        given.check_shape()?;
        let orbit = given.turned(kind)?;
        orbit.check()?;
        Ok(orbit)
    }

    /// An orbit from elements and rates that Orekit does not check.
    fn accept(elements: FieldElements<T>, rates: [T; 6], judge: bool, at: FieldEpoch<T>, mu: T) -> Self {
        let mut orbit = Self { mu, at, variables: elements.variables, values: elements.values, rates, forced: false, place: OnceLock::new(), equinoctial: OnceLock::new() };
        if judge { orbit.forced = orbit.is_forced(); }
        orbit
    }

    /// Whether the rates of elements are others than in two-body motion.
    fn is_forced(&self) -> bool {
        /// Largest difference of the rate of the angle (rad/s).
        const TOLERANCE: f64 = 1e-15;
        self.rates[..5].iter().any(|r| r.value() != 0.0)
            || self.variables.angle().and_then(|kind| kepler_rate(&self.elements(), kind, self.mu).ok()).is_some_and(|rate| (self.rates[5] - rate).value().abs() > TOLERANCE)
    }

    /// What Orekit says of elements that describe no orbit, but for the anomaly.
    fn check_shape(&self) -> Result<(), Error> {
        let [a, x, y, ..] = self.values;
        match self.variables {
            Variables::Cartesian => Ok(()),
            Variables::Keplerian(_) => {
                if (a * (-x + 1.0)).value() < 0.0 { return Err(wrong_conic(a.value(), x.value())); }
                if x.value() < 0.0 { Err(negative_eccentricity(x.value())) } else { Ok(()) }
            }
            Variables::Circular(_) | Variables::Equinoctial(_) if x.value() * x.value() + y.value() * y.value() >= 1.0 => {
                Err(not_closed(if let Variables::Circular(_) = self.variables { "FieldCircularOrbit" } else { "FieldEquinoctialOrbit" }))
            }
            _ => Ok(()),
        }
    }

    /// The same with the anomaly, which on a hyperbola has a range.
    fn check(&self) -> Result<(), Error> {
        self.check_shape()?;
        if !matches!(self.variables, Variables::Keplerian(_)) || self.is_elliptical() { return Ok(()); }
        let (truth, e) = (self.angle(Anomaly::True)?, self.values[1]);
        if (e * Scalar::cos(truth) + 1.0).value() <= 0.0 { Err(beyond_hyperbola(truth.value(), e.value())) } else { Ok(()) }
    }

    /// The orbit through a place. An acceleration of zero stands for the attraction of the central body. The kind of angle is the one that Orekit then uses, whatever
    /// `variables` says.
    pub fn from_place(variables: Variables, place: FieldPlace<T>, at: FieldEpoch<T>, mu: T) -> Result<Self, Error> {
        let [p, _, a] = place.plain();
        // Orekit cannot find a direction from the center itself, but refuses it for elements that are closed first
        if p == Vector3::ZERO && matches!(variables, Variables::Cartesian | Variables::Keplerian(_)) && !(a.scale(p.norm_sq()).norm() < mu.value() * 1e-9) {
            return Err(Hipparchus::CannotNormalizeAZeroNormVector.into());
        }
        Self::through(variables, place, is_forced(p, a, mu.value()), at, mu)
    }

    fn through(variables: Variables, place: FieldPlace<T>, forced: bool, at: FieldEpoch<T>, mu: T) -> Result<Self, Error> {
        let whole = if place.acceleration.norm_sq().value() == 0.0 { FieldPlace { acceleration: central(place.position, mu), ..place } } else { place };
        let variables = variables.with_angle(if let Variables::Keplerian(_) = variables { Anomaly::Eccentric } else { Anomaly::True });
        let elements = FieldElements::from_place(variables, &place, mu)?;
        let mut orbit = Self::accept(elements, join(whole.velocity, whole.acceleration), false, at, mu);
        orbit.place = OnceLock::from(whole);
        orbit.forced = forced;
        let Some(kind) = variables.angle() else { return Ok(orbit) };
        if !forced {
            orbit.rates = [T::ZERO; 6];
            orbit.rates[5] = kepler_rate(&elements, kind, mu)?;
            return Ok(orbit);
        }
        let rows = boxed_ok(|| orbit.jacobian(Anomaly::Mean))?;
        let r2 = place.position.norm_sq();
        let Triple([x, y, z]) = place.acceleration - place.position.by((r2.sqrt() * r2).inverse() * -mu);
        orbit.rates = from_fn(|i| {
            let [.., dx, dy, dz] = rows[i];
            if i == 5 { orbit.mean_motion_of(elements.values[0]) + dx * x + dy * y + dz * z } else { dx * x + dy * y + dz * z }
        });
        let mean = orbit.angle(Anomaly::Mean)?;
        orbit.rates[5] = orbit.turned_rate(variables.with_angle(Anomaly::Mean), mean, kind)?;
        // the rates may still be those of two-body motion
        orbit.forced = orbit.is_forced();
        Ok(orbit)
    }

    /// The orbit with a plain one's elements and rates, without derivatives.
    pub fn fixed(orbit: &Orbit, date: Epoch) -> Result<Self, Error> {
        let (at, mu) = (date.into(), T::from(orbit.mu));
        let elements = FieldElements::fixed(orbit.variables, orbit.values);
        if orbit.variables != Variables::Cartesian {
            let made = Self::accept(elements, orbit.rates.map(T::from), true, at, mu);
            if let Variables::Keplerian(_) = orbit.variables { made.check()?; }
            return Ok(made);
        }
        let made = Self::through(orbit.variables, FieldPlace::fixed([orbit.position, orbit.velocity, orbit.acceleration()?]), orbit.forced, at, mu)?;
        if orbit.semi_major_axis() > 0.0 {
            let other = orbit.convert(Variables::Equinoctial(Anomaly::True))?;
            let _ = made.equinoctial.set(Box::new(Self::fixed(&other, date)?));
        }
        Ok(made)
    }

    /// The date and the orbit without their derivatives.
    pub fn plain(&self) -> Result<(Epoch, Orbit), Error> {
        let (values, mu) = (self.values.map(T::value), self.mu.value());
        let still = match self.variables { Variables::Cartesian | Variables::Equinoctial(_) => !self.forced, _ => false };
        Ok((self.at.date, if still { Orbit::new(self.variables, values, mu)? } else { Orbit::with_rates(self.variables, values, self.rates.map(T::value), mu)? }))
    }

    pub fn elements(&self) -> FieldElements<T> { FieldElements { variables: self.variables, values: self.values } }

    /// The orbit without other forces than the attraction of the central body.
    pub fn without_forces(&self) -> Result<Self, Error> { Self::new(self.elements(), self.at, self.mu) }

    /// The orbit with another kind of angle, kept with its rate.
    pub fn with_angle(&self, kind: Anomaly) -> Result<Self, Error> {
        if self.variables == Variables::Cartesian { return Ok(self.clone()); }
        let elements = self.elements().with_angle(kind)?;
        let mut rates = self.rates;
        rates[5] = self.angle_rate(kind)?;
        Self::with_rates(elements, rates, self.at, self.mu)
    }

    /// The same without checks, whose angle comes from the conversion with its rate.
    fn turned(&self, kind: Anomaly) -> Result<Self, Error> {
        let (mut elements, mut rates) = (self.elements(), self.rates);
        if self.variables.angle() != Some(kind) {
            (elements.values[5], rates[5]) = self.moving_angle(self.variables, self.values[5], kind)?;
            elements.variables = self.variables.with_angle(kind);
        }
        Ok(Self::accept(elements, rates, true, self.at, self.mu))
    }

    /// The angle `x`, whose rate is the last one, as another kind, with its rate.
    fn moving_angle(&self, from: Variables, x: T, to: Anomaly) -> Result<(T, T), Error> {
        let angle = Derivative1 { v: x.part(), d: self.rates[5].part() };
        let Derivative1 { v, d } = turn(from, self.values[0].value() < 0.0, [self.moving(1), self.moving(1), self.moving(2)], angle, to)?;
        Ok((T::whole(v), T::whole(d)))
    }

    /// An element with its rate.
    fn moving(&self, i: usize) -> Derivative1<T::Part> { Derivative1 { v: self.values[i].part(), d: self.rates[i].part() } }

    fn turned_rate(&self, from: Variables, x: T, to: Anomaly) -> Result<T, Error> { self.moving_angle(from, x, to).map(|(_, rate)| rate) }

    /// The angle of the elements as another kind. Cartesian variables have none.
    pub fn angle(&self, kind: Anomaly) -> Result<T, Error> { self.elements().angle(kind) }

    pub fn angle_rate(&self, kind: Anomaly) -> Result<T, Error> {
        if self.variables.angle() == Some(kind) { Ok(self.rates[5]) } else { self.turned_rate(self.variables, self.values[5], kind) }
    }

    pub fn is_elliptical(&self) -> bool { self.semi_major_axis().value() > 0.0 }

    pub fn semi_major_axis(&self) -> T {
        if self.variables != Variables::Cartesian { return self.values[0]; }
        let [p, v] = self.cartesian();
        let r = p.norm();
        r / (-r * v.norm_sq() / self.mu + 2.0)
    }

    /// The values of Cartesian variables.
    fn cartesian(&self) -> [Triple<T>; 2] { let [a, b, c, d, e, f] = self.values; [Triple([a, b, c]), Triple([d, e, f])] }

    /// Position and velocity.
    pub(super) fn motion(&self) -> Result<[Triple<T>; 2], Error> {
        if let Some(place) = self.place.get() { return Ok([place.position, place.velocity]); }
        self.elements().motion(self.mu)
    }

    /// The coordinates, with an acceleration that contains that by other forces.
    pub fn place(&self) -> Result<FieldPlace<T>, Error> {
        if let Some(place) = self.place.get() { return Ok(*place); }
        let [position, velocity] = self.motion()?;
        let attraction = central(position, self.mu);
        let acceleration = if self.forced { attraction + self.extra_acceleration()? } else { attraction };
        let place = FieldPlace { position, velocity, acceleration };
        let _ = self.place.set(place);
        Ok(place)
    }

    pub fn stamped(&self) -> Result<StampedPlace<T>, Error> { Ok(self.place()?.at(self.at)) }

    /// The position, which costs less than the whole place. That of elements comes from these even if they were made from another one.
    pub fn position(&self) -> Result<Triple<T>, Error> { self.elements().position() }

    /// The acceleration (m/s^2) by other forces than the attraction of the central body. There is none where the elements do not have all derivatives, as for circular
    /// and equatorial orbits.
    pub fn extra_acceleration(&self) -> Result<Triple<T>, Error> {
        if self.variables == Variables::Cartesian {
            let place = self.place()?;
            let r = place.position.norm();
            return Ok(place.acceleration + place.position.by(self.mu / (r.square() * r)));
        }
        let mut rates = self.rates;
        let rows = boxed_ok(|| self.jacobian(Anomaly::Mean))?;
        rates[5] = self.angle_rate(Anomaly::Mean)? - self.mean_motion();
        let [.., x, y, z] = apart(|| FieldLu::new(*rows).map(|lu| lu.solve(rates))).ok_or(Hipparchus::SingularMatrix)?;
        Ok(Triple([x, y, z]))
    }

    /// Derivatives of position and velocity by the elements with this kind of angle. There are none where the elements do not have all derivatives.
    pub fn jacobian_by_elements(&self, kind: Anomaly) -> Result<[[T; 6]; 6], Error> { Ok(FieldLu::new(self.jacobian(kind)?).ok_or(Hipparchus::SingularMatrix)?.inverse()) }

    /// Two-body mean motion (rad/s).
    pub fn mean_motion(&self) -> T { self.mean_motion_of(self.semi_major_axis()) }

    fn mean_motion_of(&self, a: T) -> T { let size = a.abs(); (size.inverse() * self.mu).sqrt() / size }

    /// Derivative of the two-body mean motion by the semi-major axis.
    pub fn mean_motion_slope(&self) -> T { self.mean_motion() / self.semi_major_axis() * -1.5 }

    /// The time (s) of a revolution, infinite for a hyperbola.
    pub fn period(&self) -> T {
        let a = self.semi_major_axis();
        if a.value() > 0.0 { a * (T::from(PI) * 2.0) * (a / self.mu).sqrt() } else { T::from(f64::INFINITY) }
    }

    /// Least distance (m) from the center.
    pub fn periapsis_radius(&self) -> Result<T, Error> { Ok(self.semi_major_axis() * (-self.get(Element::Eccentricity)? + 1.0)) }

    /// Largest distance, which a hyperbola does not have.
    pub fn apoapsis_radius(&self) -> Result<T, Error> { if self.is_elliptical() { Ok(self.semi_major_axis() * (self.get(Element::Eccentricity)? + 1.0)) } else { Err(Orekit::HyperbolicOrbitDoesNotHaveAnApoapsis.into()) } }

    /// Adds the rates by the attraction `mu` of the central body to those of the variables with this kind of angle.
    pub fn add_kepler_rates(&self, kind: Anomaly, mu: T, rates: &mut [T; 6]) -> Result<(), Error> {
        if self.variables != Variables::Cartesian { rates[5] = rates[5] + kepler_rate(&self.elements(), kind, mu)?; return Ok(()); }
        let [p, v] = self.cartesian();
        let r2 = p.norm_sq();
        let pull = p.by(-(r2 * r2.sqrt()).inverse() * mu);
        for (rate, x) in rates.iter_mut().zip(join(v, pull)) { *rate = *rate + x; }
        Ok(())
    }

    /// The equinoctial orbit that a Cartesian one takes some elements from.
    fn equinoctial(&self) -> Result<&Self, Error> {
        if let Some(orbit) = self.equinoctial.get() { return Ok(orbit); }
        let mut place = self.place()?;
        if !self.forced { place.acceleration = Triple::ZERO; }
        let orbit = Self::from_place(Variables::Equinoctial(Anomaly::True), place, self.at, self.mu)?;
        Ok(self.equinoctial.get_or_init(|| Box::new(orbit)))
    }

    /// The value of an element, whatever the variables are.
    pub fn get(&self, element: Element) -> Result<T, Error> {
        use Element::*;
        let (y, a) = (&self.values, self.semi_major_axis());
        if element == SemiMajorAxis { return Ok(a); }
        match self.variables {
            Variables::Cartesian => {
                let [p, v] = self.cartesian();
                match element {
                    Eccentricity => {
                        let mu_a = a * self.mu;
                        if !(a.value() > 0.0) { return Ok((-(p.cross(v).norm_sq() / mu_a) + 1.0).sqrt()); }
                        let se = p.dot(v) / mu_a.sqrt();
                        let ce = p.norm() * v.norm_sq() / self.mu - 1.0;
                        Ok((ce.square() + se.square()).sqrt())
                    }
                    Inclination => north().angle_to(p.cross(v)).ok_or(Hipparchus::ZeroNorm.into()),
                    Hx | Hy => {
                        let Triple([x, y, z]) = p.cross(v).unit().ok_or(Hipparchus::CannotNormalizeAZeroNormVector)?;
                        Ok(if points_back(x.value(), y.value(), z.value()) { T::from(f64::NAN) } else if element == Hx { -y / (z + 1.0) } else { x / (z + 1.0) })
                    }
                    _ => self.equinoctial()?.get(element),
                }
            }
            Variables::Keplerian(_) => Ok(match element {
                Eccentricity => y[1],
                Inclination => y[2],
                Longitude(kind) => y[3] + y[4] + self.angle(kind)?,
                _ => self.common(element),
            }),
            Variables::Circular(_) => Ok(match element {
                Eccentricity => (y[1].square() + y[2].square()).sqrt(),
                Inclination => y[3],
                Longitude(kind) => self.angle(kind)? + y[4],
                _ => self.common(element),
            }),
            Variables::Equinoctial(_) => Ok(match element {
                SemiMajorAxis => a,
                Ex => y[1],
                Ey => y[2],
                Hx => y[3],
                Hy => y[4],
                Eccentricity => (y[1].square() + y[2].square()).sqrt(),
                Inclination => (y[3].square() + y[4].square()).sqrt().atan() * 2.0,
                Longitude(kind) => self.angle(kind)?,
            }),
        }
    }

    /// Components of the vectors of equinoctial elements, from Keplerian or circular ones.
    fn common(&self, element: Element) -> T {
        let elements = self.elements();
        match element {
            Element::Ex => elements.eccentricity_vector()[0],
            Element::Ey => elements.eccentricity_vector()[1],
            Element::Hx => elements.inclination_vector()[0],
            _ => elements.inclination_vector()[1],
        }
    }

    /// The rate of an element. If only the central body acts, it is zero for all but the longitude.
    pub fn rate(&self, element: Element) -> Result<T, Error> {
        use Element::*;
        let (y, d) = (&self.values, &self.rates);
        let backward = |i: T| matches!(element, Hx | Hy) && is_backward(i);
        match self.variables {
            Variables::Cartesian => self.cartesian_rate(element),
            Variables::Keplerian(_) => {
                match element {
                    SemiMajorAxis => return Ok(d[0]),
                    Eccentricity => return Ok(d[1]),
                    Inclination => return Ok(d[2]),
                    Longitude(kind) => return Ok(d[3] + d[4] + self.angle_rate(kind)?),
                    _ => {}
                }
                if backward(y[2]) { return Ok(T::from(f64::NAN)); }
                if !self.forced { return Ok(T::ZERO); }
                let (e, i, w, node) = (self.moving(1), self.moving(2), self.moving(3), self.moving(4));
                Ok(T::whole(match element {
                    Ex => e * Scalar::cos(w + node),
                    Ey => e * Scalar::sin(w + node),
                    Hx => Scalar::cos(node) * (i * 0.5).tan(),
                    _ => Scalar::sin(node) * (i * 0.5).tan(),
                }.d))
            }
            Variables::Circular(_) => {
                match element {
                    SemiMajorAxis => return Ok(d[0]),
                    Eccentricity => return Ok((y[1] * d[1] + y[2] * d[2]) / self.get(Eccentricity)?),
                    Inclination => return Ok(d[3]),
                    Longitude(kind) => return Ok(self.angle_rate(kind)? + d[4]),
                    _ => {}
                }
                if backward(y[3]) { return Ok(T::from(f64::NAN)); }
                if !self.forced { return Ok(T::ZERO); }
                let (s, c) = y[4].sin_cos();
                let (ex, ey) = (|| d[1] - y[2] * d[4], || d[2] + y[1] * d[4]);
                let t = (y[3] * 0.5).tan();
                Ok(match element {
                    Ex => ex() * c - ey() * s,
                    Ey => ey() * c + ex() * s,
                    Hx => c * 0.5 * (t * t + 1.0) * d[3] - s * t * d[4],
                    _ => s * 0.5 * (t * t + 1.0) * d[3] + c * t * d[4],
                })
            }
            Variables::Equinoctial(_) => Ok(match element {
                SemiMajorAxis => d[0],
                Ex => d[1],
                Ey => d[2],
                Hx => d[3],
                Hy => d[4],
                Longitude(kind) => self.angle_rate(kind)?,
                _ if !self.forced => T::ZERO,
                Eccentricity => (y[1] * d[1] + y[2] * d[2]) / (y[1].square() + y[2].square()).sqrt(),
                Inclination => { let h2 = y[3].square() + y[4].square(); (y[3] * d[3] + y[4] * d[4]) * 2.0 / (h2.sqrt() * (h2 + 1.0)) }
            }),
        }
    }

    fn cartesian_rate(&self, element: Element) -> Result<T, Error> {
        use Element::*;
        if let Ex | Ey | Longitude(_) = element { return self.equinoctial()?.rate(element); }
        if !self.forced { return Ok(T::ZERO); }
        let place = self.place()?;
        let [position, velocity, acceleration] = [place.position, place.velocity, place.acceleration].map(|v| Triple(v.0.map(T::part)));
        let (p, v) = (second(position, velocity, acceleration), second(velocity, acceleration, Triple::ZERO));
        let mu = self.mu.part();
        let per = mu.inverse();
        Ok(T::whole(match element {
            SemiMajorAxis => { let r = p.norm(); r / -((r * v.norm_sq()).times(per) - 2.0) }
            Eccentricity => {
                let r = p.norm();
                let share = (r * v.norm_sq()).times(per);
                let a = r / (-share + 2.0);
                let se = p.dot(v) / a.times(mu).sqrt();
                let ce = share - 1.0;
                (ce.square() + se.square()).sqrt()
            }
            Inclination => p.cross(v).angle_to_fixed(Vector3::PLUS_K).ok_or(Hipparchus::ZeroNorm)?,
            _ => {
                let Triple([x, y, z]) = p.cross(v).unit().ok_or(Hipparchus::CannotNormalizeAZeroNormVector)?;
                if points_back(x.value(), y.value(), z.value()) { return Ok(T::from(f64::NAN)); }
                if element == Hx { -y / (z + 1.0) } else { x / (z + 1.0) }
            }
        }.d))
    }

    /// The same orbit in other variables, with the kind of angle that Orekit uses after a conversion; the orbit itself if it has such variables already.
    pub fn convert(&self, variables: Variables) -> Result<Self, Error> {
        if std::mem::discriminant(&self.variables) == std::mem::discriminant(&variables) { return Ok(self.clone()); }
        match variables {
            Variables::Keplerian(_) => apart(|| Self::from_place(variables, self.place()?, self.at, self.mu)),
            Variables::Cartesian => {
                let orbit = apart(|| Self::through(variables, self.place()?, self.forced, self.at, self.mu))?;
                if let Variables::Equinoctial(_) = self.variables { let _ = orbit.equinoctial.set(Box::new(self.clone())); }
                Ok(orbit)
            }
            Variables::Circular(_) => apart(|| self.to_circular()),
            Variables::Equinoctial(_) => {
                use Element::*;
                const ALL: [Element; 6] = [SemiMajorAxis, Ex, Ey, Hx, Hy, Longitude(Anomaly::True)];
                let (mut values, mut rates) = ([T::ZERO; 6], [T::ZERO; 6]);
                for (i, element) in ALL.into_iter().enumerate() { (values[i], rates[i]) = apart(|| Ok::<_, Error>((self.get(element)?, self.rate(element)?)))?; }
                Ok(Self::accept(FieldElements { variables: Variables::Equinoctial(Anomaly::True), values }, rates, true, self.at, self.mu))
            }
        }
    }

    fn to_circular(&self) -> Result<Self, Error> {
        use Element::*;
        let [a, i, hx, hy, qx, qy, longitude] = {
            let mut all = [T::ZERO; 7];
            for (x, element) in all.iter_mut().zip([SemiMajorAxis, Inclination, Hx, Hy, Ex, Ey, Longitude(Anomaly::True)]) { *x = self.get(element)?; }
            all
        };
        let h2 = hx.square() + hy.square();
        let h = h2.sqrt();
        let node = hy.atan2(hx);
        let (s, c) = if h.value() == 0.0 { node.sin_cos() } else { (hy / h, hx / h) };
        let elements = FieldElements { variables: Variables::Circular(Anomaly::True), values: [a, qx * c + qy * s, qy * c - qx * s, i, node, longitude - node] };
        let mut rates = [T::ZERO; 6];
        if self.forced {
            let [a, dx, dy, ex, ey, longitude] = {
                let mut all = [T::ZERO; 6];
                for (x, element) in all.iter_mut().zip([SemiMajorAxis, Hx, Hy, Ex, Ey, Longitude(Anomaly::True)]) { *x = self.rate(element)?; }
                all
            };
            let node = (hx * dy - hy * dx) / h2;
            let (x, y) = (|| ex + qy * node, || ey - qx * node);
            rates = [a, x() * c + y() * s, y() * c - x() * s, (c * dx + s * dy) * 2.0 / (h2 + 1.0), node, longitude - node];
        } else { rates[5] = kepler_rate(&elements, Anomaly::True, self.mu)?; }
        Ok(Self::accept(elements, rates, self.forced, self.at, self.mu))
    }

    /// The orbit in the variables of another one, with its angles as near to those of the other one as whole turns allow, as `OrbitParamsType.normalize`.
    pub fn near(&self, other: &Self, variables: Variables) -> Result<Self, Error> {
        let (orbit, other) = (self.convert(variables)?, other.convert(variables)?);
        let Some(kind) = orbit.variables.angle() else { return Ok(orbit) };
        let mut elements = orbit.elements();
        let fixed = match variables { Variables::Keplerian(_) => 3, Variables::Circular(_) => 4, _ => 5 };
        for i in fixed..5 { elements.values[i] = normalize_angle(elements.values[i], other.values[i]); }
        elements.values[5] = normalize_angle(elements.values[5], other.angle(kind)?);
        if orbit.forced { Self::with_rates(elements, orbit.rates, orbit.at, orbit.mu) } else { Self::new(elements, orbit.at, orbit.mu) }
    }

    /// The orbit some seconds later, if the acceleration by other forces stays the same.
    pub fn shifted(&self, dt: f64) -> Result<Self, Error> { self.shifted_by(T::from(dt)) }

    /// The same for a time with derivatives.
    pub fn shifted_by(&self, dt: T) -> Result<Self, Error> {
        if dt.is_zero() {
            if self.variables == Variables::Cartesian { return Self::from_place(self.variables, self.place()?, self.at.shifted_by(dt), self.mu); }
            return Self::with_rates(self.elements(), self.rates, self.at, self.mu);
        }
        self.moved(self.ahead(|n| n * dt, self.at.shifted_by(dt))?, dt)
    }

    /// The same for a time without rounding, whose shift of the date is exact.
    pub fn shifted_exact(&self, dt: TimeOffset) -> Result<Self, Error> {
        let (seconds, at) = (dt.to_f64(), self.at.shifted_exact(dt));
        let time = T::from(seconds);
        if self.variables == Variables::Cartesian {
            if time.is_zero() { return Self::from_place(self.variables, self.place()?, at, self.mu); }
            return self.moved(self.ahead(|n| n * time, at)?, time);
        }
        self.moved(self.ahead(|n| n * seconds, at)?, time)
    }

    /// The orbit after two-body motion for a time that `by` multiplies the mean motion with.
    fn ahead(&self, by: impl Fn(T) -> T, at: FieldEpoch<T>) -> Result<Self, Error> {
        if self.variables == Variables::Cartesian {
            let [p, v] = self.cartesian();
            let (p, v) = super::smooth::kepler_ahead_by(p, v, self.mu, by)?;
            return Self::from_place(self.variables, FieldPlace::new(p, v), at, self.mu);
        }
        let mut elements = self.elements();
        let (mean, change) = (self.angle(Anomaly::Mean)?, by(self.mean_motion()));
        elements.values[5] = if let Variables::Keplerian(_) = self.variables { change + mean } else { mean + change };
        elements.variables = self.variables.with_angle(Anomaly::Mean);
        Self::new(elements, at, self.mu)
    }

    /// Adds what the acceleration by other forces does in the time `dt` to an orbit after two-body motion.
    fn moved(&self, ahead: Self, dt: T) -> Result<Self, Error> {
        if !self.forced { return Ok(ahead); }
        let (place, extra) = (ahead.place()?, self.extra_acceleration()?);
        let velocity = extra.scale(dt) + place.velocity;
        let position = extra.scale(dt.square() / 2.0) + place.position;
        let r2 = position.norm_sq();
        let acceleration = extra + place.position.by(-self.mu / (r2.sqrt() * r2));
        Self::from_place(self.variables, FieldPlace { position, velocity, acceleration }, ahead.at, self.mu)
    }

    /// The place at another date.
    pub fn place_at(&self, at: &FieldEpoch<T>) -> Result<StampedPlace<T>, Error> {
        let offset = at.date.since_exact(self.at.date);
        let rest = at.since(&self.at) - offset.to_f64();
        self.shifted_exact(offset)?.shifted_by(rest)?.stamped()
    }

    /// The position at another date.
    pub fn position_at(&self, at: &FieldEpoch<T>) -> Result<Triple<T>, Error> { self.ahead_at(at).map(|p| if at.has_zero_field() { unturned(p) } else { p }) }

    /// The same before the change from the frame of the orbit to itself.
    pub(crate) fn ahead_at(&self, at: &FieldEpoch<T>) -> Result<Triple<T>, Error> {
        let dt = at.since(&self.at);
        if dt.is_zero() { return self.position(); }
        let position = self.ahead(|n| n * dt, self.at.shifted_by(dt))?.position()?;
        Ok(if self.forced { self.extra_acceleration()?.scale(dt.square() / 2.0) + position } else { position })
    }

    /// An orbit of the same kind at the same date through another place, which may be this one in another frame.
    pub(crate) fn remade(&self, place: FieldPlace<T>) -> Result<Self, Error> {
        let orbit = Self::from_place(self.variables, place, self.at, self.mu)?;
        match self.variables.angle() { Some(kind) if orbit.variables.angle() != Some(kind) => orbit.with_angle(kind), _ => Ok(orbit) }
    }
}

/// Whether a momentum points straight down.
fn points_back(x: f64, y: f64, z: f64) -> bool { x * x + y * y == 0.0 && z < 0.0 }

#[cfg(test)]
mod tests {
    use super::*;
    use crate::math::gradient::Gradient;
    use crate::time::Interpolation;

    type N = Gradient<6>;
    const MU: f64 = 3.986004415e14;

    /// An orbit whose elements are the variables.
    fn orbit(variables: Variables, values: [f64; 6]) -> FieldOrbit<N> {
        FieldOrbit::new(FieldElements { variables, values: from_fn(|i| N::variable(i, values[i])) }, Epoch::J2000.into(), N::from(MU)).unwrap()
    }

    fn all() -> [FieldOrbit<N>; 4] {
        [orbit(Variables::Keplerian(Anomaly::True), [7.2e6, 0.02, 1.0, 0.5, 2.0, 3.0]), orbit(Variables::Keplerian(Anomaly::Mean), [-2e7, 1.4, 2.0, 0.5, 2.0, 0.3]),
            orbit(Variables::Circular(Anomaly::Eccentric), [7.2e6, 0.001, -0.002, 1.7, 2.0, 3.0]), orbit(Variables::Equinoctial(Anomaly::Mean), [4.2e7, 0.1, 0.2, 0.01, 0.02, 1.0])]
    }

    #[test]
    fn derivatives_are_those_of_the_jacobian() {
        for orbit in all() {
            let kind = orbit.variables.angle().unwrap();
            let (rows, place) = (orbit.jacobian_by_elements(kind).unwrap(), orbit.place().unwrap());
            for (i, x) in place.position.0.into_iter().chain(place.velocity.0).enumerate() {
                for k in 0..6 { assert!((x.d[k] - rows[i][k].v).abs() <= 1e-9 * rows[i].iter().map(|x| x.v.abs()).fold(0.0, f64::max), "{:?} {i} {k}: {} {}", orbit.variables, x.d[k], rows[i][k].v); }
            }
        }
    }

    #[test]
    fn there_and_back() {
        for orbit in all() {
            let sets = [Variables::Cartesian, Variables::Keplerian(Anomaly::True), Variables::Circular(Anomaly::True), Variables::Equinoctial(Anomaly::True)];
            for set in &sets[..if orbit.is_elliptical() { 4 } else { 2 }] {
                let kind = orbit.variables.angle().unwrap();
                let back = orbit.convert(*set).unwrap().convert(orbit.variables).unwrap().with_angle(kind).unwrap().near(&orbit, orbit.variables).unwrap();
                for (i, (a, b)) in back.values.iter().zip(&orbit.values).enumerate() {
                    assert!((a.v - b.v).abs() < 1e-8 * b.v.abs().max(1.0), "{i}: {a:?} {b:?}");
                    // the variables are the elements themselves
                    for k in 0..6 { assert!((a.d[k] - b.d[k]).abs() * orbit.values[k].v.abs() < 1e-6 * b.v.abs().max(1.0), "{:?} through {set:?}, {i} {k}: {a:?}", orbit.variables); }
                }
            }
        }
    }

    #[test]
    fn a_time_with_derivatives_adds_the_velocity() {
        for mut orbit in all() {
            orbit.values = orbit.values.map(|x| N::from(x.v));
            let later = orbit.shifted_by(N::variable(0, 60.0)).unwrap();
            let place = later.place().unwrap();
            for i in 0..3 { assert!((place.position.0[i].d[0] - place.velocity.0[i].v).abs() < 1e-8); }
            assert_eq!(later.at.shift.d[0], 1.0);
            assert!((later.shifted(-60.0).unwrap().position().unwrap() - orbit.position().unwrap()).norm().v < 1e-6);
        }
    }

    #[test]
    fn orbits_between_others_are_on_the_way() {
        for orbit in all() {
            let samples: Vec<_> = (0..5).map(|k| orbit.shifted(30.0 * f64::from(k)).unwrap()).collect();
            let at = FieldEpoch::after(Epoch::J2000, N::variable(1, 70.0));
            for variables in [orbit.variables, Variables::Cartesian] {
                let samples: Vec<_> = samples.iter().map(|o| o.convert(variables).unwrap()).collect();
                let found = FieldOrbit::interpolate(&samples, &at, &Interpolation { points: 5, threshold: 0.0 }, 2).unwrap().position().unwrap();
                let there = orbit.shifted_by(N::variable(1, 70.0)).unwrap().position().unwrap();
                for (a, b) in found.0.iter().zip(&there.0) { assert!((a.v - b.v).abs() < 1e-2 && (a.d[1] - b.d[1]).abs() < 1.0, "{a:?} {b:?}"); }
            }
            let mut other = samples;
            other[2].mu = N::from(1.0);
            assert!(FieldOrbit::interpolate(&other, &at, &Interpolation { points: 2, threshold: 0.0 }, 2).is_err());
        }
    }
}
