//! Orbits from six named numbers and back.
use super::Error;
use crate::frames::{Frame, Tree};
use crate::math::matrix::{inverse, Matrix6};
use crate::orbits::{Anomaly, Orbit};
use crate::parameters::{check_scale, Driver};
use crate::propagation::Variables;
use crate::time::Epoch;
use std::array::from_fn;
use std::f64::consts::PI;

/// Makes orbits of one kind from its parameters: the counterpart of `CartesianOrbitFactory`, `KeplerianOrbitFactory`, `CircularOrbitFactory` and `EquinoctialOrbitFactory`.
///
/// The parameters are not selected at first. As in Orekit they keep to their limits: an eccentricity above 1 becomes 1, so that hyperbolas cannot be made again from their elements, and Cartesian coordinates are free.
///
/// ```
/// use orekit_rs::builders::OrbitFactory;
/// use orekit_rs::frames::Tree;
/// use orekit_rs::orbits::{Anomaly, Orbit};
/// use orekit_rs::propagation::Variables;
/// use orekit_rs::time::Epoch;
///
/// let start = Orbit::new(Variables::Keplerian(Anomaly::Mean), [7.0e6, 0.01, 1.7, 0.0, 0.0, 0.5], 3.986004415e14).unwrap();
/// // the size of the small changes: 10 m
/// let mut factory = OrbitFactory::new(&start, Anomaly::Mean, Tree::GCRF, Epoch::J2000, 10.0)?;
/// factory.drivers[0].set_normalized(1.0);
/// assert_eq!(factory.drivers[0].name, "a");
/// assert!(factory.orbit()?.values[0] > 7.0e6);
/// # Ok::<(), orekit_rs::builders::Error>(())
/// ```
#[derive(Clone, Debug, PartialEq)]
pub struct OrbitFactory {
    /// The coordinates or elements, in the order of [`Orbit::values`].
    pub drivers: [Driver; 6],
    variables: Variables,
    pub frame: Frame,
    pub date: Epoch,
    /// Attraction of the central body (m^3/s^2).
    pub mu: f64,
}

impl OrbitFactory {
    /// For orbits like this one, with this kind of angle. `position` is the change of the position (m) that belongs to a change of the normalized values by 1.
    pub fn new(template: &Orbit, angle: Anomaly, frame: Frame, date: Epoch, position: f64) -> Result<Self, Error> {
        let variables = template.variables.with_angle(angle);
        let values = numbers(template, variables)?;
        let scales = template.scales(position).ok_or(Error::Singular)?;
        let mut drivers = from_fn(|i| Driver::of(names(variables)[i], values[i], scales[i], limits(variables, i)));
        for d in &mut drivers {
            *d = Driver::new(&d.name, d.reference, d.scale, d.limits())?;
            d.set(d.reference);
        }
        Ok(Self { drivers, variables, frame, date, mu: template.mu })
    }

    pub fn variables(&self) -> Variables { self.variables }
    /// From now on the last element is another kind of angle. As in Orekit it keeps its name and its value.
    pub fn set_angle(&mut self, angle: Anomaly) { self.variables = self.variables.with_angle(angle); }

    /// The orbit of the values as they are now.
    pub fn orbit(&self) -> Result<Orbit, Error> { Orbit::new(self.variables, from_fn(|i| self.drivers[i].value()), self.mu).ok_or(Error::NoOrbit) }

    /// Another orbit, given in some frame, for the references and the values. The scales stay.
    pub fn reset(&mut self, orbit: &Orbit, frame: Frame, date: Epoch, tree: &Tree) -> Result<(), Error> {
        let turned = if frame == self.frame { *orbit } else { tree.orbit(orbit, frame, self.frame, date)? };
        let values = numbers(&turned.convert(self.variables).ok_or(Error::NoOrbit)?, self.variables)?;
        for (d, x) in self.drivers.iter_mut().zip(values) {
            d.reference = x;
            d.set(x);
        }
        (self.date, self.mu) = (date, orbit.mu);
        Ok(())
    }

    /// Derivatives of position and velocity with respect to the elements.
    pub fn by_elements(&self) -> Result<Matrix6, Error> {
        let m = self.by_coordinates()?;
        // Orekit goes on with what is not a number, which then is all of it
        if m.as_flattened().iter().any(|x| x.is_nan()) { return Ok([[f64::NAN; 6]; 6]); }
        inverse(&m, 0.0).ok_or(Error::Singular)
    }
    /// Derivatives of the elements with respect to position and velocity.
    pub fn by_coordinates(&self) -> Result<Matrix6, Error> { self.orbit()?.jacobian(self.variables).ok_or(Error::NoOrbit) }

    /// What `clone` gives in Orekit: the references are the values as they are now. All other copies, those of Rust, are the same as the original. A scale must not be too small then.
    pub fn renewed(&self) -> Result<Self, Error> { Ok(Self { drivers: renewed(&self.drivers)?, ..self.clone() }) }
}

/// The same parameters, counted from the values that they have now.
pub(super) fn renewed(drivers: &[Driver; 6]) -> Result<[Driver; 6], Error> {
    for d in drivers { check_scale(d.scale)?; }
    Ok(drivers.clone().map(|mut d| {
        (d.reference, d.reference_date) = (d.value(), None);
        d.set(d.reference);
        d
    }))
}

fn numbers(orbit: &Orbit, variables: Variables) -> Result<[f64; 6], Error> {
    let mut values = orbit.values;
    if let Some(kind) = variables.angle() { values[5] = orbit.angle_alone(kind).ok_or(Error::NoOrbit)?; }
    Ok(values)
}

fn names(variables: Variables) -> [&'static str; 6] {
    let of = |kind: Anomaly, [mean, eccentric, truth]: [&'static str; 3]| match kind { Anomaly::Mean => mean, Anomaly::Eccentric => eccentric, Anomaly::True => truth };
    match variables {
        Variables::Cartesian => ["Px", "Py", "Pz", "Vx", "Vy", "Vz"],
        Variables::Keplerian(kind) => ["a", "e", "i", "ω", "Ω", of(kind, ["M", "E", "v"])],
        Variables::Circular(kind) => ["a", "ex", "ey", "i", "Ω", of(kind, ["αM", "αE", "αv"])],
        Variables::Equinoctial(kind) => ["a", "ex", "ey", "hx", "hy", of(kind, ["λM", "λE", "λv"])],
    }
}

/// Between what element number `i` has to be.
fn limits(variables: Variables, i: usize) -> [f64; 2] {
    match (variables, i) {
        (Variables::Cartesian, _) => Driver::FREE,
        (_, 0) => Driver::POSITIVE,
        (Variables::Keplerian(_), 1) => [0.0, 1.0],
        (Variables::Keplerian(_), 2) | (Variables::Circular(_), 3) => [0.0, PI],
        (Variables::Circular(_) | Variables::Equinoctial(_), 1 | 2) => [-1.0, 1.0],
        _ => Driver::FREE,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const MU: f64 = 3.986004415e14;
    fn factory(values: [f64; 6]) -> Result<OrbitFactory, Error> {
        OrbitFactory::new(&Orbit::new(Variables::Keplerian(Anomaly::Mean), values, MU).unwrap(), Anomaly::True, Tree::GCRF, Epoch::J2000, 10.0)
    }

    #[test]
    fn names_and_copies() {
        let mut f = factory([7.0e6, 0.01, 1.7, 0.1, 0.2, 0.5]).unwrap();
        assert_eq!(f.drivers.each_ref().map(|d| d.name.as_str()), ["a", "e", "i", "ω", "Ω", "v"]);
        f.drivers[1].set_normalized(2.0);
        let copy = f.renewed().unwrap();
        assert_eq!((copy.drivers[1].normalized(), copy.drivers[1].reference), (0.0, f.drivers[1].value()));
        assert_eq!(copy.orbit().unwrap().values, f.orbit().unwrap().values);
        f.drivers[1].set(4.0);
        assert_eq!(f.drivers[1].value(), 1.0);
    }

    #[test]
    fn hyperbolas_are_lost() {
        let f = factory([-7.0e6, 1.5, 1.7, 0.1, 0.2, 0.5]).unwrap();
        assert_eq!((f.drivers[0].value(), f.drivers[1].value()), (0.0, 1.0));
    }
}
