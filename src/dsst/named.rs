//! The parameters of the forces on mean elements by the names that Orekit gives them, as `propagation::Named` has them for those on satellites.
use super::Forces;
use crate::atmosphere::Drag;
use crate::bodies::{Body, Center, Ephemeris};
use crate::forces::drag::{DRAG_COEFFICIENT, DRAG_FACTOR};
use crate::forces::{Adjustable, ATTRACTION, CENTRAL_ATTRACTION, COEFFICIENT, LIGHT_FACTOR, REFLECTION};
use crate::parameters::{Driver, Names, Owner};
use crate::propagation::{Parameter, Sunlight};

/// The central attraction of each force, where that is not the one of its gravity field or, for the others, that of the orbit.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Central<'a> {
    pub zonal: Option<f64>, pub tesseral: Option<f64>,
    /// One for each of the other bodies.
    pub bodies: Option<&'a [f64]>,
    pub sunlight: Option<f64>, pub drag: Option<f64>,
    /// Of a Newtonian attraction that was given. In a propagation this is the attraction for the orbit too.
    pub newtonian: Option<f64>,
}

/// Forces with parameters that can change, made from others that stay as they are.
#[derive(Clone)]
pub struct Named<'a> { own: Own<'a>, names: Names }

/// The forces with the values that their parameters have now.
#[derive(Clone)]
struct Own<'a> {
    base: Forces<'a>, mu: f64, zonal: f64, tesseral: f64, newtonian: Option<f64>,
    bodies: Vec<(Body, f64)>, by_bodies: Vec<f64>,
    /// With the central attraction for each.
    sunlight: Option<(Sunlight, &'a Ephemeris, f64)>, drag: Option<(Drag<'a>, f64)>,
    /// Whether the central attraction of the orbit comes first, as in orbit determination.
    of_orbits: bool,
}

/// Where a force keeps the value of a parameter.
#[derive(Clone, Copy)]
enum Slot { Orbit, Zonal, Tesseral, Body(usize), ByBody(usize), LightFactor, Reflection, Sunlight, DragFactor, DragCoefficient, Drag, Newtonian }

impl<'a> Named<'a> {
    /// With the values that the forces have now. These are also the references, except that gravity fields have their own attraction for that, and factors 1.
    pub fn new(base: Forces<'a>) -> Self { Self::with(base, false) }

    /// The same for orbit determination, where the central attraction of the orbit comes first, and a Newtonian attraction last only if it was given.
    pub fn of_orbits(base: Forces<'a>) -> Self { Self::with(base, true) }

    fn with(base: Forces<'a>, of_orbits: bool) -> Self {
        let central = base.given();
        let own = Own { base, mu: base.mu, newtonian: central.newtonian, of_orbits, zonal: central.zonal.unwrap_or(base.mu), tesseral: central.tesseral.unwrap_or(base.mu),
            bodies: base.bodies.map_or(Vec::new(), |b| b.1.to_vec()), by_bodies: (0..base.bodies.map_or(0, |b| b.1.len())).map(|i| base.by_body(i)).collect(),
            sunlight: base.sunlight.map(|(light, ephemeris)| (light, ephemeris, central.sunlight.unwrap_or(base.mu))), drag: base.drag.map(|d| (d, central.drag.unwrap_or(base.mu))) };
        Self { names: Names::of(&own), own }
    }

    /// The forces with the values that the parameters have now.
    pub fn forces(&self) -> Forces<'_> {
        let own = &self.own;
        Forces { mu: own.newtonian.unwrap_or(own.mu), bodies: own.base.bodies.map(|(ephemeris, _)| (ephemeris, own.bodies.as_slice())), sunlight: own.sunlight.map(|(light, ephemeris, _)| (light, ephemeris)), drag: own.drag.map(|d| d.0),
            central: Central { zonal: Some(own.zonal), tesseral: Some(own.tesseral), bodies: Some(&own.by_bodies), sunlight: own.sunlight.map(|s| s.2), drag: own.drag.map(|d| d.1), newtonian: own.newtonian }, ..own.base }
    }

    /// All parameters of all forces, in the order of the forces.
    pub fn parameters(&self) -> Vec<Adjustable> { self.names.parameters(&self.own) }

    /// Whether matrices are to get a column for the parameters of this name.
    pub fn select(&mut self, name: &str, on: bool) { self.names.select(name, on); }

    /// Gives all parameters of one name the same value, that of the last force which has the name, as Orekit does when it is asked for matrices or finds orbits (F286 in docs/UPSTREAM-FINDINGS.md).
    pub fn join(&mut self) { self.names.together(&mut self.own, |_, _, _| {}); }

    /// Joins the parameters and then sets that of a name; `false` if there is none.
    pub fn set(&mut self, name: &str, value: f64) -> bool { self.names.set(&mut self.own, name, value) }

    /// Joins the parameters and gives the selected ones other values, in the order of [`Self::columns`]: how many of their scales they are away from their references.
    pub fn set_normalized(&mut self, values: &[f64]) { self.names.set_normalized(&mut self.own, values); }

    /// All parameters, each name once, as they are when they are joined, in the order of the names.
    pub fn joined(&self) -> Vec<Adjustable> { self.names.common(&self.own, |_| true) }

    /// The selected parameters, each name once, as they are when they are joined, in the order that Orekit gives the columns of its matrices.
    pub fn columns(&self) -> Vec<Adjustable> { self.names.common(&self.own, |name| self.names.is_selected(name)) }

    /// A parameter as it is when all are joined.
    pub(crate) fn find(&self, parameter: Parameter) -> Option<Driver> { self.names.find(&self.own, parameter) }
}

impl Owner for Own<'_> {
    type Place = Slot;

    fn places(&self) -> Vec<(Slot, Adjustable)> {
        let mut all = Vec::new();
        let mut add = |slot, parameter, driver| all.push((slot, Adjustable { parameter, driver }));
        let attraction = |name: &str, reference: f64, gm: f64| Driver::of(name, reference, ATTRACTION, Driver::POSITIVE).with(gm);
        let central = |reference: f64, gm: f64| attraction(CENTRAL_ATTRACTION, reference, gm);
        let factor = |name: &str, value: f64| Driver::of(name, 1.0, COEFFICIENT, Driver::POSITIVE).with(value);
        let coefficient = |name: &str, reference: f64, value: f64| Driver::of(name, reference, COEFFICIENT, Driver::FREE).with(value);
        let (base, given) = (&self.base, self.base.central);
        let made_with = |own: Option<f64>| own.unwrap_or(base.mu);
        if self.of_orbits { add(Slot::Orbit, Parameter::CentralAttraction, central(base.mu, self.mu)); }
        if let Some(field) = base.zonal { add(Slot::Zonal, Parameter::CentralAttraction, central(field.mu, self.zonal)); }
        if let Some((field, _)) = base.tesseral { add(Slot::Tesseral, Parameter::CentralAttraction, central(field.mu, self.tesseral)); }
        for (i, ((&(body, gm), before), &mu)) in self.bodies.iter().zip(base.bodies.map_or(&[][..], |b| b.1)).zip(&self.by_bodies).enumerate() {
            add(Slot::Body(i), Parameter::Attraction(body), attraction(&format!("{} attraction coefficient", Center::from(body).name()), before.1, gm));
            add(Slot::ByBody(i), Parameter::CentralAttraction, central(base.by_body(i), mu));
        }
        if let (Some((light, _, mu)), Some((before, _))) = (&self.sunlight, &base.sunlight) {
            add(Slot::LightFactor, Parameter::LightFactor, factor(LIGHT_FACTOR, light.factor));
            add(Slot::Reflection, Parameter::ReflectionCoefficient, coefficient(REFLECTION, before.reflection, light.reflection));
            add(Slot::Sunlight, Parameter::CentralAttraction, central(made_with(given.sunlight), *mu));
        }
        if let (Some((drag, mu)), Some(before)) = (&self.drag, &base.drag) {
            add(Slot::DragFactor, Parameter::DragFactor, factor(DRAG_FACTOR, drag.factor));
            add(Slot::DragCoefficient, Parameter::DragCoefficient, coefficient(DRAG_COEFFICIENT, before.coefficient, drag.coefficient));
            add(Slot::Drag, Parameter::CentralAttraction, central(made_with(given.drag), *mu));
        }
        if self.newtonian.is_some() || !self.of_orbits { add(Slot::Newtonian, Parameter::CentralAttraction, central(made_with(given.newtonian), self.newtonian.unwrap_or(self.mu))); }
        all
    }

    fn put(&mut self, slot: Slot, driver: &Driver) {
        let value = driver.value();
        match slot {
            Slot::Orbit => self.mu = value,
            Slot::Zonal => self.zonal = value,
            Slot::Tesseral => self.tesseral = value,
            Slot::Body(i) => self.bodies[i].1 = value,
            Slot::ByBody(i) => self.by_bodies[i] = value,
            Slot::LightFactor => if let Some((light, ..)) = &mut self.sunlight { light.factor = value; },
            Slot::Reflection => if let Some((light, ..)) = &mut self.sunlight { light.reflection = value; },
            Slot::Sunlight => if let Some((.., mu)) = &mut self.sunlight { *mu = value; },
            Slot::DragFactor => if let Some((drag, _)) = &mut self.drag { drag.factor = value; },
            Slot::DragCoefficient => if let Some((drag, _)) = &mut self.drag { drag.coefficient = value; },
            Slot::Drag => if let Some((_, mu)) = &mut self.drag { *mu = value; },
            Slot::Newtonian => self.newtonian = Some(value),
        }
    }
}
