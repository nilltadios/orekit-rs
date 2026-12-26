//! The parameters of all forces of a propagation by the names that Orekit gives them.
//!
//! In Orekit each force has parameters with values of their own. When a propagator is asked for matrices, or built for an estimator, all parameters of one name get one value, and matrices have one column
//! for them. [`Named`] does that before a propagation, so that nothing looks for names during one.
use super::{Burner, Central, Forces, Maneuvers, Parameter, Sunlight};
use crate::atmosphere::Drag;
use crate::bodies::{Body, Center, Ephemeris};
use crate::forces::{Adjustable, Force, More, ATTRACTION, CENTRAL_ATTRACTION, COEFFICIENT, LIGHT_FACTOR, REFLECTION};
use crate::forces::drag::{DRAG_COEFFICIENT, DRAG_FACTOR};
use crate::frames::Earth;
use crate::parameters::{by_name, Driver, Drivers, List};
use crate::time::Epoch;

/// Forces with parameters that can change, made from others that stay as they are.
#[derive(Clone)]
pub struct Named<'a> {
    base: &'a Forces<'a>,
    mu: f64, central: Central, bodies: Vec<(Body, f64)>, sunlight: Option<(Sunlight, &'a Ephemeris, &'a Earth)>, drag: Option<Drag<'a>>,
    /// If they have changed.
    more: Option<More<'a>>, maneuvers: Option<Maneuvers<'a>>,
    /// What has a name, by its place among the parameters, once all of one name are joined. They stay so: a value that is set later goes to all of them, and each cuts it off at its own limits.
    joined: Option<(Drivers, List)>,
    /// Names of what matrices have columns for.
    selected: Vec<String>,
    /// Whether the central attraction of the orbit comes first, as in orbit determination.
    of_orbits: bool,
}

/// Where a force keeps the value of a parameter.
#[derive(Clone, Copy)]
enum Slot { Gravity, Body(usize), Relativity, LightFactor, Reflection, DragFactor, DragCoefficient, SolidTides, OceanTides,
    /// Of a less common force by its number, and the number of the parameter there.
    More(usize, usize),
    Thrust(usize), Central,
    /// Only for orbit determination.
    Newtonian }

impl<'a> Named<'a> {
    /// With the values that the forces have now. Of the parameters, those are selected that the less common forces have selected.
    pub fn new(base: &'a Forces<'a>) -> Self { Self::with(base, false) }

    /// The same for orbit determination. In Orekit a builder of propagators has a parameter for the central attraction, that of the first guess of the orbit, which comes before those of the forces. So it gives
    /// the reference, but the last of the forces gives the value, and a Newtonian attraction is not among them unless it was given.
    pub fn of_orbits(base: &'a Forces<'a>) -> Self { Self::with(base, true) }

    fn with(base: &'a Forces<'a>, of_orbits: bool) -> Self {
        let mut named = Self { base, mu: base.mu, central: base.central, bodies: base.bodies.map_or(Vec::new(), |b| b.1.to_vec()), sunlight: base.sunlight, drag: base.drag, more: None, maneuvers: None, joined: None, selected: Vec::new(), of_orbits };
        named.selected = named.slots().into_iter().map(|(_, a)| a.driver).filter(|d| d.selected).map(|d| d.name).collect();
        named
    }

    /// The forces with the values that the parameters have now.
    pub fn forces(&self) -> Forces<'_> {
        Forces { mu: self.mu, central: self.central, bodies: self.base.bodies.map(|(ephemeris, _)| (ephemeris, self.bodies.as_slice())), sunlight: self.sunlight, drag: self.drag,
            more: self.more.as_ref().or(self.base.more), maneuvers: self.maneuvers.as_ref().or(self.base.maneuvers), ..*self.base }
    }

    /// All parameters in the order of the forces, with that of the Newtonian attraction last as in Orekit.
    fn slots(&self) -> Vec<(Slot, Adjustable)> {
        let mut all = Vec::new();
        let mut add = |slot, parameter, driver| all.push((slot, Adjustable { parameter, driver }));
        let attraction = |name: &str, gm: f64| Driver::of(name, gm, ATTRACTION, Driver::POSITIVE);
        let central = |gm: f64| attraction(CENTRAL_ATTRACTION, gm);
        // Orekit has 1 for the reference of factors
        let factor = |name: &str, value: f64| Driver::of(name, 1.0, COEFFICIENT, Driver::POSITIVE).with(value);
        // what the forces were made with stays the reference, and what gravity and tides take instead of that of their field is a value set later
        let (base, own) = (self.base, &self.central);
        let coefficient = |name: &str, reference: f64, value: f64| Driver::of(name, reference, COEFFICIENT, Driver::FREE).with(value);
        let first = base.bodies.map_or(&[][..], |b| b.1);
        if self.of_orbits { add(Slot::Central, Parameter::CentralAttraction, central(base.mu).with(self.mu)); }
        if let Some((field, _)) = base.gravity { add(Slot::Gravity, Parameter::CentralAttraction, central(field.mu).with(own.gravity.unwrap_or(field.mu))); }
        for (i, (&(body, gm), before)) in self.bodies.iter().zip(first).enumerate() { add(Slot::Body(i), Parameter::Attraction(body), attraction(&format!("{} attraction coefficient", Center::from(body).name()), before.1).with(gm)); }
        if base.relativity { add(Slot::Relativity, Parameter::CentralAttraction, central(base.central.relativity.unwrap_or(base.mu)).with(own.relativity.unwrap_or(self.mu))); }
        if let (Some((light, ..)), Some((before, ..))) = (&self.sunlight, &base.sunlight) {
            add(Slot::LightFactor, Parameter::LightFactor, factor(LIGHT_FACTOR, light.factor));
            add(Slot::Reflection, Parameter::ReflectionCoefficient, coefficient(REFLECTION, before.reflection, light.reflection));
        }
        if let (Some(drag), Some(before)) = (&self.drag, &base.drag) {
            add(Slot::DragFactor, Parameter::DragFactor, factor(DRAG_FACTOR, drag.factor));
            add(Slot::DragCoefficient, Parameter::DragCoefficient, coefficient(DRAG_COEFFICIENT, before.coefficient, drag.coefficient));
        }
        if let Some(tides) = &base.tides {
            if let Some((solid, _)) = tides.solid { add(Slot::SolidTides, Parameter::CentralAttraction, central(solid.field.mu).with(own.solid_tides.unwrap_or(solid.field.mu))); }
            if let Some(ocean) = tides.ocean { add(Slot::OceanTides, Parameter::CentralAttraction, central(ocean.field.mu).with(own.ocean_tides.unwrap_or(ocean.field.mu))); }
        }
        if let Some(more) = self.more.as_ref().or(base.more) {
            for (i, (force, before)) in more.forces().iter().zip(base.more.map_or(&[][..], More::forces)).enumerate() {
                for (k, (a, before)) in force.adjustable(i).into_iter().zip(before.adjustable(i)).enumerate() { add(Slot::More(i, k), a.parameter, a.driver.referring(before.driver.reference)); }
            }
        }
        if let Some(m) = self.maneuvers.as_ref().or(base.maneuvers) {
            let first = base.maneuvers.map_or(&[][..], |m| &m.burns);
            for (i, (burn, before)) in m.burns.iter().zip(first).enumerate() { add(Slot::Thrust(i), Parameter::Thrust(i), Driver::of("", before.thrust(), crate::forces::THRUST, Driver::POSITIVE).with(burn.thrust())); }
        }
        if !self.of_orbits { add(Slot::Central, Parameter::CentralAttraction, central(base.mu).with(self.mu)); } else if let (Some(gm), Some(before)) = (own.newtonian, base.central.newtonian) { add(Slot::Newtonian, Parameter::CentralAttraction, central(before).with(gm)); }
        all
    }

    /// Gives a force the value of a parameter.
    fn put(&mut self, slot: Slot, driver: &Driver) {
        let value = driver.value();
        let base = self.base;
        match slot {
            Slot::Gravity => self.central.gravity = Some(value),
            Slot::Body(i) => self.bodies[i].1 = value,
            Slot::Relativity => self.central.relativity = Some(value),
            Slot::LightFactor => if let Some((light, ..)) = &mut self.sunlight { light.factor = value; },
            Slot::Reflection => if let Some((light, ..)) = &mut self.sunlight { light.reflection = value; },
            Slot::DragFactor => if let Some(drag) = &mut self.drag { drag.factor = value; },
            Slot::DragCoefficient => if let Some(drag) = &mut self.drag { drag.coefficient = value; },
            Slot::SolidTides => self.central.solid_tides = Some(value),
            Slot::OceanTides => self.central.ocean_tides = Some(value),
            Slot::More(i, k) => if let Some(before) = base.more { self.more.get_or_insert_with(|| before.clone()).forces[i].put(i, k, driver); },
            Slot::Thrust(i) => if let Some(before) = base.maneuvers {
                let burn = &mut self.maneuvers.get_or_insert_with(|| before.clone()).burns[i];
                *burn = burn.with_thrust(value);
            },
            Slot::Central => self.mu = value,
            Slot::Newtonian => self.central.newtonian = Some(value),
        }
    }

    /// All parameters of all forces, in the order of the forces.
    pub fn parameters(&self) -> Vec<Adjustable> {
        self.slots().into_iter().map(|(_, a)| self.marked(a.parameter, a.driver)).collect()
    }

    /// A parameter with its selection.
    fn marked(&self, parameter: Parameter, mut driver: Driver) -> Adjustable {
        driver.selected = self.is_selected(&driver.name);
        Adjustable { parameter, driver }
    }

    /// Whether matrices get a column for the parameters of this name.
    pub fn is_selected(&self, name: &str) -> bool { !name.is_empty() && self.selected.iter().any(|s| s == name) }

    /// Whether matrices are to get one.
    pub fn select(&mut self, name: &str, on: bool) {
        self.selected.retain(|s| s != name);
        if on { self.selected.push(name.into()); }
    }

    /// Joins the parameters by their names, and lets `change` have the common ones before all forces get their values.
    fn together(&mut self, change: impl FnOnce(&mut Drivers, &List, &[(Slot, Adjustable)])) {
        let slots: Vec<_> = self.slots().into_iter().filter(|(_, a)| !a.driver.name.is_empty()).collect();
        let (mut all, list) = self.joined.take().unwrap_or_else(|| {
            let (mut all, mut list) = (Drivers::default(), List::default());
            for (_, a) in &slots { all.insert(a.driver.clone()); }
            // the scales of all forces are good
            for id in 0..slots.len() { let _ = all.add(&mut list, id); }
            (all, list)
        });
        change(&mut all, &list, &slots);
        for (id, (slot, _)) in slots.iter().enumerate() { self.put(*slot, &all[id]); }
        self.joined = Some((all, list));
    }

    /// Gives all parameters of one name the same value, as Orekit does when it is asked for matrices or finds orbits, and not before: that of the last force that has the name, as far as the limits of all allow. The
    /// Newtonian attraction is the last force.
    pub fn join(&mut self) { self.together(|_, _, _| {}); }

    /// Joins the parameters and then sets that of a name; `false` if there is none.
    pub fn set(&mut self, name: &str, value: f64) -> bool {
        let mut found = false;
        self.together(|all, list, _| if let Some(id) = all.find(list, name) { all.set(id, value); found = true; });
        found
    }

    /// The selected parameters, each name once, as they are when they are joined, in the order that Orekit gives the columns of its matrices.
    pub fn columns(&self) -> Vec<Adjustable> { self.common(|name| self.is_selected(name)) }

    /// The parameters with some names, as they are when they are joined, in the order of the names.
    fn common(&self, wanted: impl Fn(&str) -> bool) -> Vec<Adjustable> {
        let mut columns = Vec::new();
        self.clone().together(|all, list, slots| for id in all.of(list) {
            let driver = &all[id];
            let Some((_, a)) = slots.iter().find(|(_, a)| a.driver.name == driver.name).filter(|_| wanted(&driver.name)) else { continue };
            columns.push(self.marked(a.parameter, driver.clone()));
        });
        columns.sort_by(|a, b| by_name(&a.driver.name, &b.driver.name));
        columns
    }

    /// A parameter as it is when all are joined.
    pub(crate) fn find(&self, parameter: Parameter) -> Option<Driver> {
        let slots = self.slots();
        let (_, own) = slots.iter().find(|(_, a)| a.parameter == parameter)?;
        if own.driver.name.is_empty() { return Some(own.driver.clone()); }
        self.common(|name| name == own.driver.name).pop().map(|a| a.driver)
    }

    /// Lets something burn between other dates.
    pub(crate) fn burn_between(&mut self, burner: Burner, dates: [Epoch; 2]) {
        let base = self.base;
        match burner {
            Burner::Burn(i) => if let Some(before) = base.maneuvers {
                let burn = &mut self.maneuvers.get_or_insert_with(|| before.clone()).burns[i];
                *burn = burn.between(dates);
            },
            Burner::Engine(i) => if let Some(before) = base.more && let Force::Engine(e) = &mut self.more.get_or_insert_with(|| before.clone()).forces[i] { e.burn_between(dates); },
        }
    }

    /// Joins the parameters and sets some of them; what the forces do not have does not matter.
    pub(crate) fn adjust(&mut self, values: &[(Parameter, f64)]) {
        self.together(|all, list, slots| for &(parameter, value) in values {
            let id = slots.iter().find(|(_, a)| a.parameter == parameter).and_then(|(_, a)| all.find(list, &a.driver.name));
            if let Some(id) = id { all.set(id, value); }
        });
        for (slot, mut a) in self.slots() {
            let Some(&(_, value)) = values.iter().find(|v| a.driver.name.is_empty() && v.0 == a.parameter) else { continue };
            a.driver.set(value);
            self.put(slot, &a.driver);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::forces::{Light, Shadow, Craft, Surface};

    /// The last force gives the value, within the limits of each.
    #[test]
    fn one_value_for_a_name() {
        let ephemeris = Ephemeris::default();
        let bodies = [(Body::Sun, 1.3e20), (Body::Moon, 4.9e12)];
        let earth = Earth { utc: crate::time::Utc::parse_tai_utc_dat(" 1972 JAN  1 =JD 2441317.5  TAI-UTC=  10.0       S + (MJD - 41317.) X 0.0      S").unwrap(), eop: crate::frames::Eop::EMPTY };
        let light = Force::Light(Light { reference: 1.0, max_check: 60.0, threshold: 1e-7, shadow: Shadow::Cylinder { radius: 6.4e6 },
            craft: Craft::Sphere { factor: 2.0, area: 1.0, surface: Surface::Classical { absorption: 0.5, specular: 0.3 } }, ephemeris: &ephemeris });
        let more = More::new(vec![Force::LenseThirring { gm: 3.0e14 }, light, Force::DeSitter { gm: 1.4e20, ephemeris: &ephemeris }], crate::events::Scene { earth: &earth, grids: None,
            ellipsoid: crate::ellipsoid::Ellipsoid { radius: 6.4e6, flattening: 0.0 }, ephemeris: None, others: crate::events::Fleet::NONE, attitude: crate::attitude::Attitude::Fixed(crate::math::Rotation::IDENTITY), magnetic: [None; 2] }, None);
        let forces = Forces { mu: 4.0e14, bodies: Some((&ephemeris, &bodies)), relativity: true, central: Central { relativity: Some(3.5e14), ..Central::default() }, more: Some(&more), ..Forces::default() };
        let mut named = Named::new(&forces);
        assert_eq!(named.forces().central.relativity, Some(3.5e14));
        for name in ["central attraction coefficient", "Sun attraction coefficient", "Moon attraction coefficient"] { named.select(name, true); }
        named.select("Moon attraction coefficient", false);
        let columns = named.columns();
        assert_eq!(columns.iter().map(|a| (a.parameter, a.driver.value(), a.driver.reference)).collect::<Vec<_>>(),
            [(Parameter::Attraction(Body::Sun), 1.4e20, 1.3e20), (Parameter::CentralAttraction, 4.0e14, 3.5e14)]);
        named.join();
        let value = |named: &Named, name: &str| named.parameters().into_iter().filter(|a| a.driver.name == name).map(|a| a.driver.value()).collect::<Vec<_>>();
        assert_eq!(value(&named, "central attraction coefficient"), [4.0e14; 3]);
        assert!(named.set("central attraction coefficient", 3.9e14) && !named.set("something else", 1.0));
        assert_eq!((named.forces().mu, named.forces().central.relativity), (3.9e14, Some(3.9e14)));
        assert!(named.set("reflection coefficient", 1.5));
        assert_eq!(value(&named, "reflection coefficient"), [1.0]);
        // the common one keeps what was set
        assert!(named.set("Moon attraction coefficient", 4.8e12));
        named.adjust(&[(Parameter::Attraction(Body::Sun), 1.5e20), (Parameter::DragCoefficient, 2.0)]);
        assert_eq!(named.forces().bodies.unwrap().1[0].1, 1.5e20);
        assert_eq!(named.find(Parameter::Attraction(Body::Sun)).unwrap().value(), 1.5e20);
    }
}
