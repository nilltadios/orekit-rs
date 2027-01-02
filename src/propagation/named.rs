//! The parameters of all forces of a propagation by the names that Orekit gives them.
//!
//! In Orekit each force has parameters with values of their own. When a propagator is asked for matrices, or built for an estimator, all parameters of one name get one value, and matrices have one column
//! for them. [`Named`] does that before a propagation, so that nothing looks for names during one.
use super::{Burner, Central, Forces, Maneuvers, Parameter, Sunlight};
use crate::atmosphere::Drag;
use crate::bodies::{Body, Center, Ephemeris};
use crate::forces::{Adjustable, Force, More, ATTRACTION, CENTRAL_ATTRACTION, COEFFICIENT, FLOW, FLOWS_OUT, LIGHT_FACTOR, REFLECTION, THRUST};
use crate::forces::drag::{DRAG_COEFFICIENT, DRAG_FACTOR};
use crate::events::{Driven, Limit};
use crate::frames::Earth;
use crate::parameters::{Driver, Names, Owner};
use crate::time::Epoch;

/// Forces with parameters that can change, made from others that stay as they are.
#[derive(Clone)]
pub struct Named<'a> { own: Own<'a>, names: Names }

/// The forces with the values that their parameters have now.
#[derive(Clone)]
struct Own<'a> {
    base: &'a Forces<'a>,
    mu: f64, central: Central, bodies: Vec<(Body, f64)>, sunlight: Option<(Sunlight, &'a Ephemeris, &'a Earth)>, drag: Option<Drag<'a>>,
    /// If they have changed.
    more: Option<More<'a>>, maneuvers: Option<Maneuvers<'a>>,
    /// The burns whose dates have names.
    burns: Vec<(Burner, String, Driven)>,
    /// Whether the central attraction of the orbit comes first, as in orbit determination.
    of_orbits: bool,
}

/// Where a force keeps the value of a parameter.
#[derive(Clone, Copy)]
enum Slot { Gravity, Body(usize), Relativity, LightFactor, Reflection, DragFactor, DragCoefficient, SolidTides, OceanTides,
    /// Of a less common force by its number, and the number of the parameter there.
    More(usize, usize),
    Thrust(usize), Flow(usize),
    /// A date or the duration of a burn, by its number in [`Own::burns`].
    Burning(usize, Limit), Central,
    /// Only for orbit determination.
    Newtonian }

impl<'a> Named<'a> {
    /// With the values that the forces have now. Of the parameters, those are selected that the less common forces have selected.
    pub fn new(base: &'a Forces<'a>) -> Self { Self::with(base, false) }

    /// The same for orbit determination. In Orekit a builder of propagators has a parameter for the central attraction, that of the first guess of the orbit, which comes before those of the forces. So it gives
    /// the reference, but the last of the forces gives the value, and a Newtonian attraction is not among them unless it was given.
    pub fn of_orbits(base: &'a Forces<'a>) -> Self { Self::with(base, true) }

    fn with(base: &'a Forces<'a>, of_orbits: bool) -> Self {
        let mut own = Own { base, mu: base.mu, central: base.central, bodies: base.bodies.map_or(Vec::new(), |b| b.1.to_vec()), sunlight: base.sunlight, drag: base.drag, more: None, maneuvers: None, burns: Vec::new(), of_orbits };
        own.burns = own.dated().collect();
        own.share();
        Self { names: Names::of(&own), own }
    }

    /// The forces with the values that the parameters have now.
    pub fn forces(&self) -> Forces<'_> { self.own.forces() }

    /// All parameters of all forces, in the order of the forces.
    pub fn parameters(&self) -> Vec<Adjustable> { self.names.parameters(&self.own) }

    /// Whether matrices get a column for the parameters of this name.
    pub fn is_selected(&self, name: &str) -> bool { self.names.is_selected(name) }

    /// Whether matrices are to get one.
    pub fn select(&mut self, name: &str, on: bool) { self.names.select(name, on); }

    /// Gives all parameters of one name the same value, as Orekit does when it is asked for matrices or finds orbits, and not before: that of the last force that has the name, as far as the limits of all allow. The
    /// Newtonian attraction is the last force.
    pub fn join(&mut self) { self.names.together(&mut self.own, |_, _, _| {}); }

    /// Joins the parameters and then sets that of a name; `false` if there is none.
    pub fn set(&mut self, name: &str, value: f64) -> bool { self.names.set(&mut self.own, name, value) }

    /// Joins the parameters and gives the selected ones other values, in the order of [`Self::columns`]: how many of their scales they are away from their references.
    pub fn set_normalized(&mut self, values: &[f64]) { self.names.set_normalized(&mut self.own, values); }

    /// All parameters, each name once, as they are when they are joined, in the order of the names.
    pub fn joined(&self) -> Vec<Adjustable> { self.names.common(&self.own, |_| true) }

    /// The selected parameters, each name once, as they are when they are joined, in the order that Orekit gives the columns of its matrices.
    pub fn columns(&self) -> Vec<Adjustable> { self.names.common(&self.own, |name| self.is_selected(name)) }

    /// A parameter as it is when all are joined.
    pub(crate) fn find(&self, parameter: Parameter) -> Option<Driver> { self.names.find(&self.own, parameter) }

    /// Joins the parameters and sets some of them; what the forces do not have does not matter.
    pub(crate) fn adjust(&mut self, values: &[(Parameter, f64)]) { self.names.adjust(&mut self.own, values); }

    /// Lets something burn between other dates.
    pub(crate) fn burn_between(&mut self, burner: Burner, dates: [Epoch; 2]) { self.own.burn_between(burner, dates); }

    /// See [`Own::burning_with`].
    pub(crate) fn burning_with(&self, burner: Burner) -> Vec<(Burner, Driven)> { self.own.burning_with(burner) }
}

impl<'a> Own<'a> {
    /// The burns between two dates that have a name.
    fn dated(&self) -> impl Iterator<Item = (Burner, String, Driven)> + use<'a> {
        let base = self.base;
        let engines = base.more.into_iter().flat_map(|m| m.forces().iter().enumerate()).filter_map(|(i, f)| if let Force::Engine(e) = f { Some((Burner::Engine(i), e.burn_name.clone()?)) } else { None });
        let burns = base.maneuvers.into_iter().flat_map(|m| m.names.iter().enumerate()).filter_map(|(i, name)| Some((Burner::Burn(i), name.clone()?)));
        engines.chain(burns).filter_map(|(burner, name)| { let [start, stop] = burner.dates(base)?; Some((burner, name, Driven::new(start, stop))) })
    }

    /// This burn and all others whose dates have the same names, in the order of the forces, as far as they burn between dates.
    pub(crate) fn burning_with(&self, burner: Burner) -> Vec<(Burner, Driven)> {
        match self.burns.iter().find(|b| b.0 == burner) {
            Some((_, name, _)) => self.burns.iter().filter(|b| b.1 == *name).map(|b| (b.0, b.2)).collect(),
            None => burner.dates(self.base).map(|[start, stop]| (burner, Driven::new(start, stop))).into_iter().collect(),
        }
    }

    /// Lets forces that have parameters of the same name know them by the same [`Parameter`], that of the first one.
    fn share(&mut self) {
        let slots = self.places();
        for (i, (slot, a)) in slots.iter().enumerate().filter(|(_, s)| !s.1.driver.name.is_empty()) {
            let Some((_, first)) = slots[..i].iter().find(|(_, b)| b.driver.name == a.driver.name).filter(|(_, b)| b.parameter != a.parameter) else { continue };
            match *slot {
                Slot::More(i, k) => if let Some(more) = self.own_more() { more.forces[i].share(k, first.parameter); },
                Slot::Thrust(i) => if let Some(m) = self.own_maneuvers() { m.burns[i].shared[0] = Some(first.parameter); },
                Slot::Flow(i) => if let Some(m) = self.own_maneuvers() { m.burns[i].shared[1] = Some(first.parameter); },
                // of burns of one name, Orekit differentiates by the dates of the first one alone
                _ => {}
            }
        }
    }

    /// The less common forces and the manoeuvres, as they can be changed.
    fn own_more(&mut self) -> Option<&mut More<'a>> { let base = self.base.more?; Some(self.more.get_or_insert_with(|| base.clone())) }
    fn own_maneuvers(&mut self) -> Option<&mut Maneuvers<'a>> { let base = self.base.maneuvers?; Some(self.maneuvers.get_or_insert_with(|| base.clone())) }

    /// The forces with the values that the parameters have now.
    pub fn forces(&self) -> Forces<'_> {
        Forces { mu: self.mu, central: self.central, bodies: self.base.bodies.map(|(ephemeris, _)| (ephemeris, self.bodies.as_slice())), sunlight: self.sunlight, drag: self.drag,
            more: self.more.as_ref().or(self.base.more), maneuvers: self.maneuvers.as_ref().or(self.base.maneuvers), ..*self.base }
    }

    /// Adds what `ParameterDrivenDateIntervalDetector` has for a burn whose dates have names.
    fn add_dates(&self, burner: Burner, add: &mut impl FnMut(Slot, Parameter, Driver)) {
        let Some((t, (_, name, now))) = self.burns.iter().enumerate().find(|(_, b)| b.0 == burner) else { return };
        for (limit, end) in Limit::ALL.into_iter().zip(["_START", "_STOP", "_MEDIAN", "_DURATION"]) {
            let (reference, limits) = if limit == Limit::Duration { (now.first_duration(), Driver::POSITIVE) } else { (0.0, Driver::FREE) };
            add(Slot::Burning(t, limit), Parameter::Timing(burner, limit), Driver::of(&format!("{name}{end}"), reference, 1.0, limits).with(now.value(limit)));
        }
    }

    /// Lets something burn between other dates.
    fn burn_between(&mut self, burner: Burner, dates: [Epoch; 2]) {
        match burner {
            Burner::Burn(i) => if let Some(m) = self.own_maneuvers() { m.burns[i] = m.burns[i].between(dates); },
            Burner::Engine(i) => if let Some(more) = self.own_more() && let Force::Engine(e) = &mut more.forces[i] { e.burn_between(dates); },
        }
    }
}

impl Owner for Own<'_> {
    type Place = Slot;

    fn places(&self) -> Vec<(Slot, Adjustable)> {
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
                self.add_dates(Burner::Engine(i), &mut add);
            }
        }
        if let Some(m) = self.maneuvers.as_ref().or(base.maneuvers) {
            let first = base.maneuvers.map_or(&[][..], |m| &m.burns);
            for (i, (burn, before)) in m.burns.iter().zip(first).enumerate() {
                let called = |what: &str| m.names.get(i).and_then(Option::as_ref).map_or(String::new(), |name| format!("{name}{what}"));
                let [thrust, flow] = burn.parameters(i);
                add(Slot::Thrust(i), thrust, Driver::of(&called("thrust"), before.thrust(), THRUST, Driver::POSITIVE).with(burn.thrust()));
                add(Slot::Flow(i), flow, Driver::of(&called("flow rate"), before.flow(), FLOW, FLOWS_OUT).with(burn.flow()));
                self.add_dates(Burner::Burn(i), &mut add);
            }
        }
        if !self.of_orbits { add(Slot::Central, Parameter::CentralAttraction, central(base.mu).with(self.mu)); } else if let (Some(gm), Some(before)) = (own.newtonian, base.central.newtonian) { add(Slot::Newtonian, Parameter::CentralAttraction, central(before).with(gm)); }
        all
    }

    fn put(&mut self, slot: Slot, driver: &Driver) {
        let value = driver.value();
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
            Slot::More(i, k) => if let Some(more) = self.own_more() { more.forces[i].put(i, k, driver); },
            Slot::Thrust(i) => if let Some(m) = self.own_maneuvers() { m.burns[i] = m.burns[i].with_thrust(value); },
            Slot::Flow(i) => if let Some(m) = self.own_maneuvers() { m.burns[i] = m.burns[i].with_flow(value); },
            Slot::Burning(t, limit) => { self.burns[t].2.put(limit, value); }
            Slot::Central => self.mu = value,
            Slot::Newtonian => self.central.newtonian = Some(value),
        }
    }

    fn ends_burn(slot: Slot) -> bool { matches!(slot, Slot::Burning(_, Limit::Duration)) }

    fn settle(&mut self) {
        for t in 0..self.burns.len() {
            let (burner, dates) = (self.burns[t].0, self.burns[t].2.dates());
            if burner.dates(&self.forces()).is_some_and(|now| now != dates) { self.burn_between(burner, dates); }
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

    /// Those whose dates have the name of the burn that is asked for, not of another one.
    #[test]
    fn burns_with_the_dates_of_one_name() {
        use crate::propagation::{Burn, Cost};
        let utc = crate::time::Utc::parse_tai_utc_dat(" 1972 JAN  1 =JD 2441317.5  TAI-UTC=  10.0       S + (MJD - 41317.) X 0.0      S").unwrap();
        let earth = Earth { utc, eop: crate::frames::Eop::EMPTY };
        let burn = |t: f64| Burn::new(Epoch::J2000.shifted(t), 60.0, 1.0, 300.0, crate::math::Vector3::PLUS_I, Cost::Norm, None);
        let maneuvers = Maneuvers { burns: [0.0, 100.0, 200.0].map(burn).into(), names: ["a", "b", "a"].map(|n| Some(n.to_string())).into(), impulses: Vec::new(), earth: &earth };
        let forces = Forces { mu: 4.0e14, maneuvers: Some(&maneuvers), ..Default::default() };
        let named = Named::new(&forces);
        let with = |i| named.burning_with(Burner::Burn(i)).into_iter().map(|b| match b.0 { Burner::Burn(i) | Burner::Engine(i) => i }).collect::<Vec<_>>();
        assert_eq!([0, 1, 2].map(with), [vec![0, 2], vec![1], vec![0, 2]]);
    }
}
