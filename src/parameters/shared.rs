//! Parameters of several forces that have the same names.
use super::{by_name, Driver, Drivers, List};
use crate::forces::Adjustable;
use crate::propagation::Parameter;

/// Forces, which keep the values of their parameters in places of their own.
pub(crate) trait Owner: Clone {
    type Place: Copy;
    /// All parameters in the order of the forces, with those of the Newtonian attraction last as in Orekit.
    fn places(&self) -> Vec<(Self::Place, Adjustable)>;
    /// Gives a force the value of a parameter.
    fn put(&mut self, place: Self::Place, driver: &Driver);
    /// Whether this is the last of the four parameters of one burn: its start, stop, middle and duration.
    fn ends_burn(_: Self::Place) -> bool { false }
    /// Follows after all have their values.
    fn settle(&mut self) {}
}

/// What is selected, and what has a name once all of one name are joined. They stay so: a value that is set later goes to all of them, and each cuts it off at its own limits.
#[derive(Clone, Debug, Default)]
pub(crate) struct Names { joined: Option<(Drivers, List)>, selected: Vec<String> }

impl Names {
    /// Those are selected that the forces have selected.
    pub fn of(owner: &impl Owner) -> Self { Self { joined: None, selected: owner.places().into_iter().map(|(_, a)| a.driver).filter(|d| d.selected).map(|d| d.name).collect() } }

    /// All parameters of all forces, in the order of the forces.
    pub fn parameters(&self, owner: &impl Owner) -> Vec<Adjustable> { owner.places().into_iter().map(|(_, a)| self.marked(a.parameter, a.driver)).collect() }

    /// A parameter with its selection.
    fn marked(&self, parameter: Parameter, mut driver: Driver) -> Adjustable {
        driver.selected = self.is_selected(&driver.name);
        Adjustable { parameter, driver }
    }

    pub fn is_selected(&self, name: &str) -> bool { !name.is_empty() && self.selected.iter().any(|s| s == name) }

    pub fn select(&mut self, name: &str, on: bool) {
        self.selected.retain(|s| s != name);
        if on { self.selected.push(name.into()); }
    }

    /// Joins the parameters by their names, and lets `change` have the common ones before all forces get their values.
    pub fn together<O: Owner>(&mut self, owner: &mut O, change: impl FnOnce(&mut Drivers, &List, &[(O::Place, Adjustable)])) {
        let places: Vec<_> = owner.places().into_iter().filter(|(_, a)| !a.driver.name.is_empty()).collect();
        let (mut all, list) = self.joined.take().unwrap_or_else(|| {
            let (mut all, mut list) = (Drivers::default(), List::default());
            for (id, (place, a)) in places.iter().enumerate() {
                all.insert(self.marked(a.parameter, a.driver.clone()).driver);
                if O::ends_burn(*place) { all.bind([id - 3, id - 2, id - 1, id]); }
            }
            // the scales of all forces are good
            for id in 0..places.len() { let _ = all.add(&mut list, id); }
            (all, list)
        });
        for (id, (_, a)) in places.iter().enumerate() { all.select(id, self.is_selected(&a.driver.name)); }
        change(&mut all, &list, &places);
        for (id, (place, _)) in places.iter().enumerate() { owner.put(*place, &all[id]); }
        owner.settle();
        self.joined = Some((all, list));
    }

    /// Joins the parameters and then sets that of a name; `false` if there is none.
    pub fn set(&mut self, owner: &mut impl Owner, name: &str, value: f64) -> bool {
        let mut found = false;
        self.together(owner, |all, list, _| if let Some(id) = all.find(list, name) { all.set(id, value); found = true; });
        found
    }

    /// Joins the parameters and gives those that are selected other values, in the order of the names: how many of their scales they are away from their references.
    pub fn set_normalized(&mut self, owner: &mut impl Owner, values: &[f64]) {
        self.together(owner, |all, list, _| {
            let mut selected = list.clone();
            all.filter(&mut selected, true);
            all.sort(&mut selected);
            for (id, &x) in all.of(&selected).collect::<Vec<_>>().into_iter().zip(values) { all.set_normalized(id, x); }
        });
    }

    /// The parameters with some names, as they are when they are joined, in the order of the names.
    pub fn common(&self, owner: &impl Owner, wanted: impl Fn(&str) -> bool) -> Vec<Adjustable> {
        let mut columns = Vec::new();
        self.clone().together(&mut owner.clone(), |all, list, places| for id in all.of(list) {
            let driver = &all[id];
            let Some((_, a)) = places.iter().find(|(_, a)| a.driver.name == driver.name).filter(|_| wanted(&driver.name)) else { continue };
            columns.push(self.marked(a.parameter, driver.clone()));
        });
        columns.sort_by(|a, b| by_name(&a.driver.name, &b.driver.name));
        columns
    }

    /// A parameter as it is when all are joined.
    pub fn find(&self, owner: &impl Owner, parameter: Parameter) -> Option<Driver> {
        let places = owner.places();
        let (_, own) = places.iter().find(|(_, a)| a.parameter == parameter)?;
        if own.driver.name.is_empty() { return Some(own.driver.clone()); }
        self.common(owner, |name| name == own.driver.name).pop().map(|a| a.driver)
    }

    /// Joins the parameters and sets some of them; what the forces do not have does not matter.
    pub fn adjust(&mut self, owner: &mut impl Owner, values: &[(Parameter, f64)]) {
        self.together(owner, |all, list, places| for &(parameter, value) in values {
            let id = places.iter().find(|(_, a)| a.parameter == parameter).and_then(|(_, a)| all.find(list, &a.driver.name));
            if let Some(id) = id { all.set(id, value); }
        });
        for (place, mut a) in owner.places() {
            let Some(&(_, value)) = values.iter().find(|v| a.driver.name.is_empty() && v.0 == a.parameter) else { continue };
            a.driver.set(value);
            owner.put(place, &a.driver);
        }
    }
}
