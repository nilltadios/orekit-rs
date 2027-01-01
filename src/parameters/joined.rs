//! Parameters of the same name, which always have the same value.
use super::{by_name, check_scale, Dates, Driver, Side};
use crate::errors::Error;
use crate::events::Limit;
use crate::lof::Number as _;
use crate::time::Epoch;

/// Parameters by their numbers, some of which are joined, as those in Orekit's `ParameterDriversList`s.
///
/// Joined parameters have a common one, which is another parameter and has a number like the others. A change of any of them goes to the common one, and from there to all others. Each of them keeps to its own
/// limits, though: where these differ, so can the values.
#[derive(Clone, Debug)]
pub struct Drivers<D: Dates = Epoch> { all: Vec<Joined<D>>, groups: Vec<Group> }

impl<D: Dates> Default for Drivers<D> { fn default() -> Self { Self { all: Vec::new(), groups: Vec::new() } } }

/// A parameter, and the group that it belongs to.
#[derive(Clone, Debug)]
struct Joined<D: Dates> { driver: Driver<D>, group: Option<usize>,
    /// For a date or the duration of a burn: the numbers of its start, stop, middle and duration, and which of them it is.
    burn: Option<([usize; 4], Limit)> }

#[derive(Clone, Debug)]
struct Group { common: usize, members: Vec<usize> }

/// A list of parameters, one for each name, as Orekit's `ParameterDriversList`. Only [`Drivers`] knows what is in it.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct List(Vec<usize>);

impl<D: Dates> std::ops::Index<usize> for Drivers<D> {
    type Output = Driver<D>;
    fn index(&self, id: usize) -> &Driver<D> { &self.all[self.current(id)].driver }
}

impl Drivers {
    /// None yet. For numbers with derivatives take the default.
    pub fn new() -> Self { Self::default() }
}

impl<D: Dates> Drivers<D> {
    /// Takes a parameter and returns its number.
    pub fn insert(&mut self, driver: Driver<D>) -> usize {
        self.all.push(Joined { driver, group: None, burn: None });
        self.all.len() - 1
    }

    /// The number of a parameter, or of the one that took its place when two groups became one.
    fn current(&self, id: usize) -> usize {
        match self.group(id) { Some(g) if !g.members.contains(&id) => g.common, _ => id }
    }
    fn group(&self, id: usize) -> Option<&Group> { self.all[id].group.map(|g| &self.groups[g]) }

    /// The parameters that are joined with this one, in the order in which they came, without the common one.
    pub fn members(&self, id: usize) -> &[usize] { self.group(id).map_or(&[], |g| &g.members) }

    /// Tells a change of `id` to all that are joined with it: `tell` gets the parameter to change and the one that has changed.
    fn spread(&mut self, id: usize, tell: impl Fn(&mut Driver<D>, &Driver<D>)) {
        let Some(g) = self.all[id].group else { return };
        let common = self.groups[g].common;
        if id != common { self.tell(common, id, &tell); }
        self.tell_members(g, id, &tell);
    }
    fn tell_members(&mut self, g: usize, but: usize, tell: impl Fn(&mut Driver<D>, &Driver<D>)) {
        let common = self.groups[g].common;
        for k in 0..self.groups[g].members.len() {
            let member = self.groups[g].members[k];
            if member != but { self.tell(member, common, &tell); }
        }
    }
    fn tell(&mut self, to: usize, from: usize, tell: impl Fn(&mut Driver<D>, &Driver<D>)) {
        if let Ok([to, from]) = self.all.get_disjoint_mut([to, from]) { tell(&mut to.driver, &from.driver); }
    }

    fn change(&mut self, id: usize, first: impl FnOnce(&mut Driver<D>), tell: impl Fn(&mut Driver<D>, &Driver<D>)) {
        let id = self.current(id);
        first(&mut self.all[id].driver);
        self.spread(id, tell);
    }

    /// Says that these are the start, the stop, the middle and the duration of one burn: a change of one that is selected moves two others, before those that are joined with it hear of it.
    pub(crate) fn bind(&mut self, burn: [usize; 4]) { for (id, limit) in burn.into_iter().zip(Limit::ALL) { self.all[id].burn = Some((burn, limit)); } }

    pub fn set(&mut self, id: usize, value: D::Number) {
        let id = self.current(id);
        self.place(id, value);
        let Some(g) = self.all[id].group else { return };
        let common = self.groups[g].common;
        if id != common { self.place(common, self.all[id].driver.value); }
        for k in 0..self.groups[g].members.len() {
            let member = self.groups[g].members[k];
            if member != id { self.place(member, self.all[common].driver.value); }
        }
    }

    /// Changes one alone, and what depends on it.
    fn place(&mut self, id: usize, value: D::Number) {
        let Joined { driver, burn, .. } = &mut self.all[id];
        let old = driver.value;
        driver.set(value);
        let (Some((burn, limit)), true) = (*burn, driver.selected) else { return };
        for (other, share) in limit.moves((self.all[id].driver.value - old).value()) {
            let other = burn[other as usize];
            self.set(other, self.all[other].driver.value + share);
        }
    }
    pub fn set_normalized(&mut self, id: usize, normalized: D::Number) { self.set(id, self[id].physical(normalized)); }
    pub fn set_reference(&mut self, id: usize, reference: D::Number) { self.change(id, |d| d.reference = reference, |to, from| to.reference = from.reference); }
    pub fn set_reference_date(&mut self, id: usize, date: Option<D>) { self.change(id, |d| d.reference_date = date, |to, from| to.reference_date.clone_from(&from.reference_date)); }
    pub fn set_scale(&mut self, id: usize, scale: f64) { self.change(id, |d| d.scale = scale, |to, from| to.scale = from.scale); }
    pub fn select(&mut self, id: usize, selected: bool) { self.change(id, |d| d.selected = selected, |to, from| to.selected = from.selected); }
    pub fn rename(&mut self, id: usize, name: &str) { self.change(id, |d| d.name = name.into(), |to, from| to.name.clone_from(&from.name)); }
    /// As in Orekit, those that are joined with it keep their dates.
    pub fn set_validity(&mut self, id: usize, validity: [Epoch; 2]) {
        let id = self.current(id);
        self.all[id].driver.validity = validity;
    }
    pub fn set_least(&mut self, id: usize, least: f64) -> Result<(), Error> { self.limit(id, Side::Least, least) }
    pub fn set_most(&mut self, id: usize, most: f64) -> Result<(), Error> { self.limit(id, Side::Most, most) }

    fn limit(&mut self, id: usize, side: Side, limit: f64) -> Result<(), Error> {
        let id = self.current(id);
        side.check(&self.all[id].driver, limit)?;
        if let Some(g) = self.group(id) {
            for &k in g.members.iter().chain([&g.common]) { side.check(&self.all[k].driver, limit)?; }
        }
        // all have the new limit before the first value moves, and that of the parameter itself moves last
        let tell = |d: &mut Driver<D>| { d.limits[side as usize] = limit; if side.excludes(d) { d.set(limit.into()); } };
        self.all[id].driver.limits[side as usize] = limit;
        if let Some(g) = self.all[id].group {
            let common = self.groups[g].common;
            self.all[common].driver.limits[side as usize] = limit;
            self.tell_members(g, id, |to, _| tell(to));
            if id != common && side.excludes(&self.all[common].driver) {
                self.all[common].driver.set(limit.into());
                self.tell_members(g, id, |to, from| to.set(from.value));
            }
        }
        if side.excludes(&self.all[id].driver) { self.set(id, limit.into()); }
        Ok(())
    }

    /// The numbers of the common parameters of a list.
    pub fn of(&self, list: &List) -> impl DoubleEndedIterator<Item = usize> + ExactSizeIterator { list.0.iter().map(|&id| self.current(id)) }
    pub fn find(&self, list: &List, name: &str) -> Option<usize> { self.of(list).find(|&id| self.all[id].driver.name == name) }

    /// Adds a parameter to a list, and joins it with that of its name if there is one: all get its value and its reference date, and they are selected if one of them was. If both are joined with others already, they keep their
    /// values until the next change. The first of a name must have a scale that is not too small.
    pub fn add(&mut self, list: &mut List, id: usize) -> Result<(), Error> {
        let id = self.current(id);
        match (self.find(list, &self.all[id].driver.name), self.all[id].group) {
            (Some(here), Some(g)) => self.merge(here, self.groups[g].common),
            (Some(here), None) => self.join(here, id),
            (None, Some(g)) => list.0.push(self.groups[g].common),
            (None, None) => list.0.push(self.start(id)?),
        }
        Ok(())
    }

    /// The common parameter of a new group.
    fn start(&mut self, id: usize) -> Result<usize, Error> {
        let mut driver = self.all[id].driver.clone();
        check_scale(&driver.name, driver.scale)?;
        driver.set(driver.value);
        let (g, common) = (self.groups.len(), self.all.len());
        self.all.push(Joined { driver, group: Some(g), burn: None });
        self.groups.push(Group { common, members: vec![id] });
        self.all[id].group = Some(g);
        Ok(common)
    }

    fn join(&mut self, common: usize, id: usize) {
        let Driver { value, reference_date, .. } = self.all[id].driver.clone();
        self.set(common, value);
        self.set_reference_date(common, reference_date);
        self.select_both(common, id);
        self.all[id].group = self.all[common].group;
        self.members_of(common).push(id);
    }

    fn members_of(&mut self, id: usize) -> &mut Vec<usize> { let g = self.all[id].group.unwrap_or(0); &mut self.groups[g].members }

    /// If one of them is selected, both are.
    fn select_both(&mut self, a: usize, b: usize) {
        if self.all[a].driver.selected { self.select(b, true); } else { self.select(a, self.all[b].driver.selected); }
    }

    /// Makes one group of two. That of `other` is empty then, and `other` stands for `common`.
    fn merge(&mut self, common: usize, other: usize) {
        if common == other { return; }
        self.set_reference_date(common, self.all[other].driver.reference_date.clone());
        self.select_both(common, other);
        let moved = std::mem::take(self.members_of(other));
        let (g, old) = (self.all[common].group, self.all[other].group);
        for joined in &mut self.all { if joined.group == old { joined.group = g; } }
        self.members_of(common).extend(moved);
    }

    /// Sorts a list by the names.
    pub fn sort(&self, list: &mut List) { list.0.sort_by(|&a, &b| by_name(&self[a].name, &self[b].name)); }
    /// Leaves only those that are selected, or only those that are not.
    pub fn filter(&self, list: &mut List, selected: bool) { list.0.retain(|&id| self[id].selected == selected); }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn of(name: &str, value: f64, limits: [f64; 2]) -> Driver { Driver::new(name, value, 1.0, limits).unwrap() }

    #[test]
    fn those_with_the_same_name_are_one() {
        let mut all = Drivers::new();
        let [a, b, c] = [("x", 1.0, [0.0, 9.0]), ("x", 5.0, [0.0, 4.0]), ("y", 7.0, Driver::FREE)].map(|(name, value, limits)| all.insert(of(name, value, limits)));
        let mut list = List::default();
        for id in [c, a, b] { all.add(&mut list, id).unwrap(); }
        all.sort(&mut list);
        let ids: Vec<_> = all.of(&list).collect();
        assert_eq!(ids.iter().map(|&id| (all[id].name.as_str(), all[id].value())).collect::<Vec<_>>(), [("x", 5.0), ("y", 7.0)]);
        all.set(a, 3.0);
        assert_eq!((all[a].value(), all[b].value(), all[ids[0]].value()), (3.0, 3.0, 3.0));
        all.set(ids[0], 8.0);
        assert_eq!((all[a].value(), all[b].value(), all[ids[0]].value()), (8.0, 4.0, 8.0));
        // another parameter does not allow this
        assert!(all.set_least(a, 6.0).unwrap_err().is(crate::errors::Hipparchus::NumberTooLarge));
        assert_eq!(all[a].limits(), [0.0, 9.0]);
        all.select(b, true);
        all.filter(&mut list, true);
        assert_eq!(all.of(&list).collect::<Vec<_>>(), [ids[0]]);
    }

    #[test]
    fn groups_become_one() {
        let mut all = Drivers::new();
        let [a, b] = [1.0, 2.0].map(|value| all.insert(of("x", value, Driver::FREE)));
        let (mut one, mut two) = (List::default(), List::default());
        all.add(&mut one, a).unwrap();
        all.add(&mut two, b).unwrap();
        all.add(&mut one, b).unwrap();
        assert_eq!((all[a].value(), all[b].value()), (1.0, 2.0));
        assert!(all.of(&one).eq(all.of(&two)));
        all.set(b, 4.0);
        assert_eq!((all[a].value(), all.members(a)), (4.0, &[a, b][..]));
    }
}
