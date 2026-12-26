//! Which of the numbers of the observations each parameter with a name is.
use super::Guess;
use crate::parameters::{Driver, Drivers, Error, List};
use crate::time::Epoch;

/// The parameters of measurements that are to be found, in the order in which they are among [`super::Model::others`]. Those with the same name are one.
#[derive(Clone, Debug, Default)]
pub struct Numbers(List);

impl Numbers {
    /// All that are selected among the parameters of the measurements of a fit, sorted by their names. Those that measurements have in common may be there more than once. From now on, parameters with the same name have the same value,
    /// selected or not, and those without a reference date have this one, as in Orekit's `BatchLSEstimator`.
    pub fn of_fit(all: &mut Drivers, parameters: impl IntoIterator<Item = usize>, date: Epoch) -> Result<Self, Error> {
        let mut list = List::default();
        for id in parameters { all.add(&mut list, id)?; }
        set_dates(all, &list, date);
        all.filter(&mut list, true);
        all.sort(&mut list);
        Ok(Self(list))
    }

    /// Some parameters, all of them selected, in the order in which a filter gets them (`KalmanEstimatorBuilder.estimatedMeasurementsParameters`), and the date of its first state for those without a reference date.
    /// For the others see [`Numbers::before`].
    pub fn of_filter(all: &mut Drivers, parameters: impl IntoIterator<Item = usize>, date: Epoch) -> Result<Self, Error> {
        let mut list = List::default();
        for id in parameters { all.add(&mut list, id)?; }
        set_dates(all, &list, date);
        Ok(Self(list))
    }

    /// Gives those parameters of the next measurement of a filter a reference date that have none yet: the date of the measurement before, or of the first state.
    pub fn before(all: &mut Drivers, parameters: impl IntoIterator<Item = usize>, last: Epoch) {
        for id in parameters { if all[id].reference_date.is_none() { all.set_reference_date(id, Some(last)); } }
    }

    /// Which one a parameter is, by its name.
    pub fn of(&self, all: &Drivers, parameter: &Driver) -> Option<usize> { all.of(&self.0).position(|id| all[id].name == parameter.name) }

    /// Where to start from.
    pub fn guesses(&self, all: &Drivers) -> Vec<Guess> { all.of(&self.0).map(|id| Guess::from(&all[id])).collect() }

    /// Gives the parameters the values that were found.
    pub fn take(&self, all: &mut Drivers, values: &[f64]) {
        let ids: Vec<usize> = all.of(&self.0).collect();
        for (id, value) in ids.into_iter().zip(values) { all.set(id, *value); }
    }

    /// The parameters themselves, by their numbers among all.
    pub fn parameters(&self, all: &Drivers) -> Vec<usize> { all.of(&self.0).collect() }
}

fn set_dates(all: &mut Drivers, list: &List, date: Epoch) {
    let ids: Vec<usize> = all.of(list).collect();
    Numbers::before(all, ids, date);
}
