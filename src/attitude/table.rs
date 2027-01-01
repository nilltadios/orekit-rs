//! Attitudes between those of a table (`TabulatedProvider`, `TabulatedLofOffset` and `AggregateBoundedAttitudeProvider`).
use super::Motion;
use crate::ccsds::{Sample, MOST_CONDITIONS};
use crate::coordinates::{FieldTurn, StampedTurn};
use crate::ephemeris::window;
use crate::math::scalar::Scalar;
use crate::time::{Epoch, FieldEpoch, Interpolation};

/// Attitudes at some dates. If they are relative to local orbital axes, [`Motion::after`] the motion of these gives the attitude.
#[derive(Clone, Debug)]
pub struct Table { rows: Vec<(Epoch, Motion)>, samples: usize, conditions: usize }

impl Table {
    /// Interpolates between `samples` attitudes, using their rotation, also their rate, and also their acceleration if `conditions` is
    /// 1, 2 or 3. `None` if there are too few attitudes or this is too much.
    pub fn new(mut rows: Vec<(Epoch, Motion)>, samples: usize, conditions: usize) -> Option<Self> {
        rows.sort_by_key(|r| r.0);
        (samples > 0 && samples <= rows.len() && (1..=3).contains(&conditions) && samples * conditions <= MOST_CONDITIONS).then_some(Self { rows, samples, conditions })
    }

    pub fn start(&self) -> Epoch { self.rows[0].0 }

    /// `None` outside of the table, or if two attitudes have the same date. A date that is no number is not outside of it.
    pub fn at(&self, date: Epoch) -> Option<Motion> {
        let rows = if date.since(self.start()).is_nan() { &self.rows[..self.samples] } else { window(&self.rows, self.samples, date, |r| r.0)? };
        between(rows, self.conditions, date)
    }

    /// The same at a date with derivatives.
    pub fn field_at<T: Scalar>(&self, at: &FieldEpoch<T>) -> Option<FieldTurn<T>> {
        let rows = if at.date.since(self.start()).is_nan() { &self.rows[..self.samples] } else { window(&self.rows, self.samples, at.date, |r| r.0)? };
        let samples: Vec<_> = rows.iter().map(|(date, motion)| StampedTurn::fixed(*date, motion)).collect();
        field_between(&samples, self.conditions, at)
    }

    /// By the last of several tables, in the order of the dates from which they count, that has started, or else by the first.
    pub fn of_many(tables: &[(Epoch, Self)], date: Epoch) -> Option<Motion> { tables.iter().rev().find(|t| t.0 <= date).or(tables.first())?.1.at(date) }
}

pub(super) fn field_between<T: Scalar>(samples: &[StampedTurn<T>], conditions: usize, at: &FieldEpoch<T>) -> Option<FieldTurn<T>> {
    Some(StampedTurn::interpolate(samples, at, &Interpolation { points: samples.len(), ..Interpolation::default() }, conditions - 1)?.turn)
}

/// Interpolation through all of these attitudes.
pub(super) fn between(rows: &[(Epoch, Motion)], conditions: usize, date: Epoch) -> Option<Motion> {
    let mut previous = rows.first()?.0;
    let samples: Vec<Sample> = rows.iter().map(|&(epoch, motion)| {
        let gap = epoch.since(std::mem::replace(&mut previous, epoch));
        Sample { dt: epoch.since(date), gap, motion }
    }).collect();
    Motion::interpolate(&samples, conditions)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_size_of_a_table() {
        let motion = |x: f64| Motion { rotation: crate::math::Rotation::IDENTITY, rate: crate::math::Vector3::new(x, 0.0, 0.0), acceleration: crate::math::Vector3::ZERO };
        let rows: Vec<_> = (0..200).rev().map(|i| (Epoch::J2000.shifted(f64::from(i)), motion(f64::from(i)))).collect();
        assert_eq!(Table::new(rows.clone(), 2, 1).unwrap().start(), Epoch::J2000);
        assert_eq!([(128, 2), (129, 2), (200, 1), (201, 1), (85, 3), (86, 3), (0, 1), (2, 0), (2, 4)].map(|(samples, conditions)| Table::new(rows.clone(), samples, conditions).is_some()),
            [true, false, true, false, true, false, false, false, false]);
    }
}
