//! Attitudes between those of a table (`TabulatedProvider`, `TabulatedLofOffset` and `AggregateBoundedAttitudeProvider`).
use super::Motion;
use crate::ccsds::{Sample, MOST_CONDITIONS};
use crate::ephemeris::window;
use crate::time::Epoch;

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

    /// By the last of several tables, in the order of the dates from which they count, that has started, or else by the first.
    pub fn of_many(tables: &[(Epoch, Self)], date: Epoch) -> Option<Motion> { tables.iter().rev().find(|t| t.0 <= date).or(tables.first())?.1.at(date) }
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
