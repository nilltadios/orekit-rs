//! Attitudes between those of a table (`TabulatedProvider`, `TabulatedLofOffset` and `AggregateBoundedAttitudeProvider`).
use super::Motion;
use crate::ccsds::{Sample, MOST_CONDITIONS};
use crate::coordinates::{FieldTurn, StampedTurn};
use crate::ephemeris::window;
use crate::errors::{Error, Hipparchus, Orekit};
use crate::math::scalar::Scalar;
use crate::time::{Epoch, FieldEpoch, Interpolation};

/// Attitudes at some dates. If they are relative to local orbital axes, [`Motion::after`] the motion of these gives the attitude.
#[derive(Clone, Debug)]
pub struct Table { rows: Vec<(Epoch, Motion)>, samples: usize, conditions: usize }

impl Table {
    /// Interpolates between `samples` attitudes, using their rotation, also their rate, and also their acceleration if `conditions` is
    /// 1, 2 or 3.
    pub fn new(mut rows: Vec<(Epoch, Motion)>, samples: usize, conditions: usize) -> Result<Self, Error> {
        rows.sort_by_key(|r| r.0);
        if samples == 0 { return Err(Error::new(Hipparchus::NumberTooSmall, [0.into(), 1.into()])); }
        if samples > rows.len() { return Err(Error::new(Orekit::NotEnoughCachedNeighbors, [rows.len().into(), samples.into()])); }
        if !(1..=3).contains(&conditions) { return Err(Error::unchecked("attitudes have a rotation, a rate and an acceleration")); }
        if samples * conditions > MOST_CONDITIONS { return Err(Error::refused("so many attitudes are not used at once")); }
        Ok(Self { rows, samples, conditions })
    }

    fn near(&self, date: Epoch) -> Result<&[(Epoch, Motion)], Error> {
        window(&self.rows, self.samples, date, |r| r.0).ok_or_else(|| {
            let (first, last) = (self.start(), self.rows[self.rows.len() - 1].0);
            let (message, end, gap) = if date < first { (Orekit::UnableToGenerateNewDataBefore, first, first.since(date)) } else { (Orekit::UnableToGenerateNewDataAfter, last, date.since(last)) };
            Error::new(message, [end.into(), date.into(), gap.into()])
        })
    }

    pub fn start(&self) -> Epoch { self.rows[0].0 }

    /// An error outside of the table, or if two attitudes have the same date. A date that is no number is not outside of it.
    pub fn at(&self, date: Epoch) -> Result<Motion, Error> {
        let rows = if date.since(self.start()).is_nan() { &self.rows[..self.samples] } else { self.near(date)? };
        between(rows, self.conditions, date)
    }

    /// The same at a date with derivatives.
    pub fn field_at<T: Scalar>(&self, at: &FieldEpoch<T>) -> Result<FieldTurn<T>, Error> {
        let rows = if at.date.since(self.start()).is_nan() { &self.rows[..self.samples] } else { self.near(at.date)? };
        let samples: Vec<_> = rows.iter().map(|(date, motion)| StampedTurn::fixed(*date, motion)).collect();
        field_between(&samples, self.conditions, at)
    }

    /// By the last of several tables, in the order of the dates from which they count, that has started, or else by the first.
    pub fn of_many(tables: &[(Epoch, Self)], date: Epoch) -> Result<Motion, Error> { tables.iter().rev().find(|t| t.0 <= date).or(tables.first()).ok_or_else(super::no_law)?.1.at(date) }
}

pub(super) fn field_between<T: Scalar>(samples: &[StampedTurn<T>], conditions: usize, at: &FieldEpoch<T>) -> Result<FieldTurn<T>, Error> {
    Ok(StampedTurn::interpolate(samples, at, &Interpolation { points: samples.len(), ..Interpolation::default() }, conditions - 1)?.turn)
}

/// Two samples have the same date, which divides by zero in Hipparchus.
#[cold]
fn twice() -> Error { Error::new(Hipparchus::DuplicatedAbscissaDivisionByZero, [0.0.into()]) }

/// Interpolation through all of these attitudes.
pub(super) fn between(rows: &[(Epoch, Motion)], conditions: usize, date: Epoch) -> Result<Motion, Error> {
    let mut previous = rows.first().ok_or_else(super::no_law)?.0;
    let samples: Vec<Sample> = rows.iter().map(|&(epoch, motion)| {
        let gap = epoch.since(std::mem::replace(&mut previous, epoch));
        Sample { dt: epoch.since(date), gap, motion }
    }).collect();
    Motion::interpolate(&samples, conditions).ok_or_else(twice)
}
