//! The same at dates with derivatives. The changes of frame that are kept belong to one kind of numbers, and to dates that have no derivatives: what the date has of them
//! comes in only between the kept ones.
use super::{Conditions, Interpolating, Kept, Shifting};
use crate::errors::Error;
use crate::frames::heap::{apart, boxed, boxed_ok};
use crate::frames::{FieldStaticTransform, FieldTransform};
use crate::math::scalar::Scalar;
use crate::time::{Epoch, FieldEpoch};

/// Computes an exact change of frame, with the date that it has then. It goes through other frames, so the changes are on the heap.
pub(in crate::frames) type Make<'m, T> = dyn FnMut(Epoch) -> (Epoch, Box<FieldTransform<T>>) + 'm;

/// The counterpart of [`Interpolating`], with the same dates but a memory of its own.
pub struct FieldInterpolating<T> { conditions: Conditions, kept: Kept<Box<FieldTransform<T>>> }

impl<T: Scalar> FieldInterpolating<T> {
    pub fn like(plain: &Interpolating) -> Self { Self { conditions: plain.conditions, kept: Kept::new(plain.kept.neighbors, plain.kept.grid) } }

    /// The change of frame at a date; `make` computes the exact one, with the date that it has then. 
    pub fn at(&mut self, date: &FieldEpoch<T>, make: &mut Make<'_, T>) -> Result<Box<FieldTransform<T>>, Error> {
        if !date.date.is_finite() { return Err(Error::told("a change of frame cannot be interpolated at an infinite date")); }
        let (near, conditions) = (self.kept.neighbors(date.date, make), self.conditions);
        boxed_ok(|| FieldTransform::interpolate(&near.map(|(t, change)| (*t, **change)).collect::<Vec<_>>(), date, conditions).ok_or_else(|| Error::told("a change of frame cannot be interpolated")))
    }
}

/// The counterpart of [`Shifting`].
pub struct FieldShifting<T> { interpolating: FieldInterpolating<T>, kept: Kept<Result<Box<FieldTransform<T>>, Error>> }

impl<T: Scalar> FieldShifting<T> {
    pub fn like(plain: &Shifting) -> Self { Self { interpolating: FieldInterpolating::like(&plain.interpolating), kept: Kept::new(plain.kept.neighbors, plain.kept.grid) } }

    /// The nearest change of frame that is kept, its date, and how long after it the date is.
    fn nearest(&mut self, date: &FieldEpoch<T>, make: &mut Make<'_, T>) -> Result<(Epoch, Box<FieldTransform<T>>, T), Error> {
        if !date.date.is_finite() { return Err(Error::told("a change of frame cannot be interpolated at an infinite date")); }
        let Self { interpolating, kept } = self;
        let away = |t: Epoch| date.since_epoch(t).value().abs();
        let (t, change) = kept.neighbors(date.date, &mut |t| (t, interpolating.at(&t.into(), make))).reduce(|a, b| if away(a.0) < away(b.0) { a } else { b }).expect("a table has neighbors");
        Ok((*t, apart(|| change.clone())?, date.since_epoch(*t)))
    }

    /// The change of frame at a date; `make` computes the exact one, with the date that it has then.
    pub fn at(&mut self, date: &FieldEpoch<T>, make: &mut Make<'_, T>) -> Result<Box<FieldTransform<T>>, Error> {
        self.dated(date, make).map(|d| d.1)
    }

    /// The same with the date that it has then, which is rounded.
    pub fn dated(&mut self, date: &FieldEpoch<T>, make: &mut Make<'_, T>) -> Result<(Epoch, Box<FieldTransform<T>>), Error> {
        self.nearest(date, make).map(|(t, change, dt)| (t.shifted(dt.value()), boxed(|| change.shifted_by(dt))))
    }

    /// The same for positions only, which is rounded otherwise.
    pub fn at_rest(&mut self, date: &FieldEpoch<T>, make: &mut Make<'_, T>) -> Result<Box<FieldStaticTransform<T>>, Error> {
        self.nearest(date, make).map(|(_, change, dt)| boxed(|| change.static_shifted_by(dt)))
    }
}
