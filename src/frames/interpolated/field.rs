//! The same at dates with derivatives. The changes of frame that are kept belong to one kind of numbers, and to dates that have no derivatives: what the date has of them
//! comes in only between the kept ones.
use super::{Conditions, Interpolating, Kept, Shifting};
use crate::frames::{FieldStaticTransform, FieldTransform};
use crate::math::scalar::Scalar;
use crate::time::{Epoch, FieldEpoch};

/// The counterpart of [`Interpolating`], with the same dates but a memory of its own.
pub struct FieldInterpolating<T> { conditions: Conditions, kept: Kept<FieldTransform<T>> }

impl<T: Scalar> FieldInterpolating<T> {
    pub fn like(plain: &Interpolating) -> Self { Self { conditions: plain.conditions, kept: Kept::new(plain.kept.neighbors, plain.kept.grid) } }

    /// The change of frame at a date; `make` computes the exact one, with the date that it has then. None if the samples cannot be interpolated.
    pub fn at(&mut self, date: &FieldEpoch<T>, make: &mut dyn FnMut(Epoch) -> (Epoch, FieldTransform<T>)) -> Option<FieldTransform<T>> {
        if !date.date.is_finite() { return None; }
        let near: Vec<_> = self.kept.neighbors(date.date, make).copied().collect();
        FieldTransform::interpolate(&near, date, self.conditions)
    }
}

/// The counterpart of [`Shifting`].
pub struct FieldShifting<T> { interpolating: FieldInterpolating<T>, kept: Kept<Option<FieldTransform<T>>> }

impl<T: Scalar> FieldShifting<T> {
    pub fn like(plain: &Shifting) -> Self { Self { interpolating: FieldInterpolating::like(&plain.interpolating), kept: Kept::new(plain.kept.neighbors, plain.kept.grid) } }

    /// The nearest change of frame that is kept, its date, and how long after it the date is.
    fn nearest(&mut self, date: &FieldEpoch<T>, make: &mut dyn FnMut(Epoch) -> (Epoch, FieldTransform<T>)) -> Option<(Epoch, FieldTransform<T>, T)> {
        if !date.date.is_finite() { return None; }
        let Self { interpolating, kept } = self;
        let away = |t: Epoch| date.since_epoch(t).value().abs();
        let &(t, change) = kept.neighbors(date.date, &mut |t| (t, interpolating.at(&t.into(), make))).reduce(|a, b| if away(a.0) < away(b.0) { a } else { b })?;
        Some((t, change?, date.since_epoch(t)))
    }

    /// The change of frame at a date; `make` computes the exact one, with the date that it has then.
    pub fn at(&mut self, date: &FieldEpoch<T>, make: &mut dyn FnMut(Epoch) -> (Epoch, FieldTransform<T>)) -> Option<FieldTransform<T>> {
        self.dated(date, make).map(|d| d.1)
    }

    /// The same with the date that it has then, which is rounded.
    pub fn dated(&mut self, date: &FieldEpoch<T>, make: &mut dyn FnMut(Epoch) -> (Epoch, FieldTransform<T>)) -> Option<(Epoch, FieldTransform<T>)> {
        self.nearest(date, make).map(|(t, change, dt)| (t.shifted(dt.value()), change.shifted_by(dt)))
    }

    /// The same for positions only, which is rounded otherwise.
    pub fn at_rest(&mut self, date: &FieldEpoch<T>, make: &mut dyn FnMut(Epoch) -> (Epoch, FieldTransform<T>)) -> Option<FieldStaticTransform<T>> {
        self.nearest(date, make).map(|(_, change, dt)| change.static_shifted_by(dt))
    }
}
