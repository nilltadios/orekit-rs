//! Gravity fields, whose coefficients may change with time.
use crate::errors::Error;
use crate::propagation::GravityFile;
use crate::time::Epoch;
use std::borrow::Cow;
use std::ops::Deref;
use std::sync::Arc;

/// Spherical harmonics of the gravity field without normalization, by degree and order.
#[derive(Clone)]
pub struct Harmonics { pub mu: f64, pub radius: f64, pub degree: usize, pub order: usize, pub c: Vec<Vec<f64>>, pub s: Vec<Vec<f64>>,
    /// A file without normalization that says how some of them change with time, at least up to this degree and order.
    pub varying: Option<Arc<GravityFile>> }

impl Harmonics {
    /// Those of a file without normalization, up to a degree and an order that it has.
    pub fn of(file: Arc<GravityFile>, degree: usize, order: usize) -> Self {
        let rows = |k: usize| (0..=degree).map(|n| (0..=degree).map(|m| if m <= n.min(order) { file.constant(n, m)[k] } else { 0.0 }).collect()).collect();
        Self { mu: file.mu, radius: file.radius, degree, order, c: rows(0), s: rows(1), varying: Some(file).filter(|f| f.is_varying()) }
    }
}

/// A field with its coefficients at the date that was asked for last.
pub(crate) struct Field<'a> { now: Cow<'a, Harmonics>, date: Option<Epoch>,
    /// Whether the file has none for that date.
    pub outside: bool }

impl<'a> Field<'a> {
    pub fn new(field: &'a Harmonics) -> Self { Self { now: Cow::Borrowed(field), date: None, outside: false } }

    /// The field at a date, with the coefficients of those orders that are wanted. They are not numbers outside the dates of the file.
    pub fn at(&mut self, date: Epoch, wanted: impl Fn(usize) -> bool) -> &Harmonics {
        if let Some(file) = &self.now.varying && self.date != Some(date) {
            let file = file.clone();
            let now = self.now.to_mut();
            let (degree, order) = (now.degree, now.order);
            let inside = file.varying_at(date, |n, m| n <= degree && m <= order && wanted(m), |n, m, [c, s]| (now.c[n][m], now.s[n][m]) = (c, s));
            self.outside = inside.is_err();
            if self.outside { for row in now.c.iter_mut().chain(&mut now.s) { row.fill(f64::NAN); } }
            self.date = Some(date);
        }
        &self.now
    }

    /// Why the file has nothing for a date.
    #[cold]
    pub fn fault(&self, date: Epoch) -> Option<Error> { self.now.varying.as_ref()?.varying_at(date, |_, _| false, |_, _, _| ()).err() }
}

impl Deref for Field<'_> { type Target = Harmonics; fn deref(&self) -> &Harmonics { &self.now } }
