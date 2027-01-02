//! What air pushes on, with parameters that change over time. At each date the force only reads numbers from a table; all names are settled before.
use super::{corners, tabled, Adjustable, Hull, Panels, Spans};
use crate::events::Detector;
use crate::parameters::{Driver, Models, Sequence, Shared};
use crate::time::Epoch;

pub const DRAG_FACTOR: &str = "global drag factor";
pub const DRAG_COEFFICIENT: &str = "drag coefficient";

/// A shape for air (`DragSensitive`), and from when on it takes which of its parameters as drag coefficient.
#[derive(Clone)]
pub struct Exposed<'a> { hull: Hull<'a>, coefficients: Vec<(Epoch, Option<usize>)> }

impl<'a> Exposed<'a> {
    /// `IsotropicDrag`: a sphere with a cross section (m^2) and drag coefficients along time. Its parameters are the factor for the whole effect and then these.
    pub fn sphere(area: f64, coefficients: Sequence) -> (Self, Vec<Driver>) {
        let numbers = coefficients.numbers().map(|(from, k)| (from, k.map(|k| k + 1))).collect();
        (Self { hull: Hull::Sphere { area }, coefficients: numbers }, std::iter::once(factor(1.0)).chain(coefficients.drivers).collect())
    }

    /// The same with one coefficient for all dates.
    pub fn constant(area: f64, coefficient: f64) -> (Self, Vec<Driver>) {
        let coefficient = Driver::of(DRAG_COEFFICIENT, coefficient, super::COEFFICIENT, Driver::FREE);
        (Self { hull: Hull::Sphere { area }, coefficients: vec![(Epoch::PAST_INFINITY, Some(1))] }, vec![factor(1.0), coefficient])
    }

    /// Panels, whose only parameter is the factor for the whole effect.
    pub fn panels(panels: Panels<'a>, value: f64) -> (Self, Vec<Driver>) {
        (Self { hull: Hull::Panels(panels), coefficients: vec![(Epoch::PAST_INFINITY, Some(0))] }, vec![factor(value)])
    }

    /// Shapes that follow each other, as in `TimeSpanDragForce`, first with one for all dates. The usual names of the parameters of later ones get the date.
    pub fn followed((exposed, drivers): (Self, Vec<Driver>)) -> Models<Self> { Models::always((exposed, drivers), &[DRAG_FACTOR, DRAG_COEFFICIENT, "lift ratio"]) }
}

fn factor(value: f64) -> Driver { Driver::of(DRAG_FACTOR, 1.0, super::COEFFICIENT, Driver::POSITIVE).with(value) }

/// A shape and which parameters are its factor and its drag coefficient.
#[derive(Clone)]
pub(super) struct Shape<'a> { pub hull: Hull<'a>, pub factor: usize, pub coefficient: usize }

/// Shapes for all dates with their parameters.
#[derive(Clone)]
pub struct Hulls<'a> { pub(super) parameters: Vec<Adjustable>, shapes: Spans<Option<Shape<'a>>>, borders: Vec<Epoch>, pub(super) changes: Option<Detector> }

impl<'a> Hulls<'a> {
    /// One shape. As in `DragForce`, the integration restarts where the validity of a parameter starts or ends.
    pub fn always((exposed, drivers): (Exposed<'a>, Vec<Driver>)) -> Self {
        let mut borders: Vec<Epoch> = drivers.iter().flat_map(|d| d.validity).filter(|d| ![Epoch::PAST_INFINITY, Epoch::FUTURE_INFINITY].contains(d)).collect();
        borders.sort();
        borders.dedup();
        let changes = if borders.is_empty() { None } else { corners(&borders) };
        let takes = (0..drivers.len()).collect();
        Self::new(Shared { drivers, models: vec![(Epoch::PAST_INFINITY, exposed, takes)] }, borders, changes)
    }

    /// Shapes that follow each other. As in `TimeSpanDragForce`, the integration restarts only where one follows another, not where their own coefficients change.
    pub fn following(shapes: Models<Exposed<'a>>) -> Self {
        let shared = shapes.share();
        let borders: Vec<_> = shared.models[1..].iter().map(|m| m.0).collect();
        let changes = corners(&borders);
        Self::new(shared, borders, changes)
    }

    /// Whether one shape or coefficient follows another.
    pub(crate) fn changes(&self) -> bool { self.shapes.values().nth(1).is_some() }

    fn new(Shared { drivers, models }: Shared<Exposed<'a>>, borders: Vec<Epoch>, changes: Option<Detector>) -> Self {
        let mut shapes = Vec::new();
        for (i, (from, exposed, takes)) in models.iter().enumerate() {
            let end = models.get(i + 1).map_or(Epoch::FUTURE_INFINITY, |m| m.0);
            let shape = |k: Option<usize>| k.map(|k| Shape { hull: exposed.hull.clone(), factor: takes[0], coefficient: takes[k] });
            let first = exposed.coefficients.iter().rposition(|c| c.0 <= *from).unwrap_or(0);
            shapes.push((*from, shape(exposed.coefficients[first].1)));
            shapes.extend(exposed.coefficients[first + 1..].iter().take_while(|c| c.0 < end).map(|c| (c.0, shape(c.1))));
        }
        Self { parameters: tabled(drivers), shapes: Spans::of(shapes.into_iter()), borders, changes }
    }

    /// What there is at a date, if its drag coefficient is known then.
    pub(super) fn at(&self, date: Epoch) -> Option<&Shape<'a>> { self.shapes.at(date).as_ref() }

    /// The shape with its factor and its drag coefficient.
    pub(crate) fn taken(&self, date: Epoch) -> Option<(&Hull<'a>, [f64; 2])> { self.at(date).map(|s| (&s.hull, [self.value(s.factor), self.value(s.coefficient)])) }
    /// The dates at which the integration restarts.
    pub(crate) fn borders(&self) -> &[Epoch] { &self.borders }

    /// The value of parameter `k`.
    pub(super) fn value(&self, k: usize) -> f64 { self.parameters[k].driver.value() }

    /// Whether any shape depends on the attitude.
    pub(super) fn turns(&self) -> bool { self.shapes.values().flatten().any(|s| s.hull.turns()) }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn two_shapes_change() {
        let shape = || Exposed::sphere(3.0, crate::parameters::SequenceBuilder::new("drag coefficient", 1.0, [0.0, 10.0], Some(2.0)).build().unwrap());
        assert!(!Hulls::always(shape()).changes());
        let mut two = Models::always(shape(), &["drag coefficient"]);
        two.after(shape(), Epoch::J2000, crate::time::Scale::Tai);
        assert!(Hulls::following(two).changes());
    }
}
