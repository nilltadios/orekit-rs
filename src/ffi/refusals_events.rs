//! What Orekit refuses when detectors are made, for [`super::refusals`].
use super::refusals::Words;
use crate::errors::Error;
use crate::forces::{Facing, Panel, Panels};
use crate::math::Vector3;
use crate::events::{Dates, Ellipse, Mask, Polygon};
use crate::propagation::field::FieldDates;
use crate::time::{Epoch, FieldEpoch};

pub(super) fn answer(name: &str, mut q: Words) -> Result<(), Error> {
    match name {
        "mask" => { let points: Vec<[f64; 2]> = (0..q.whole()).map(|_| q.numbers()).collect(); Mask::new(&points).map(|_| ()) }
        "polygon" => { let (center, meridian) = (q.vector(), q.vector()); let [radius] = q.numbers(); Polygon::regular(center, meridian, radius, q.whole() as usize, q.whole() != 0).map(|_| ()) }
        "ball" => {
            let like = Panel { facing: Facing::fixed(Vector3::PLUS_I), two_sided: false, area: 1.0, drag: 2.0, lift: 0.0, absorption: 0.5, reflection: 0.0 };
            Panels::ball(q.whole(), q.number(), like).map(|_| ())
        }
        "ellipse" => { let (center, meridian) = (q.vector(), q.vector()); Ellipse::new(center, meridian, q.numbers()).map(|_| ()) }
        _ => {
            let gap = q.number();
            let dates: Vec<Epoch> = (0..q.whole()).map(|_| q.date()).collect();
            if name == "dates" { return Dates::new(&dates, gap).map(|_| ()); }
            FieldDates::<f64>::new(&dates.into_iter().map(FieldEpoch::from).collect::<Vec<_>>(), gap).map(|_| ())
        }
    }
}
