//! What Orekit refuses when detectors are made, for [`super::refusals`].
use super::refusals::Words;
use crate::errors::Error;
use crate::forces::{Facing, Panel, Panels};
use crate::math::Vector3;
use crate::events::{Dates, Ellipse, Mask, Polygon};
use crate::propagation::field::FieldDates;
use crate::time::{Epoch, FieldEpoch, FieldSpans, Timeline, GiveUp, Limits};

pub(super) fn answer(name: &str, mut q: Words) -> Result<(), Error> {
    match name {
        "mask" => { let points: Vec<[f64; 2]> = (0..q.whole()).map(|_| q.numbers()).collect(); Mask::new(&points).map(|_| ()) }
        "polygon" => { let (center, meridian) = (q.vector(), q.vector()); let [radius] = q.numbers(); Polygon::regular(center, meridian, radius, q.whole() as usize, q.whole() != 0).map(|_| ()) }
        "ball" => {
            let like = Panel { facing: Facing::fixed(Vector3::PLUS_I), two_sided: false, area: 1.0, drag: 2.0, lift: 0.0, absorption: 0.5, reflection: 0.0 };
            Panels::ball(q.whole(), q.number(), like).map(|_| ())
        }
        "ellipse" => { let (center, meridian) = (q.vector(), q.vector()); Ellipse::new(center, meridian, q.numbers()).map(|_| ()) }
        "change" => {
            let (k, to, erase) = (q.whole() as usize, q.date(), q.whole() != 0);
            let (mut plain, mut field) = (Timeline::always(0), FieldSpans::always(0));
            for i in 0..q.whole() { let date = q.date(); plain.after(date, i, false); field.change_after(FieldEpoch::<f64>::from(date), i, false); }
            let (moved, same) = (plain.move_change(k, to, erase), field.move_change(k, to.into(), erase));
            assert_eq!(moved, same);
            moved
        }
        "old value" => {
            let limits = Limits { count: q.whole() as usize, range: q.number(), give_up: [GiveUp::Earliest, GiveUp::Latest, GiveUp::Farthest][q.whole() as usize] };
            let (mut plain, mut field) = (Timeline::always(0), FieldSpans::always(0));
            plain.limit(limits);
            field.limit(limits);
            let asked = q.date();
            for i in 0..q.whole() { let date = q.date(); plain.after(date, i, false); field.change_after(FieldEpoch::<f64>::from(date), i, false); }
            let found = plain.find(asked).copied();
            assert_eq!(found, field.find(&asked.into()).copied());
            found.map(|_| ())
        }
        _ => {
            let gap = q.number();
            let dates: Vec<Epoch> = (0..q.whole()).map(|_| q.date()).collect();
            if name == "dates" { return Dates::new(&dates, gap).map(|_| ()); }
            FieldDates::<f64>::new(&dates.into_iter().map(FieldEpoch::from).collect::<Vec<_>>(), gap).map(|_| ())
        }
    }
}
