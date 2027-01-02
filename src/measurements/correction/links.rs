//! Corrections of what satellites measure of each other.
use super::super::links::{self, Link, Traced};
use super::super::oneway::{self, OneWay};
use super::super::partials::{chosen, distinct, terms, Columns, Orbit, Unknowns, AMBIGUITY, PARAMETERS};
use super::super::passage::End;
use super::super::{Clock, Found, Satellite};
use super::atmosphere::{collect, none, ionosphere, ionosphere_with_derivatives, ByNumber, Medium};
use super::ends::{longer, Sort};
use super::{add, Correction, Corrections};
use crate::ellipsoid::Ellipsoid;
use crate::frames::Earth;
use crate::math::gradient::Gradient;
use crate::time::Epoch;

/// The measurement of [`super::super::measure_link`], with corrections, one after the other.
pub fn measure_link_corrected(kind: Link, satellites: [&Satellite; 2], date: Epoch, corrections: &[Correction]) -> Option<f64> {
    let (value, traced) = links::trace(kind, satellites, date)?;
    correct(kind, satellites, traced, corrections, value)
}

/// The same with the derivatives of [`super::super::measure_link_with_parameters`], which these corrections do not change.
pub fn measure_link_corrected_with_parameters(kind: Link, satellites: [&Satellite; 2], date: Epoch, corrections: &[Correction], chosen: u32) -> Option<[f64; 20]> {
    Some(estimate_link_corrected::<19>(kind, satellites, date, corrections, Unknowns::bits(12, chosen))?.0.row())
}

fn estimate_link_corrected<const N: usize>(kind: Link, satellites: [&Satellite; 2], date: Epoch, corrections: &[Correction], unknowns: Unknowns) -> Option<(Gradient<N>, Epoch)> {
    let (mut value, traced) = links::estimate(kind, satellites, date, unknowns)?;
    let turn = traced.turn;
    value.v = correct(kind, satellites, traced, corrections, value.v)?;
    Some((value, turn))
}

/// The same for what is to be `found` of all [`PARAMETERS`] and for the numbers of clock models, and when the other satellite sent or returned the signal.
pub(crate) fn estimate_link_found(kind: Link, satellites: [&Satellite; 2], date: Epoch, corrections: &[Correction], found: &Found) -> Option<(Gradient<{ 12 + PARAMETERS }>, ByNumber, Epoch)> {
    let clocks = satellites.map(|s| &s.clock);
    if clocks.iter().all(|c| c.variables().is_empty()) {
        let (row, turn) = estimate_link_corrected::<19>(kind, satellites, date, corrections, Unknowns::bits(12, bits(found)))?;
        return Some((spread(row, 12), ByNumber::new(), turn));
    }
    // for a range, Orekit takes the first place of a number that both clocks have
    let last = !matches!(kind, Link::Range { .. });
    let ((row, turn), columns) = Columns::with(&distinct(numbers(clocks, found), last), few(found), PARAMETERS, |c| estimate_link_corrected::<{ 12 + PARAMETERS }>(kind, satellites, date, corrections, Unknowns::columns(12, c)))?;
    let by_number = columns.by_number(12, [row, Gradient::constant(0.0)], &distinct(clocks.iter().flat_map(|c| c.variables()).collect(), last));
    Some((spread(columns.slots::<{ 12 + PARAMETERS }, 19>(12, row), 12), by_number, turn))
}

/// As here the ambiguity comes right after the clocks, and nothing else.
fn bits(found: &Found) -> u32 { chosen(&few(found)) }
fn few(found: &Found) -> Found { std::array::from_fn(|i| match i { 0..6 => found[i], 6 => found[AMBIGUITY], _ => None }) }
fn numbers([a, b]: [&Clock; 2], found: &Found) -> Vec<usize> { [terms(a, 0, found), terms(b, 3, found), found[AMBIGUITY].into_iter().collect()].concat() }

/// Puts the derivatives after the first ones where all [`PARAMETERS`] have theirs.
fn spread<const N: usize, const M: usize>(row: Gradient<N>, first: usize) -> Gradient<M> {
    Gradient { v: row.v, d: std::array::from_fn(|i| if i < first + 6 { row.d[i] } else if i == first + AMBIGUITY { row.d[first + 6] } else { 0.0 }) }
}

/// The measurement of [`super::super::measure_from`], with corrections. The Earth matters for the ionosphere only.
#[allow(clippy::too_many_arguments)]
pub fn measure_from_corrected<'s>(earth: &Earth, ellipsoid: &Ellipsoid, kind: OneWay, clock: &Clock, sender: impl Fn(Epoch) -> Option<Satellite<'s>>, satellite: &Satellite, date: Epoch, corrections: Corrections) -> Option<f64> {
    let way = oneway::way(satellite, date, clock, |d| sender(d).map(|s| (s.position, s.velocity)))?;
    let ends = way.ends();
    correct_from((earth, ellipsoid), kind, sender, satellite, ends, corrections, kind.value(way, kind.ambiguity()))
}

/// The same with the derivatives of [`super::super::measure_from_with_derivatives`], to which only the ionosphere adds something.
#[allow(clippy::too_many_arguments)]
pub fn measure_from_corrected_with_derivatives<'s>(earth: &Earth, ellipsoid: &Ellipsoid, kind: OneWay, clock: &Clock, sender: impl Fn(Epoch) -> Option<Satellite<'s>>, satellite: &Satellite, date: Epoch, corrections: Corrections, chosen: u32)
    -> Option<([f64; 14], ByNumber)> {
    let (value, numbers) = estimate_from::<13>((earth, ellipsoid), kind, clock, sender, satellite, date, corrections, Unknowns::bits(6, chosen))?;
    Some((Gradient::row(value), numbers))
}

/// The same for what is to be `found` of all [`PARAMETERS`] and for the numbers of clock models.
#[allow(clippy::too_many_arguments)]
pub(crate) fn estimate_from_found<'s>(earth: &Earth, ellipsoid: &Ellipsoid, kind: OneWay, clock: &Clock, sender: impl Fn(Epoch) -> Option<Satellite<'s>>, satellite: &Satellite, date: Epoch, corrections: Corrections, found: &Found)
    -> Option<(Gradient<{ 6 + PARAMETERS }>, ByNumber)> {
    let clocks = [&satellite.clock, clock];
    if clocks.iter().all(|c| c.variables().is_empty()) {
        let (row, numbers) = estimate_from::<13>((earth, ellipsoid), kind, clock, sender, satellite, date, corrections, Unknowns::bits(6, bits(found)))?;
        return Some((spread(row, 6), numbers));
    }
    let ((row, numbers), columns) = Columns::with(&distinct(numbers(clocks, found), true), few(found), PARAMETERS, |c| {
        estimate_from::<{ 6 + PARAMETERS }>((earth, ellipsoid), kind, clock, &sender, satellite, date, corrections, Unknowns::columns(6, c))
    })?;
    let mut all = columns.by_number(6, [row, Gradient::constant(0.0)], &distinct(clocks.iter().flat_map(|c| c.variables()).collect(), true));
    for (number, change) in numbers { collect(&mut all, Some(number), change[0]); }
    Some((spread(columns.slots::<{ 6 + PARAMETERS }, 13>(6, row), 6), all))
}

#[allow(clippy::too_many_arguments)]
fn estimate_from<'s, const N: usize>((earth, ellipsoid): (&Earth, &Ellipsoid), kind: OneWay, clock: &Clock, sender: impl Fn(Epoch) -> Option<Satellite<'s>>, satellite: &Satellite, date: Epoch, corrections: Corrections, unknowns: Unknowns)
    -> Option<(Gradient<N>, ByNumber)> {
    let way = oneway::way_from(clock, &sender, satellite, date, unknowns)?;
    let (ends, mut value) = (way.ends(), kind.value(way, unknowns.number(6, kind.ambiguity())));
    let mut numbers = ByNumber::new();
    for c in corrections.all {
        if let (OneWay::Range, Some(Medium::Ionosphere(source, frequency, found))) = (kind, c.medium(corrections.others)) {
            let itrf = earth.gcrf_to_itrf(satellite.date, None).rotation;
            let (change, by_content) = ionosphere_with_derivatives(&source, frequency, ellipsoid, itrf, &Orbit::of(satellite, 0), itrf.apply(sender(satellite.date)?.position))?;
            add(&mut value, 1.0, change);
            collect(&mut numbers, found, by_content);
            // of the parameters of the clock, Orekit only looks at the bias here, for which there must be just one with such a name
            if let Clock::Model(model, _) = clock { collect(&mut numbers, model.bias?.found, none(change.v)); } else { unknowns.add(3, &mut value, none(change.v)); }
        }
    }
    value.v = correct_from((earth, ellipsoid), kind, sender, satellite, ends, corrections, value.v)?;
    Some((value, numbers))
}

fn correct(kind: Link, given: [&Satellite; 2], traced: Traced, corrections: &[Correction], mut value: f64) -> Option<f64> {
    let sort = match kind { Link::Range { .. } => Sort::Length, Link::OneWay(kind) => kind.into() };
    let ends = &traced.ends[..traced.count];
    // Orekit goes on from where the satellites were when the signal was at the other one, if it is a range
    let start = if let Link::Range { .. } = kind { given.map(|s| Some(traced.turn.since(s.date))) } else { [None; 2] };
    for c in corrections {
        if !c.matters(sort) { continue; }
        value += if let Correction::WindUp(turning) = c { turning.between(ends, given[0], given[1])? } else if let Correction::Antennas(own, other) = c {
            let at = |k: usize, end: &End| {
                let from = start[k].map_or(given[k].date, |dt| given[k].date.shifted(dt));
                [own, other][k].mounted(given[k], start[k].into_iter().chain([end.date.since(from)]))
            };
            let down = longer([at(1, &ends[ends.len() - 2])?, at(0, &ends[ends.len() - 1])?])?;
            match (sort, ends) {
                (Sort::Cycles(wavelength), _) => down / wavelength,
                (_, [first, second, _]) => 0.5 * (longer([at(0, first)?, at(1, second)?])? + down),
                _ => down,
            }
        } else { c.by_ends(sort, ends, &[*given[0], *given[1]])? };
    }
    Some(value)
}

fn correct_from<'s>((earth, ellipsoid): (&Earth, &Ellipsoid), kind: OneWay, sender: impl Fn(Epoch) -> Option<Satellite<'s>>, satellite: &Satellite, ends: [End; 2], corrections: Corrections, mut value: f64) -> Option<f64> {
    let sort = kind.into();
    for c in corrections.all {
        if let (OneWay::Range, Some(Medium::Ionosphere(source, frequency, _))) = (kind, c.medium(corrections.others)) {
            let itrf = earth.gcrf_to_itrf(satellite.date, None).rotation;
            value += ionosphere(&source, frequency, ellipsoid, itrf, satellite, itrf.apply(sender(satellite.date)?.position))?;
        }
        if !c.matters(sort) { continue; }
        value += if let Correction::WindUp(turning) = c { turning.between(&ends, satellite, &sender(satellite.date)?)? } else if let Correction::Antennas(own, other) = c {
            let there = Satellite { mu: satellite.mu, ..sender(ends[0].date)? };
            let more = longer([other.mounted(&there, [0.0])?, own.mounted(satellite, [ends[1].date.since(satellite.date)])?])?;
            if let Sort::Cycles(wavelength) = sort { more / wavelength } else { more }
        } else { c.by_ends(sort, &ends, &[*satellite])? };
    }
    Some(value)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The clock of the satellite has the first three, and that of the sender the next ones.
    #[test]
    fn numbers_of_two_clocks() {
        let mut found: Found = Default::default();
        (found[0], found[3], found[5], found[AMBIGUITY]) = (Some(4), Some(2), Some(1), Some(7));
        assert_eq!(numbers([&Clock::PERFECT; 2], &found), [4, 2, 1, 7]);
    }
}
