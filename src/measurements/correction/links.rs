//! Corrections of what satellites measure of each other.
use super::super::links::{self, Link, Traced};
use super::super::oneway::{self, OneWay};
use super::super::partials::{Orbit, Unknowns};
use super::super::passage::End;
use super::super::{Clock, Satellite};
use super::atmosphere::{collect, constant, ionosphere, ionosphere_with_derivatives, ByNumber, Medium};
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
    Some(estimate_link_corrected(kind, satellites, date, corrections, chosen)?.0.row())
}

/// The same, and when the other satellite sent or returned the signal.
pub(crate) fn estimate_link_corrected(kind: Link, satellites: [&Satellite; 2], date: Epoch, corrections: &[Correction], chosen: u32) -> Option<(Gradient<19>, Epoch)> {
    let (mut value, traced) = links::estimate::<19>(kind, satellites, date, chosen)?;
    let turn = traced.turn;
    value.v = correct(kind, satellites, traced, corrections, value.v)?;
    Some((value, turn))
}

/// The measurement of [`super::super::measure_from`], with corrections. The Earth matters for the ionosphere only.
#[allow(clippy::too_many_arguments)]
pub fn measure_from_corrected(earth: &Earth, ellipsoid: &Ellipsoid, kind: OneWay, clock: &Clock, sender: impl Fn(Epoch) -> Option<Satellite>, satellite: &Satellite, date: Epoch, corrections: Corrections) -> Option<f64> {
    let way = oneway::way(satellite, date, clock, |d| sender(d).map(|s| (s.position, s.velocity)))?;
    let ends = way.ends();
    correct_from((earth, ellipsoid), kind, sender, satellite, ends, corrections, kind.value(way, kind.ambiguity()))
}

/// The same with the derivatives of [`super::super::measure_from_with_derivatives`], to which only the ionosphere adds something.
#[allow(clippy::too_many_arguments)]
pub fn measure_from_corrected_with_derivatives(earth: &Earth, ellipsoid: &Ellipsoid, kind: OneWay, clock: &Clock, sender: impl Fn(Epoch) -> Option<Satellite>, satellite: &Satellite, date: Epoch, corrections: Corrections, chosen: u32)
    -> Option<([f64; 14], ByNumber)> {
    let way = oneway::way_from(clock, &sender, satellite, date, chosen)?;
    let (ends, mut value) = (way.ends(), kind.value(way, Unknowns { first: 6, chosen }.number(6, kind.ambiguity())));
    let mut numbers = ByNumber::new();
    for c in corrections.all {
        if let (OneWay::Range, Some(Medium::Ionosphere(source, frequency, found))) = (kind, c.medium(corrections.others)) {
            let itrf = earth.gcrf_to_itrf(satellite.date, None).rotation;
            let (change, by_content) = ionosphere_with_derivatives(&source, frequency, ellipsoid, itrf, &Orbit::of(satellite, 0), itrf.apply(sender(satellite.date)?.position))?;
            add(&mut value, 1.0, change);
            collect(&mut numbers, found, by_content);
            // of the numbers of the clock, Orekit only looks at the first one here
            constant(&mut value, 9, chosen >> 3 & 1, change.v);
        }
    }
    value.v = correct_from((earth, ellipsoid), kind, sender, satellite, ends, corrections, value.v)?;
    Some((Gradient::row(value), numbers))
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

fn correct_from((earth, ellipsoid): (&Earth, &Ellipsoid), kind: OneWay, sender: impl Fn(Epoch) -> Option<Satellite>, satellite: &Satellite, ends: [End; 2], corrections: Corrections, mut value: f64) -> Option<f64> {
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
