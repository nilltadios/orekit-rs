//! Light from the Sun and from the Earth, with derivatives.
use super::super::events::Detector;
use super::super::measures::{Ground, Interval, Measure, Occultation};
use super::super::numerical::{Force, Push};
use super::super::{AtOrigin, Celestial, Error, FieldState, Whereabouts};
use super::craft::{lit, Looks};
use super::gravity::{place, position};
use crate::coordinates::{FieldRotation, Triple};
use crate::forces::light::{cone, Rediffused, Solar, LIGHT_SPEED, TWO_PI};
use crate::forces::Craft;
use crate::frames::{FieldTree, Frame, Mover, Track};
use crate::math::scalar::Scalar;
use crate::math::{Convention, Vector3};
use crate::propagation::sunlight::{lit_fraction, Angles, SUN_RADIUS};
use crate::time::{Dated, Epoch, JULIAN_YEAR};
use std::cell::RefCell;
use std::f64::consts::PI;

const MARGIN: f64 = 1.0e-10;

/// What hides the Sun.
#[derive(Clone, Debug)]
pub enum Cast {
    /// The Sun's disk behind the limbs of one or more ellipsoids, of which only two may overlap (`SolarRadiationPressure`).
    Limbs(Vec<Ground>),
    /// The Sun's disk, of a radius `sun`, behind that of a sphere around the origin (`ConicallyShadowedLightFluxModel`).
    Cone { radius: f64, sun: f64 },
    /// Parallel rays and a sphere (`CylindricallyShadowedLightFluxModel`).
    Cylinder { radius: f64 },
}

/// Pressure of sunlight.
pub struct Sunshine<'a> {
    /// Pressure at a distance times the square of that distance (N).
    pub reference: f64,
    pub cast: Cast, pub craft: Craft<'a>, pub looks: Looks, pub sun: Celestial<'a>,
    /// Longest interval between checks for the shadow (s) and the accuracy of its dates (s).
    pub max_check: f64, pub threshold: f64,
    /// Orekit's cone remembers where the Sun was at the last date without derivatives.
    last: RefCell<Last>,
}

#[derive(Clone, Copy, Debug, Default)]
struct Last { start: Option<(Epoch, Frame)>, sun: Option<(Epoch, Vector3)> }

impl<'a> Sunshine<'a> {
    pub fn new(reference: f64, cast: Cast, craft: Craft<'a>, looks: Looks, sun: Celestial<'a>, [max_check, threshold]: [f64; 2]) -> Self {
        Self { reference, cast, craft, looks, sun, max_check, threshold, last: RefCell::default() }
    }

    fn sun_for_edge<T: Scalar>(&self, tree: &FieldTree<'_, T>, s: &FieldState<T>) -> Result<Triple<T>, Error> {
        let at = s.at();
        if !at.has_zero_field() { return self.sun.position_at(tree, &at, s.frame()); }
        let mut last = self.last.borrow_mut();
        if let Some((date, there)) = last.sun && date == at.date { return Ok(Triple::fixed(there)); }
        let there = match last.start {
            // the first one is a position with derivatives that lost them, which rounds in another way
            Some((date, frame)) if last.sun.is_none() && date == at.date => self.sun.position_at(tree, &at, frame)?.plain(),
            start => Mover { frame: self.sun.frame, path: Track { ephemeris: self.sun.ephemeris, center: self.sun.center } }.position(tree.plain(), start.map_or(s.frame(), |s| s.1), at.date),
        };
        last.sun = Some((at.date, there));
        Ok(Triple::fixed(there))
    }

    /// Changes its sign at the edge of the umbra or of the penumbra of a sphere.
    fn edge<T: Scalar>(&self, tree: &FieldTree<'_, T>, s: &FieldState<T>, [radius, size]: [f64; 2], umbra: bool) -> Result<T, Error> {
        let p = position(s)?;
        let sun = self.sun_for_edge(tree, s)?;
        let along = -p.dot(sun.unit().ok_or(Error::Path)?);
        let near = sun.norm().inverse();
        let sine = near * if umbra { size - radius } else { size + radius };
        let cosine = (-sine.square() + 1.0).sqrt();
        let wide = if umbra { T::abs((along * sine - radius) / cosine) } else { (along * sine + radius) / cosine };
        Ok(wide / (p.norm_sq() - along.square()).sqrt() - 1.0)
    }
}

/// The share of the Sun that is visible beside some bodies.
fn unhidden<T: Scalar>(hiding: &[Ground], sun: &Celestial<'_>, tree: &FieldTree<'_, T>, s: &FieldState<T>) -> Result<T, Error> {
    let seen = |light: &dyn Whereabouts<T>, radius: f64, by: Ground| {
        let [separation, earth, sun] = Occultation { light, radius, by }.angles(tree, s)?;
        Ok::<_, Error>(Angles { separation, earth, sun })
    };
    let angles = hiding.iter().map(|&by| seen(sun, SUN_RADIUS, by)).collect::<Result<Vec<_>, _>>()?;
    let sun2 = angles[0].sun * angles[0].sun;
    let mut sum = T::ZERO;
    for (i, a) in angles.iter().enumerate() {
        let share = lit_fraction(a);
        if share.is_zero() { return Ok(T::ZERO); }
        sum = sum + share;
        for j in i + 1..hiding.len() {
            let other = lit_fraction(&angles[j]);
            if other.is_zero() { return Ok(T::ZERO); }
            if other.value() == 1.0 { continue; }
            let both = seen(&AtOrigin(hiding[i].frame), hiding[i].shape.radius, hiding[j])?;
            sum = sum - (T::ONE - lit_fraction(&both)) * (both.sun * both.sun) / sun2;
        }
    }
    Ok(sum - (hiding.len() - 1) as f64)
}

/// At the edges of the shadows of bodies.
fn limbs<'d, T: Scalar>(hiding: &[Ground], sun: &'d Celestial<'d>, [max_check, threshold]: [f64; 2]) -> Vec<Detector<'d, T>> {
    hiding.iter().flat_map(|&by| [(true, -MARGIN), (false, MARGIN)].map(|(umbra, margin)| Detector {
        measure: Measure::eclipse(Occultation { light: sun, radius: SUN_RADIUS, by }, umbra, T::from(margin)), interval: Interval::Constant(max_check), threshold: T::from(threshold), max_calls: 100,
    })).collect()
}

impl<T: Scalar> Force<T> for Sunshine<'_> {
    fn begin(&self, _: &FieldTree<'_, T>, initial: &FieldState<T>, _: &crate::time::FieldEpoch<T>) -> Result<(), Error> {
        *self.last.borrow_mut() = Last { start: Some((initial.at().date, initial.frame())), sun: None };
        Ok(())
    }

    fn push(&self, tree: &FieldTree<'_, T>, state: &FieldState<T>) -> Result<Option<Push<T>>, Error> {
        let p = position(state)?;
        let sun = self.sun.position_at(tree, &state.at(), state.frame())?;
        let from_sun = p - sun;
        let r2 = from_sun.norm_sq();
        let flux = match &self.cast {
            Cast::Limbs(hiding) => {
                // around the Sun nothing hides it
                let share = if sun.plain().norm() < 2.0 * SUN_RADIUS { T::ONE } else { unhidden(hiding, &self.sun, tree, state)? };
                from_sun.by(share * self.reference / r2 / r2.sqrt())
            }
            round => {
                let share = match round {
                    Cast::Cone { radius, sun: size } => {
                        if p.norm().value() == 0.0 || from_sun.norm().value() == 0.0 { return Err(Error::Path); }
                        cone(p, sun, *radius, *size)
                    }
                    Cast::Cylinder { radius } => {
                        let to_sun = sun.unit().ok_or(Error::Path)?;
                        let along = p.dot(to_sun);
                        if along.value() < 0.0 && (p - to_sun.scale(along)).norm().value() <= *radius { T::ZERO } else { T::ONE }
                    }
                    Cast::Limbs(_) => unreachable!("handled above"),
                };
                from_sun.scale((r2 * r2.sqrt()).inverse() * self.reference).scale(share)
            }
        };
        Ok(Some(lit(&self.craft, &self.looks, tree, state, flux)?.into()))
    }

    fn switches(&self) -> Vec<Detector<'_, T>> {
        let one = |measure| Detector { measure, interval: Interval::Constant(self.max_check), threshold: T::from(self.threshold), max_calls: 100 };
        match &self.cast {
            Cast::Limbs(hiding) => limbs(hiding, &self.sun, [self.max_check, self.threshold]),
            Cast::Cone { radius, sun } => {
                let sizes = [*radius, *sun];
                [true, false].map(|umbra| one(Measure::of(move |tree, s| self.edge(tree, s, sizes, umbra)))).into()
            }
            Cast::Cylinder { radius } => vec![one(Measure::cylinder(&self.sun, T::from(*radius)))],
        }
    }
}

/// Empirical pressure of sunlight for navigation satellites (`ECOM2`), with what hides the Sun: a sphere, whose shadow only makes the integration start anew.
#[derive(Clone)]
pub struct Radiation<'a> { pub coefficients: Solar<'a>, pub sun: Celestial<'a>, pub hiding: Ground, pub max_check: f64, pub threshold: f64 }

impl<T: Scalar> Force<T> for Radiation<'_> {
    fn push(&self, tree: &FieldTree<'_, T>, state: &FieldState<T>) -> Result<Option<Push<T>>, Error> {
        let (p, sun) = (position(state)?, self.sun.position_at(tree, &state.at(), state.frame())?);
        let unit = |v: Triple<T>| v.unit().ok_or(Error::Path);
        let z = place(state)?.place.momentum();
        let y = unit(z.cross(sun))?;
        let x = unit(y.cross(z))?;
        let d = unit(sun - p)?;
        let along = unit(d.cross(p))?;
        let across = d.cross(along);
        let u = p.dot(y).atan2(p.dot(x));
        let sum = |(constant, waves): &(f64, Vec<[f64; 2]>), first: usize| waves.iter().enumerate().fold(T::from(*constant), |sum, (i, [c, s])| {
            let (sine, cosine) = (u * (2 * i + first) as f64).sin_cos();
            sum + cosine * T::from(*c) + sine * T::from(*s)
        });
        let Solar { d: straight, b, y: panel, .. } = &self.coefficients;
        Ok(Some(Triple::sum([sum(straight, 2), T::from(*panel), sum(b, 1)], [d, along, across]).into()))
    }
    fn switches(&self) -> Vec<Detector<'_, T>> { limbs(&[self.hiding], &self.sun, [self.max_check, self.threshold]) }
}

/// Light and heat from the Earth (`KnockeRediffusedForceModel`).
#[derive(Clone)]
pub struct Glow<'a> { pub model: Rediffused<'a>, pub looks: Looks, pub sun: Celestial<'a> }

impl<T: Scalar> Force<T> for Glow<'_> {
    fn push(&self, tree: &FieldTree<'_, T>, state: &FieldState<T>) -> Result<Option<Push<T>>, Error> {
        let (model, p) = (&self.model, position(state)?);
        let radius = model.radius;
        let sun = self.sun.position_at(tree, &state.at(), state.frame())?;
        let distance = sun.norm() / 149597870691.0;
        let flux = (distance * distance).inverse() * (4.5606e-6 * LIGHT_SPEED);
        let (sine, cosine) = (state.at().since_epoch(model.reference) * (TWO_PI / JULIAN_YEAR)).sin_cos();
        let season = |size: f64| cosine * size + sine * 0.0 + 0.0;
        let (albedo, emissivity) = (season(0.10), season(-0.07));
        let varying = |x: T, first: T, [mean, second]: [f64; 2]| (T::ONE * x + 0.0) * first + ((T::from(1.5) * x + 0.0) * x + -0.5) * second + mean;
        let below = p.unit().ok_or(Error::Path)?.times(radius);
        let aside = p.orthogonal();
        let r = p.norm();
        let horizon = (r.inverse() * radius).acos();
        let (cells, step) = model.cells();
        let turn = |axis, angle| FieldRotation::from_axis_angle(axis, angle, Convention::VectorOperator).ok_or(Error::Path);
        let turns = (0..cells).map(|i| turn(below, T::from((f64::from(i) + 0.5) * step))).collect::<Result<Vec<_>, _>>()?;
        let mut sum = Triple::ZERO;
        let mut inner = T::ZERO;
        while inner.value() < horizon.value() {
            let outer = if inner.value() + 1.5 * model.resolution < horizon.value() { inner + model.resolution } else { horizon };
            let middle = (inner + outer) * 0.5;
            let first = turn(aside, middle)?.apply(below);
            let area = area(radius, r, [inner, outer, middle], cells);
            for turn in &turns {
                let cell = turn.apply(first);
                let up = p - cell;
                let (up_norm, cell_norm) = (up.norm(), cell.norm());
                let slant = cell.dot(up) / (cell_norm * up_norm);
                if slant.value() > 0.0 {
                    let x = Scalar::sin(cell.delta());
                    let heat = varying(x, emissivity, [0.68, -0.18]);
                    let day = cell.dot(sun) / (cell_norm * sun.norm());
                    let reflected = if day.value() > 0.0 { varying(x, albedo, [0.34, 0.29]) } else { T::ZERO };
                    let both = reflected * flux * day + heat * flux * 0.25;
                    sum = sum + up.scale(area * slant / (up_norm.square() * up_norm * T::from(PI))).scale(both / LIGHT_SPEED);
                }
            }
            inner = outer;
        }
        Ok(Some(lit(&model.craft, &self.looks, tree, state, sum)?.into()))
    }
}

/// Area of a cell between two rings around the point below the satellite.
fn area<T: Scalar>(radius: f64, r: T, [inner, outer, middle]: [T; 3], cells: i32) -> T {
    let h = r - radius;
    let versine = |angle: T| { let s = Scalar::sin(angle * 0.5); s * 2.0 * s };
    let apart = |x: T| h.square() + r * (2.0 * radius) * x;
    let seen = |angle: T| { let x = versine(angle); x * (radius * radius) * (-x + 2.0) / apart(x) };
    let x = versine(middle);
    let d2 = apart(x);
    d2 * PI * d2 * (seen(outer) - seen(inner)) / ((h - r * x) * (h + x * radius) * f64::from(cells))
}
