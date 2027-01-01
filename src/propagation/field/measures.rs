//! What detectors measure with derivatives, and how often they look: the field versions of Orekit's detectors, each named beside its function.
use super::events::{Detector, Function};
use super::{Error, FieldPath, FieldState, PlainPath, Whereabouts};
use crate::bodies::{moon, sun, BodyFrame, Center, Ephemeris};
use crate::coordinates::{FieldPlace, StampedPlace, Triple};
use crate::ellipsoid::field::FieldGeodetic;
use crate::ellipsoid::{Ellipsoid, Triaxial};
use crate::events::live::{History, Shape};
use crate::events::{Apside, Driven, Mask, Refraction};
use crate::frames::dual::Timed;
use crate::frames::{FieldKinematicTransform, FieldStaticTransform, FieldTransform, FieldTree, Frame, FullTransform, Mover, StaticTransform, Track};
use crate::math::fast;
use crate::math::field_rotation::FieldRotation;
use crate::math::scalar::{Derivative1, Derivative2, Scalar};
use crate::math::Vector3;
use crate::orbits::field::normalize_angle;
use crate::orbits::{Anomaly, Orbit};
use crate::time::{Dated, Epoch, FieldEpoch, Utc};
use std::f64::consts::{FRAC_PI_2, PI, TAU};

/// Whether events count at a state, where the measure has this value.
pub type Predicate<'d, T> = dyn Fn(&FieldTree<'_, T>, &FieldState<T>, T) -> Result<bool, Error> + 'd;

/// A function of the state whose sign changes are events. Those that need nothing but the state are made by the functions of this type; angles are in rad and distances in m.
pub enum Measure<'d, T: Scalar> {
    Of(Box<Function<'d, T>>),
    /// Time from the closest of several dates, alternately before and after it (`FieldDateDetector`).
    Dates(FieldDates<T>),
    /// The opposite (`FieldNegateDetector`).
    Not(Box<Self>),
    /// Positive while all of these are, or any (`FieldBooleanDetector`).
    All(Vec<Self>), Any(Vec<Self>),
    /// The same events later by these times, or earlier if negative, as if nothing but the central body acted around each date (`FieldEventShifter`). The handler gets the state at the original
    /// date unless `keep_date`.
    Shifted { of: Box<Self>, increasing: T, decreasing: T, keep_date: bool },
    /// Only the events that increase, or decrease (`FieldEventSlopeFilter`).
    Slope { of: Box<Self>, increasing: bool },
    /// Only the events that happen while something holds (`FieldEventEnablingPredicateFilter`). The handler hears in which direction the measure itself changes, or with `filtered` what the
    /// filter makes of it, which can be the opposite.
    Enabled { of: Box<Self>, when: Box<Predicate<'d, T>>, filtered: bool },
}

impl<T: Scalar> Measure<'_, T> {
    /// Whether a numerical propagator shows it whole states. Orekit thinks that all others, also functions from outside, need only date, path, mass and rotation, and gives them a state
    /// without data and without a rate of the attitude (finding F419).
    pub(super) fn needs_all(&self) -> bool {
        match self {
            Self::Enabled { .. } => true,
            Self::Not(of) | Self::Slope { of, .. } | Self::Shifted { of, .. } => of.needs_all(),
            Self::All(parts) | Self::Any(parts) => parts.iter().any(Self::needs_all),
            _ => false,
        }
    }
}

/// Dates in order.
#[derive(Clone, Debug)]
pub struct FieldDates<T> { dates: Vec<FieldEpoch<T>>, /// The one given first, which is crossed increasing.
    first: usize }

impl<T: Scalar> FieldDates<T> {
    /// As from adding them one after the other to a detector, before or after the earlier ones: `None` if one is not more than `gap` seconds from these.
    pub fn new(given: &[FieldEpoch<T>], gap: f64) -> Option<Self> {
        let mut dates: Vec<FieldEpoch<T>> = Vec::new();
        let mut first = 0;
        for d in given {
            let (Some(low), Some(high)) = (dates.first(), dates.last()) else { dates.push(*d); continue };
            if low.since(d).value() > gap { dates.insert(0, *d); first += 1; } else if d.since(high).value() > gap { dates.push(*d); } else { return None; }
        }
        Some(Self { dates, first })
    }

    /// `k` is the closest date found by the previous call.
    fn value(&self, date: &FieldEpoch<T>, k: &mut usize) -> T {
        let Some(closest) = self.dates.get(*k) else { return T::from(-1.0) };
        let since = |k: usize| date.since(&self.dates[k]).value();
        let until = |k: usize| self.dates[k].since(date).value();
        let from = date.since(closest).value();
        if from < 0.0 {
            while *k > 0 && since(*k - 1) < until(*k) { *k -= 1; }
        } else if from > 0.0 {
            while *k + 1 < self.dates.len() && since(*k + 1) > until(*k) { *k += 1; }
        }
        let closest = &self.dates[*k];
        if (*k + self.first).is_multiple_of(2) { date.since(closest) } else { closest.since(date) }
    }
}

/// An ellipsoid that is fixed in a frame of the tree.
#[derive(Clone, Copy, Debug)]
pub struct Ground { pub shape: Ellipsoid, pub frame: Frame }

impl Ground {
    fn local<T: Scalar>(&self, tree: &FieldTree<'_, T>, from: Frame, at: &FieldEpoch<T>, position: Triple<T>) -> Result<Triple<T>, Error> {
        Ok(if from == self.frame { position } else { tree.position(from, self.frame, at, position)? })
    }
    fn below<T: Scalar>(&self, tree: &FieldTree<'_, T>, state: &FieldState<T>) -> Result<FieldGeodetic<T>, Error> {
        Ok(self.shape.field_geodetic(self.local(tree, state.frame(), &state.at(), here(state)?)?))
    }
}

/// Always at the origin of a frame, such as that of a station.
#[derive(Clone, Copy, Debug)]
pub struct AtOrigin(pub Frame);

impl<T: Scalar> Whereabouts<T> for AtOrigin {
    fn stamped_at(&self, tree: &FieldTree<'_, T>, at: &FieldEpoch<T>, frame: Frame) -> Result<StampedPlace<T>, Error> {
        Ok(tree.transform::<FieldTransform<T>>(self.0, frame, at)?.apply_fixed([Vector3::ZERO; 3]).at(*at))
    }
    fn position_at(&self, tree: &FieldTree<'_, T>, at: &FieldEpoch<T>, frame: Frame) -> Result<Triple<T>, Error> { Ok(tree.transform::<FieldStaticTransform<T>>(self.0, frame, at)?.position_fixed(Vector3::ZERO)) }
    fn velocity_at(&self, tree: &FieldTree<'_, T>, at: &FieldEpoch<T>, frame: Frame) -> Result<Triple<T>, Error> { Ok(tree.transform::<FieldKinematicTransform<T>>(self.0, frame, at)?.position_velocity(Triple::ZERO, Triple::ZERO).1) }
}

/// The Sun, the Moon or another body of an ephemeris.
#[derive(Clone, Copy)]
pub struct Celestial<'e> { pub ephemeris: &'e Ephemeris, pub center: Center, /// The one of [`Celestial::above`] in the tree.
    pub frame: Frame }

impl Celestial<'_> {
    /// The frame in which an ephemeris gives a body.
    pub fn above(center: Center) -> BodyFrame { crate::bodies::field::above(center) }
}

impl<T: Scalar> Whereabouts<T> for Celestial<'_> {
    fn stamped_at(&self, tree: &FieldTree<'_, T>, at: &FieldEpoch<T>, frame: Frame) -> Result<StampedPlace<T>, Error> {
        let (place, _) = self.ephemeris.field_place(self.center, at).ok_or(Error::Outside(at.date))?;
        Ok(tree.state(self.frame, frame, at, place)?.at(*at))
    }
    fn position_at(&self, tree: &FieldTree<'_, T>, at: &FieldEpoch<T>, frame: Frame) -> Result<Triple<T>, Error> {
        let (place, _) = self.ephemeris.field_place(self.center, at).ok_or(Error::Outside(at.date))?;
        Ok(tree.position(self.frame, frame, at, place.position)?)
    }
    fn plain_position_at(&self, tree: &FieldTree<'_, T>, date: Epoch, frame: Frame) -> Result<Vector3, Error> {
        let position = Mover { frame: self.frame, path: Track { ephemeris: self.ephemeris, center: self.center } }.position(tree.plain(), frame, date);
        if position.x.is_nan() { Err(Error::Outside(date)) } else { Ok(position) }
    }
    fn velocity_at(&self, tree: &FieldTree<'_, T>, at: &FieldEpoch<T>, frame: Frame) -> Result<Triple<T>, Error> {
        let (place, _) = self.ephemeris.field_place(self.center, at).ok_or(Error::Outside(at.date))?;
        Ok(tree.position_velocity(self.frame, frame, at, place.position, place.velocity)?.1)
    }
}

/// The Sun or the Moon by a short series, for use without an ephemeris (`AnalyticalSolarPositionProvider`, `AnalyticalLunarPositionProvider`). `eme2000` is that frame in the tree.
#[derive(Clone, Copy)]
pub struct ShortSeries<'u> { pub sun: bool, pub utc: &'u Utc, pub eme2000: Frame }

impl ShortSeries<'_> {
    fn position<T: Scalar>(&self, at: &FieldEpoch<T>) -> Triple<T> { if self.sun { sun::field_position_eme2000(at, self.utc) } else { moon::field_position_eme2000(at, self.utc) } }
}

/// Velocities and accelerations have the bits of Orekit only in frames that do not move against EME2000: for others it differentiates the change of the frame together with the series.
impl<T: Scalar> Whereabouts<T> for ShortSeries<'_> {
    fn stamped_at(&self, tree: &FieldTree<'_, T>, at: &FieldEpoch<T>, frame: Frame) -> Result<StampedPlace<T>, Error> {
        let place = |Triple([x, y, z]): Triple<Derivative2<T>>| FieldPlace { position: Triple([x.v, y.v, z.v]), velocity: Triple([x.d, y.d, z.d]), acceleration: Triple([x.dd, y.dd, z.dd]) };
        let position = self.position(&at.accelerating());
        if frame == self.eme2000 { return Ok(place(position).at(*at)); }
        let change = tree.transform::<FieldTransform<T>>(self.eme2000, frame, at)?;
        if [change.turn.rate, change.turn.acceleration, change.place.velocity, change.place.acceleration].iter().any(|v| v.plain() != Vector3::ZERO) { return Ok(change.apply(place(position)).at(*at)); }
        // the change is an inverted one if its rotation has a negative first element, which then has negative zeros as derivatives
        let still = |v: f64| if v < 0.0 { -Derivative2::<T>::from(-v) } else { v.into() };
        let StaticTransform { translation: t, rotation: q } = change.at_rest().plain();
        let change = FieldStaticTransform { translation: Triple::fixed(t), rotation: FieldRotation([still(q.q0), q.q1.into(), q.q2.into(), q.q3.into()]) };
        Ok(place(change.position(position)).at(*at))
    }
    fn position_at(&self, tree: &FieldTree<'_, T>, at: &FieldEpoch<T>, frame: Frame) -> Result<Triple<T>, Error> {
        let position = self.position(at);
        if frame == self.eme2000 { Ok(position) } else { Ok(tree.position(self.eme2000, frame, at, position)?) }
    }
}

/// Something in the way of the light of a body of some radius (`OccultationEngine`).
#[derive(Clone, Copy)]
pub struct Occultation<'d, T: Scalar> { pub light: &'d dyn Whereabouts<T>, pub radius: f64, pub by: Ground }

impl<T: Scalar> Occultation<'_, T> {
    /// Angles seen from the satellite: between the centres, the radius of the body in the way towards the light, and that of the light.
    pub fn angles(&self, tree: &FieldTree<'_, T>, state: &FieldState<T>) -> Result<[T; 3], Error> {
        let satellite = state.path.position_in(tree, self.by.frame)?;
        let light = self.light.position_at(tree, &state.at(), self.by.frame)?;
        let limb = Triaxial::from(self.by.shape).field_limb(satellite, light).ok_or(Error::Inside)?;
        let (to_light, to_limb) = (satellite - light, satellite - limb);
        let between = to_light.angle(satellite);
        let radius = (to_light.norm().inverse() * self.radius).asin();
        Ok(if radius.value().is_nan() { [T::from(PI), T::ZERO, T::ZERO] } else { [between, to_limb.angle(satellite), radius] })
    }
}

fn here<T: Scalar>(state: &FieldState<T>) -> Result<Triple<T>, Error> { state.path.position().ok_or(Error::Orbit) }
fn place<T: Scalar>(state: &FieldState<T>) -> Result<StampedPlace<T>, Error> { state.path.stamped().ok_or(Error::Orbit) }

/// Elevation as seen through the air, which has no part in the derivatives.
fn seen<T: Scalar>(elevation: T, air: Option<&Refraction>) -> T { air.map_or(elevation, |a| elevation + a.at(elevation.value())) }

/// Longitudes made positive, so that a range may cross the meridian opposite to Greenwich.
fn positive(longitude: f64) -> f64 { if longitude < 0.0 { longitude + TAU } else { longitude } }

fn lesser<T: Scalar>(a: T, b: T) -> T { if a.value() < b.value() || a.value().is_nan() { a } else { b } }
pub(super) fn greater<T: Scalar>(a: T, b: T) -> T { if a.value() > b.value() || a.value().is_nan() { a } else { b } }

/// Finds dates where an integration has to start anew (`EventDetectorsProvider.getFieldDateDetector`).
pub(super) fn corners<T: Scalar>(dates: &[Epoch]) -> Option<Detector<'static, T>> {
    let interval = Interval::dates(dates);
    let gap = if let Interval::Dates { gap, .. } = interval { gap } else { 1.0e10 };
    let measure = Measure::Dates(FieldDates::new(&dates.iter().map(|&d| d.into()).collect::<Vec<_>>(), gap / 2.0)?);
    Some(Detector { measure, interval, threshold: T::from(1e-10), max_calls: 100 })
}

/// A tree for numbers that also have the derivative by time, which the rates below need.
pub type Rates<'t, T> = FieldTree<'t, Derivative1<<T as Scalar>::Part>>;

/// The motion of a satellite as such numbers.
fn moving<T: Scalar>(state: &FieldState<T>) -> Result<(FieldEpoch<Derivative1<T::Part>>, Triple<Derivative1<T::Part>>), Error> {
    let part = |x: T, d: T| Derivative1 { v: x.part(), d: d.part() };
    let (at, p, v) = { let s = place(state)?; (state.at(), s.place.position.0, s.place.velocity.0) };
    // the date keeps no other derivative, as in Orekit (F294)
    Ok((FieldEpoch { date: at.date, shift: part(T::ZERO, T::ONE) }, Triple(std::array::from_fn(|i| part(p[i], v[i])))))
}

impl<'d, T: Scalar + 'd> Measure<'d, T> {
    pub fn of(f: impl Fn(&FieldTree<'_, T>, &FieldState<T>) -> Result<T, Error> + 'd) -> Self { Self::Of(Box::new(f)) }

    /// Grows through 0 at periapsis (`FieldApsideDetector`).
    pub fn apside() -> Self { Self::of(|_, s| Ok(here(s)?.dot(s.path.velocity().ok_or(Error::Orbit)?))) }
    /// Height above the xy plane of a frame (`FieldNodeDetector`).
    pub fn node(frame: Frame) -> Self { Self::of(move |tree, s| Ok(s.path.position_in(tree, frame)?.0[2])) }
    /// Height above a plane through the origin of a frame, given its normal (`FieldPlaneCrossingDetector`).
    pub fn plane(frame: Frame, normal: Vector3) -> Self {
        let normal = normal.normalize();
        Self::of(move |tree, s| Ok(s.path.position_in(tree, frame)?.dot_fixed(normal)))
    }

    /// Less a limit (`FieldAltitudeDetector`).
    pub fn altitude(ground: Ground, limit: T) -> Self { Self::of(move |tree, s| Ok(ground.below(tree, s)?.altitude - limit.value() + limit.addendum())) }
    /// Less a limit (`FieldLatitudeCrossingDetector`).
    pub fn latitude(ground: Ground, limit: f64) -> Self { Self::of(move |tree, s| Ok(ground.below(tree, s)?.latitude - limit)) }
    /// Less a limit; also changes sign on the opposite meridian, which [`Measure::longitude_crossing`] avoids.
    pub fn longitude(ground: Ground, limit: f64) -> Self {
        Self::of(move |tree, s| {
            let Triple([x, y, _]) = tree.position(s.frame(), ground.frame, &s.at(), here(s)?)?;
            Ok(normalize_angle(y.atan2(x), T::from(limit)) - limit)
        })
    }
    /// `FieldLongitudeCrossingDetector`.
    pub fn longitude_crossing(ground: Ground, limit: f64) -> Self {
        Self::Enabled { of: Box::new(Self::longitude(ground, limit)), when: Box::new(|_, _, g| Ok(g.value().abs() < 0.5 * PI)), filtered: true }
    }
    /// Positive between two latitudes (`FieldLatitudeRangeCrossingDetector`).
    pub fn latitude_range(ground: Ground, from: f64, to: f64) -> Self {
        let (low, high) = (fast::min(from, to), fast::max(from, to));
        Self::of(move |tree, s| { let x = ground.below(tree, s)?.latitude; Ok((x - low) * (-x + high)) })
    }
    /// Positive between two longitudes, eastward from the first one (`FieldLongitudeRangeCrossingDetector`).
    pub fn longitude_range(ground: Ground, from: f64, to: f64) -> Self {
        let (from, to) = (positive(from), positive(to));
        let sign = Scalar::sign(to - from);
        Self::of(move |tree, s| {
            let p = place(s)?.place.position;
            let x = ground.shape.field_geodetic(ground.local(tree, s.frame(), &s.at(), p)?).longitude;
            let x = if x.value() < 0.0 { x + TAU } else { x };
            Ok((x - from) * (-x + to) * sign)
        })
    }
    /// Rate of the latitude (`FieldLatitudeExtremumDetector`).
    pub fn latitude_rate<'t: 'd>(rates: &'d Rates<'t, T>, ground: Ground) -> Self {
        Self::of(move |_, s| { let (at, p) = moving(s)?; Ok(T::whole(ground.shape.field_geodetic(ground.local(rates, s.frame(), &at, p)?).latitude.d)) })
    }
    /// Rate of the longitude (`FieldLongitudeExtremumDetector`).
    pub fn longitude_rate<'t: 'd>(rates: &'d Rates<'t, T>, ground: Ground) -> Self {
        Self::of(move |_, s| {
            let (at, p) = moving(s)?;
            let Triple([x, y, _]) = rates.position(s.frame(), ground.frame, &at, p)?;
            Ok(T::whole(y.atan2(x).d))
        })
    }

    /// Time since a date (`FieldSingleDateDetector`).
    pub fn date(date: Epoch) -> Self { Self::of(move |_, s| Ok(s.at().since_epoch(date))) }
    /// Positive between two dates, whichever is the earlier one (`FieldTimeIntervalDetector`).
    pub fn between(a: Epoch, b: Epoch) -> Self { if b < a { Self::from_to([b, a]) } else { Self::from_to([a, b]) } }
    /// Positive between the present dates of an interval, never if it ends before it starts (`FieldParameterDrivenDateIntervalDetector`).
    pub fn driven(span: &Driven) -> Self { Self::from_to(span.dates()) }
    fn from_to([from, to]: [Epoch; 2]) -> Self { Self::of(move |_, s| Ok(lesser(s.at().since_epoch(from), -s.at().since_epoch(to)))) }

    /// Elevation above a minimum, as seen from a station of the tree, see [`crate::frames::Tree::standing`] (`FieldElevationDetector`).
    pub fn elevation(station: Frame, minimum: f64, air: Option<Refraction>) -> Self {
        Self::of(move |tree, s| {
            let p = s.path.position_in(tree, station)?;
            Ok(seen(tree.position(station, station, &s.at(), p)?.delta(), air.as_ref()) - minimum)
        })
    }
    /// Elevation above obstacles.
    pub fn masked(station: Frame, mask: Mask, air: Option<Refraction>) -> Self {
        Self::of(move |tree, s| {
            let look = tree.tracking(station, s.frame(), &s.at(), here(s)?)?;
            Ok(seen(look.elevation, air.as_ref()) - mask.elevation(look.azimuth.value()))
        })
    }
    /// Rate of the elevation (`FieldElevationExtremumDetector`).
    pub fn elevation_rate<'t: 'd>(rates: &'d Rates<'t, T>, station: Frame) -> Self {
        Self::of(move |_, s| { let (at, p) = moving(s)?; Ok(T::whole(rates.position(s.frame(), station, &at, p)?.delta().d)) })
    }
    /// Positive while the Sun is lower than `dusk` (`FieldGroundAtNightDetector`).
    pub fn night(station: Frame, sun: &'d dyn Whereabouts<T>, dusk: T, air: Option<Refraction>) -> Self {
        Self::of(move |tree, s| {
            let p = sun.position_at(tree, &s.at(), s.frame())?;
            Ok(-seen(tree.position(s.frame(), station, &s.at(), p)?.delta(), air.as_ref()) + dusk.value() + dusk.addendum())
        })
    }

    /// Negative while a body is hidden, wholly (`umbra`) or at least partly (`FieldEclipseDetector`).
    pub fn eclipse(occultation: Occultation<'d, T>, umbra: bool, margin: T) -> Self {
        Self::of(move |tree, s| {
            let [between, limb, light] = occultation.angles(tree, s)?;
            Ok((if umbra { between - limb + light } else { between - limb - light }) + margin)
        })
    }
    /// Negative in the shadow of a sphere lit by parallel rays (`FieldCylindricalShadowEclipseDetector`).
    pub fn cylinder(sun: &'d dyn Whereabouts<T>, radius: T) -> Self {
        Self::of(move |tree, s| {
            let (sun, p) = (sun.position_at(tree, &s.at(), s.frame())?.normalize(), here(s)?);
            let along = p.dot(sun);
            Ok(if along.value() >= 0.0 { p.norm() / radius } else { (p - sun.scale(along)).norm() / radius - 1.0 })
        })
    }
    /// A limit less the angle between something, mostly the Sun, and the orbital plane (`FieldBetaAngleDetector`).
    pub fn beta(sun: &'d dyn Whereabouts<T>, frame: Frame, limit: T) -> Self {
        Self::of(move |tree, s| {
            let sun = sun.position_at(tree, &s.at(), frame)?;
            let place = s.path.stamped_in(tree, frame)?.place;
            Ok(limit - (-sun.angle(place.position.cross(place.velocity)) + FRAC_PI_2))
        })
    }
    /// Angle between the satellite and a beacon seen by an observer, less a limit (`FieldAngularSeparationDetector`).
    pub fn separation(beacon: &'d dyn Whereabouts<T>, observer: &'d dyn Whereabouts<T>, limit: T) -> Self {
        Self::of(move |tree, s| {
            let p = here(s)?;
            let [b, o] = [beacon, observer].map(|x| x.position_at(tree, &s.at(), s.frame()));
            let o = o?;
            Ok((p - o).angle(b? - o) - limit)
        })
    }
    /// Rate of that angle (`FieldExtremumAngularSeparationDetector`).
    pub fn separation_rate<'t: 'd>(rates: &'d Rates<'t, T>, beacon: &'d dyn Whereabouts<Derivative1<T::Part>>, observer: &'d dyn Whereabouts<Derivative1<T::Part>>) -> Self {
        Self::of(move |_, s| {
            let (at, p) = moving(s)?;
            let [b, o] = [beacon, observer].map(|x| x.position_at(rates, &at, s.frame()));
            let o = o?;
            Ok(T::whole((p - o).angle(b? - o).d))
        })
    }
    /// Distance from something else, less a limit (`FieldRelativeDistanceDetector`).
    pub fn distance(other: &'d dyn Whereabouts<T>, limit: T) -> Self {
        Self::of(move |tree, s| { let p = other.position_at(tree, &s.at(), s.frame())?; Ok((here(s)? - p).norm() - limit) })
    }
    /// Grows through 0 when something else is closest (`FieldExtremumApproachDetector`).
    pub fn approach(other: &'d dyn Whereabouts<T>) -> Self {
        Self::of(move |tree, s| {
            let (p, v) = (here(s)?, s.path.velocity().ok_or(Error::Orbit)?);
            let other = other.stamped_at(tree, &s.at(), s.frame())?.place;
            Ok((other.position - p).dot(other.velocity - v))
        })
    }

    /// Only the events in one direction.
    pub fn slope(self, increasing: bool) -> Self { Self::Slope { of: Box::new(self), increasing } }
    /// Only the events while something holds.
    pub fn only_if(self, when: impl Fn(&FieldTree<'_, T>, &FieldState<T>, T) -> Result<bool, Error> + 'd) -> Self { Self::Enabled { of: Box::new(self), when: Box::new(when), filtered: false } }
    pub fn shifted(self, increasing: T, decreasing: T, keep_date: bool) -> Self { Self::Shifted { of: Box::new(self), increasing, decreasing, keep_date } }
}

impl<'d, T: Scalar> std::ops::Not for Measure<'d, T> {
    type Output = Self;
    fn not(self) -> Self { Self::Not(Box::new(self)) }
}

/// Longest interval between checks (s).
pub enum Interval<'d, T> {
    Constant(f64),
    /// A share of the period, but at most `limit` (`FieldPeriodBasedAdaptableInterval`).
    Period { limit: f64, share: f64 },
    /// Just past the next of these dates, which are in order; `gap` is the shortest time between two of them.
    Dates { dates: Vec<Epoch>, gap: f64 },
    /// Time to the next apside in the direction of propagation.
    Apside(Apside),
    /// Fine checks between two elevations at a station of the tree, coarser ones away from the horizon.
    Elevation { station: Frame, lower: f64, upper: f64, fine: f64 },
    /// The shortest of several.
    Shortest(Vec<Self>),
    /// Of the state and whether the search goes forward (`FieldAdaptableInterval`).
    Of(Box<Checks<'d, T>>),
}

/// A function that gives the longest interval.
pub type Checks<'d, T> = dyn Fn(&FieldTree<'_, T>, &FieldState<T>, bool) -> Result<f64, Error> + 'd;

impl<T> From<f64> for Interval<'_, T> { fn from(seconds: f64) -> Self { Self::Constant(seconds) } }

impl<T: Scalar> Interval<'_, T> {
    /// Checks for these dates, as `DateDetectionAdaptableIntervalFactory` chooses them.
    pub fn dates(given: &[Epoch]) -> Self {
        const LONGEST: f64 = 1.0e10;
        if given.len() < 2 { return Self::Constant(LONGEST); }
        let mut dates = given.to_vec();
        dates.sort();
        dates.dedup();
        let gap = dates.windows(2).fold(LONGEST, |gap, d| fast::min(gap, d[1].since(d[0])));
        Self::Dates { dates, gap }
    }

    pub fn at(&self, tree: &FieldTree<'_, T>, state: &FieldState<T>, forward: bool) -> Result<f64, Error> {
        let orbit = || match state.plain(tree.plain())?.path { PlainPath::Orbit(orbit) => Ok(orbit), PlainPath::Free(_) => Err(Error::Path) };
        Ok(match self {
            Self::Constant(limit) => *limit,
            Self::Period { limit, share } => match &state.path {
                FieldPath::Orbit(orbit, _) if orbit.is_elliptical() => fast::min(*limit, share * orbit.period().value()),
                _ => *limit,
            },
            Self::Dates { dates, gap } => {
                let now = state.plain(tree.plain())?.date;
                let next = if forward { dates.iter().find(|&&d| now < d) } else { dates.iter().rev().find(|&&d| d < now) };
                next.map_or(f64::INFINITY, |d| if forward { d.since(now) } else { now.since(*d) }).abs() + gap / 2.0
            }
            Self::Apside(which) => to_apside(&orbit()?, *which, forward).ok_or(Error::Orbit)?,
            Self::Elevation { station, lower, upper, fine } => {
                let plain = state.plain(tree.plain())?;
                let place = match &plain.path { PlainPath::Orbit(orbit) => orbit.position, PlainPath::Free(place) => place[0] };
                let elevation = tree.plain().position(plain.frame, *station, plain.date, place).delta();
                if elevation <= *lower || elevation >= *upper {
                    let spin = tree.plain().transform::<FullTransform>(*station, plain.frame, plain.date).turn.rate.norm();
                    let orbit = orbit()?;
                    let [a, e, _] = orbit.shape().ok_or(Error::Orbit)?;
                    let rp = a * (1.0 - e);
                    let vp = (orbit.mu * (1.0 + e) / rp).sqrt();
                    let delta = if elevation <= *lower { lower - elevation } else { elevation - upper };
                    fast::max(*fine, delta / (spin + vp / rp))
                } else { *fine }
            }
            Self::Shortest(all) => { let mut least = f64::INFINITY; for i in all { least = fast::min(least, i.at(tree, state, forward)?); } least }
            Self::Of(f) => f(tree, state, forward)?,
        })
    }
}

/// Time to the next apside of two-body motion.
fn to_apside(orbit: &Orbit, which: Apside, forward: bool) -> Option<f64> {
    let orbit = orbit.convert(crate::propagation::Variables::Keplerian(Anomaly::Mean))?;
    let (n, mean) = (orbit.mean_motion(), orbit.angle(Anomaly::Mean)?.0);
    let peri = || { let m = fast::normalize_angle(mean, PI); if forward { (TAU - m) / n } else { m / n } };
    let apo = || { let m = fast::normalize_angle(mean, TAU); if forward { (TAU + PI - m) / n } else { (m - PI) / n } };
    Some(match which { Apside::Either => fast::min(peri(), apo()), Apside::Periapsis => peri(), Apside::Apoapsis => apo() })
}

impl<'d, T: Scalar + 'd> Detector<'d, T> {
    /// Orekit's usual settings: checks every 600 s, accuracy 1e-6 s.
    pub fn new(measure: Measure<'d, T>) -> Self { Self { measure, interval: Interval::Constant(600.0), threshold: T::from(1.0e-6), max_calls: 100 } }

    /// Several detectors as one, whose measure is made from theirs, with the strictest of their settings.
    pub fn combine(parts: Vec<Self>, measure: impl FnOnce(Vec<Measure<'d, T>>) -> Measure<'d, T>) -> Self {
        let mut strictest = (T::from(f64::INFINITY), u32::MAX);
        let (mut measures, mut intervals) = (Vec::new(), Vec::new());
        for d in parts {
            if d.threshold.value() < strictest.0.value() { strictest.0 = d.threshold; }
            strictest.1 = strictest.1.min(d.max_calls);
            measures.push(d.measure);
            intervals.push(d.interval);
        }
        Self { measure: measure(measures), interval: Interval::Shortest(intervals), threshold: strictest.0, max_calls: strictest.1 }
    }
}

enum Memory {
    Nothing,
    /// Index of the date closest to the latest one asked for.
    Dates(usize),
    Slope(History),
    /// The history and the latest value.
    Enabled(History, f64),
}

/// A measure in use, with what it remembers during one propagation.
pub struct Live<'c, 'd, T: Scalar> { measure: &'c Measure<'d, T>, memory: Memory, parts: Vec<Self> }

impl<'c, 'd, T: Scalar> Live<'c, 'd, T> {
    pub fn new(measure: &'c Measure<'d, T>, forward: bool) -> Self {
        let part = |m: &'c Measure<'d, T>| Self::new(m, forward);
        let (memory, parts) = match measure {
            Measure::Of(_) => (Memory::Nothing, Vec::new()),
            Measure::Dates(dates) => (Memory::Dates(dates.first), Vec::new()),
            Measure::Not(m) => (Memory::Nothing, vec![part(m)]),
            Measure::All(m) | Measure::Any(m) => (Memory::Nothing, m.iter().map(part).collect()),
            Measure::Shifted { of, .. } => (Memory::Nothing, vec![part(of)]),
            Measure::Slope { of, .. } => (Memory::Slope(History::new(forward)), vec![part(of)]),
            Measure::Enabled { of, .. } => (Memory::Enabled(History::new(forward), f64::NAN), vec![part(of)]),
        };
        Self { measure, memory, parts }
    }

    pub fn value(&mut self, tree: &FieldTree<'_, T>, s: &FieldState<T>) -> Result<T, Error> {
        let parts = &mut self.parts;
        let mut fold = |choose: fn(T, T) -> T| {
            let mut g = None;
            for p in parts.iter_mut() { let next = p.value(tree, s)?; g = Some(g.map_or(next, |g| choose(g, next))); }
            Ok(g.unwrap_or(T::from(f64::NAN)))
        };
        match (self.measure, &mut self.memory) {
            (Measure::Of(f), _) => f(tree, s),
            (Measure::Dates(dates), Memory::Dates(k)) => Ok(dates.value(&s.at(), k)),
            (Measure::Not(_), _) => Ok(-fold(lesser)?),
            (Measure::All(_), _) => fold(lesser),
            (Measure::Any(_), _) => fold(greater),
            (Measure::Shifted { increasing, decreasing, .. }, _) => {
                let [up, down] = [-*increasing, -*decreasing];
                let a = parts[0].value(tree, &s.shifted_by(up)?)?;
                let b = parts[0].value(tree, &s.shifted_by(down)?)?;
                Ok(if up.value() >= down.value() { greater(a, b) } else { lesser(a, b) })
            }
            (Measure::Slope { increasing, .. }, Memory::Slope(history)) => {
                let g = parts[0].value(tree, s)?;
                let forward = history.forward;
                Ok(shaped(history.shape(s.at().date, |shape| shape.for_slope(g.value(), *increasing, forward)), g))
            }
            (Measure::Enabled { when, .. }, Memory::Enabled(history, before)) => {
                let g = parts[0].value(tree, s)?;
                let enabled = when(tree, s, g)?;
                Ok(shaped(history.enabled(before, s.at().date, g.value(), enabled), g))
            }
            _ => unreachable!("memory is made for the measure"),
        }
    }

    /// After an event that changed the motion: filters forget the date and value from which they go on, but not what they did. Those that ask for a condition also look
    /// where the target lies from the new state, which is behind if the handler gave a state after it.
    pub fn restart(&mut self, forward: bool) {
        if let Memory::Enabled(history, before) = &mut self.memory { history.restart_towards(forward); *before = f64::NAN; }
        for p in &mut self.parts { p.restart(forward); }
    }

    /// The state, if it is another one, and the direction that the handler of the innermost filtered detector is told.
    pub fn told(&self, state: &FieldState<T>, increasing: bool) -> Result<(Option<FieldState<T>>, bool), Error> {
        let (moved, increasing) = match (self.measure, &self.memory) {
            (Measure::Slope { increasing, .. }, _) => (None, *increasing),
            (Measure::Enabled { filtered: false, .. }, Memory::Enabled(history, _)) => (None, (history.current() == Shape::Same) == increasing),
            (Measure::Shifted { increasing: up, decreasing: down, keep_date, .. }, _) => (if *keep_date { None } else { Some(state.shifted_by(-if increasing { *up } else { *down })?) }, increasing),
            _ => return Ok((None, increasing)),
        };
        let (further, increasing) = self.parts[0].told(moved.as_ref().unwrap_or(state), increasing)?;
        Ok((further.or(moved), increasing))
    }
}

/// What a filter makes of a value.
fn shaped<T: Scalar>(shape: Shape, g: T) -> T {
    match shape {
        Shape::Unset => T::ZERO,
        Shape::Same => g,
        Shape::Opposite => -g,
        Shape::Negative => lesser(T::from(-f64::MIN_POSITIVE), lesser(-g, g)),
        Shape::Positive => greater(T::from(f64::MIN_POSITIVE), greater(-g, g)),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Of two equal numbers the second counts, with its derivatives.
    #[test]
    fn the_greater_of_two() {
        use crate::math::scalar::Derivative1;
        let [a, b, c] = [(1.0, 2.0), (1.0, 3.0), (0.5, 4.0)].map(|(v, d)| Derivative1 { v, d });
        assert_eq!([greater(a, b), greater(b, a), greater(a, c), greater(c, a)].map(|x| x.d), [3.0, 2.0, 2.0, 2.0]);
        assert!(greater(f64::NAN, 1.0).is_nan());
    }

    /// As in `EventDetectionSettings` of Orekit.
    #[test]
    fn usual_settings_of_a_detector() {
        let detector = Detector::<f64>::new(Measure::date(Epoch::J2000));
        assert!(matches!(detector.interval, Interval::Constant(600.0)) && detector.threshold == 1.0e-6 && detector.max_calls == 100);
    }
}
