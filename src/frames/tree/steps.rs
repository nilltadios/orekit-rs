//! The change from one frame of the tree to the next, with three levels of detail.
use super::super::accelerated;
use super::super::earth::Instant;
use super::super::tables::PZ90_11;
use super::change::{Kept, Latest};
use super::field::{Kind, Route};
use super::{Data, Earth, EarthFrame, Frame, FullTransform, StaticTransform, Transform, Tree, Way};
use crate::bodies::{BodyAxes, BodyFrame, Detail, Ephemeris, Moment};
use crate::ccsds::Motion;
use crate::frames::{Chain, Helmert, ItrfVersion, Spin};
use crate::math::{Convention, Rotation, Vector3};
use crate::time::Epoch;
use std::cell::OnceCell;

pub(super) const UNKNOWN: Vector3 = Vector3::new(f64::NAN, f64::NAN, f64::NAN);
pub(super) const UNTURNED: Rotation = Rotation::new(f64::NAN, f64::NAN, f64::NAN, f64::NAN);

/// A change of frame that depends on the date. Transforms with less detail are those with all of it, cut, unless they are given too.
pub trait Provider {
    /// The change from the frame above. `tree` serves those that depend on other frames, which must not be below this one.
    fn full(&self, tree: &Tree<'_>, date: Epoch) -> FullTransform;
    /// The same without accelerations.
    fn kinematic(&self, tree: &Tree<'_>, date: Epoch) -> Transform { self.full(tree, date).into() }
    /// The same for positions only.
    fn fixed(&self, tree: &Tree<'_>, date: Epoch) -> StaticTransform { self.full(tree, date).into() }
    /// All of it with its date, which Orekit rounds for some.
    #[doc(hidden)]
    fn dated(&self, tree: &Tree<'_>, date: Epoch) -> (Epoch, FullTransform) { (date, self.full(tree, date)) }
    #[doc(hidden)]
    fn kind(&self) -> Kind<'_> { Kind::Plain }
    /// Whether it never asks `tree`.
    #[doc(hidden)]
    fn is_alone(&self) -> bool { false }
}

impl<F: Fn(Epoch) -> FullTransform> Provider for F {
    fn full(&self, _: &Tree<'_>, date: Epoch) -> FullTransform { self(date) }
    fn is_alone(&self) -> bool { true }
}

/// What the steps at one date share, computed at most once.
pub(super) struct At<'t> {
    pub date: Epoch,
    moving: bool,
    sidereal: bool,
    moment: OnceCell<Moment>,
    /// For the first two sets of Earth orientation data on the way, more than which are rare.
    earths: [OnceCell<Instant<'t>>; 2],
}

impl<'t> At<'t> {
    pub fn new<T: Level>(date: Epoch, sidereal: bool) -> Self {
        Self { date, moving: T::MOVING, sidereal, moment: OnceCell::new(), earths: [const { OnceCell::new() }; 2] }
    }

    fn earth<R>(&self, earth: &'t Earth, then: impl Fn(&Instant<'t>) -> R) -> R {
        let make = || earth.instant(self.date, self.moving, self.sidereal);
        for slot in &self.earths {
            let instant = slot.get_or_init(make);
            if std::ptr::eq(instant.earth, earth) { return then(instant); }
        }
        then(&make())
    }
}

/// How much a change of frame contains: [`StaticTransform`], [`Transform`] or [`FullTransform`].
pub trait Level: Detail + Send + sealed::Sealed {
    #[doc(hidden)]
    const MOVING: bool;
    #[doc(hidden)]
    fn given(provider: &dyn Provider, tree: &Tree<'_>, date: Epoch) -> Self;
    #[doc(hidden)]
    fn earth(at: &Instant<'_>, frame: EarthFrame) -> Self;
    #[doc(hidden)]
    fn latest(kept: &mut Kept) -> &mut Latest<Self>;
    /// No numbers at all.
    #[doc(hidden)]
    const UNDEFINED: Self;
    /// Whether there are no numbers.
    #[doc(hidden)]
    fn is_undefined(&self) -> bool;
}

mod sealed {
    pub trait Sealed {}
    impl Sealed for super::StaticTransform {}
    impl Sealed for super::Transform {}
    impl Sealed for super::FullTransform {}
}

impl Level for StaticTransform {
    const MOVING: bool = false;
    const UNDEFINED: Self = Self { translation: UNKNOWN, rotation: UNTURNED };
    fn latest(kept: &mut Kept) -> &mut Latest<Self> { &mut kept.fixed }
    fn is_undefined(&self) -> bool { self.translation.x.is_nan() || self.rotation.q0.is_nan() }
    fn given(provider: &dyn Provider, tree: &Tree<'_>, date: Epoch) -> Self { provider.fixed(tree, date) }
    fn earth(at: &Instant<'_>, frame: EarthFrame) -> Self {
        let step = |f| { let Transform { translation, spin, .. } = at.step(f); Self { translation, rotation: spin.rotation } };
        match frame {
            EarthFrame::Realization(version) => at.realized(version, step(EarthFrame::Itrf), |h| h.still(at.date)),
            EarthFrame::Pz9011 => PZ90_11.still(at.date),
            _ => step(frame),
        }
    }
}

impl Level for Transform {
    const MOVING: bool = true;
    const UNDEFINED: Self = Self { translation: UNKNOWN, velocity: UNKNOWN, spin: Spin { rotation: UNTURNED, rate: UNKNOWN } };
    fn latest(kept: &mut Kept) -> &mut Latest<Self> { &mut kept.kinematic }
    fn is_undefined(&self) -> bool { self.translation.x.is_nan() || self.spin.rotation.q0.is_nan() }
    fn given(provider: &dyn Provider, tree: &Tree<'_>, date: Epoch) -> Self { provider.kinematic(tree, date) }
    fn earth(at: &Instant<'_>, frame: EarthFrame) -> Self { at.step(frame) }
}

impl Level for FullTransform {
    const MOVING: bool = true;
    const UNDEFINED: Self = Self { translation: UNKNOWN, velocity: UNKNOWN, acceleration: UNKNOWN, turn: Motion { rotation: UNTURNED, rate: UNKNOWN, acceleration: UNKNOWN } };
    fn latest(kept: &mut Kept) -> &mut Latest<Self> { &mut kept.full }
    fn is_undefined(&self) -> bool { self.translation.x.is_nan() || self.turn.rotation.q0.is_nan() }
    fn given(provider: &dyn Provider, tree: &Tree<'_>, date: Epoch) -> Self { provider.full(tree, date) }
    fn earth(at: &Instant<'_>, frame: EarthFrame) -> Self {
        let turn = |turn| Self { turn, ..Self::IDENTITY };
        let step = |f| { let Spin { rotation, rate } = at.step(f).spin; turn(Motion::uniform(rotation, rate)) };
        match frame {
            EarthFrame::Mod => turn(accelerated::precession(at.earth.eop.conventions, at.date)),
            EarthFrame::Tod => turn(accelerated::nutation(&at.earth.eop, at.date)),
            EarthFrame::Ecliptic => turn(accelerated::ecliptic(at.earth.eop.conventions, at.date)),
            EarthFrame::Realization(version) => at.realized(version, step(EarthFrame::Itrf), |h| h.full(at.date)),
            EarthFrame::Pz9011 => PZ90_11.full(at.date),
            _ => step(frame),
        }
    }
}

impl Instant<'_> {
    /// The step to ITRF brought from the realization that the data refer to on this day to another one.
    fn realized<T: Chain>(&self, version: ItrfVersion, raw: T, change: impl Fn(&Helmert) -> T) -> T {
        let of_data = self.earth.eop.itrf_version(self.date);
        if of_data == version { raw } else { raw.then(&of_data.through(version, change)) }
    }
}

impl<'a> Tree<'a> {
    pub(super) fn data<'t>(&'t self, data: Data<'a>) -> &'t Earth where 'a: 't {
        match data { Data::Bare(c) => &self.bare[c as usize], Data::Given(earth) => earth }
    }

    pub(super) fn step_at<'t, T: Level>(&'t self, frame: Frame, at: &At<'t>) -> T where 'a: 't {
        match &self.node(frame).way {
            Way::Fixed(change) => T::from(*change),
            Way::Earth(data, frame) => at.earth(self.data(*data), |i| T::earth(i, *frame)),
            Way::Teme => at.earth(&self.bare[0], |i| {
                let angle = i.earth.eop.conventions.equation_of_equinoxes(i.date, &i.nutation().0, 0.0);
                T::from(StaticTransform { translation: Vector3::ZERO, rotation: Rotation::from_axis_angle(Vector3::PLUS_K, angle, Convention::FrameTransform) }.into())
            }),
            Way::Body(ephemeris, frame) => T::step(ephemeris, *frame, *at.moment.get_or_init(|| Moment::new(at.date))),
            Way::Given(provider) => { let date = at.date; self.with_room(frame, || T::given(&**provider, self, date)).unwrap_or(T::UNDEFINED) }
        }
    }

    /// Whether a change from the frame above is not a number only because of the formula that the user gave for a body: Orekit throws no exception then.
    pub(super) fn is_by_formula<T: Level>(&self, frame: Frame, date: Epoch) -> bool { self.with_room(frame, || self.comes_from_formula::<T>(frame, date)).unwrap_or(false) }

    fn comes_from_formula<T: Level>(&self, frame: Frame, date: Epoch) -> bool {
        fn seen<T: Level>(tree: &Tree<'_>, from: Frame, to: Frame, date: Epoch) -> bool {
            let (change, undefined) = tree.checked::<T>(from, to, date);
            change.is_undefined() && !undefined
        }
        let body = |ephemeris: &Ephemeris, body| ephemeris.is_by_formula(body, Moment::new(date));
        let center = |ephemeris, primary, other| body(ephemeris, BodyFrame::new(primary, BodyAxes::Rotating { other, ratio: 0.0 }));
        match &self.node(frame).way {
            Way::Body(ephemeris, frame) => body(ephemeris, *frame),
            Way::Given(provider) => match provider.kind() {
                Kind::Body(ephemeris, frame) => body(ephemeris, frame),
                Kind::Barycenter(ephemeris, primary, other) => center(ephemeris, primary, other),
                // turns between samples that are not numbers are not known here
                Kind::Interpolated(raw, _) | Kind::Shifted(raw, _) => matches!(raw.kind(), Kind::Barycenter(ephemeris, primary, other) if center(ephemeris, primary, other)),
                Kind::Like(frame) => self.is_by_formula::<T>(frame, date),
                Kind::Turned { parent, axes } => seen::<T>(self, parent, axes, date),
                Kind::Centered { parent, frame, way: Route::Origin } if !T::MOVING => seen::<StaticTransform>(self, frame, parent, date),
                Kind::Centered { parent, frame, way: Route::Origin } | Kind::Local { parent, frame, way: Route::Origin, .. } => seen::<FullTransform>(self, frame, parent, date),
                _ => false,
            },
            Way::Fixed(_) | Way::Earth(..) | Way::Teme => false,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// One number that is missing is enough.
    #[test]
    fn changes_that_are_not_known() {
        let some = Vector3::new(f64::NAN, 1.0, 2.0);
        let full = FullTransform::IDENTITY;
        assert!(!full.is_undefined() && FullTransform { translation: some, ..full }.is_undefined());
        let kinematic = Transform::from(full);
        assert!(!kinematic.is_undefined() && Transform { translation: some, ..kinematic }.is_undefined());
        let fixed = StaticTransform::from(full);
        assert!(!fixed.is_undefined() && StaticTransform { translation: some, ..fixed }.is_undefined());
    }
}
