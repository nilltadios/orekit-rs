//! Changes of frame at dates with derivatives, between the frames of a [`Tree`].
use super::change::Latest;
use super::super::earth::FieldInstant;
use super::super::interpolated::{FieldInterpolating, FieldShifting};
use crate::bodies::{BodyFrame, Center, Ephemeris, FieldMoment, FieldStep};
use super::{Earth, Frame, FrameError, Interpolating, Level, Provider, Shifting, StaticTransform, Transform, FullTransform, Tree, Way};
use crate::coordinates::{FieldTurn, Triple};
use crate::frames::{between, Chain, FieldKinematicTransform, FieldStaticTransform, FieldTransform};
use crate::math::scalar::Scalar;
use crate::math::Vector3;
use crate::time::{Epoch, FieldEpoch};
use std::cell::{OnceCell, RefCell};
use std::collections::HashMap;
use std::rc::Rc;
use std::sync::{Mutex, PoisonError};

/// How the providers of this library make their changes, so that they can make them for any kind of numbers.
#[doc(hidden)]
#[derive(Clone, Copy)]
pub enum Kind<'p> {
    /// Known at plain dates only.
    Plain,
    /// As another frame hangs.
    Like(Frame),
    Interpolated(&'p dyn Provider, &'p Mutex<Interpolating>),
    Shifted(&'p dyn Provider, &'p Mutex<Shifting>),
    /// The axes of the parent at something that moves in another frame.
    Centered { parent: Frame, frame: Frame, way: Route },
    /// The place of the parent with the axes of another frame.
    Turned { parent: Frame, axes: Frame },
    Body(&'p Ephemeris, BodyFrame),
    Barycenter(&'p Ephemeris, Center, Center),
}

/// A change of frame that depends on a date with derivatives, see [`FieldTree::give`]. Transforms with less detail are those with all of it, cut, unless they
/// are given too. A closure from [`FieldEpoch`] to [`FieldTransform`] is one.
pub trait FieldProvider<T: Scalar> {
    /// The change from the frame above. `tree` serves those that depend on other frames, which must not be below this one.
    fn full(&self, tree: &FieldTree<'_, T>, date: &FieldEpoch<T>) -> Result<FieldTransform<T>, FrameError>;
    /// The same without accelerations.
    fn kinematic(&self, tree: &FieldTree<'_, T>, date: &FieldEpoch<T>) -> Result<FieldKinematicTransform<T>, FrameError> { Ok(self.full(tree, date)?.kinematic()) }
    /// The same for positions only.
    fn fixed(&self, tree: &FieldTree<'_, T>, date: &FieldEpoch<T>) -> Result<FieldStaticTransform<T>, FrameError> { Ok(self.full(tree, date)?.at_rest()) }
}

impl<T: Scalar, F: Fn(&FieldEpoch<T>) -> FieldTransform<T>> FieldProvider<T> for F {
    fn full(&self, _: &FieldTree<'_, T>, date: &FieldEpoch<T>) -> Result<FieldTransform<T>, FrameError> { Ok(self(date)) }
}

/// How much a change of frame with derivatives contains: [`FieldStaticTransform`], [`FieldKinematicTransform`] or [`FieldTransform`].
pub trait FieldLevel<T: Scalar>: FieldStep<T, Still = Self::Plain> {
    /// The same without derivatives.
    type Plain: Level;
    #[doc(hidden)]
    fn given(provider: &dyn FieldProvider<T>, tree: &FieldTree<'_, T>, date: &FieldEpoch<T>) -> Result<Self, FrameError>;
    #[doc(hidden)]
    fn latest(kept: &mut FieldKept<T>) -> &mut Latest<Self, Dated>;
    /// Between the samples of a table.
    #[doc(hidden)]
    fn shifted(table: &mut FieldShifting<T>, date: &FieldEpoch<T>, make: &mut dyn FnMut(Epoch) -> FieldTransform<T>) -> Option<Self> { table.at(date, make).map(Self::cut) }
}

impl<T: Scalar> FieldLevel<T> for FieldStaticTransform<T> {
    fn latest(kept: &mut FieldKept<T>) -> &mut Latest<Self, Dated> { &mut kept.fixed }
    type Plain = StaticTransform;
    fn given(provider: &dyn FieldProvider<T>, tree: &FieldTree<'_, T>, date: &FieldEpoch<T>) -> Result<Self, FrameError> { provider.fixed(tree, date) }
    fn shifted(table: &mut FieldShifting<T>, date: &FieldEpoch<T>, make: &mut dyn FnMut(Epoch) -> FieldTransform<T>) -> Option<Self> { table.at_rest(date, make) }
}

impl<T: Scalar> FieldLevel<T> for FieldKinematicTransform<T> {
    fn latest(kept: &mut FieldKept<T>) -> &mut Latest<Self, Dated> { &mut kept.kinematic }
    type Plain = Transform;
    fn given(provider: &dyn FieldProvider<T>, tree: &FieldTree<'_, T>, date: &FieldEpoch<T>) -> Result<Self, FrameError> { provider.kinematic(tree, date) }
}

impl<T: Scalar> FieldLevel<T> for FieldTransform<T> {
    fn latest(kept: &mut FieldKept<T>) -> &mut Latest<Self, Dated> { &mut kept.full }
    type Plain = FullTransform;
    fn given(provider: &dyn FieldProvider<T>, tree: &FieldTree<'_, T>, date: &FieldEpoch<T>) -> Result<Self, FrameError> { provider.full(tree, date) }
}

/// How something moves, so that a frame can follow it at dates with derivatives.
#[doc(hidden)]
#[derive(Clone, Copy)]
pub enum Route {
    /// Known at plain dates only.
    Plain,
    /// Always at the origin of its frame.
    Origin,
}

/// At the origin of another frame, with the axes of the parent.
struct AtOrigin { parent: Frame, frame: Frame }

impl<T: Scalar> FieldProvider<T> for AtOrigin {
    fn full(&self, tree: &FieldTree<'_, T>, date: &FieldEpoch<T>) -> Result<FieldTransform<T>, FrameError> {
        Ok((-tree.transform::<FieldTransform<T>>(self.frame, self.parent, date)?.apply_fixed([Vector3::ZERO; 3])).into())
    }
    fn fixed(&self, tree: &FieldTree<'_, T>, date: &FieldEpoch<T>) -> Result<FieldStaticTransform<T>, FrameError> {
        let translation = -tree.transform::<FieldStaticTransform<T>>(self.frame, self.parent, date)?.position_fixed(Vector3::ZERO);
        Ok(FieldStaticTransform { translation, ..FieldStaticTransform::IDENTITY })
    }
}

/// Turned as another frame, but not moved.
struct TurnedLike { parent: Frame, axes: Frame }

impl<T: Scalar> FieldProvider<T> for TurnedLike {
    fn full(&self, tree: &FieldTree<'_, T>, date: &FieldEpoch<T>) -> Result<FieldTransform<T>, FrameError> { Ok(tree.transform::<FieldTransform<T>>(self.parent, self.axes, date)?.turn.into()) }
    fn kinematic(&self, tree: &FieldTree<'_, T>, date: &FieldEpoch<T>) -> Result<FieldKinematicTransform<T>, FrameError> {
        let FieldKinematicTransform { rotation, rate, .. } = tree.transform(self.parent, self.axes, date)?;
        Ok(FieldKinematicTransform { rotation, rate, ..FieldKinematicTransform::IDENTITY })
    }
    fn fixed(&self, tree: &FieldTree<'_, T>, date: &FieldEpoch<T>) -> Result<FieldStaticTransform<T>, FrameError> {
        Ok(FieldStaticTransform { translation: Triple::ZERO, rotation: tree.transform::<FieldStaticTransform<T>>(self.parent, self.axes, date)?.rotation })
    }
}

/// What is kept between dates for an interpolated frame.
enum Table<T> { Interpolated(FieldInterpolating<T>), Shifted(FieldShifting<T>) }

/// A tree of frames as seen by one kind of numbers with derivatives, the counterpart of the methods of `Frame` for `FieldAbsoluteDate`:
///
/// ```
/// # use orekit_rs::frames::{FieldStaticTransform, FieldTree, Tree};
/// # use orekit_rs::math::gradient::Gradient;
/// # use orekit_rs::time::{Epoch, FieldEpoch, Utc};
/// # let utc = Utc::parse_tai_utc_dat(" 1972 JAN  1 =JD 2441317.5  TAI-UTC=  10.0       S + (MJD - 41317.) X 0.0      S\n").unwrap();
/// let mut tree = Tree::new(&utc);
/// let teme = tree.teme();
/// let tree = FieldTree::new(&tree);
/// let date = FieldEpoch::from(Epoch::J2000).shifted_by(Gradient { v: 0.0, d: [1.0] });
/// let change: FieldStaticTransform<_> = tree.transform(Tree::GCRF, teme, &date).unwrap();
/// ```
///
/// It has its own memory of what interpolated frames need, as Orekit has one for each kind of numbers, and so its results can depend on the dates that it was
/// asked for before, but not on those that the [`Tree`] was asked for.
pub struct FieldTree<'t, T> {
    tree: &'t Tree<'t>,
    given: HashMap<Frame, Box<dyn FieldProvider<T> + 't>>,
    /// By the address of the provider, which stays where it is as long as the tree is borrowed.
    tables: RefCell<HashMap<*const (), Rc<RefCell<Table<T>>>>>,
    peers: RefCell<HashMap<Frame, FieldKept<T>>>,
}

/// The changes to a peer.
pub struct FieldKept<T> { full: Latest<FieldTransform<T>, Dated>, kinematic: Latest<FieldKinematicTransform<T>, Dated>, fixed: Latest<FieldStaticTransform<T>, Dated> }

/// A date with the text of its derivatives.
type Dated = (Epoch, String);

impl<T: Scalar> FieldKept<T> { fn get<L: FieldLevel<T>>(&mut self, key: &Dated) -> Option<L> { L::latest(self).get(key) } }

/// What the steps at one date share.
struct At<'t, T> { date: FieldEpoch<T>, sidereal: bool, moment: OnceCell<FieldMoment<T>>, earths: [OnceCell<FieldInstant<'t, T>>; 2] }

impl<'t, T: Scalar> At<'t, T> {
    fn earth<R>(&self, earth: &'t Earth, then: impl Fn(&FieldInstant<'t, T>) -> R) -> R {
        let make = || FieldInstant::new(earth, self.date, self.sidereal);
        for slot in &self.earths {
            let instant = slot.get_or_init(make);
            if std::ptr::eq(instant.earth, earth) { return then(instant); }
        }
        then(&make())
    }
}

impl<'t, T: Scalar> FieldTree<'t, T> {
    pub fn new(tree: &'t Tree<'_>) -> Self { Self { tree, given: HashMap::new(), tables: RefCell::default(), peers: RefCell::default() } }

    /// The frames themselves.
    pub fn plain(&self) -> &'t Tree<'t> { self.tree }

    /// Says how a frame that hangs by something of the user changes at dates with derivatives. Without this there is an error for such a frame.
    pub fn give(&mut self, frame: Frame, provider: impl FieldProvider<T> + 't) { self.given.insert(frame, Box::new(provider)); }

    /// The change from one frame to another, with as much detail as the wanted type has. As in Orekit it is the one of [`Tree::transform`] if the date has no
    /// derivatives, or if they are all zero.
    pub fn transform<L: FieldLevel<T>>(&self, from: Frame, to: Frame, date: &FieldEpoch<T>) -> Result<L, FrameError> {
        if let Some(change) = self.to_peer(from, to, date) { return change; }
        if date.has_zero_field() { return L::known(&self.tree.transform(from, to, date.date)).ok_or_else(|| self.undefined(to)); }
        let at = self.at(self.tree.node(from).sidereal || self.tree.node(to).sidereal, date);
        self.compose(from, to, |frame| self.step_at(frame, &at))
    }

    /// The change to the peer, if `to` is the one of `from`, see [`Tree::set_peer`]. It is kept here for as many dates as there, by their derivatives too. As in
    /// Orekit it is always made of full steps, also for a date without derivatives.
    fn to_peer<L: FieldLevel<T>>(&self, from: Frame, to: Frame, date: &FieldEpoch<T>) -> Option<Result<L, FrameError>> {
        let most = self.tree.kept_to(from, to)?;
        // equal numbers with other signs of zeros are others
        let key = (date.date, format!("{:?}", date.shift.addendum()));
        let known = self.peers.borrow_mut().entry(from).or_insert_with(|| FieldKept { full: Latest::new(most), kinematic: Latest::new(most), fixed: Latest::new(most) }).get::<L>(&key);
        Some(known.map_or_else(|| {
            let at = self.at(self.tree.node(from).sidereal || self.tree.node(to).sidereal, date);
            let change = self.compose(from, to, |frame| self.step_at::<FieldTransform<T>>(frame, &at).map(L::cut))?;
            if let Some(kept) = self.peers.borrow_mut().get_mut(&from) { L::latest(kept).put(key.clone(), change); }
            Ok(change)
        }, Ok))
    }

    fn at(&self, sidereal: bool, date: &FieldEpoch<T>) -> At<'t, T> { At { date: *date, sidereal, moment: OnceCell::new(), earths: [const { OnceCell::new() }; 2] } }

    /// The change from the frame above to this one, also for a date without derivatives; none for GCRF.
    pub fn step<L: FieldLevel<T>>(&self, frame: Frame, date: &FieldEpoch<T>) -> Result<L, FrameError> { self.step_at(frame, &self.at(self.tree.node(frame).sidereal, date)) }

    /// Puts changes together; the first error on the way counts.
    fn compose<L: FieldLevel<T>>(&self, from: Frame, to: Frame, step: impl Fn(Frame) -> Result<L, FrameError>) -> Result<L, FrameError> {
        let error = OnceCell::new();
        let change = between(from, to, |f| self.tree.parent(f), |f| step(f).unwrap_or_else(|e| { let _ = error.set(e); L::IDENTITY }));
        error.into_inner().map_or(Ok(change), Err)
    }

    fn step_at<L: FieldLevel<T>>(&self, frame: Frame, at: &At<'t, T>) -> Result<L, FrameError> {
        if let Some(provider) = self.given.get(&frame) { return L::given(&**provider, self, &at.date); }
        Ok(match &self.tree.node(frame).way {
            Way::Fixed(change) => L::cut(FieldTransform::fixed(change)),
            Way::Earth(data, frame) => at.earth(self.tree.data(*data), |i| i.to(*frame)),
            Way::Teme => at.earth(&self.tree.bare[0], |i| L::cut(FieldTurn::still(i.teme()).into())),
            Way::Body(ephemeris, body) => return self.body(ephemeris, *body, frame, at.moment.get_or_init(|| FieldMoment::new(at.date))),
            Way::Given(provider) => return self.provided(&**provider, frame, &at.date),
        })
    }

    fn body<L: FieldLevel<T>>(&self, ephemeris: &Ephemeris, body: BodyFrame, frame: Frame, m: &FieldMoment<T>) -> Result<L, FrameError> { L::body(ephemeris, body, m).ok_or_else(|| self.undefined(frame)) }

    fn undefined(&self, frame: Frame) -> FrameError { FrameError::Undefined(self.tree.name(frame).into()) }

    fn unknown(&self, frame: Frame) -> FrameError { FrameError::NoDerivatives(self.tree.name(frame).into()) }

    /// The change that a provider of this library gives for a frame.
    fn provided<L: FieldLevel<T>>(&self, provider: &'t dyn Provider, frame: Frame, date: &FieldEpoch<T>) -> Result<L, FrameError> {
        match provider.kind() {
            Kind::Plain => Err(self.unknown(frame)),
            Kind::Like(other) => self.step(other, date),
            Kind::Centered { parent, frame: from, way: Route::Origin } => L::given(&AtOrigin { parent, frame: from }, self, date),
            Kind::Centered { .. } => Err(self.unknown(frame)),
            Kind::Turned { parent, axes } => L::given(&TurnedLike { parent, axes }, self, date),
            Kind::Body(ephemeris, body) => self.body(ephemeris, body, frame, &FieldMoment::new(*date)),
            Kind::Barycenter(ephemeris, primary, secondary) => ephemeris.field_barycenter(primary, secondary, date).map(L::cut).ok_or_else(|| self.undefined(frame)),
            Kind::Interpolated(raw, like) => self.tabulated(provider, raw, frame, date, || Table::Interpolated(FieldInterpolating::like(&like.lock().unwrap_or_else(PoisonError::into_inner)))),
            Kind::Shifted(raw, like) => self.tabulated(provider, raw, frame, date, || Table::Shifted(FieldShifting::like(&like.lock().unwrap_or_else(PoisonError::into_inner)))),
        }
    }

    fn tabulated<L: FieldLevel<T>>(&self, provider: &'t dyn Provider, raw: &'t dyn Provider, frame: Frame, date: &FieldEpoch<T>, new: impl FnOnce() -> Table<T>) -> Result<L, FrameError> {
        let table = Rc::clone(self.tables.borrow_mut().entry(std::ptr::from_ref(provider).cast()).or_insert_with(|| Rc::new(RefCell::new(new()))));
        let mut error = None;
        let mut make = |t: Epoch| self.provided(raw, frame, &t.into()).unwrap_or_else(|e| { error = Some(e); FieldTransform::IDENTITY });
        let change = match &mut *table.borrow_mut() {
            Table::Interpolated(table) => table.at(date, &mut make).map(L::cut),
            Table::Shifted(table) => L::shifted(table, date, &mut make),
        };
        if let Some(error) = error {
            // what was kept is wrong
            self.tables.borrow_mut().remove(&std::ptr::from_ref(provider).cast());
            return Err(error);
        }
        change.ok_or_else(|| FrameError::NotInterpolated(self.tree.name(frame).into()))
    }
}
