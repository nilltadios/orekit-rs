//! Frames that change after they were made: other transforms, frames that are attached later, frozen ones, and memories between two frames.
use super::field::Kind;
use super::{Frame, FullTransform, Level, Provider, StaticTransform, Transform, Tree, Way};
use crate::ccsds::Motion;
use crate::errors::{Error, Orekit, Part};
use crate::frames::Chain;
use crate::time::Epoch;
use std::collections::BTreeMap;
use std::sync::{Mutex, PoisonError};

/// How a frame is to hang below another one: a [`FullTransform`] that stays the same, or [`Hanging::by`] a provider.
pub struct Hanging<'a>(pub(super) Way<'a>);

impl<'a> Hanging<'a> {
    pub fn by(provider: impl Provider + Send + Sync + 'a) -> Self { Self(Way::Given(Box::new(provider))) }
}

impl From<FullTransform> for Hanging<'_> { fn from(change: FullTransform) -> Self { Self(Way::Fixed(change)) } }

/// A frame that is not connected to GCRF yet, of the [`Tree`] that gave it out.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Orphan(u32);

pub(super) struct Waiting<'a> {
    name: String,
    children: Vec<Orphan>,
    /// Name of what it was attached to.
    parent: Option<String>,
    way: Option<(Way<'a>, bool)>,
    frame: Option<Frame>,
}

/// The counterparts of `UpdatableFrame` and `getFrozenFrame`.
impl<'a> Tree<'a> {
    /// Replaces the transform of a frame that hangs by a fixed one, so that at a date the change between two other frames, one of
    /// which must be below it or the frame itself, is the given one. A `change` equal to [`FullTransform::IDENTITY`] is taken for the constant of Orekit.
    pub fn update(&mut self, frame: Frame, from: Frame, to: Frame, change: FullTransform, date: Epoch) -> Result<(), Error> {
        let name = |f: Frame| Part::from(self.name(f));
        let (Some(parent), Way::Fixed(_)) = (self.parent(frame), &self.node(frame).way) else { return Err(Error::refused(format!("frame {} does not hang by a fixed transform", self.name(frame)))) };
        let within = |f| f == frame || self.is_below(f, frame);
        let (a, b, a_to_b) = match (within(from), within(to)) {
            (true, true) => return Err(Error::new(Orekit::FrameAncestorOfBothFrames, [frame, from, to].map(name))),
            (false, false) => return Err(Error::new(Orekit::FrameAncestorOfNeitherFrame, [frame, from, to].map(name))),
            (true, false) => (to, from, if change == FullTransform::IDENTITY { change } else { change.inverse() }),
            (false, true) => (from, to, change),
        };
        let parent_to_a: FullTransform = self.transform(parent, a, date);
        let change = parent_to_a.then(&a_to_b.then(&self.transform(b, frame, date)));
        self.nodes[frame.0 as usize].way = Way::Fixed(change);
        Ok(())
    }

    /// A frame that stays, with respect to `reference`, where `frame` is at a date. It is inertial if the reference is.
    pub fn frozen(&mut self, frame: Frame, reference: Frame, date: Epoch, name: impl Into<String>) -> Frame {
        let FullTransform { translation, turn, .. } = self.transform(reference, frame, date);
        self.fixed(reference, FullTransform { translation, turn: Motion::still(turn.rotation), ..FullTransform::IDENTITY }, name, self.is_inertial(reference))
    }
}

/// The counterpart of `OrphanFrame`.
impl<'a> Tree<'a> {
    /// A frame that hangs nowhere yet.
    pub fn orphan(&mut self, name: impl Into<String>) -> Orphan {
        self.orphans.push(Waiting { name: name.into(), children: Vec::new(), parent: None, way: None, frame: None });
        Orphan(self.orphans.len() as u32 - 1)
    }

    fn waiting(&mut self, orphan: Orphan) -> &mut Waiting<'a> { &mut self.orphans[orphan.0 as usize] }

    /// Hangs an orphan below another one. If that one is connected to GCRF, or will be, so is this one, with all below it.
    pub fn adopt(&mut self, parent: Orphan, child: Orphan, change: impl Into<Hanging<'a>>, inertial: bool) -> Result<(), Error> {
        let name = self.waiting(parent).name.clone();
        self.promise(child, name, change.into(), inertial)?;
        self.waiting(parent).children.push(child);
        if let Some(frame) = self.waiting(parent).frame { self.settle(child, frame); }
        Ok(())
    }

    /// Hangs an orphan, with all below it, below a frame of the tree.
    pub fn attach(&mut self, orphan: Orphan, parent: Frame, change: impl Into<Hanging<'a>>, inertial: bool) -> Result<(), Error> {
        self.promise(orphan, self.name(parent).into(), change.into(), inertial)?;
        self.settle(orphan, parent);
        Ok(())
    }

    fn promise(&mut self, orphan: Orphan, parent: String, change: Hanging<'a>, inertial: bool) -> Result<(), Error> {
        let waiting = self.waiting(orphan);
        if let Some(parent) = &waiting.parent { return Err(Error::new(Orekit::FrameAlreadyAttached, [waiting.name.clone().into(), parent.clone().into()])); }
        (waiting.parent, waiting.way) = (Some(parent), Some((change.0, inertial)));
        Ok(())
    }

    fn settle(&mut self, orphan: Orphan, parent: Frame) {
        let waiting = self.waiting(orphan);
        let Some((way, inertial)) = waiting.way.take() else { return };
        let (name, children) = (waiting.name.clone(), waiting.children.clone());
        let frame = self.add(parent, way, name, inertial);
        self.waiting(orphan).frame = Some(frame);
        for child in children { self.settle(child, frame); }
    }

    /// The orphans that hang directly below this one.
    pub fn children(&self, orphan: Orphan) -> &[Orphan] { &self.orphans[orphan.0 as usize].children }

    /// The frame that an orphan became, once it is connected to GCRF.
    pub fn frame_of(&self, orphan: Orphan) -> Result<Frame, Error> {
        let waiting = &self.orphans[orphan.0 as usize];
        waiting.frame.ok_or_else(|| Error::new(Orekit::FrameNotAttached, [waiting.name.clone().into()]))
    }
}

/// Changes to one other frame, kept by their dates.
pub(super) struct Peer { to: Frame, kept: Mutex<Kept> }

/// The changes of each kind.
pub struct Kept { pub(super) full: Latest<FullTransform>, pub(super) kinematic: Latest<Transform>, pub(super) fixed: Latest<StaticTransform> }

/// The changes at the dates that were asked for last.
pub struct Latest<T, D = Epoch> { most: usize, asked: u64, changes: BTreeMap<D, (u64, T)>, order: BTreeMap<u64, D> }

impl<T: Copy, D: Ord + Clone> Latest<T, D> {
    pub(super) fn new(most: usize) -> Self { Self { most, asked: 0, changes: BTreeMap::new(), order: BTreeMap::new() } }

    pub(super) fn get(&mut self, date: &D) -> Option<T> {
        let (asked, change) = self.changes.get_mut(date)?;
        self.order.remove(asked);
        self.asked += 1;
        *asked = self.asked;
        self.order.insert(self.asked, date.clone());
        Some(*change)
    }

    pub(super) fn put(&mut self, date: D, change: T) {
        if self.get(&date).is_some() { return; }
        self.asked += 1;
        self.changes.insert(date.clone(), (self.asked, change));
        self.order.insert(self.asked, date);
        while self.changes.len() > self.most { if let Some((_, oldest)) = self.order.pop_first() { self.changes.remove(&oldest); } }
    }
}

/// The counterpart of `setPeerCaching`.
impl Tree<'_> {
    /// Keeps the changes from a frame to one other, its peer, for the dates that were asked for last, up to `most` of each kind. `None` ends this.
    ///
    /// As in Orekit this changes results: those with less detail are then cut from full steps, which can round differently, and those that are kept stay
    /// the same after [`Tree::update`], or if a provider would give others.
    pub fn set_peer(&mut self, frame: Frame, peer: Option<(Frame, usize)>) {
        self.nodes[frame.0 as usize].peer = peer.map(|(to, most)| Box::new(Peer { to, kept: Mutex::new(Kept { full: Latest::new(most), kinematic: Latest::new(most), fixed: Latest::new(most) }) }));
    }

    /// Whether a change of frame can depend on the dates that were asked for before.
    pub(crate) fn remembers(&self) -> bool {
        self.nodes.iter().any(|n| n.peer.is_some() || matches!(&n.way, Way::Given(p) if matches!(p.kind(), Kind::Interpolated(..) | Kind::Shifted(..))))
    }

    pub fn peer(&self, frame: Frame) -> Option<Frame> { self.node(frame).peer.as_ref().map(|p| p.to) }

    /// For how many dates the changes from one frame to another are kept, if they are.
    pub(super) fn kept_to(&self, from: Frame, to: Frame) -> Option<usize> {
        let peer = self.node(from).peer.as_ref().filter(|p| p.to == to)?;
        Some(peer.kept.lock().unwrap_or_else(PoisonError::into_inner).full.most)
    }

    /// The change to the peer, if `to` is the one of `from`.
    pub(super) fn to_peer<T: Level>(&self, from: Frame, to: Frame, date: Epoch) -> Option<T> {
        let peer = self.node(from).peer.as_ref().filter(|p| p.to == to)?;
        let kept = || peer.kept.lock().unwrap_or_else(PoisonError::into_inner);
        let known = T::latest(&mut kept()).get(&date);
        Some(known.unwrap_or_else(|| {
            // without the lock, because a provider may ask for the same frames
            let at = self.at::<FullTransform>(from, to, date);
            let change = self.compose(from, to, date, |frame| T::from(self.step_at(frame, &at))).0;
            T::latest(&mut kept()).put(date, change);
            change
        }))
    }
}
