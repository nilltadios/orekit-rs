//! A tree of frames that can grow: GCRF is the root, the frames of the Earth and of the bodies have their places below it as in Orekit, and
//! any other frame may hang below any of them.
//!
//! ```
//! # use orekit_rs::frames::{FullTransform, StaticTransform, Tree};
//! # use orekit_rs::math::Vector3;
//! # use orekit_rs::time::{Epoch, Utc};
//! # let utc = Utc::parse_tai_utc_dat(" 1972 JAN  1 =JD 2441317.5  TAI-UTC=  10.0       S + (MJD - 41317.) X 0.0      S\n").unwrap();
//! let mut tree = Tree::new(&utc);
//! let camera = tree.fixed(Tree::GCRF, FullTransform { translation: Vector3::PLUS_I, ..FullTransform::IDENTITY }, "camera", true);
//! let teme = tree.teme();
//! let change: StaticTransform = tree.transform(camera, teme, Epoch::J2000);
//! ```
//!
//! A change of frame is put together step by step along the way over the nearest common frame, in the order of Orekit, because
//! another order rounds differently. For the same reason the three kinds of changes, [`StaticTransform`], [`Transform`] and
//! [`FullTransform`], can differ in the last bits of what they share.
mod bodies;
mod chain;
mod change;
mod field;
mod field_states;
mod known;
mod moving;
mod states;
mod steps;
pub use change::{Hanging, Orphan};
pub use field::{FieldLevel, FieldProvider, FieldTree};
pub(crate) use moving::Track;
pub use moving::{on_elements, on_orbit, ElementsPath, Mover, OrbitPath, Path};
pub use steps::{Level, Provider};
use super::{between, Conventions, Earth, EarthFrame, Eop, FullTransform, Interpolating, Shifting, StaticTransform, Transform};
use crate::bodies::{BodyFrame, Ephemeris};
use crate::time::{Epoch, Utc};
use change::{Peer, Waiting};
use std::cell::Cell;
use std::fmt;
use steps::At;

/// A frame of the [`Tree`] that gave it out, and of no other.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Frame(u32);

/// Frames and how they hang together. It borrows the Earth orientation data and the ephemerides of its frames. Asking for transforms needs no
/// exclusive access, so that many threads can do it.
pub struct Tree<'a> {
    nodes: Vec<Node<'a>>,
    /// The Earth without corrections, for each edition of the conventions.
    bare: [Earth; 3],
    orphans: Vec<Waiting<'a>>,
    /// The longest chain of frames that ask each other.
    longest: u32,
}

struct Node<'a> {
    name: String,
    inertial: bool,
    parent: Option<Frame>,
    depth: usize,
    /// Whether the way down to it needs sidereal time.
    sidereal: bool,
    /// How many frames ask each other for the change to this one, and for that from GCRF.
    chain: u32,
    reach: u32,
    way: Way<'a>,
    peer: Option<Box<Peer>>,
}

/// How a frame hangs below its parent.
enum Way<'a> {
    Fixed(FullTransform),
    Earth(Data<'a>, EarthFrame),
    Teme,
    Body(&'a Ephemeris, BodyFrame),
    Given(Box<dyn Provider + Send + Sync + 'a>),
}

/// Earth orientation data of a frame.
#[derive(Clone, Copy)]
enum Data<'a> { Bare(Conventions), Given(&'a Earth) }

/// What cannot be done with frames, in the words of Orekit.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum FrameError {
    /// Name and depth of a frame, and how far up its ancestor was looked for.
    NoAncestor { frame: String, depth: usize, levels: usize },
    /// Names of an orphan and of what it was attached to before.
    AlreadyAttached(String, String),
    /// Name of an orphan without a way to GCRF.
    NotAttached(String),
    /// Names of the frame to update, and of the two others.
    AncestorOfBoth(String, [String; 2]),
    AncestorOfNeither(String, [String; 2]),
    /// Name of a frame that cannot be updated; Orekit has another class for those that can.
    NotFixed(String),
    /// Name of a frame in which no orbit may be given.
    NotInertial(String),
    /// Orekit makes no orbit of this kind from the position and velocity.
    NoOrbit,
    /// Name of a frame whose change is known at plain dates only.
    NoDerivatives(String),
    /// Name of a frame that is not defined at the date: beyond the ephemeris, or where the bodies do not span its axes.
    Undefined(String),
    /// Name of a frame between whose samples nothing can be interpolated.
    NotInterpolated(String),
    /// Name of a frame, how many frames ask each other for the change to it at a date with derivatives, and how many may, see [`FieldTree::allow_chains`]. Orekit goes on until its stack is full.
    LongChain { frame: String, frames: usize, most: usize },
}

impl fmt::Display for FrameError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NoAncestor { frame, depth, levels } => write!(f, "frame {frame} has depth {depth}, it cannot have an ancestor {levels} levels above"),
            Self::AlreadyAttached(frame, parent) => write!(f, "frame {frame} is already attached to frame {parent}"),
            Self::NotAttached(frame) => write!(f, "frame {frame} is not attached to the main frames tree"),
            Self::AncestorOfBoth(frame, [a, b]) => write!(f, "frame {frame} is an ancestor of both frames {a} and {b}"),
            Self::AncestorOfNeither(frame, [a, b]) => write!(f, "frame {frame} is an ancestor of neither frame {a} nor {b}"),
            Self::NotFixed(frame) => write!(f, "frame {frame} does not hang by a fixed transform"),
            Self::NotInertial(frame) => write!(f, "non pseudo-inertial frame \"{frame}\""),
            Self::NoOrbit => write!(f, "no orbit of this kind through the position and velocity"),
            Self::NoDerivatives(frame) => write!(f, "the change to frame {frame} is not known at dates with derivatives"),
            Self::Undefined(frame) => write!(f, "frame {frame} is not defined at this date"),
            Self::LongChain { frame, frames, most } => write!(f, "the change to frame {frame} goes through a chain of {frames} frames that ask each other, and no more than {most} are allowed"),
            Self::NotInterpolated(frame) => write!(f, "the change to frame {frame} cannot be interpolated"),
        }
    }
}

impl std::error::Error for FrameError {}

impl<'a> Tree<'a> {
    /// The root.
    pub const GCRF: Frame = Frame(0);

    /// A tree with nothing but GCRF. The leap seconds serve the frames without Earth orientation data.
    pub fn new(utc: &Utc) -> Self {
        let root = Node { name: "GCRF".into(), inertial: true, parent: None, depth: 0, sidereal: false, chain: 0, reach: 0, way: Way::Fixed(FullTransform::IDENTITY), peer: None };
        Self { nodes: vec![root], bare: Conventions::ALL.map(|c| Earth { utc: utc.clone(), eop: Eop::uncorrected(c) }), orphans: Vec::new(), longest: 0 }
    }

    /// The leap seconds that it knows.
    pub fn utc(&self) -> &Utc { &self.bare[0].utc }

    /// Hangs a frame below another one.
    pub fn hang(&mut self, parent: Frame, by: impl Into<Hanging<'a>>, name: impl Into<String>, inertial: bool) -> Frame {
        self.add(parent, by.into().0, name.into(), inertial)
    }

    /// Hangs a frame below another one by a change of frame that stays the same.
    pub fn fixed(&mut self, parent: Frame, change: FullTransform, name: impl Into<String>, inertial: bool) -> Frame {
        self.hang(parent, change, name, inertial)
    }

    /// Hangs a frame below another one by a change of frame that depends on the date: a closure from [`Epoch`] to [`FullTransform`], or
    /// something else that is a [`Provider`].
    pub fn moving(&mut self, parent: Frame, provider: impl Provider + Send + Sync + 'a, name: impl Into<String>, inertial: bool) -> Frame {
        self.hang(parent, Hanging::by(provider), name, inertial)
    }

    fn add(&mut self, parent: Frame, way: Way<'a>, name: String, inertial: bool) -> Frame {
        let above = self.node(parent);
        let sidereal = above.sidereal || matches!(way, Way::Earth(_, EarthFrame::Gtod) | Way::Teme);
        let chain = self.chain_of(&way);
        let node = Node { name, inertial, parent: Some(parent), depth: above.depth + 1, sidereal, chain, reach: chain.max(above.reach), way, peer: None };
        self.longest = self.longest.max(node.reach);
        self.nodes.push(node);
        Frame(self.nodes.len() as u32 - 1)
    }

    fn node(&self, frame: Frame) -> &Node<'a> { &self.nodes[frame.0 as usize] }

    /// Names need not differ.
    pub fn name(&self, frame: Frame) -> &str { &self.node(frame).name }
    /// Whether a frame counts as inertial, so that orbits may be given in it.
    pub fn is_inertial(&self, frame: Frame) -> bool { self.node(frame).inertial }
    /// The frame above, `None` for GCRF.
    pub fn parent(&self, frame: Frame) -> Option<Frame> { self.node(frame).parent }
    /// How many frames are above.
    pub fn depth(&self, frame: Frame) -> usize { self.node(frame).depth }

    /// The frame some levels above.
    pub fn ancestor(&self, frame: Frame, levels: usize) -> Result<Frame, FrameError> {
        let mut up = Some(frame);
        for _ in 0..levels.min(self.depth(frame) + 1) { up = up.and_then(|f| self.parent(f)); }
        up.ok_or_else(|| FrameError::NoAncestor { frame: self.name(frame).into(), depth: self.depth(frame), levels })
    }

    /// Whether a frame is below another one, at any depth.
    pub fn is_below(&self, frame: Frame, other: Frame) -> bool {
        let (depth, above) = (self.depth(frame), self.depth(other));
        depth > above && self.ancestor(frame, depth - above) == Ok(other)
    }

    /// The nearest frame that is above both, or one of them.
    pub fn common(&self, a: Frame, b: Frame) -> Frame {
        let mut common = a;
        while common != b && !self.is_below(b, common) { common = self.parent(common).unwrap_or(Self::GCRF); }
        common
    }

    /// The change from one frame to another, with as much detail as the wanted type has.
    pub fn transform<T: Level>(&self, from: Frame, to: Frame, date: Epoch) -> T {
        if let Some(change) = self.to_peer(from, to, date) { return change; }
        self.checked(from, to, date).0
    }

    /// The change without the help of a peer, and whether it is not defined.
    fn checked<T: Level>(&self, from: Frame, to: Frame, date: Epoch) -> (T, bool) {
        let at = self.at::<T>(from, to, date);
        self.compose(from, to, date, |frame| self.step_at(frame, &at))
    }

    fn at<T: Level>(&self, from: Frame, to: Frame, date: Epoch) -> At<'_> { At::new::<T>(date, self.node(from).sidereal || self.node(to).sidereal) }

    /// The change from the frame above to this one; none for GCRF.
    pub fn step<T: Level>(&self, frame: Frame, date: Epoch) -> T { self.step_at(frame, &At::new::<T>(date, self.node(frame).sidereal)) }

    /// The changes from the frames above at a date, for a way that starts and ends at two frames and may go on outside of the tree.
    pub(crate) fn steps<'t, T: Level>(&'t self, from: Frame, to: Frame, date: Epoch) -> impl Fn(Frame) -> T + 't where 'a: 't {
        let at = self.at::<T>(from, to, date);
        move |frame| self.step_at(frame, &at)
    }

    /// The same to a frame that is not in the tree, but hangs below one of it by this change.
    pub(crate) fn transform_below<T: Level>(&self, from: Frame, above: Frame, last: FullTransform, date: Epoch) -> T {
        let at = self.at::<T>(from, above, date);
        let parent = |f: Option<Frame>| f.map_or(Some(Some(above)), |f| self.parent(f).map(Some));
        between(Some(from), None, parent, |f| f.map_or_else(|| T::from(last), |f| self.step_at(f, &at)))
    }

    /// Puts any kind of changes together, given those from each frame above. Where one of them is not defined, Orekit throws an exception and does not look at the
    /// frames after it. Neither are they asked here, so that their tables of samples stay as they are, and none of the result is a number.
    /// It goes on after a formula of the user that gives none. Also says whether something was not defined.
    fn compose<T: Level>(&self, from: Frame, to: Frame, date: Epoch, step: impl Fn(Frame) -> T) -> (T, bool) {
        let undefined = Cell::new(false);
        let change = between(from, to, |f| self.parent(f), |f| {
            if undefined.get() { return T::UNDEFINED; }
            let change = step(f);
            if change.is_undefined() { undefined.set(!self.is_by_formula::<T>(f, date)); }
            change
        });
        (change, undefined.get())
    }
}

#[cfg(test)]
mod tests;
