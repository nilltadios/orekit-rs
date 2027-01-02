//! Chains of frames that ask each other: one follows an orbit that is given in another, which turns as a third one, and so on. Each of them asks the next before it knows its own change, and
//! that takes some kilobytes of stack.
use super::field::Kind;
use super::{Frame, FrameError, Provider, Tree, Way};
use std::cell::Cell;
use std::thread::{scope, Builder};

/// As many frames as may ask each other on any thread. In 1 MB of stack, the least that Java and Rust usually give, there is room for 250, but only for some 60 within the largest propagations.
pub(super) const USUAL: u32 = 50;
/// More stack than one more frame takes, also without optimization, and than all else that is done there.
const EACH: usize = 48 << 10;
const REST: usize = 2 << 20;

thread_local! { static ROOM: Cell<u32> = const { Cell::new(USUAL) } }

/// The frames that a change of frame asks for; none if it may be any.
fn asked(provider: &dyn Provider) -> Option<Vec<Frame>> {
    match provider.kind() {
        Kind::Plain => provider.is_alone().then(Vec::new),
        Kind::Like(frame) => Some(vec![frame]),
        Kind::Interpolated(raw, _) | Kind::Shifted(raw, _) => asked(raw),
        Kind::Centered { parent, frame, .. } | Kind::Local { parent, frame, .. } => Some(vec![parent, frame]),
        Kind::Turned { parent, axes } => Some(vec![parent, axes]),
        Kind::Standing(..) | Kind::Body(..) | Kind::Barycenter(..) => Some(Vec::new()),
    }
}

impl Tree<'_> {
    /// How many frames ask each other for a change, at most.
    pub(super) fn chain_of(&self, way: &Way<'_>) -> u32 {
        let Way::Given(provider) = way else { return 0 };
        1 + asked(&**provider).map_or(self.longest, |frames| frames.iter().map(|&f| self.node(f).reach).max().unwrap_or(0))
    }

    /// Does something that asks for the change to a frame, on a thread of its own if the chain of frames is too long for this one. None if there cannot be a thread with as much stack.
    #[inline]
    pub(super) fn with_room<R: Send>(&self, frame: Frame, work: impl FnOnce() -> R + Send) -> Option<R> {
        let chain = self.node(frame).chain;
        if chain <= USUAL { Some(work()) } else { far(chain, work) }
    }

    /// Whether frames ask each other for the change to one of them in a longer chain than dates with derivatives can have, for which there are no other threads.
    pub(super) fn is_too_long(&self, frame: Frame, most: u32) -> Option<FrameError> {
        let chain = self.node(frame).chain;
        (chain > most).then(|| FrameError::LongChain { frame: self.name(frame).into(), frames: chain as usize, most: most as usize })
    }
}

#[cold]
#[inline(never)]
fn far<R: Send>(chain: u32, work: impl FnOnce() -> R + Send) -> Option<R> {
    if chain <= ROOM.get() { return Some(work()); }
    let size = (chain as usize).checked_mul(EACH)?.checked_add(REST)?;
    scope(|s| {
        let thread = Builder::new().stack_size(size).spawn_scoped(s, move || { ROOM.set(chain); work() }).ok()?;
        Some(thread.join().unwrap_or_else(|e| std::panic::resume_unwind(e)))
    })
}
