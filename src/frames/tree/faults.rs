//! Why there is no change between two frames, or no place of something. A change that is not defined has no numbers; only who needs the reason asks for it here, and then the way is gone again.
use super::{Frame, Mover, Path, Tree, Way};
use crate::bodies::Moment;
use crate::errors::Error;
use crate::time::Epoch;

impl Tree<'_> {
    /// The error for a change that [`Tree::transform`] could not give: that of the first frame on the way which has none.
    #[cold]
    pub fn fault(&self, from: Frame, to: Frame, date: Epoch) -> Error {
        let common = self.common(from, to);
        let up = |frame: Frame| std::iter::successors(Some(frame), |f| self.parent(*f)).take_while(move |f| *f != common);
        up(from).chain(up(to)).find_map(|frame| self.fault_of(frame, date))
            .unwrap_or_else(|| Error::refused(format!("what was given for the frames from {} to {} has no change at this date", self.name(from), self.name(to))))
    }

    /// The error for the change from the frame above, if there is none.
    #[cold]
    pub(super) fn fault_of(&self, frame: Frame, date: Epoch) -> Option<Error> {
        match &self.node(frame).way {
            Way::Fixed(_) | Way::Earth(..) | Way::Teme => None,
            Way::Body(ephemeris, body) => ephemeris.fault_of(*body, Moment::new(date)),
            Way::Given(provider) => provider.fault(self, date),
        }
    }
}

impl<P: Path + ?Sized> Mover<P> {
    /// The error where something has no place in a frame.
    #[cold]
    pub(crate) fn fault(&self, tree: &Tree<'_>, to: Frame, date: Epoch) -> Error {
        if let Some(why) = self.path.fault(date) { return why; }
        if self.path.position(date).x.is_nan() { return Error::refused("what was given for something that moves has no place at this date"); }
        tree.fault(self.frame, to, date)
    }

    /// The same, if there is an error.
    #[cold]
    pub(super) fn fault_in(&self, tree: &Tree<'_>, to: Frame, date: Epoch) -> Option<Error> {
        self.state(tree, to, date)[0].x.is_nan().then(|| self.fault(tree, to, date))
    }
}
