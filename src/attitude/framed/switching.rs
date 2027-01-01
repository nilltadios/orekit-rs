//! Laws that follow each other when something happens, asked in any frame (`AttitudesSequence`, `AttitudesSwitcher`).
use super::{Framed, Moving, Motion, Sky};
use crate::attitude::table::between;
use crate::attitude::Dated;
use crate::frames::{Frame, Mover, Path};
use crate::time::{Epoch, Timeline};
use std::sync::Arc;

/// Laws of which one holds at each date, with transitions between them. Whoever finds the events tells them to [`Switching::change`] and [`Switching::turn`], in the order in which
/// a propagation meets them.
#[derive(Clone)]
pub struct Switching { laws: Vec<Framed>, pub(super) forward: bool, line: Timeline<Phase> }

/// What holds between two dates.
#[derive(Clone)]
pub(super) enum Phase { Law(usize), Slew(Arc<Slew>) }

/// A transition that has begun.
pub(super) struct Slew {
    pub(super) laws: [usize; 2],
    /// The attitude at the event, in the frame of the state then.
    pub(super) frame: Frame, pub(super) anchor: Dated,
    /// The date on the other side, and the attitude there if it is seen from another path.
    pub(super) date: Epoch, pub(super) seen: Option<Motion>,
    range: [Epoch; 2],
    /// Whether the event is at its beginning, since the propagation went forward.
    pub(super) forward: bool,
    pub(super) blend: Blending,
}

/// How long it takes from one law to the next (s), and the attitudes on the way. `path` is where the law on the other side is seen from, once, at the event
/// (`withPVCoordinatesProvider`); without it that is the satellite each time.
#[derive(Clone)]
pub struct Transition { pub duration: f64, pub blend: Blending, pub path: Option<Arc<Mover<dyn Path + Send + Sync>>> }

/// The attitudes on the way from one law to the next.
#[derive(Clone)]
pub enum Blending {
    /// Interpolation in the frame asked for that matches the rotations at both ends (1), the rates too (2), or the accelerations too (3): `TanyginTransitionModel`.
    Conditions(usize),
    /// Something of the user (`AbstractFixedDurationTransitionModel.interpolate`).
    Own(Blender),
}

/// Makes the attitude at a date in the last frame, given those at both ends in the first one; see [`Sky::turned`].
pub type Blender = Arc<dyn Fn(&Sky<'_>, &Moving<'_>, [Dated; 2], Frame, Epoch, Frame) -> Option<Motion> + Send + Sync>;

/// What happens to a satellite: when, the frame of its state, its attitude there with the date for which it counts, and the accuracy of the date (s).
#[derive(Clone, Copy)]
pub struct Event { pub date: Epoch, pub frame: Frame, pub attitude: Dated, pub threshold: f64 }

impl Switching {
    /// Laws of which the one with the number `first` holds until something happens, in a propagation forward or backward. `None` if there is no such law.
    pub fn new(laws: Vec<Framed>, first: usize, forward: bool) -> Option<Self> { (first < laws.len()).then(|| Self { laws, forward, line: Timeline::always(Phase::Law(first)) }) }

    pub fn laws(&self) -> &[Framed] { &self.laws }

    pub(super) fn phase(&self, date: Epoch) -> &Phase { let spans = self.line.spans(); &spans[spans.iter().rposition(|s| s.0 <= date).unwrap_or(0)].1 }

    /// Before another propagation from a date: forgets what would change after that, or before it if this goes backward. A transition there stays whole. With a `margin` (s) all stays up to so much further on
    /// (`AttitudesSwitcher`).
    pub(super) fn go(&mut self, start: Epoch, forward: bool, margin: Option<f64>) {
        self.forward = forward;
        let spans = self.line.spans();
        if spans.len() == 1 { return; }
        let here = spans.iter().rposition(|s| s.0 <= start).unwrap_or(0);
        let limit = match (margin, forward) {
            (Some(margin), _) => start.shifted(if forward { margin } else { -margin }),
            (None, true) => if let Phase::Slew(slew) = &spans[here].1 { slew.range[1] } else { start },
            (None, false) => {
                let k = if here > 0 && spans[here].0 == start && matches!(spans[here].1, Phase::Law(_)) { here - 1 } else { here };
                if k > 0 && matches!(spans[k].1, Phase::Slew(_)) { spans[k - 1].0 } else { start }
            }
        };
        self.line = if forward { self.line.range(Epoch::PAST_INFINITY, limit) } else { self.line.range(limit, Epoch::FUTURE_INFINITY) };
    }

    /// The law that follows at an event at which `past` gives way to `future`, if the first of them in the direction of the propagation holds then.
    fn next(&self, date: Epoch, past: usize, future: usize) -> Option<usize> {
        let (now, next) = if self.forward { (past, future) } else { (future, past) };
        (matches!(self.phase(date), Phase::Law(k) if *k == now) && next < self.laws.len()).then_some(next)
    }

    fn put(&mut self, date: Epoch, phase: Phase) { if self.forward { self.line.after(date, phase, false); } else { self.line.before(date, phase, false); } }

    /// One law replaces another at once. Whether it did: the other one must hold.
    pub fn change(&mut self, date: Epoch, past: usize, future: usize) -> bool {
        let next = self.next(date, past, future);
        if let Some(next) = next { self.put(date, Phase::Law(next)); }
        next.is_some()
    }

    /// Lets a transition from one law to another begin at an event or, backward, end there. Whether it does: the law on this side must hold. `None` where Orekit fails: there may be no
    /// attitude on the other side, or the transition is shorter than the accuracy of the event. The satellite is the one that goes on from the state at the event.
    pub fn turn(&mut self, sky: &Sky<'_>, satellite: &Moving<'_>, event: &Event, past: usize, future: usize, transition: &Transition) -> Option<bool> {
        let Transition { duration, blend, path } = transition;
        let usable = *duration > 0.0 && duration.is_finite() && !matches!(blend, Blending::Conditions(n) if !(1..=3).contains(n));
        if !usable { return None; }
        let Some(next) = self.next(event.date, past, future) else { return Some(false) };
        if past == future { return Some(self.change(event.date, past, future)); }
        let date = event.date.shifted(if self.forward { *duration } else { -duration });
        let there = self.laws[next].motion(sky, path.as_deref().map_or(satellite, |path| path), date, event.frame)?;
        let range = if self.forward { [event.attitude.0, date] } else { [date, event.attitude.0] };
        if range[1].since(range[0]) < event.threshold { return None; }
        let slew = Slew { laws: [past, future], frame: event.frame, anchor: event.attitude, date, seen: path.is_some().then_some(there), range, forward: self.forward, blend: blend.clone() };
        self.put(event.date, Phase::Slew(Arc::new(slew)));
        self.put(date, Phase::Law(next));
        Some(true)
    }

    /// The law that decides at a date, if it is one.
    pub(super) fn law(&self, date: Epoch) -> Result<&Framed, &Slew> {
        Ok(&self.laws[match self.phase(date) {
            Phase::Law(k) => *k,
            Phase::Slew(s) if date < s.range[0] => s.laws[0],
            Phase::Slew(s) if date > s.range[1] => s.laws[1],
            Phase::Slew(s) => return Err(s),
        }])
    }

    pub(super) fn date(&self, date: Epoch) -> Epoch { self.law(date).map_or(date, |law| law.date(date)) }

    pub(super) fn motion(&self, sky: &Sky<'_>, satellite: &Moving<'_>, date: Epoch, to: Frame) -> Option<Motion> {
        let slew = match self.law(date) { Ok(law) => return law.motion(sky, satellite, date, to), Err(slew) => slew };
        let other = &self.laws[slew.laws[usize::from(slew.forward)]];
        let there = match slew.seen { Some(motion) => motion, None => other.motion(sky, satellite, slew.date, slew.frame)? };
        let there = (other.date(slew.date), there);
        let ends = if slew.forward { [slew.anchor, there] } else { [there, slew.anchor] };
        match &slew.blend {
            Blending::Own(blend) => blend(sky, satellite, ends, slew.frame, date, to),
            Blending::Conditions(n) => {
                let [(d0, a0), (d1, a1)] = ends;
                between(&[(d0, sky.turned(a0, slew.frame, to, d0)?), (d1, sky.turned(a1, slew.frame, to, d1)?)], *n, date)
            }
        }
    }

    /// The rotation alone; in a transition Orekit takes that of the whole attitude, also where rounding puts the date just outside, so that one of the laws decides.
    pub(super) fn rotation(&self, sky: &Sky<'_>, satellite: &Moving<'_>, date: Epoch, to: Frame) -> Option<crate::math::Rotation> {
        match self.phase(date) { Phase::Law(k) => self.laws[*k].rotation(sky, satellite, date, to), Phase::Slew(_) => Some(self.motion(sky, satellite, date, to)?.rotation) }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn laws_that_do_not_exist_and_when_others_hold() {
        let law = || Framed::Along(crate::frames::Tree::GCRF);
        assert!(Switching::new(vec![law()], 0, true).is_some() && Switching::new(vec![law()], 1, true).is_none());
        let mut one = Switching::new(vec![law()], 0, true).unwrap();
        assert!(!one.change(Epoch::J2000, 0, 1));
        let mut two = Switching::new(vec![law(), law()], 0, true).unwrap();
        assert!(two.change(Epoch::J2000, 0, 1));
        let holds = |date: Epoch| matches!(two.phase(date), Phase::Law(0));
        assert_eq!([Epoch::J2000.shifted(-1.0), Epoch::J2000, Epoch::J2000.shifted(1.0)].map(holds), [true, false, false]);
    }
}
