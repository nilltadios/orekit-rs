//! Laws that follow each other on the way of a propagation with derivatives (`AttitudesSwitcher`, `AttitudesSequence` with `getFieldEventDetectors`).
use super::field::FieldSky;
use super::{Event, Framed, Sky, Switching, Transition};
use crate::coordinates::FieldRotation;
use crate::frames::{on_orbit, FieldTree, Frame, Mover};
use crate::math::scalar::Scalar;
use crate::errors::Error;
use crate::propagation::field::{Detector, FieldAttitude, FieldLaw, FieldState, PlainPath, Whereabouts};
use crate::propagation::Action;
use crate::time::{Dated, Epoch, FieldEpoch};
use std::cell::RefCell;

/// An event at which one law gives way to another.
pub struct Relay<'d, T: Scalar> {
    /// Makes what looks for it, for each propagation.
    pub detector: Box<dyn Fn() -> Detector<'d, T> + 'd>,
    /// The numbers of the laws before and after it in time.
    pub laws: [usize; 2],
    /// Whether it counts where the function increases, and where it decreases.
    pub increasing: bool, pub decreasing: bool,
    /// How one law goes over into the other (`AttitudesSequence`). Without it they change at once (`AttitudesSwitcher`).
    pub transition: Option<Transition>,
    /// What comes after an event with a transition, also after one that changes nothing. Without a transition the integration always starts anew.
    pub then: Action,
}

/// Some laws and the events between them. What it has found stays for the next propagation, as far as that starts later.
///
/// As in Orekit a transition ends at the event if the propagation goes backward. Without derivatives it always begins there (F493).
pub struct Following<'s, T: Scalar> { law: RefCell<Framed>, sky: FieldSky<'s, T>, plain: Sky<'s>, relays: Vec<Relay<'s, T>> }

impl<'s, T: Scalar> Following<'s, T> {
    /// The law with the number `first` holds until something happens. The laws are asked with `sky`, and where a transition begins with `plain`. `None` if there is no such law.
    pub fn new(laws: Vec<Framed>, first: usize, relays: Vec<Relay<'s, T>>, sky: FieldSky<'s, T>, plain: Sky<'s>) -> Option<Self> {
        let known = relays.iter().all(|r| r.laws.iter().all(|&k| k < laws.len()));
        Some(Self { law: RefCell::new(Framed::Switching(Switching::new(laws, first, true).filter(|_| known)?)), sky, plain, relays })
    }

    fn change<R>(&self, act: impl FnOnce(&mut Switching) -> R) -> R {
        let Framed::Switching(line) = &mut *self.law.borrow_mut() else { unreachable!("made so") };
        act(line)
    }
}

impl<T: Scalar> FieldLaw<T> for Following<'_, T> {
    fn attitude(&self, tree: &FieldTree<'_, T>, path: &dyn Whereabouts<T>, at: &FieldEpoch<T>, frame: Frame) -> Result<FieldAttitude<T>, Error> { self.law.borrow().field_attitude(tree, &self.sky, path, at, frame) }
    fn rotation(&self, tree: &FieldTree<'_, T>, path: &dyn Whereabouts<T>, at: &FieldEpoch<T>, frame: Frame) -> Result<FieldRotation<T>, Error> { self.law.borrow().field_rotation(tree, &self.sky, path, at, frame) }

    fn switches(&self) -> Vec<Detector<'_, T>> { self.relays.iter().map(|r| (r.detector)()).collect() }

    /// `SwitchEventFunction` of an `AttitudesSequence` says that it depends on more than the main variables.
    fn sees_all(&self, which: usize) -> bool { self.relays[which].transition.is_some() }

    fn begin(&self, start: &FieldState<T>, target: &FieldEpoch<T>) {
        let (start, forward) = (start.at().date, target.date.since(start.at().date) >= 0.0);
        for relay in &self.relays { self.change(|line| line.go(start, forward, relay.transition.is_none().then(|| (relay.detector)().threshold.value()))); }
    }

    fn switched(&self, tree: &FieldTree<'_, T>, which: usize, state: &FieldState<T>, increasing: bool) -> Result<Action, Error> {
        let relay = &self.relays[which];
        let [past, future] = relay.laws;
        let counts = if increasing { relay.increasing } else { relay.decreasing };
        let Some(transition) = &relay.transition else {
            if counts { self.change(|line| line.change(state.at().date, past, future)); }
            return Ok(Action::ResetDerivatives);
        };
        if counts {
            let state = state.plain(tree.plain())?;
            let event = Event { date: state.date, frame: state.frame, attitude: state.attitude, threshold: (relay.detector)().threshold.value() };
            let turn = |satellite: &super::Moving<'_>| self.change(|line| line.turn(&self.plain, satellite, &event, past, future, transition));
            match state.path {
                PlainPath::Orbit(orbit) => turn(&on_orbit(state.frame, orbit, state.date)),
                PlainPath::Free([p, v, a]) => {
                    let coasting = move |date: Epoch| { let dt = date.since(state.date); [crate::math::Vector3::combine([1.0, dt, 0.5 * dt * dt], [p, v, a]), crate::math::Vector3::combine([1.0, dt], [v, a]), a] };
                    turn(&Mover { frame: state.frame, path: coasting })
                }
            }.ok_or_else(|| Error::told("no attitude to turn to"))?;
        }
        Ok(relay.then)
    }
}
