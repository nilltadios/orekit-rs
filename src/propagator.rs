//! One interface for all propagators: the counterpart of Orekit's `Propagator`, `AbstractPropagator` and the classes that carry them out. The reasons for its form
//! are in `docs/PORTING.md`.
//!
//! Every propagator has an initial state, a frame and an attitude law, and goes to a date or from one date to another, also backward. What it gives is the whole
//! [`State`]. For positions of many satellites at many dates by formula, the functions of [`crate::analytical`], [`crate::tle`] and [`crate::gnss`] are faster.
//!
//! ```
//! use orekit_rs::attitude::Law;
//! use orekit_rs::errors::Error;
//! use orekit_rs::frames::{Conventions, Earth, EarthFrame, Eop, Tree};
//! use orekit_rs::math::Rotation;
//! use orekit_rs::orbits::{Anomaly, Orbit};
//! use orekit_rs::propagation::Variables;
//! use orekit_rs::propagator::{Analytical, Propagator, World};
//! use orekit_rs::time::{Epoch, Utc};
//!
//! /// Works with every propagator.
//! fn rises(satellite: &mut dyn Propagator, date: Epoch) -> Result<bool, Error> { Ok(satellite.propagate(date)?.velocity().z > 0.0) }
//!
//! # fn main() -> Result<(), Box<dyn std::error::Error>> {
//! let utc = Utc::parse_tai_utc_dat(" 1972 JAN  1 =JD 2441317.5  TAI-UTC=  10.0       S + (MJD - 41317.) X 0.0      S\n")?;
//! let earth = Earth { utc: utc.clone(), eop: Eop::uncorrected(Conventions::Iers2010) };
//! let mut tree = Tree::new(&utc);
//! let ground = tree.earth(&earth, EarthFrame::Itrf);
//! let world = World { tree: &tree, ground, earth: &earth, ephemeris: None };
//! let orbit = Orbit::new(Variables::Keplerian(Anomaly::Mean), [7.0e6, 0.01, 1.7, 0.0, 0.0, 0.0], 3.986004415e14).unwrap();
//! let mut satellite = Analytical::kepler(world, Tree::GCRF, Epoch::J2000, &orbit, orbit.mu, Law::Fixed(Rotation::IDENTITY), 1000.0)?;
//! assert!(rises(&mut satellite, Epoch::J2000.shifted(600.0))?);
//! // it goes on from there
//! assert_eq!(satellite.start(), Some(Epoch::J2000.shifted(600.0)));
//! # Ok(())
//! # }
//! ```
mod common;
mod equations;
mod events;
mod formula;
mod glonass;
mod impelled;
mod integrated;
mod joined;
mod kept;
mod matrices;
mod mean;
mod provided;
mod state;
mod steps;
mod together;
pub use equations::{Equations, Rates};
pub(crate) use common::placed;
#[cfg(test)]
mod tests;
pub use events::{Answer, Event, EventHandler, Events};
pub(crate) use events::Watch;
pub use common::Site;
pub use formula::{Adopted, Analytical, Fixed, Formula, Glonass, Point, Sbas};
pub use glonass::FromMessage;
pub use impelled::Impelled;
pub use integrated::{Arrived, Coasting, Dynamics, Integrated, Leg, Numerical};
pub(crate) use integrated::without_end;
pub use joined::{Adapted, Effect, Joined};
pub use kept::{Kept, Limited, Listed};
pub use matrices::{By, Column, Harvester, Wanted};
pub use mean::Averaging;
pub use provided::{Computed, Provided, Provider};
pub use state::{Numbers, Path, State};
pub(crate) use steps::Once;
pub use steps::{Each, Every, FixedStepHandler, Handlers, Recorder, Step, StepHandler, Ticket};
pub use together::{propagate_together, EveryTogether, FixedGroupHandler, GroupHandler, Member, Numbering};

use crate::analytical::flight::no_matrices;
use crate::attitude::Law;
use crate::bodies::Ephemeris;
use crate::errors::{Error, Orekit};
use crate::frames::{Earth, Frame, Tree};
use crate::math::Vector3;
use crate::time::Epoch;
use std::sync::Arc;

/// What propagators look at and share: the frames, which of them turns with the Earth, the Earth orientation of that one, and the bodies, which only some laws and forces need.
#[derive(Clone, Copy)]
pub struct World<'a> { pub tree: &'a Tree<'a>, pub ground: Frame, pub earth: &'a Earth, pub ephemeris: Option<&'a Ephemeris> }

/// What goes along with one propagation. All of it is lent for the time of the propagation.
#[derive(Default)]
pub struct Along<'c> {
    pub steps: Option<&'c mut (dyn StepHandler + 'c)>,
    pub events: Option<Events<'c>>,
    /// Whether [`Propagator::ephemeris`] is wanted afterwards: integrated propagators then keep all steps, the others can always give it.
    pub keep: bool,
}

/// A satellite that can be brought to any date. `'a` is how long its [`World`] lives.
pub trait Propagator<'a>: Send {
    fn world(&self) -> World<'a>;
    /// The frame of its states.
    fn frame(&self) -> Frame;
    fn law(&self) -> &Law;
    /// Another attitude law for what follows. The initial state stays as it is.
    fn set_law(&mut self, law: Law);
    /// The initial state. An error if it has none, where Orekit gives `null`, or if something in it cannot be computed.
    fn initial(&self) -> Result<State, Error>;
    /// Starts anew from another state.
    fn reset(&mut self, state: &State) -> Result<(), Error>;
    /// Where the next propagation starts if nothing else is said: the end of the last one.
    fn start(&self) -> Option<Epoch>;
    /// What it computes for each of its states, in the order in which that came.
    fn provided(&self) -> &[Provided<'a>];
    /// Computes something more for each state from now on, under a name that is not used yet. A propagator that integrates takes only numbers: a change of its states would also change what its forces
    /// see in Orekit, and here they do not look at whole states.
    fn provide(&mut self, new: Provided<'a>) -> Result<(), Error>;
    /// Computes what has this name no longer.
    fn withdraw(&mut self, name: &str);
    /// Integrates more numbers beside the motion from now on, under a name that is not used yet. Only propagators that integrate can do that, and as in Orekit they never stop.
    fn integrate(&mut self, _new: Arc<dyn Equations + 'a>) -> Result<(), Error> { Err(Error::refused("only a propagator that integrates can integrate more numbers")) }
    /// What it integrates beside the motion, in the order in which that came: the names, and how many numbers each has.
    fn integrated(&self) -> Vec<(&str, usize)> { Vec::new() }
    /// Computes matrices from now on, which states have under their names, and gives what reads them there. Asked again it computes others beside the former ones, as Orekit does.
    fn matrices(&mut self, _wanted: Wanted) -> Result<Box<dyn Harvester + 'a>, Error> { Err(no_matrices()) }
    /// Goes from one date to another, forward or backward, with company, and gives the state at the end.
    fn run(&mut self, start: Epoch, target: Epoch, along: Along) -> Result<State, Error>;
    /// Changes the motion from the date of a state on, or before it, up to the next change, as an event does; the initial state and the start stay. Only propagators by formula can do that.
    fn reset_from(&mut self, _state: &State, _forward: bool) -> Result<(), Error> { Err(Orekit::NonResetableState.into()) }
    /// The motion between the ends of the last propagation, to be asked later; `None` if it cannot be had. It has a copy of all it needs, while Orekit's stays tied to the propagator.
    fn ephemeris(&self) -> Result<Box<dyn Bounded<'a> + 'a>, Error>;

    /// How the numbers that it integrates and their rates come from one of its states, as Orekit finds them for a shorter step. None for the others.
    #[doc(hidden)]
    fn numbering(&mut self) -> Option<Numbering<'a>> { None }

    /// Goes on to a date.
    fn propagate(&mut self, target: Epoch) -> Result<State, Error> { self.go(target, Along::default()) }
    /// Goes on to a date with company.
    fn go(&mut self, target: Epoch, along: Along) -> Result<State, Error> {
        let start = self.start().ok_or_else(no_start)?;
        self.run(start, target, along)
    }
    /// Position in a frame at a date, to which it goes.
    fn position(&mut self, date: Epoch, frame: Frame) -> Result<Vector3, Error> { Ok(self.propagate(date)?.position_in(self.world().tree, frame)) }
    /// Position and velocity in a frame at a date, to which it goes.
    fn position_velocity(&mut self, date: Epoch, frame: Frame) -> Result<(Vector3, Vector3), Error> {
        let there = self.propagate(date)?;
        // Orekit asks for the acceleration too
        there.motion()?;
        Ok(there.position_velocity_in(self.world().tree, frame))
    }
}

/// A propagator that knows the motion only between two dates (`BoundedPropagator`).
pub trait Bounded<'a>: Propagator<'a> {
    /// The first and the last date.
    fn span(&self) -> [Epoch; 2];
    /// Another one of these.
    fn copy(&self) -> Box<dyn Bounded<'a> + 'a>;
}

/// Where a model gives no position.
#[cold]
pub(crate) fn nowhere(date: Epoch) -> Error { Error::refused(format!("there is no state with numbers at {date:?}")) }

/// For what a propagation leaves behind, before there was one.
#[cold]
pub(crate) fn no_way() -> Error { Error::unchecked("there was no propagation yet") }

/// Nothing says where to begin, which Orekit finds out without a message of its own.
#[cold]
pub(crate) fn no_start() -> Error { Error::unchecked("there is no initial state") }

/// Orekit goes on for ever where a propagator gives the state of another date than that which is asked for.
#[cold]
pub(crate) fn never_there(date: Epoch) -> Error { Error::endless(format!("there is only a state of another date for {date:?}")) }

/// Orekit has the numbers of a state under names, and fails without a message of its own where some are missing.
#[cold]
pub(crate) fn no_numbers(name: &str) -> Error { Error::unchecked(format!("wrong count of the numbers \"{name}\" or of their rates")) }

/// For numbers that a state does not have.
#[cold]
pub(crate) fn unknown_numbers(name: &str) -> Error { Error::new(Orekit::UnknownAdditionalData, [name.into()]) }

/// For a date too far before or after what a propagation has left behind.
#[cold]
pub(crate) fn out_of_range(date: Epoch, [first, last]: [Epoch; 2]) -> Error {
    let (message, gap) = if date < first { (Orekit::OutOfRangeEphemeridesDateBefore, first.since(date)) } else { (Orekit::OutOfRangeEphemeridesDateAfter, date.since(last)) };
    Error::new(message, [date.into(), first.into(), last.into(), gap.into()])
}
