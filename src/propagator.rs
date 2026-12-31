//! One interface for all propagators: the counterpart of Orekit's `Propagator`, `AbstractPropagator` and the classes that carry them out. The reasons for its form
//! are in `docs/PORTING.md`.
//!
//! Every propagator has an initial state, a frame and an attitude law, and goes to a date or from one date to another, also backward. What it gives is the whole
//! [`State`]. For positions of many satellites at many dates by formula, the functions of [`crate::analytical`], [`crate::tle`] and [`crate::gnss`] are faster.
//!
//! ```
//! use orekit_rs::attitude::Law;
//! use orekit_rs::frames::{Conventions, Earth, EarthFrame, Eop, Tree};
//! use orekit_rs::math::Rotation;
//! use orekit_rs::orbits::{Anomaly, Orbit};
//! use orekit_rs::propagation::Variables;
//! use orekit_rs::propagator::{Analytical, Error, Propagator, World};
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
pub use joined::{Adapted, Effect, Joined};
pub use kept::{Kept, Limited, Listed};
pub use matrices::{By, Column, Harvester, Wanted};
pub use mean::Averaging;
pub use provided::{Computed, Provided, Provider};
pub use state::{Numbers, Path, State};
pub(crate) use steps::Once;
pub use steps::{Each, Every, FixedStepHandler, Handlers, Recorder, Step, StepHandler, Ticket};
pub use together::{propagate_together, EveryTogether, FixedGroupHandler, GroupHandler, Member, Numbering};

use crate::analytical::Rejected;
use crate::attitude::Law;
use crate::bodies::Ephemeris;
use crate::frames::{Earth, Frame, FrameError, Tree};
use crate::math::Vector3;
use crate::propagation::Failure;
use crate::time::Epoch;
use std::fmt;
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
    /// The initial state, if it has one.
    fn initial(&self) -> Option<State>;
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
    fn integrate(&mut self, _new: Arc<dyn Equations + 'a>) -> Result<(), Error> { Err(Error::Equations) }
    /// What it integrates beside the motion, in the order in which that came: the names, and how many numbers each has.
    fn integrated(&self) -> Vec<(&str, usize)> { Vec::new() }
    /// Computes matrices from now on, which states have under their names, and gives what reads them there. Asked again it computes others beside the former ones, as Orekit does.
    fn matrices(&mut self, _wanted: Wanted) -> Result<Box<dyn Harvester + 'a>, Error> { Err(Error::Matrices) }
    /// Goes from one date to another, forward or backward, with company, and gives the state at the end.
    fn run(&mut self, start: Epoch, target: Epoch, along: Along) -> Result<State, Error>;
    /// Changes the motion from the date of a state on, or before it, up to the next change, as an event does; the initial state and the start stay. Only propagators by formula can do that.
    fn reset_from(&mut self, _state: &State, _forward: bool) -> Result<(), Error> { Err(Error::Fixed) }
    /// The motion between the ends of the last propagation, to be asked later; `None` if it cannot be had. It has a copy of all it needs, while Orekit's stays tied to the propagator.
    fn ephemeris(&self) -> Option<Box<dyn Bounded<'a> + 'a>>;

    /// How the numbers that it integrates and their rates come from one of its states, as Orekit finds them for a shorter step. None for the others.
    #[doc(hidden)]
    fn numbering(&mut self) -> Option<Numbering<'a>> { None }

    /// Goes on to a date.
    fn propagate(&mut self, target: Epoch) -> Result<State, Error> { self.go(target, Along::default()) }
    /// Goes on to a date with company.
    fn go(&mut self, target: Epoch, along: Along) -> Result<State, Error> {
        let start = self.start().ok_or(Error::NoState)?;
        self.run(start, target, along)
    }
    /// Position in a frame at a date, to which it goes.
    fn position(&mut self, date: Epoch, frame: Frame) -> Result<Vector3, Error> { Ok(self.propagate(date)?.position_in(self.world().tree, frame)) }
    /// Position and velocity in a frame at a date, to which it goes.
    fn position_velocity(&mut self, date: Epoch, frame: Frame) -> Result<(Vector3, Vector3), Error> {
        let there = self.propagate(date)?;
        // Orekit asks for the acceleration too
        there.motion().ok_or(Error::Model(date))?;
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

/// Why there is no state.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum Error {
    /// It has not been told where to begin.
    NoState,
    /// Nothing starts at an infinite date.
    Infinite,
    /// The model cannot take this state.
    Rejected(Rejected),
    /// This motion cannot be changed.
    Fixed,
    /// The model gives no state at this date.
    Model(Epoch),
    /// A date outside of what is stored.
    Outside(Epoch),
    /// There is no attitude at this date, or the law needs an ephemeris that is not there.
    Attitude(Epoch),
    /// A state in another frame than that of the propagator, which has this name.
    OtherFrame(String),
    Frame(FrameError),
    /// The wrong kind of path: an orbit where there is no central body, or none where there is one.
    Path,
    /// Something else is computed under this name.
    Name(String),
    /// A propagator that integrates cannot change its states on the way.
    Change,
    /// Only a propagator that integrates can integrate more numbers.
    Equations,
    /// This propagator has no matrices.
    Matrices,
    /// The state lacks some of the numbers with this name, or their equations gave too few or too many rates.
    Numbers(String),
    /// More numbers beside the motion than the 240 that there is room for.
    TooMany(usize),
    /// The integration did not come to its end.
    Integration(Failure),
    /// A mass that is not above zero.
    Mass(f64),
    /// These detectors cannot look at the states of this propagator, for this reason.
    Detector(&'static str),
    /// An event could not be found near this date, or a detector had no value there.
    Event(Epoch),
    /// Events have changed the state too often. Orekit would never end.
    Endless(Epoch),
    /// What a handler said.
    Handler(String),
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NoState => write!(f, "initial state not specified for orbit propagation"),
            Self::Infinite => write!(f, "cannot start the propagation from an infinitely far date"),
            Self::Rejected(why) => write!(f, "the model cannot take this state: {why:?}"),
            Self::Fixed => write!(f, "reset state not allowed"),
            Self::Model(date) => write!(f, "no state at {date:?}"),
            Self::Outside(date) => write!(f, "nothing is stored for {date:?}"),
            Self::Attitude(date) => write!(f, "no attitude at {date:?}"),
            Self::OtherFrame(name) => write!(f, "the state is not in the frame {name} of the propagator"),
            Self::Frame(why) => why.fmt(f),
            Self::Path => write!(f, "an orbit is needed where there is a central body, and none where there is none"),
            Self::Name(name) => write!(f, "name \"{name}\" is already used for an additional state"),
            Self::Change => write!(f, "the states of an integration cannot be changed on the way"),
            Self::Equations => write!(f, "only a propagator that integrates can integrate more numbers"),
            Self::Matrices => write!(f, "this propagator has no state transition matrices"),
            Self::Numbers(name) => write!(f, "wrong count of the numbers \"{name}\" or of their rates"),
            Self::TooMany(count) => write!(f, "{count} numbers beside the motion are too many"),
            Self::Integration(why) => write!(f, "the integration failed: {why:?}"),
            Self::Mass(mass) => write!(f, "the mass of the spacecraft is not positive: {mass} kg"),
            Self::Detector(why) => f.write_str(why),
            Self::Event(date) => write!(f, "no event could be located near {date:?}"),
            Self::Endless(date) => write!(f, "events change the state again and again near {date:?}"),
            Self::Handler(why) => f.write_str(why),
        }
    }
}

impl std::error::Error for Error {}

impl From<Rejected> for Error { fn from(why: Rejected) -> Self { if why == Rejected::Fixed { Self::Fixed } else { Self::Rejected(why) } } }
impl From<Failure> for Error { fn from(why: Failure) -> Self { Self::Integration(why) } }
impl From<FrameError> for Error { fn from(why: FrameError) -> Self { Self::Frame(why) } }
