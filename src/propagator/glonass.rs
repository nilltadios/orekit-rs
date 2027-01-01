//! Numerical propagation of a GLONASS satellite from its message (`GLONASSNumericalPropagator`).
use crate::errors::{Error, Orekit};
use super::integrated::{state, with_equations, Arrived, Dynamics, Integrated, Leg};
use super::kept::Kept;
use super::{Path, Propagator, State, World, nowhere};
use crate::attitude::{Law, Motion};
use crate::frames::Frame;
use crate::gnss::{glonass::{fixed, sent, Course, Settings, MU}, StateMessage};
use crate::math::{Rotation, Vector3};
use crate::orbits::Orbit;
use crate::propagation::{observed::{carry, Pace, Turned}, Variables};
use crate::time::Epoch;

/// The motion that the interface document of GLONASS describes. As in Orekit, what a propagation to a date gives has gone through the frame PZ-90.11 on the way, but not what a propagation from one date to
/// another gives, nor what handlers and the way kept show, nor the state from which it goes on.
pub struct FromMessage { message: StateMessage, settings: Settings, ground: Frame }

impl<'a> Integrated<'a, FromMessage> {
    /// With states in `frame`, which is inertial; `ground` is PZ-90.11. The satellite starts where the message says.
    pub fn glonass(world: World<'a>, frame: Frame, ground: Frame, message: StateMessage, settings: Settings, law: Law, mass: f64) -> Result<Self, Error> {
        let [x, y, z, vx, vy, vz] = sent(&message, &world.earth.utc);
        let orbit = orbit(message.date, Vector3::new(x, y, z), Vector3::new(vx, vy, vz), Vector3::ZERO)?;
        let mut new = Self::of(world, frame, FromMessage { message, settings, ground }, law);
        new.reset(&State::new(message.date, frame, Path::Orbit(orbit), Motion::still(Rotation::IDENTITY), mass))?;
        Ok(new)
    }
}

fn orbit(date: Epoch, p: Vector3, v: Vector3, a: Vector3) -> Result<Orbit, Error> { Orbit::from_motion(Variables::Cartesian, p, v, a, MU).ok().ok_or_else(|| nowhere(date)) }

impl<'a> Dynamics<'a> for FromMessage {
    fn accepts(&self, state: &State) -> Result<(), Error> { state.orbit().map(|_| ()).ok_or_else(|| Orekit::UndefinedOrbit.into()) }
    fn variables(&self) -> Option<Variables> { Some(Variables::Cartesian) }

    fn go(&mut self, leg: Leg<'_, 'a, '_>) -> Result<Arrived<'a>, Error> {
        let Leg { common, from, target, steps: handler, watch, keep, .. } = leg;
        let (start, end, about) = (from.date, target.since(from.date), Some((Variables::Cartesian, MU)));
        let show = |t: f64, y: &[f64; 7], slope: &[f64; 7], turned: Turned, beside: [&[f64]; 2]| state(common, about, start.shifted(t), y, slope, turned, beside);
        let course = Course::new(&self.message, &common.world.earth.utc, &self.settings, start, keep);
        let (done, course, landed) = with_equations(common, about, &from, false, |freight, _| carry(course, freight, &show, handler, watch, start, &from.row(), end, Pace::Even(self.settings.step.abs()), keep))?;
        let done = done?;
        let last = state(common, about, if done.t == end { target } else { start.shifted(done.t) }, &done.y, &done.slope, Turned::Whole, landed.x())?;
        Ok((last, course.recording.map(|r| Kept::new(start, done.t, target, about, r, None).with(landed))))
    }

    fn told(&self, world: World<'a>, state: State) -> Result<State, Error> {
        let (p, v) = (state.position(), state.velocity());
        let [x, y, z, vx, vy, vz] = fixed(&self.message, &world.earth.utc, state.date, &[p.x, p.y, p.z, v.x, v.y, v.z]);
        let [p, v, a] = world.tree.state(self.ground, state.frame, state.date, [Vector3::new(x, y, z), Vector3::new(vx, vy, vz), Vector3::ZERO]);
        Ok(State { path: Path::Orbit(orbit(state.date, p, v, a)?), mass_rate: 0.0, ..state })
    }
}
