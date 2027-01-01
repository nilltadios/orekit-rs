//! Propagators of satellites whose messages give a state or an almanac, with the settings that Orekit's builders have at first.
//! The usual law keeps the satellite aligned with the frame of the states; Orekit's keeps it aligned with EME2000, also when the states are in another frame.
use crate::errors::Error;
use crate::attitude::Law;
use crate::frames::Frame;
use crate::analytical::glonass::Almanac;
use crate::gnss::glonass::Settings;
use crate::gnss::StateMessage;
use crate::math::Rotation;
use crate::propagator::{Analytical, Fixed, FromMessage, Glonass, Integrated, Sbas, World};

/// `SBASPropagatorBuilder`. The Earth-fixed frame of the message is at first that of the world.
#[derive(Clone)]
pub struct SbasBuilder<'a> { pub world: World<'a>, pub message: StateMessage,
    /// The Earth-fixed frame.
    pub ground: Frame,
    /// The frame of the states, which Orekit takes for EME2000 if it is not told another one.
    pub frame: Frame, pub law: Law, pub mass: f64,
    /// Central attraction (m^3/s^2).
    pub mu: f64 }

impl<'a> SbasBuilder<'a> {
    /// For 1000 kg that do not turn in this frame, with the attraction of the interface document.
    pub fn new(world: World<'a>, frame: Frame, message: StateMessage) -> Self { Self { world, message, ground: world.ground, frame, law: Law::Fixed(Rotation::IDENTITY), mass: 1000.0, mu: 3.986005e14 } }
    pub fn build(&self) -> Result<Analytical<'a, Fixed<Sbas>>, Error> {
        let motion = Sbas { message: self.message, mu: self.mu };
        Ok(Analytical::of(self.world, self.frame, Fixed { motion, mass: self.mass, ground: self.ground }, self.law.clone())?)
    }
}

/// `GLONASSAnalyticalPropagatorBuilder`. The Earth-fixed frame of the almanac is at first that of the world.
#[derive(Clone)]
pub struct GlonassBuilder<'a> { pub world: World<'a>, pub almanac: Almanac,
    /// The Earth-fixed frame.
    pub ground: Frame,
    /// The frame of the states, which Orekit takes for EME2000 if it is not told another one.
    pub frame: Frame, pub law: Law, pub mass: f64 }

impl<'a> GlonassBuilder<'a> {
    /// For 1000 kg that do not turn in this frame.
    pub fn new(world: World<'a>, frame: Frame, almanac: Almanac) -> Self { Self { world, almanac, ground: world.ground, frame, law: Law::Fixed(Rotation::IDENTITY), mass: 1000.0 } }
    pub fn build(&self) -> Result<Analytical<'a, Fixed<Glonass>>, Error> { Ok(Analytical::of(self.world, self.frame, Fixed { motion: Glonass(self.almanac), mass: self.mass, ground: self.ground }, self.law.clone())?) }
}

/// `GLONASSNumericalPropagatorBuilder`.
#[derive(Clone)]
pub struct IntegratedGlonassBuilder<'a> { pub world: World<'a>, pub message: StateMessage,
    /// PZ-90.11.
    pub ground: Frame,
    pub settings: Settings,
    /// Whether the Moon and the Sun pull as the message says. If not, it is computed from where they are.
    pub accelerations: bool,
    /// The frame of the states, which Orekit takes for EME2000 if it is not told another one.
    pub frame: Frame, pub law: Law, pub mass: f64 }

impl<'a> IntegratedGlonassBuilder<'a> {
    /// For 1000 kg that do not turn in this frame.
    pub fn new(world: World<'a>, frame: Frame, ground: Frame, message: StateMessage, settings: Settings, accelerations: bool) -> Self {
        Self { world, message, ground, settings, accelerations, frame, law: Law::Fixed(Rotation::IDENTITY), mass: 1000.0 }
    }
    pub fn build(&self) -> Result<Integrated<'a, FromMessage>, Error> {
        // without accelerations in the message those of the bodies count
        let (mut message, mut settings) = (self.message, self.settings);
        if self.accelerations { if message.state[2] == [0.0; 3] { (settings.moon, settings.sun) = (0.0, 0.0); } } else { message.state[2] = [0.0; 3]; }
        Ok(Integrated::glonass(self.world, self.frame, self.ground, message, settings, self.law.clone(), self.mass)?)
    }
}
