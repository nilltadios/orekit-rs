//! Stations and satellites with the names of their parameters, as Orekit has all of them.
use super::{Clock, Found, Limits, Observer};
use crate::clocks::{Model, Reading};
use crate::frames::{Drift, EarthShift};
use crate::math::Vector3;
use crate::parameters::{Driver, Drivers};
use crate::time::Epoch;
use std::f64::consts::PI;

/// A station or a satellite by the numbers that its parameters have among some [`Drivers`].
#[derive(Clone, Debug)]
pub struct Participant {
    pub clock: Model,
    /// How far a station is from its place (m) to the east, to the north and up.
    pub offset: Option<[usize; 3]>,
    /// How the Earth is turned for a station that moves: the angle of the prime meridian and its rate, and the same of the pole in x and in y. Their names are the same for all stations.
    pub shift: Option<[usize; EarthShift::COUNT]>,
}

/// What the parameters of a [`Participant`] say at some time.
#[derive(Clone, Debug)]
pub struct Now { clock: Reading, offset: Option<Vector3>, shift: Option<EarthShift>, limits: Limits }

impl Now {
    /// For [`super::Satellite::clock`]. In an orbit determination, the parameters that are looked for get other values later.
    pub fn clock(&self) -> Clock<'_> { Clock::Model(&self.clock, &[]) }

    /// The station with this clock, where it is now.
    pub fn at<'a>(&'a self, station: Observer<'a>) -> Observer<'a> {
        let station = station.with_clock(self.clock()).within(&self.limits);
        let station = if let Some(offset) = self.offset { station.with_offset(offset) } else { station };
        if let Some(shift) = self.shift { station.on_shifted_earth(shift) } else { station }
    }
}

/// What one is for a measurement: the satellite that is looked for, the station or the other satellite, or the second station.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Role { Satellite, Observer, Second }

impl Participant {
    /// A satellite, whose usual name is that of its number among those that are looked for. Without a `clock`, it gets one with three terms.
    pub fn satellite(all: &mut Drivers, number: usize, name: Option<&str>, clock: Option<Model>) -> Self {
        let clock = clock.unwrap_or_else(|| Model::of_participant(all, name.unwrap_or(&format!("sat-{number}"))));
        Self { clock, offset: None, shift: None }
    }

    /// A station that is not moved by anything (`GroundStation`).
    pub fn station(all: &mut Drivers, name: &str, clock: Option<Model>) -> Self {
        let clock = clock.unwrap_or_else(|| Model::of_participant(all, name));
        let offset = ["East", "North", "Zenith"].map(|axis| all.insert(Driver::of(&format!("{name}-offset-{axis}"), 0.0, 1.0, Driver::FREE)));
        Self { clock, offset: Some(offset), shift: None }
    }

    /// A station for [`Observer::moved_by`] (`EarthBasedStation`).
    pub fn moved_station(all: &mut Drivers, name: &str, clock: Option<Model>) -> Self {
        let station = Self::station(all, name, clock);
        let mut of = |name: &str, limits| all.insert(Driver::of(name, 0.0, EarthShift::SCALE, limits));
        let mut pair = |offset: &str, rate: &str| [of(offset, [-PI, PI]), of(rate, Driver::FREE)];
        let [[a, b], [c, d], [e, f]] = [pair("prime-meridian-offset", "prime-meridian-drift"), pair("polar-offset-X", "polar-drift-X"), pair("polar-offset-Y", "polar-drift-Y")];
        Self { shift: Some([a, b, c, d, e, f]), ..station }
    }

    /// All parameters in Orekit's order. Those of a measurement are at first those of its satellites, then of the stations or the satellite on a known orbit, where the emitter of a bistatic measurement comes before the receiver, and at last the ambiguity and those of the
    /// corrections.
    pub fn parameters(&self) -> Vec<usize> { [&self.clock.parameters()[..], self.offset.as_ref().map_or(&[], |o| o), self.shift.as_ref().map_or(&[], |s| s)].concat() }

    /// What its parameters say now. `number` tells which of the numbers that are to be found a parameter is, if it is one.
    pub fn read(&self, all: &Drivers, number: &impl Fn(&Driver) -> Option<usize>) -> Now {
        let value = |id: usize| all[id].value();
        let shift = self.shift.map(|ids| {
            let drift = |k: usize| Drift { since: all[ids[k]].reference_date.unwrap_or(Epoch::J2000), offset: value(ids[k]), rate: value(ids[k + 1]) };
            EarthShift { meridian: drift(0), pole: [drift(2), drift(4)] }
        });
        let mut limits = Limits::USUAL;
        for (limits, id) in limits.offset.iter_mut().zip(self.offset.iter().flatten()) { *limits = all[*id].limits(); }
        for (limits, id) in limits.shift.iter_mut().zip(self.shift.iter().flatten()) { *limits = all[*id].limits(); }
        Now { limits, clock: self.clock.read(all, number), offset: self.offset.map(|[x, y, z]| Vector3::new(value(x), value(y), value(z))), shift }
    }

    /// Writes down which of the [`super::PARAMETERS`] of a measurement the parameters besides those of the clock are. For an ambiguity see [`super::AMBIGUITY`].
    pub fn find(&self, all: &Drivers, role: Role, number: &impl Fn(&Driver) -> Option<usize>, found: &mut Found) {
        let [offset, shift] = match role { Role::Satellite => return, Role::Observer => [6, 16], Role::Second => [12, 22] };
        for (k, id) in self.offset.iter().flatten().enumerate() { found[offset + k] = number(&all[*id]); }
        for (k, id) in self.shift.iter().flatten().enumerate() { found[shift + k] = number(&all[*id]); }
    }
}
