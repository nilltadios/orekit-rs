//! Measurements of a satellite from one or two stations on the ground, or from another satellite, with the time the signal travels.
//! From the given state to the time of the signal, the satellite moves on its orbit with a constant acceleration by other forces, as in Orekit.
//!
//! Clocks, places of stations and the shift of the Earth are numbers, or parameters with Orekit's names, which a [`Participant`] has.
pub mod apparent;
mod correction;
mod ellipse;
mod filtering;
mod forced;
pub mod generation;
mod links;
mod oneway;
mod partials;
mod participants;
mod passage;
pub use correction::{measure_corrected, measure_corrected_with_parameters, Antenna, ByNumber, Correction, Corrections, Dipoles, WindUp, ZenithSpan};
pub use correction::{measure_from_corrected, measure_from_corrected_with_derivatives, measure_link_corrected, measure_link_corrected_with_parameters};
pub use filtering::{is_close, is_above};
pub use links::{measure_link, measure_link_with_derivatives, measure_link_with_parameters, Link};
pub use oneway::{measure_from, measure_from_with_derivatives, wind_up, OneWay};
pub(crate) use correction::{estimate_found, estimate_from_found, estimate_link_found};
pub(crate) use partials::after_steps;
pub use participants::{Now, Participant, Role};
pub use partials::{measure_with_derivatives, measure_with_parameters, AMBIGUITY, PARAMETERS};

use crate::clocks::Reading;
use crate::bodies::{Body, Moment};
use crate::displacement::{displacement, Displacement};
use crate::ellipsoid::Ellipsoid;
use crate::errors::Error;
use crate::frames::{Earth, EarthShift, Spin, Transform};
use crate::ground::Station;
use crate::math::fast::{asin, atan2, normalize_angle, sin_cos};
use crate::math::gradient::Real;
use crate::math::{Rotation, Vector3};
use crate::orbits::{cartesian, Anomaly, Elements, Equinoctial, Orbit};
use crate::propagation::Variables;
use crate::time::Epoch;

/// Speed of light (m/s).
pub const C: f64 = 299_792_458.0;
const PER_C: f64 = 1.0 / C;

/// How much a clock is ahead (s): the coefficients of 1, t and t² for the time t (s) since `reference`.
#[derive(Clone, Copy, Debug, PartialEq)]
#[repr(C)]
pub struct Terms { pub reference: Epoch, pub terms: [f64; 3] }

/// The clock of a station or satellite.
#[derive(Clone, Copy, Debug)]
pub enum Clock<'a> {
    /// With three numbers, which are among the [`PARAMETERS`] of a measurement.
    Terms(Terms),
    /// Of any kind, with the values that its parameters have among the numbers that are to be found, see [`Corrections::others`].
    Model(&'a Reading, &'a [f64]),
}

impl From<Terms> for Clock<'_> {
    fn from(terms: Terms) -> Self { Self::Terms(terms) }
}

impl<'a> Clock<'a> {
    pub const PERFECT: Self = Self::Terms(Terms { reference: Epoch::J2000, terms: [0.0; 3] });

    /// An error where a model has no offset.
    fn offset(&self, date: Epoch) -> Result<f64, Error> {
        match self { Self::Terms(c) => Ok(ahead(c.terms, date.since(c.reference))), Self::Model(model, others) => model.offset(date, others).map(|o| o.bias) }
    }

    fn rate(&self, date: Epoch) -> Result<f64, Error> {
        match self { Self::Terms(c) => Ok(faster(c.terms, date.since(c.reference))), Self::Model(model, others) => model.offset(date, others).map(|o| o.rate) }
    }

    /// The same with the current terms, of which the first is that number of the [`PARAMETERS`].
    pub(crate) fn changed(self, first: usize, now: &Current<'a>) -> Self {
        match self {
            Self::Terms(c) => Self::Terms(Terms { terms: std::array::from_fn(|i| now.of(first + i, c.terms[i])), ..c }),
            Self::Model(model, _) => Self::Model(model, now.others),
        }
    }

    /// When it really is that late.
    fn correct(&self, date: Epoch) -> Result<Epoch, Error> { Ok(date.shifted(-self.offset(date)?)) }

    /// The numbers of what is to be found in a model, see [`clocks::Clock::variables`].
    fn variables(&self) -> Vec<usize> {
        let mut all = Vec::new();
        if let Self::Model(model, _) = self { model.clock.variables(&mut all); }
        all
    }
}

/// Which of the numbers that are to be found each of the [`PARAMETERS`] is, and what these numbers are now.
#[derive(Clone, Copy)]
pub(crate) struct Current<'a> { pub found: &'a Found, pub others: &'a [f64] }

impl Current<'_> {
    fn of(&self, i: usize, known: f64) -> f64 { self.found[i].map_or(known, |k| self.others[k]) }
}

/// Which of the numbers that are to be found each of the [`PARAMETERS`] is, if it is one.
pub type Found = [Option<usize>; PARAMETERS];

fn ahead<T: Real>([a, b, c]: [T; 3], t: T) -> T { (c * t + b) * t + a }
/// Rate of [`ahead`].
fn faster<T: Real>([_, b, c]: [T; 3], t: T) -> T { c * 2.0 * t + b }

/// A satellite in GCRF. Its acceleration may be left at zero if there are no forces but the central attraction.
#[derive(Clone, Copy, Debug)]
pub struct Satellite<'a> { pub date: Epoch, pub position: Vector3, pub velocity: Vector3, pub acceleration: Vector3, pub mu: f64, pub clock: Clock<'a>,
    /// If it has elements rather than a position and velocity.
    pub elements: Option<Moved> }

/// Elements as given and as found `again` from position and velocity, the acceleration by other forces than the central attraction, if their rates tell of any, and whether they were found from the place where such an acceleration
/// moved the satellite. Orekit moves it with the first ones, and signals with the second ones, which only satellites have whose signals are followed without derivatives.
#[derive(Clone, Copy, Debug)]
pub struct Moved { orbit: Equinoctial, again: Option<Equinoctial>, extra: Option<Vector3>, from_place: bool }

impl Satellite<'_> {
    /// The same with another clock.
    pub fn with_clock<'c>(&self, clock: Clock<'c>) -> Satellite<'c> {
        let Self { date, position, velocity, acceleration, mu, elements, .. } = *self;
        Satellite { date, position, velocity, acceleration, mu, clock, elements }
    }
}

impl<'a> Satellite<'a> {
    /// On an orbit with these elements.
    pub(crate) fn on(orbit: Equinoctial, date: Epoch, mu: f64, clock: Clock<'a>) -> Self {
        let (position, velocity) = orbit.position_velocity(mu);
        let again = Equinoctial::from_cartesian_orbit(position, velocity, mu, Anomaly::True).unwrap_or(orbit);
        Self { date, position, velocity, acceleration: Vector3::ZERO, mu, clock, elements: Some(Moved { orbit, again: Some(again), extra: None, from_place: false }) }
    }

    /// On an orbit whose elements also change by other forces, if its rates say so.
    pub(crate) fn moving(orbit: &Orbit, date: Epoch, clock: Clock<'a>) -> Result<Self, Error> {
        let Variables::Equinoctial(kind) = orbit.variables else { return Err(Error::refused("the satellite has no equinoctial elements")) };
        let (acceleration, extra) = if orbit.forced { (orbit.acceleration()?, Some(orbit.extra_acceleration()?)) } else { (Vector3::ZERO, None) };
        let elements = Some(Moved { orbit: Equinoctial::new(orbit.values, kind), again: None, extra, from_place: false });
        Ok(Self { date, position: orbit.position, velocity: orbit.velocity, acceleration, mu: orbit.mu, clock, elements })
    }

    /// Two-body motion, and what other forces add if their acceleration stays the same.
    fn at(&self, date: Epoch) -> Result<(Vector3, Vector3), Error> {
        let dt = date.since(self.date);
        match self.elements { Some(Moved { again, .. }) => Ok(again.ok_or_else(|| Error::refused("signals of a satellite on such elements are followed with derivatives only"))?.shifted(self.mu, dt).position_velocity(self.mu)), None => self.after(dt).map(|s| (s.position, s.velocity)) }
    }

    /// Position and velocity as they follow from the elements, which other forces make differ in the last digits from those that it was moved to. Orekit takes these for some corrections.
    fn by_elements(&self) -> (Vector3, Vector3) {
        match self.elements { Some(Moved { orbit, from_place: true, .. }) => orbit.position_velocity(self.mu), _ => (self.position, self.velocity) }
    }

    /// All of it `dt` seconds later.
    pub fn after(&self, dt: f64) -> Result<Self, Error> {
        let date = self.date.shifted(dt);
        if dt == 0.0 {
            let (position, velocity) = self.by_elements();
            return Ok(Self { date, position, velocity, ..*self });
        }
        if let Some(Moved { orbit, extra, .. }) = self.elements {
            orbit.check()?;
            let there = orbit.shifted(self.mu, dt);
            let Some(extra) = extra else { return Ok(Self::on(there, date, self.mu, self.clock)); };
            let (p, v) = there.position_velocity(self.mu);
            let (position, velocity) = (extra.scale(dt * dt / 2.0) + p, extra.scale(dt) + v);
            let r2 = position.norm_sq();
            let whole = extra + p.scale(-self.mu / (r2 * r2.sqrt()));
            let mut moved = Self::moving(&Orbit::from_motion(Variables::Equinoctial(Anomaly::True), position, velocity, whole, self.mu)?, date, self.clock)?;
            if let Some(e) = &mut moved.elements { e.from_place = true; }
            return Ok(moved);
        }
        let (p, v) = cartesian::shifted(self.position, self.velocity, self.mu, dt)?;
        if !has_other_forces(self.position, self.acceleration, self.mu) { return Ok(Self { date, position: p, velocity: v, acceleration: Vector3::ZERO, ..*self }); }
        let r = self.position.norm();
        let other = self.acceleration + self.position.scale(self.mu / (r * r * r));
        let position = other.scale(dt * dt / 2.0) + p;
        let r2 = position.norm_sq();
        Ok(Self { date, position, velocity: other.scale(dt) + v, acceleration: other + p.scale(-self.mu / (r2 * r2.sqrt())), ..*self })
    }
    /// The central attraction if no acceleration is given.
    fn whole_acceleration(&self) -> Vector3 {
        if self.acceleration.norm_sq() != 0.0 { return self.acceleration; }
        let r2 = self.position.norm_sq();
        self.position.scale(-self.mu / (r2 * r2.sqrt()))
    }
    /// Position and velocity after `dt` seconds with the same acceleration all the way, instead of on an orbit.
    fn straight(&self, dt: f64) -> (Vector3, Vector3) {
        let a = self.whole_acceleration();
        (Vector3::combine([1.0, dt, 0.5 * dt * dt], [self.position, self.velocity, a]), Vector3::combine([1.0, dt], [self.velocity, a]))
    }
    /// An error where Orekit throws because it also moves the state there, though it takes the place from [`Satellite::straight`]. In a minute no orbit is too far for this.
    fn reaches(&self, date: Epoch) -> Result<(), Error> {
        let dt = date.since(self.date);
        if dt.abs() <= 60.0 { Ok(()) } else { self.after(dt).map(|_| ()) }
    }
    /// The date a state has after a shift to `date`, which goes through a rounded number of seconds.
    fn stamp(&self, date: Epoch) -> Epoch { self.date.shifted(date.since(self.date)) }
}

/// Whether an acceleration is more than the central attraction. Zero counts as unknown.
fn has_other_forces(p: Vector3, a: Vector3, mu: f64) -> bool {
    let (tolerance, a) = (mu * 1e-9, a.scale(p.norm_sq()));
    // written like this for numbers that are not
    let known = !(a.norm() < tolerance);
    known && (a + p.normalize().scale(mu)).norm() > tolerance
}

/// A station that measures. It stands `offset` (m) to the east, to the north and up from its `base`.
#[derive(Clone, Copy, Debug)]
pub struct Observer<'a> { base: Station, offset: Vector3, station: Station, origin: Vector3, ellipsoid: Ellipsoid, clock: Clock<'a>, moves: Option<&'a [Displacement<'a>]>, shift: EarthShift, limits: &'a Limits }

/// Between which values the offset of a station (m) and the shift of the Earth stay, which matters where a correction tries values around those that they have.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Limits { pub offset: [[f64; 2]; 3], pub shift: [[f64; 2]; EarthShift::COUNT] }

impl Limits {
    /// Those that Orekit's stations are made with: only angles have any.
    pub const USUAL: Self = { let (angle, free) = ([-std::f64::consts::PI, std::f64::consts::PI], [f64::NEG_INFINITY, f64::INFINITY]); Self { offset: [free; 3], shift: [angle, free, angle, free, angle, free] } };
}

impl<'a> Observer<'a> {
    /// With a perfect clock.
    pub fn new(ellipsoid: Ellipsoid, latitude: f64, longitude: f64, altitude: f64) -> Self {
        let base = Station::new(&ellipsoid, latitude, longitude, altitude);
        Self { base, offset: Vector3::ZERO, station: base, origin: Vector3::ZERO, ellipsoid, clock: Clock::PERFECT, moves: None, shift: EarthShift::NONE, limits: &Limits::USUAL }.with_offset(Vector3::ZERO)
    }

    pub fn with_clock(self, clock: Clock<'a>) -> Self { Self { clock, ..self } }

    /// The same station, but moved by the tides or whatever else moves it. Also without any of these its places are rounded as for an `EarthBasedStation`, and no longer as for a `GroundStation`.
    pub fn moved_by(self, moves: &'a [Displacement<'a>]) -> Self { Self { moves: Some(moves), ..self } }

    /// The same station on an Earth that is turned besides its known orientation, which only matters for one that [`Self::moved_by`] was asked for. Each station may have its own shift.
    pub fn on_shifted_earth(self, shift: EarthShift) -> Self { Self { shift, ..self } }

    /// The same station whose parameters have these limits.
    pub fn within(self, limits: &'a Limits) -> Self { Self { limits, ..self } }

    /// How the Earth is turned, if it is.
    fn shift(&self) -> Option<&EarthShift> { (self.moves.is_some() && self.shift.values() != [0.0; EarthShift::COUNT]).then_some(&self.shift) }

    /// The same station so far (m) to the east, to the north and up from the place that it was made for.
    pub fn with_offset(self, offset: Vector3) -> Self {
        Self { offset, ..self }.standing_at(self.base.rotation.apply_inverse(offset + self.center()))
    }

    fn standing_at(self, origin: Vector3) -> Self {
        let p = self.ellipsoid.geodetic(origin);
        Self { station: Station::new(&self.ellipsoid, p.latitude, p.longitude, p.altitude), origin, ..self }
    }

    /// With the station where it is moved to at a date.
    fn at_date(&self, earth: &Earth, date: Epoch) -> Self {
        if self.moves.is_none() { return *self; }
        self.standing_at(self.origin + self.moved(earth, date, self.origin))
    }

    /// The same, or an error where the ephemeris for its tides has no Sun and no Moon. A satellite is taken back by the delay of its signal, which can be years for one near the horizon.
    fn known_at(&self, earth: &Earth, date: Epoch) -> Result<Self, Error> {
        let there = self.at_date(earth, date);
        let Some(ephemeris) = self.moves.and_then(|m| m.iter().find_map(|d| if let Displacement::Tide(_, ephemeris) = d { Some(ephemeris) } else { None })).filter(|_| there.origin.x.is_nan()) else { return Ok(there) };
        Err([Body::Sun, Body::EarthMoon, Body::Moon].into_iter().find_map(|body| ephemeris.fault(body, Moment::new(date))).unwrap_or_else(|| Error::refused("a station moved by tides is nowhere")))
    }

    /// An error for a place whose coordinate `x` is no number because the tides that move it there are not known.
    #[inline]
    fn exists(&self, earth: &Earth, date: Epoch, x: f64) -> Result<(), Error> { if x.is_nan() && self.moves.is_some() { self.known_at(earth, date).map(|_| ()) } else { Ok(()) } }

    /// Position and velocity in GCRF, or that error.
    fn seen(&self, earth: &Earth, date: Epoch) -> Result<(Vector3, Vector3), Error> {
        let there = self.at(earth, date);
        self.exists(earth, date, there.0.x).map(|_| there)
    }

    /// How far it is moved from its `origin` at a date.
    fn moved(&self, earth: &Earth, date: Epoch, origin: Vector3) -> Vector3 { self.moves.map_or(Vector3::ZERO, |m| displacement(m, earth, self.shift(), &self.ellipsoid, origin, date)) }

    /// The same with another clock and offset, see [`Clock::changed`].
    /// `earth` is the number of the first one of the shift of the Earth.
    fn changed(self, first: usize, earth: usize, now: &Current<'a>) -> Self {
        let shift = self.shift.values();
        let shift = self.shift.with_values(std::array::from_fn(|k| now.of(earth + k, shift[k])));
        let [x, y, z] = [self.offset.x, self.offset.y, self.offset.z];
        let offset = Vector3::new(now.of(first + 3, x), now.of(first + 4, y), now.of(first + 5, z));
        let other = self.with_clock(self.clock.changed(first, now)).on_shifted_earth(shift);
        if offset == self.offset { other } else { other.with_offset(offset) }
    }

    /// From the center of the Earth to the base, along the axes there.
    fn center(&self) -> Vector3 { -self.base.rotation.apply(self.base.offset) }

    /// Position and velocity in GCRF.
    fn at(&self, earth: &Earth, date: Epoch) -> (Vector3, Vector3) { self.to_sky(earth, date, None).position_velocity(Vector3::ZERO, Vector3::ZERO) }

    /// From the axes east, north and up at the station to GCRF, or on to what `axes` leads to from there.
    fn to_sky(&self, earth: &Earth, date: Epoch, axes: Option<Rotation>) -> Transform {
        let to_itrf = earth.gcrf_to_itrf(date, None);
        let on = axes.map(|rotation| Spin { rotation, rate: Vector3::ZERO });
        if self.moves.is_some() {
            let there = self.at_date(earth, date);
            let (back, to_gcrf) = (there.station.rotation.revert(), to_itrf.inverse());
            let known = on.map_or(to_gcrf, |on| to_gcrf.then(&on));
            return Transform { translation: back.apply_inverse(there.origin), velocity: Vector3::ZERO, spin: Spin { rotation: back, rate: Vector3::ZERO } }
                .then(&self.shift().map_or(known, |s| s.spin(date).inverse().then(&known)).into());
        }
        let s = self.station.at_rest().after(&to_itrf);
        let back = Transform { translation: s.offset, velocity: s.drift, spin: s.spin }.inverse();
        on.map_or(back, |on| back.then(&on.into()))
    }

    /// The same without its motion.
    fn at_rest_in_sky(&self, earth: &Earth, date: Epoch) -> Station {
        if self.moves.is_none() { return self.station.after(earth.gcrf_to_itrf(date, None).rotation).inverse(); }
        let t = self.to_sky(earth, date, None);
        Station { offset: t.translation, rotation: t.spin.rotation }
    }
}

/// A measurement with other values of its [`PARAMETERS`], see [`Clock::changed`].
pub(crate) fn changed<'a>(kind: Kind<'a>, observer: Observer<'a>, now: &Current<'a>) -> (Kind<'a>, Observer<'a>) {
    let kind = match kind {
        Kind::TurnAroundRange { second } => Kind::TurnAroundRange { second: second.changed(9, 22, now) },
        Kind::BistaticRange { emitter } => Kind::BistaticRange { emitter: emitter.changed(9, 22, now) },
        Kind::BistaticRangeRate { emitter } => Kind::BistaticRangeRate { emitter: emitter.changed(9, 22, now) },
        Kind::ArrivalTime { second } => Kind::ArrivalTime { second: second.changed(9, 22, now) },
        Kind::ArrivalFrequency { second, frequency } => Kind::ArrivalFrequency { second: second.changed(9, 22, now), frequency },
        Kind::Phase { wavelength, ambiguity } => Kind::Phase { wavelength, ambiguity: now.of(AMBIGUITY, ambiguity) },
        Kind::OneWay(kind) => Kind::OneWay(kind.changed(now)),
        _ => kind,
    };
    (kind, observer.changed(3, 16, now))
}

/// What is measured; `date` is when the signal arrives at the station, by its clock.
#[derive(Clone, Copy, Debug)]
pub enum Kind<'a> {
    /// Distance (m), or half the way of a signal that the satellite returns.
    Range { two_way: bool },
    /// Rate of the same (m/s).
    RangeRate { two_way: bool },
    /// Azimuth and elevation (rad), the first within half a turn of `near`.
    AzimuthElevation { near: f64 },
    /// Right ascension and declination in the frame that `axes` leads to from GCRF, the first within half a turn of `near`.
    RaDec { near: f64, axes: Rotation },
    /// Half the way of a signal from the station by the satellite to the second station and back the same way (m).
    TurnAroundRange { second: Observer<'a> },
    /// Way of a signal from the emitter by the satellite to the station (m).
    BistaticRange { emitter: Observer<'a> },
    /// Rate of the same (m/s).
    BistaticRangeRate { emitter: Observer<'a> },
    /// How much later a signal of the satellite arrives at the station than at the second one (s).
    ArrivalTime { second: Observer<'a> },
    /// How much higher its frequency is there (Hz), if the satellite sends at `frequency`.
    ArrivalFrequency { second: Observer<'a>, frequency: f64 },
    /// Distance in cycles, of which the first `ambiguity` are unknown to the station.
    Phase { wavelength: f64, ambiguity: f64 },
    /// What the satellite itself measures of a signal of the station.
    OneWay(OneWay),
}

impl<'a> Kind<'a> {
    fn second(&self) -> Option<&Observer<'a>> {
        match self {
            Self::TurnAroundRange { second: o } | Self::BistaticRange { emitter: o } | Self::BistaticRangeRate { emitter: o } | Self::ArrivalTime { second: o } | Self::ArrivalFrequency { second: o, .. } => Some(o),
            _ => None,
        }
    }
}

/// Seconds a signal needs from where `emitter` was to `receiver`. `guess` is an estimate of when it left, `offset` seconds before it
/// arrived. `warm` counts one more iteration, as Orekit does when it starts from a known solution.
fn delay(receiver: Vector3, guess: Epoch, offset: f64, warm: bool, emitter: impl Fn(Epoch) -> Result<Vector3, Error>) -> Result<f64, Error> {
    settle(receiver, offset, warm, |shift| emitter(guess.shifted(shift)))
}

/// The same without an estimate, for a signal that arrives at `date`.
fn first(receiver: Vector3, date: Epoch, emitter: impl Fn(Epoch) -> Result<Vector3, Error>) -> Result<f64, Error> {
    let guess = date.shifted(-(receiver - emitter(date)?).norm() * PER_C);
    delay(receiver, guess, date.since(guess), false, emitter)
}

/// Seconds a signal that leaves `emitter` at `date` needs to where `receiver` is then.
fn arrival(emitter: Vector3, date: Epoch, receiver: impl Fn(Epoch) -> Result<Vector3, Error>) -> Result<f64, Error> {
    let guess = date.shifted((receiver(date)? - emitter).norm() * PER_C);
    settle(emitter, guess.since(date), false, |shift| receiver(guess.shifted(-shift)))
}

/// Travel time between one `end` and the `other`, which is asked for where it was, given how much shorter the time is than `offset`.
fn settle(end: Vector3, offset: f64, warm: bool, other: impl Fn(f64) -> Result<Vector3, Error>) -> Result<f64, Error> {
    let (mut delay, mut previous) = (offset, 0.0_f64);
    for count in usize::from(warm).. {
        if count != 0 && (count > 10 || (previous - delay).abs() <= 2.0 * ulp(delay)) { break; }
        previous = delay;
        delay = end.distance(other(offset - delay)?) * PER_C;
    }
    Ok(delay)
}

fn ulp(x: f64) -> f64 { let x = x.abs(); x.next_up() - x }

/// A signal that arrives at `date` at a station at `receiver`.
struct Signal<'a> { satellite: &'a Satellite<'a>, date: Epoch, receiver: Vector3 }

impl Signal<'_> {
    fn position(&self, date: Epoch) -> Result<Vector3, Error> { Ok(self.satellite.at(date)?.0) }

    /// Travel time from the satellite, without an estimate.
    fn first(&self) -> Result<f64, Error> { first(self.receiver, self.date, |d| self.position(d)) }

    fn from(&self, guess: Epoch, warm: bool) -> Result<f64, Error> { delay(self.receiver, guess, self.date.since(guess), warm, |d| self.position(d)) }

    /// Travel times from the station to the satellite and back, given when the signal left both of them.
    fn return_trip(&self, back: Epoch, start: Option<Epoch>, warm: bool, station: impl Fn(Epoch) -> Result<Vector3, Error>) -> Result<[f64; 2], Error> {
        let second = self.from(back, warm)?;
        let relay = self.date.shifted(-second);
        let guess = start.unwrap_or(relay);
        Ok([delay(self.position(relay)?, guess, relay.since(guess), warm, station)?, second])
    }

    /// Travel times, the last one first, of a signal that comes back the way it went: from the station by the satellite to the `second` station.
    /// `late` is how long after the state of the satellite it comes back.
    fn turn_around(&self, late: f64, station: impl Fn(Epoch) -> Result<Vector3, Error>, second: impl Fn(Epoch) -> Result<Vector3, Error>) -> Result<[f64; 4], Error> {
        let satellite = self.satellite;
        let down = self.from(satellite.date, false)?;
        let dt = late - down;
        let back = satellite.after(dt)?;
        let up = first(back.position, back.date, &second)?;
        let turn = self.date.shifted(-(down + up));
        let out = Signal { satellite, date: turn, receiver: second(turn)? }.from(back.date, false)?;
        let there = satellite.after(dt - up - out)?;
        let guess = self.date.shifted(-2.0 * (up + down));
        Ok([down, up, out, delay(there.position, guess, there.date.since(guess), false, station)?])
    }

    /// When a signal left the satellite, and how long it then went to the `second` station.
    fn passing(&self, second: impl Fn(Epoch) -> Result<Vector3, Error>) -> Result<(Epoch, f64), Error> {
        let sent = self.date.shifted(-self.first()?);
        Ok((sent, arrival(self.position(sent)?, sent, second)?))
    }
}

/// When a signal by way of the satellite was received from another station. Orekit hands this date on as a number of seconds after that of the measurement, which rounds it again.
fn handed_on(received: Epoch, measured: Epoch) -> Epoch { measured.shifted(received.since(measured)) }

/// The measurement that `satellite` should give at `date`: one number, or two angles. An error if the orbit cannot be followed.
pub fn measure(kind: Kind, earth: &Earth, observer: &Observer, satellite: &Satellite, date: Epoch) -> Result<[f64; 2], Error> {
    let measured = date;
    // the station that sends a signal has a clock then, but maybe not now
    let date = if let Kind::OneWay(_) = kind { measured } else { observer.clock.correct(date)? };
    // for one-way signals Orekit first asks where the station is at another date
    let (receiver, receiver_velocity) = if let Kind::OneWay(_) = kind { observer.at(earth, date) } else { observer.seen(earth, date)? };
    let signal = Signal { satellite, date, receiver };
    let one = |x: f64| Ok([x, 0.0]);
    let place = |o: &Observer, d: Epoch| Ok(o.seen(earth, d)?.0);
    let station = |d: Epoch| place(observer, d);
    match kind {
        Kind::Range { two_way: false } => {
            let emission = satellite.stamp(date.shifted(-signal.first()?));
            // the clock of the sender is asked first, as in Orekit, here and below
            let sent = satellite.clock.offset(emission)?;
            one((observer.clock.offset(date)? - sent + date.since(emission)) * C)
        }
        Kind::Range { two_way: true } => {
            let [up, down] = signal.return_trip(date, None, false, station)?;
            one(date.since(date.shifted(-down).shifted(-up)) * C / 2.0)
        }
        Kind::RangeRate { two_way: false } => {
            let emission = satellite.stamp(date.shifted(-signal.first()?));
            let (p, v) = satellite.at(date.shifted(-signal.from(emission, true)?))?;
            let sent = satellite.clock.rate(emission)?;
            one((receiver_velocity - v).dot((receiver - p).normalize()) + (observer.clock.rate(date)? - sent) * C)
        }
        Kind::RangeRate { two_way: true } => {
            let [up, down] = signal.return_trip(date, None, false, station)?;
            let transit = date.shifted(-down);
            let [up, down] = signal.return_trip(satellite.stamp(transit), Some(transit.shifted(-up)), true, station)?;
            let transit = date.shifted(-down);
            let (p, v) = satellite.at(transit)?;
            let (q, w) = observer.seen(earth, transit.shifted(-up))?;
            one(((receiver - p).normalize().dot(receiver_velocity - v) + (q - p).normalize().dot(w - v)) / 2.0)
        }
        Kind::AzimuthElevation { near } => {
            let emission = date.shifted(-signal.first()?);
            let itrf = earth.gcrf_to_itrf(date, None).rotation;
            let point = observer.ellipsoid.geodetic(itrf.apply(receiver));
            let sight = Signal { receiver: itrf.apply_inverse(observer.ellipsoid.position(&point)), ..signal }.sight(emission)?.normalize();
            let ((sp, cp), (sl, cl)) = (sin_cos(point.latitude), sin_cos(point.longitude));
            let along = |x: Vector3| sight.dot(itrf.apply_inverse(x));
            let azimuth = atan2(along(Vector3::new(-sl, cl, 0.0)), along(Vector3::new(-cl * sp, -sl * sp, cp)));
            Ok([wrap(azimuth, near), asin(along(point.zenith()) / sight.norm())])
        }
        Kind::RaDec { near, axes } => {
            let sight = axes.apply(signal.sight(date.shifted(-signal.first()?))?.normalize());
            Ok([wrap(sight.alpha(), near), sight.delta()])
        }
        Kind::TurnAroundRange { second } => {
            let [down, up, out, start] = signal.turn_around(measured.since(satellite.date), station, |d| place(&second, d))?;
            one(((down + up) + (out + start)) * (0.5 * C))
        }
        Kind::BistaticRange { emitter } => {
            let [up, down] = signal.return_trip(date, None, false, |d| place(&emitter, d))?;
            let date = handed_on(date, measured);
            let transit = date.shifted(-down);
            let start = transit.shifted(-up);
            let sent = emitter.clock.offset(start)?;
            one((transit.since(start) + date.since(transit) + observer.clock.offset(date)? - sent) * C)
        }
        Kind::BistaticRangeRate { emitter } => {
            let place = |d: Epoch| place(&emitter, d);
            let [up, down] = signal.return_trip(date, None, false, place)?;
            let again = handed_on(date, measured);
            let (receiver, receiver_velocity) = if again == date { (receiver, receiver_velocity) } else { observer.seen(earth, again)? };
            let (date, signal) = (again, Signal { date: again, receiver, ..signal });
            let transit = date.shifted(-down);
            let [up, down] = signal.return_trip(transit, Some(transit.shifted(-up)), false, place)?;
            let transit = date.shifted(-down);
            let (p, v) = satellite.at(transit)?;
            let (q, w) = emitter.seen(earth, transit.shifted(-up))?;
            one((receiver - p).normalize().dot(receiver_velocity - v) + (q - p).normalize().dot(w - v))
        }
        Kind::ArrivalTime { second } => {
            let (sent, time) = signal.passing(|d| place(&second, d))?;
            one(later([observer, &second], date, sent, sent.shifted(time))?)
        }
        Kind::ArrivalFrequency { second, frequency } => {
            let (sent, time) = signal.passing(|d| place(&second, d))?;
            let there = sent.shifted(time);
            let (p, v) = satellite.at(sent)?;
            let rate = |(q, w): (Vector3, Vector3)| (q - p).normalize().dot(w - v);
            let change = rate((receiver, receiver_velocity)) - rate(second.seen(earth, there)?);
            // Orekit takes the station where the signal arrives first for the station itself (F188 in docs/UPSTREAM-FINDINGS.md)
            let change = if later([observer, &second], date, sent, there)? > 0.0 { -change } else { change };
            one(change * (-frequency / C))
        }
        Kind::Phase { wavelength, ambiguity } => {
            let time = signal.from(satellite.date, false)?;
            let sent = satellite.clock.offset(satellite.date)?;
            one((time + observer.clock.offset(measured)? - sent) * (C / wavelength) + ambiguity)
        }
        Kind::OneWay(kind) => {
            one(kind.value(oneway::way(satellite, measured, &observer.clock, |d| observer.seen(earth, d))?, kind.ambiguity()))
        }
    }
}

/// By how much a signal is later at the first station than at the second, by their clocks.
fn later([first, second]: [&Observer; 2], here: Epoch, sent: Epoch, there: Epoch) -> Result<f64, Error> {
    Ok((here.since(sent) + first.clock.offset(here)?) - (there.since(sent) + second.clock.offset(there)?))
}

impl Signal<'_> {
    /// Direction the satellite is seen in, given about when the signal left it.
    fn sight(&self, emission: Epoch) -> Result<Vector3, Error> {
        Ok((self.position(self.date.shifted(-self.from(emission, true)?))? - self.receiver).normalize())
    }
}

fn wrap(angle: f64, near: f64) -> f64 { angle + (normalize_angle(angle, near) - angle) }

#[cfg(test)]
mod tests {
    use super::*;

    const MU: f64 = 3.986004415e14;

    #[test]
    fn signals_take_the_time_of_their_way() {
        let satellite = Satellite { date: Epoch::J2000, position: Vector3::new(7e6, 0.0, 0.0), velocity: Vector3::new(0.0, 5e3, 5.5e3), acceleration: Vector3::ZERO, mu: MU, clock: Clock::PERFECT, elements: None };
        let receiver = Vector3::new(4e6, 4.9e6, 0.7e6);
        for date in [Epoch::J2000, Epoch::J2000.shifted(-4000.0), Epoch::J2000.shifted(500.0)] {
            let signal = Signal { satellite: &satellite, date, receiver };
            let time = signal.first().unwrap();
            let left = signal.position(date.shifted(-time)).unwrap();
            assert!((left.distance(receiver) - time * C).abs() < 1e-7);
            // from a station that does not move, both ways differ by the motion of the satellite only
            let [up, down] = signal.return_trip(date, None, false, |_| Ok(receiver)).unwrap();
            assert_eq!(down, time);
            assert!((up - down).abs() * C < 1e-6);
        }
    }

    #[test]
    fn angles_stay_near_the_observed_one() {
        for near in [-9.0, -3.0, 0.0, 4.0, 11.0] {
            let angle = wrap(1.0, near);
            assert!((angle - near).abs() <= std::f64::consts::PI && ((angle - 1.0).sin()).abs() < 1e-12);
        }
    }

    #[test]
    fn a_state_that_is_not_a_number_ends() {
        let nowhere = Vector3::new(f64::NAN, 0.0, 0.0);
        let satellite = Satellite { date: Epoch::J2000, position: nowhere, velocity: nowhere, acceleration: Vector3::ZERO, mu: MU, clock: Clock::PERFECT, elements: None };
        assert!(Signal { satellite: &satellite, date: Epoch::J2000.shifted(9.0), receiver: Vector3::ZERO }.first().unwrap_or(f64::NAN).is_nan());
    }
}
