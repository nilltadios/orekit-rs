//! The elements and corrections of a message as parameters that can be changed, as Orekit's `GNSSOrbitalElementsFactory`.
use super::partials::{by_elements, Frozen, Inertial};
use super::refit::Orbiting;
use super::{limited, Broadcast, Calendar, GnssDate, Message, System, WEEK};
use crate::frames::{Earth, Spin};
use crate::math::fast::{scalb, to_radians};
use crate::math::matrix::{inverse, Matrix6};
use crate::math::Vector3;
use crate::orbits::{Anomaly, Orbit};
use crate::propagation::Variables;
use crate::time::Epoch;
use std::array::from_fn;
use std::f64::consts::PI;

/// How many parameters there are: six elements, the seconds in the week, eleven corrections and three clock terms.
pub const ALL: usize = 21;
/// Place of the seconds in the week of the reference date.
pub const TIME: usize = 6;

/// A parameter: its name in Orekit, its first value, the size of a small change, and between which limits it stays.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Kind { pub name: &'static str, pub first: f64, pub scale: f64, pub limits: [f64; 2] }

/// The parameters in the order of the message.
pub fn parameters() -> [Kind; ALL] {
    const ANY: [f64; 2] = [f64::NEG_INFINITY, f64::INFINITY];
    let of = |name, first, power, limits| Kind { name, first, scale: scalb(1.0, power), limits };
    let correction = |name, power| of(name, 0.0, power, ANY);
    [
        of("GnssSemiMajorAxis", 26000000.0, 0, [6378137.0, f64::INFINITY]), of("GnssEccentricity", 1.0e-8, -24, [0.0, 1.0]),
        of("GnssInclination", to_radians(56.0), -24, [0.0, PI]), correction("GnssPeriapsisArgument", -24),
        correction("GnssNodeLongitude", -24), correction("GnssMeanAnomaly", -24),
        of("GnssTime", 0.0, -10, [0.0, WEEK]), correction("GnssADot", -10),
        correction("GnssDeltaN0", -36), correction("GnssDeltaN0Dot", -46),
        correction("GnssInclinationRate", -34), correction("GnssLongitudeRate", -34),
        correction("GnssLatitudeCosine", -24), correction("GnssLatitudeSine", -24),
        correction("GnssRadiusCosine", 0), correction("GnssRadiusSine", 0),
        correction("GnssInclinationCosine", -24), correction("GnssInclinationSine", -24),
        correction("GnssClock0", -26), correction("GnssClock1", -42), correction("GnssClock2", -58),
    ]
}

/// Makes messages from parameters.
#[derive(Clone, Debug)]
pub struct Factory {
    message: Broadcast,
    /// Central attraction (m^3/s^2).
    pub mu: f64,
    /// The inertial frame of the states.
    pub frame: Inertial,
    calendar: Calendar,
    rollover: Option<i32>,
    kinds: [Kind; ALL],
    values: [f64; ALL],
    /// Small changes are counted from these.
    references: [f64; ALL],
}

impl Factory {
    /// All parameters have their first values, and there is no date yet. The weeks are counted by `calendar`, and `rollover` is as for [`GnssDate::new`].
    pub fn new(system: System, message: Message, calendar: Calendar, frame: Inertial, rollover: Option<i32>) -> Self {
        let none = GnssDate::NONE;
        let message = Broadcast { system, message, prn: 0, issue: 0, toe: none, toc: none, sent: none, elements: [0.0; 6], rates: [0.0; 3], motion: [0.0; 2],
            harmonics: [[0.0; 2]; 3], clock: [0.0; 3], tgd: 0.0, delays: [0.0; 2], accuracy: 0.0, health: 0.0 };
        let kinds = parameters();
        let first = kinds.map(|k| k.first);
        Self { message, mu: system.mu(), frame, calendar, rollover, kinds, values: first, references: first }
    }

    /// Starts from a message. As in Orekit, the rate of the correction of the mean motion becomes that correction (finding F33), which [`Self::start`] can set right, and the
    /// issue, the transmission date, the health, the accuracy and the delays of single signals are forgotten (finding F299).
    pub fn of(message: &Broadcast, calendar: Calendar, frame: Inertial, rollover: Option<i32>) -> Self {
        let mut factory = Self::new(message.system, message.message, calendar, frame, rollover);
        (factory.message.prn, factory.message.tgd) = (message.prn, message.tgd);
        if message.accuracy.is_nan() { factory.message.accuracy = f64::NAN; }
        factory.set_toe(message.toe);
        let m = message;
        let ([a, i, node], [n, _], [u, r, w]) = (m.rates, m.motion, m.harmonics);
        for (k, x) in m.elements.into_iter().enumerate() { factory.start(k, x); }
        for (k, x) in [a, n, n, i, node, u[0], u[1], r[0], r[1], w[0], w[1], m.clock[0], m.clock[1], m.clock[2]].into_iter().enumerate() { factory.start(TIME + 1 + k, x); }
        factory.message.toc = message.toc;
        factory
    }

    pub fn kinds(&self) -> &[Kind; ALL] { &self.kinds }
    pub fn values(&self) -> &[f64; ALL] { &self.values }
    pub fn references(&self) -> &[f64; ALL] { &self.references }

    /// Gives a parameter another value, or the nearest that is possible. The seconds in the week move the reference date.
    pub fn set(&mut self, k: usize, value: f64) {
        let [least, most] = self.kinds[k].limits;
        self.values[k] = limited(value, least, most);
        // without a week there is no date
        if k == TIME && !self.message.toe.seconds.is_nan() { self.move_to(self.message.toe.week); }
    }

    /// Gives a parameter another value from which small changes are counted.
    pub fn start(&mut self, k: usize, value: f64) {
        self.set(k, value);
        self.references[k] = value;
    }

    /// The reference date. Changes of its seconds are still counted from the same number.
    pub fn set_toe(&mut self, toe: GnssDate) {
        self.message.toe = toe;
        self.set(TIME, toe.seconds);
    }

    pub fn set_date(&mut self, date: Epoch) { self.set_date_within(date, |seconds| seconds); }

    /// The same if the seconds in the week have other limits, which are applied to them.
    pub(crate) fn set_date_within(&mut self, date: Epoch, limit: impl FnOnce(f64) -> f64) {
        self.message.toe = GnssDate::from_epoch(date, self.calendar);
        self.set(TIME, limit(self.message.toe.seconds));
    }

    /// Orekit reads the number of the week again, and so moves dates of long ago (finding F35).
    fn move_to(&mut self, week: i64) {
        let toe = i32::try_from(week).ok().and_then(|week| GnssDate::new(week, self.values[TIME], self.calendar, self.rollover)).unwrap_or(GnssDate::NONE);
        self.message.toe = toe;
        if self.message.toc.seconds.is_nan() { self.message.toc = toe; }
    }

    /// Takes the elements of an orbit in the inertial frame at a date. As in Orekit, they are those of two-body motion in the Earth-fixed frame that is stopped at the reference date that was set
    /// before, so the satellite is not on this orbit (finding F300): [`Orbiting::through`] finds elements that take it there. `None` without that date, or for an orbit without elements; then nothing changes.
    pub fn reset(&mut self, date: Epoch, orbit: &Orbit, earth: &Earth) -> Option<()> { 
        self.reset_by(orbit, earth, |stopped| stopped.position_velocity(orbit.position, orbit.velocity))?;
        self.set_date(date);
        Some(())
    }

    /// The same for an orbit in any frame, without its date. What takes its position and velocity into the stopped frame gets the way there from the inertial frame.
    pub(crate) fn reset_by(&mut self, orbit: &Orbit, earth: &Earth, place: impl FnOnce(&Spin) -> (Vector3, Vector3)) -> Option<()> {
        let elements = elements_in(place(&self.stopped(earth)?.from_inertial), orbit)?;
        for (k, x) in elements.into_iter().enumerate() { self.start(k, x); }
        self.mu = orbit.mu;
        Some(())
    }

    /// The Earth-fixed frame stopped at the reference date.
    pub(crate) fn stopped(&self, earth: &Earth) -> Option<Frozen> {
        let toe = self.message.toe;
        (!toe.seconds.is_nan()).then(|| Frozen::new(earth.gcrf_to_itrf(toe.date, None), self.frame.below_gcrf()))
    }

    /// The message with these parameters; `None` without a reference date.
    pub fn message(&self) -> Option<Orbiting> {
        if self.message.toe.seconds.is_nan() { return None; }
        let v = &self.values;
        let elements = from_fn(|k| v[k]);
        let [_, a, dn, dn_rate, i, node, uc, us, rc, rs, ic, is, c0, c1, c2] = from_fn(|k| v[TIME + k]);
        let message = Broadcast { elements, rates: [a, i, node], motion: [dn, dn_rate], harmonics: [[uc, us], [rc, rs], [ic, is]], clock: [c0, c1, c2], ..self.message };
        Some(Orbiting { message, mu: self.mu })
    }

    /// Derivatives of position and velocity at the reference date by the six elements, and those of the elements by position and velocity, if there are any. `None` without that
    /// date or an orbit there.
    pub fn jacobians(&self, earth: &Earth) -> Option<(Matrix6, Option<Matrix6>)> {
        let satellite = self.message()?;
        let toe = satellite.message.toe.date;
        satellite.orbit_at(toe, &self.frame.from_earth(earth, toe))?;
        let by = by_elements(&satellite, self.frame, earth);
        Some((by, inverse(&by, 0.0)))
    }
}

/// Keplerian elements with the mean anomaly of an orbit that has this position and velocity in another frame. The rounding depends on the variables of the orbit.
fn elements_in((p, v): (Vector3, Vector3), orbit: &Orbit) -> Option<[f64; 6]> {
    let mut turned = Orbit::from_motion(orbit.variables, p, v, Vector3::ZERO, orbit.mu)?;
    if let Some(kind) = orbit.variables.angle() && turned.variables != orbit.variables {
        let angle = turned.angle(kind)?.0;
        turned = Orbit::new(orbit.variables, from_fn(|k| if k == 5 { angle } else { turned.values[k] }), orbit.mu)?;
    }
    let k = turned.convert(Variables::Keplerian(Anomaly::Mean))?;
    let mean = k.angle(Anomaly::Mean)?.0;
    Some(from_fn(|i| if i == 5 { mean } else { k.values[i] }))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_new_factory_has_no_satellite() {
        let factory = Factory::new(System::Gps, Message::Lnav, Calendar::Gps, Inertial::Gcrf, None);
        assert_eq!((factory.message.prn, factory.message.issue, factory.message.tgd), (0, 0, 0.0));
    }
}
