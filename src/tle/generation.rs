//! Two-line elements for a state, and their text.
use crate::orbits::not_closed;
use crate::analytical::above;
use crate::errors::{Error, Orekit};
use super::{Sgp4, Tle, MU};
use crate::analytical::brouwer_lyddane::{equinoctial, state};
use crate::analytical::{mean_elements, Search};
use crate::math::fast::{cbrt, log10, normalize_angle, pow, rint, to_degrees};
use crate::math::Vector3;
use crate::orbits::{Anomaly, Elements, Equinoctial, Keplerian};
use crate::time::{Date, Epoch, Scale, TimeOffset, Utc};
use std::f64::consts::{PI, TAU};

impl Tle {
    /// No semi-major axis may be smaller (m).
    pub(crate) const RADIUS: f64 = 6378135.0;
    /// When Orekit's `FixedPointTleGenerationAlgorithm` stops.
    pub const SEARCH: Search = Search { tolerance: 1.0e-10, limit: 100 };

    /// Elements whose position (m) and velocity (m/s) in TEME are these at `epoch`; the drag term and the numbers of the element set come from `template`. Drag has no effect at the epoch itself.
    pub fn from_state(template: &Tle, epoch: Epoch, p: Vector3, v: Vector3, utc: &Utc, search: Search) -> Result<Self, Error> {
        Self::from_orbit(template, epoch, None, p, v, utc, search)
    }

    /// The same for an orbit whose semi-major axis is `a` with its own gravitational coefficient. That is what Orekit compares with the radius of the Earth.
    pub(crate) fn from_orbit(template: &Tle, epoch: Epoch, a: Option<f64>, p: Vector3, v: Vector3, utc: &Utc, search: Search) -> Result<Self, Error> {
        Ok(template.with_elements(&Self::mean_of(template, epoch, a, p, v, utc, search)?, epoch, utc))
    }

    /// Only the elements, with angles as the search leaves them.
    pub(crate) fn mean_of(template: &Tle, epoch: Epoch, a: Option<f64>, p: Vector3, v: Vector3, utc: &Utc, search: Search) -> Result<Keplerian, Error> {
        above(a.unwrap_or_else(|| { let r = p.norm(); r / (2.0 - r * v.norm_sq() / MU) }), Self::RADIUS)?;
        let given = Keplerian::from_state(p, v, MU, Anomaly::Eccentric)?;
        if given.a < 0.0 { return Err(not_closed("EquinoctialOrbit")); }
        let theory = |mean: Keplerian| {
            let (p, v) = Sgp4::new(template.with_elements(&mean, epoch, utc)).at(epoch)?;
            let r = p.norm();
            let w = p.cross(v).normalize();
            let e = Equinoctial::from_state(p, v, MU, Anomaly::True)?;
            Ok([r / (2.0 - r * v.norm_sq() / MU), e.ex, e.ey, -w.y / (1.0 + w.z), w.x / (1.0 + w.z), e.longitude])
        };
        mean_elements("TLE", given, equinoctial(&given), 0.0, search, theory, |x| {
            let (p, v) = state(x, MU);
            Keplerian::from_state(p, v, MU, Anomaly::Eccentric)
        })
    }

    /// Semi-major axis (m) that goes with the mean motion.
    pub fn semi_major_axis(&self) -> f64 { cbrt(MU / (self.mean_motion * self.mean_motion)) }

    /// The same satellite with other mean elements.
    fn with_elements(&self, k: &Keplerian, epoch: Epoch, utc: &Utc) -> Self {
        let n = (MU / k.a.abs()).sqrt() / k.a.abs();
        let anomaly = k.angle(Anomaly::Mean);
        let turns = ((normalize_angle(anomaly, PI) + epoch.since(self.epoch) * n) / TAU).floor();
        let [pa, raan, mean_anomaly] = [k.perigee, k.node, anomaly].map(|x| normalize_angle(x, PI));
        Self { epoch, epoch_utc: Scale::Utc(utc).to_date_time(epoch), mean_motion: n, e: k.e, i: k.i, pa, raan, mean_anomaly, revolution: (self.revolution as f64 + turns) as i32, ..self.clone() }
    }

    /// Both lines, with the satellite's designations and the type of ephemeris from another first line. An error if something does not fit.
    pub fn lines(&self, first: &str) -> Result<[String; 2], Error> { self.written(first, |x, unit| x * unit / PI) }

    /// `half_turns` gives an angle that is multiplied by a number of seconds in units of half a turn.
    pub(super) fn written(&self, first: &str, half_turns: impl Fn(f64, f64) -> f64) -> Result<[String; 2], Error> {
        let (Some(head), Some(satellite), Some(kind)) = (first.get(..18), first.get(2..7), first.get(62..63)) else { return Err(Error::refused("the first line with the designations is too short")) };
        // there is no letter for more
        if self.satellite >= 340_000 { return Err(Error::new(Orekit::TleInvalidParameter, [self.satellite.into(), "satelliteNumber-1".into(), "null".into()])); }
        let put = |name, text: String, with, size| self.padded(name, text, with, size);
        let degrees = |name, angle: f64| put(name, format!("{:.4}", to_degrees(angle)), ' ', 8);
        let t = self.epoch_utc;
        let seconds = TimeOffset { seconds: (t.hour * 3600 + t.minute * 60) as i64 + t.second.seconds, attos: t.second.attos }.to_f64();
        let (mut day, mut fraction) = (t.date.j2000_day(), rint(31250.0 * seconds / 27.0) as i64);
        if fraction >= 100_000_000 { (day, fraction) = (day + 1, fraction - 100_000_000); }
        let date = Date::from_j2000_day(day);
        let of_year = day - Date { year: date.year - 1, month: 12, day: 31 }.j2000_day();
        let slope = format!("{:.8}", half_turns(self.mean_motion_dot, 1.86624e9));
        // no zero before the point
        let slope = if let Some(rest) = slope.strip_prefix("-0.") { format!("-.{rest}") } else if slope.starts_with("0.") { slope[1..].to_string() } else { slope };
        let one = [head, &put("year", (date.year % 100).to_string(), '0', 2)?, &put("day", of_year.to_string(), '0', 3)?, ".", &put("fraction", fraction.to_string(), '0', 8)?, " ",
            &put("meanMotionFirstDerivative", slope, ' ', 10)?, " ", &put("meanMotionSecondDerivative", exponential(half_turns(self.mean_motion_ddot, 5.3747712e13)), ' ', 8)?, " ",
            &put("B*", exponential(self.bstar), ' ', 8)?, " ", kind, " ", &put("elementNumber", self.element_number.to_string(), ' ', 4)?].concat();
        let two = ["2 ", satellite, " ", &degrees("inclination", self.i)?, " ", &degrees("raan", self.raan)?, " ", &put("eccentricity", (rint(self.e * 1.0e7) as i32).to_string(), '0', 7)?, " ",
            &degrees("pa", self.pa)?, " ", &degrees("meanAnomaly", self.mean_anomaly)?, " ", &put("meanMotion", format!("{:.8}", half_turns(self.mean_motion, 43200.0)), ' ', 11)?,
            &put("revolutionNumberAtEpoch", self.revolution.to_string(), ' ', 5)?].concat();
        Ok([one, two].map(|line| format!("{line}{}", super::elements::checksum(&line))))
    }

    /// A text at the right of a field, which it must not exceed.
    fn padded(&self, name: &str, text: String, with: char, size: usize) -> Result<String, Error> {
        if text.len() > size { return Err(Error::new(Orekit::TleInvalidParameter, [self.satellite.into(), name.into(), text.into()])); }
        Ok(std::iter::repeat_n(with, size - text.len()).chain(text.chars()).collect())
    }
}

/// Five digits with an implied leading point, and the exponent.
fn exponential(d: f64) -> String {
    let size = d.abs();
    let digits = |exponent: i32| (size * pow(10.0, (5 - exponent) as f64) + 0.5).floor() as i64;
    let mut exponent = if size < 1.0e-9 { -9 } else { log10(size).ceil() as i32 };
    let mut mantissa = digits(exponent);
    if mantissa == 0 { exponent = 0; } else if mantissa > 99999 {
        exponent += 1;
        mantissa = digits(exponent);
    }
    format!("{}{mantissa:05}{}{}", if d < 0.0 { '-' } else { ' ' }, if exponent <= 0 { '-' } else { '+' }, exponent.abs())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn elements_come_back_from_their_state_and_lines() {
        let utc = Utc::parse_tai_utc_dat(" 1972 JAN  1 =JD 2441317.5  TAI-UTC=  10.0       S + (MJD - 41317.) X 0.0      S").unwrap();
        let lines = ["1 25544U 98067A   08264.51782528 -.00002182  00000-0 -11606-4 0  2927", "2 25544  51.6416 247.4627 0006703 130.5360 325.0288 15.72125391563537"];
        let tle = Tle::parse(lines[0], lines[1], &utc).unwrap();
        assert_eq!(tle.lines(lines[0]).unwrap(), lines);
        let without_drag = Tle { bstar: 0.0, ..tle.clone() };
        let (p, v) = Sgp4::new(without_drag).at(tle.epoch).unwrap();
        let again = Tle::from_state(&tle, tle.epoch, p, v, &utc, Tle::SEARCH).unwrap();
        assert_eq!(again.lines(lines[0]).unwrap(), lines);
        assert!((again.mean_motion / tle.mean_motion - 1.0).abs() < 1e-9 && (again.e - tle.e).abs() < 1e-9);
        assert!(Tle::from_state(&tle, tle.epoch, p.scale(0.5), v, &utc, Tle::SEARCH).is_err());
    }
}
