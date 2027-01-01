//! GLONASS satellites from their almanac, by the formulas of their interface document: Orekit's `GLONASSAnalyticalPropagator`.
use crate::attitude::State;
use crate::frames::dual::Timed;
use crate::lof::Number;
use crate::math::fast::{cbrt, cos, normalize_angle, sin_cos};
use crate::math::second::Second;
use crate::math::Vector3;
use crate::time::{Date, DateTime, Epoch, Scale, TimeOffset, Utc};
use std::f64::consts::PI;

const EARTH_RATE: f64 = 7.2921150e-5;
const MEAN_INCLINATION: f64 = 64.8;
const MEAN_PERIOD: f64 = 40544.0;
const J2: f64 = 1.08262575e-3;
const RADIUS: f64 = 6378136.0;
pub(crate) const MU: f64 = 3.986004418e14;
/// As the interface document gives it.
#[allow(clippy::approx_constant)]
const ICD_PI: f64 = 3.14159265358979;

/// The almanac of a satellite, in SI units and radians.
#[derive(Clone, Copy, Debug)]
pub struct Almanac {
    /// When the satellite passed its first ascending node of the day.
    pub date: Epoch,
    /// The same in seconds of the day in Moscow, as given.
    pub seconds: f64,
    /// The number of that day in its interval of four years, in the scale in which the almanac was given (N_A).
    pub day: i32,
    /// The number of that interval, the first of which began in 1996 (N_4).
    pub interval: i32,
    /// The number of the day in Moscow, from which the formulas count, whatever the scale of the almanac.
    start: i32,
    /// Longitude of that node.
    pub node: f64,
    /// Correction to the mean inclination.
    pub inclination: f64,
    pub perigee: f64,
    pub eccentricity: f64,
    /// Correction to the mean time between two nodes, and its rate per orbit.
    pub period: f64,
    pub period_rate: f64,
    /// What else the almanac says; the orbit does not depend on it.
    pub satellite: Satellite,
}

/// What an almanac says about a satellite besides its orbit.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Satellite {
    /// The number of its frequency.
    pub channel: i32,
    /// 0 is dead and 1 alive.
    pub health: i32,
    /// Corrections (s) from the time of GLONASS to UTC, from that of GPS to that of GLONASS, and from that of the satellite to that of GLONASS.
    pub glonass_to_utc: f64,
    pub gps_to_glonass: f64,
    pub clock: f64,
}

impl Almanac {
    /// `seconds` in the day in Moscow, then longitude of the node, correction to the inclination, argument of perigee, eccentricity, correction to the period
    /// and its rate. `None` if the seconds are not in a day; one of 86400 s may have one more. About the satellite it says nothing, see [`Almanac::about`].
    pub fn new(day: Date, seconds: f64, orbit: [f64; 6], utc: &Utc) -> Option<Self> { Self::in_scale(day, seconds, orbit, Scale::Glonass(utc), utc) }

    /// The same with day and seconds in another scale. The formulas count the days of Moscow all the same, but take the seconds as they are, as in Orekit.
    pub fn in_scale(day: Date, seconds: f64, orbit: [f64; 6], scale: Scale, utc: &Utc) -> Option<Self> {
        let time = TimeOffset::from_f64(seconds);
        if !time.is_finite() || !(0..=86400).contains(&time.seconds) { return None; }
        // more than a day is a leap second
        let s = time.seconds.min(86399);
        let second = TimeOffset { seconds: s % 60 + time.seconds - s, attos: time.attos };
        let date = scale.to_epoch(&DateTime { date: day, hour: (s / 3600) as i32, minute: (s % 3600 / 60) as i32, second });
        Some(Self::from_node(date, seconds, orbit, scale, utc))
    }

    /// From the date of the node and what the seconds of its day in Moscow are said to be, which need not fit together (Orekit's `GLONASSOrbitalElements`).
    /// The days are numbered in `scale`.
    pub fn from_node(date: Epoch, seconds: f64, [node, inclination, perigee, eccentricity, period, period_rate]: [f64; 6], scale: Scale, utc: &Utc) -> Self {
        let (interval, day) = numbered(date, scale);
        Self { date, seconds, day, interval, start: moscow_day(date, utc).0, node, inclination, perigee, eccentricity, period, period_rate, satellite: Satellite::default() }
    }

    /// With what it says about the satellite.
    pub fn about(self, satellite: Satellite) -> Self { Self { satellite, ..self } }

    /// Earth-fixed position, velocity and acceleration (m, s). NaN if the eccentricity is not that of an ellipse.
    pub fn state(&self, date: Epoch, utc: &Utc) -> State {
        let mean_period = MEAN_PERIOD + self.period;
        let t = self.elapsed(date, utc);
        let orbit = (t.v * (1.0 / mean_period)).floor();
        let (i, e) = (MEAN_INCLINATION / 180.0 * ICD_PI + self.inclination, self.eccentricity);
        let period = (orbit * 2.0 + 1.0) * self.period_rate + self.period + MEAN_PERIOD;
        let n = 1.0 / (period * (1.0 / (2.0 * ICD_PI)));
        let a = self.semi_major_axis(period, i);
        let flattening = 1.0 / (a * (-(e * e) + 1.0) * (1.0 / RADIUS));
        let flattening = flattening * flattening;
        let ci = cos(i);
        let node_rate = flattening * n * ci * (1.5 * J2) + EARTH_RATE;
        let perigee_rate = flattening * n * (-(ci * ci * 5.0) + 1.0) * (0.75 * J2);
        let node = (-(t * node_rate)).plus(self.node);
        let perigee = (-(t * perigee_rate)).plus(self.perigee);

        let half = tan(perigee * (1.0 / 2.0)) * ((-e + 1.0) * (1.0 / (e + 1.0))).sqrt();
        let at_node = -(half.atan() * 2.0);
        let first = perigee + at_node - at_node.sin_cos().0 * e;
        let since_node = (t.plus(-(orbit * mean_period))).plus(-(orbit * orbit * self.period_rate));
        let latitude = first + since_node * n;

        let (s, c) = perigee.sin_cos();
        let (h, l) = (s * e, c * e);
        let (d1, d2) = (waves(a, i, h, l, first), waves(a, i, h, l, latitude));
        let corrected = |x: Second, k: usize| x + d2[k] - d1[k];
        let (a, h, l) = (corrected(Second::constant(a), 0), corrected(h, 1), corrected(l, 2));
        let (node, i, latitude) = (corrected(node, 3), corrected(Second::constant(i), 4), corrected(latitude, 5));
        let e = (h * h + l * l).sqrt();
        // as in Orekit: a perigee at the node, where h is 0, becomes one at a right angle to it (finding F185)
        let perigee = if e.v == 0.0 { Second::ZERO } else if l.v == e.v { Second::constant(0.5 * ICD_PI) }
            else if l.v == -e.v { Second::constant(-0.5 * ICD_PI) } else { h.atan2(l) };
        let x = eccentric_anomaly(latitude - perigee, e);
        let (s, c) = x.sin_cos();
        let truth = (s * (-e.square()).plus(1.0).sqrt()).atan2(c - e);
        let latitude = truth + perigee;
        let r = a * (-(e * e)).plus(1.0) / (e * truth.sin_cos().1).plus(1.0);
        let (s, c) = latitude.sin_cos();
        let (x, y) = (c * r, s * r);
        let ((sn, cn), (si, ci)) = (node.sin_cos(), i.sin_cos());
        let p = [x * cn - y * sn * ci, x * sn + y * cn * ci, y * si];
        let part = |f: fn(&Second) -> f64| Vector3::new(f(&p[0]), f(&p[1]), f(&p[2]));
        State { position: part(|x| x.v), velocity: part(|x| x.d), acceleration: part(|x| x.dd) }
    }

    /// Time since the node of the almanac, counted in days of Moscow that all have 86400 seconds.
    fn elapsed(&self, date: Epoch, utc: &Utc) -> Second {
        let (day, seconds) = moscow_day(date, utc);
        let days = day - self.start;
        // an almanac of another interval of four years is at most two years away
        let cycle = if self.start == 27 { 1460 } else { 1461 };
        let days = days - (days as f32 / cycle as f32 + 0.5).floor() as i32 * cycle;
        Second { v: seconds - self.seconds + 86400.0 * days as f64, d: 1.0, dd: 0.0 }
    }

    /// The semi-major axis for which the time between two nodes is `period`. NaN if there is none, for eccentricities close to 1, where Orekit never
    /// returns (F357 in docs/UPSTREAM-FINDINGS.md).
    fn semi_major_axis(&self, period: f64, i: f64) -> f64 {
        let e = self.eccentricity;
        let si = sin_cos(i).0;
        let open = -(e * e) + 1.0;
        let along = e * cos(self.perigee) + 1.0;
        let square = along * along;
        let (mut kepler, mut last) = (period, 0.0);
        for _ in 0..10_000 {
            let t = kepler * (1.0 / (2.0 * ICD_PI));
            let a = cbrt(t * t * MU);
            let flattening = 1.0 / (a * open * (1.0 / RADIUS));
            let first = -(si * si * 2.5) + 2.0;
            let sum = first * (open.sqrt() * open * (1.0 / square)) + square * along * (1.0 / open);
            kepler = period * (1.0 / (-(flattening * flattening * J2 * 1.5 * sum) + 1.0));
            if (a - last).abs() <= 0.01 || a.is_nan() { return a; }
            last = a;
        }
        f64::NAN
    }
}

/// The interval of four years that a date is in, and the number of its day there, both beginning at 1.
fn numbered(date: Epoch, scale: Scale) -> (i32, i32) {
    let interval = (scale.to_date_time(date).date.year - 1996) / 4 + 1;
    let first = DateTime { date: Date { year: 1996 + 4 * (interval - 1), month: 1, day: 1 }, hour: 0, minute: 0, second: TimeOffset::ZERO };
    (interval, (date.since(scale.to_epoch(&first)) / 86400.0) as i32 + 1)
}

/// Number of the day in its interval of four years and seconds in that day, in Moscow.
fn moscow_day(date: Epoch, utc: &Utc) -> (i32, f64) {
    let t = Scale::Utc(utc).to_date_time(date);
    let hour = t.hour + 3;
    let year = Date::from_j2000_day(t.date.j2000_day() + hour / 24).year;
    let seconds = (TimeOffset::new(((hour % 24) * 3600 + t.minute * 60) as i64, 0) + t.second).to_f64();
    let first = DateTime { date: Date { year: 1996 + (year - 1996) / 4 * 4 - 1, month: 12, day: 31 }, hour: 21, minute: 0, second: TimeOffset::ZERO };
    ((date.since(Scale::Utc(utc).to_epoch(&first)) / 86400.0) as i32 + 1, seconds)
}

/// Periodic changes by the flattening of the Earth: semi-major axis, h, l, node, inclination and latitude.
fn waves(a: f64, i: f64, h: Second, l: Second, latitude: Second) -> [Second; 6] {
    let ratio = 1.0 / (a * (1.0 / RADIUS));
    let b = ratio * ratio * (1.5 * J2);
    let (si, ci) = sin_cos(i);
    let (si2, ci2) = (si * si, ci * ci);
    let sum = |(sa, ca): (Second, Second), (sb, cb): (Second, Second)| (Second::combine([sa, ca], [cb, sb]), Second::combine([ca, -sa], [cb, sb]));
    let once = latitude.sin_cos();
    let twice = sum(once, once);
    let (thrice, four) = (sum(once, twice), sum(twice, twice));
    let ((s1, c1), (s2, c2), (s3, c3), (s4, c4)) = (once, twice, thrice, four);
    let (hs1, hc1, ls1, lc1) = (h * s1, h * c1, l * s1, l * c1);
    let (hs2, hc2, ls2, lc2) = (h * s2, h * c2, l * s2, l * c2);
    let (hs3, hc3, ls3, lc3) = (h * s3, h * c3, l * s3, l * c3);
    let (hs4, hc4, ls4, lc4) = (h * s4, h * c4, l * s4, l * c4);
    let k = -(si2 * 1.5) + 1.0;
    let (third, sixth, part, ninth) = (7.0 / 3.0, 7.0 / 6.0, 7.0 / 24.0, 49.0 / 72.0);
    let across = ls1 * 3.5 - hc1 * 2.5 - s2 * 0.5 - ls3 * sixth + hc3 * sixth;
    let da = (lc1 + hs1) * (b * 2.0 * k) + (hs1 * 0.5 - lc1 * 0.5 + c2 + lc3 * 3.5 + hs3 * 3.5) * (b * si2);
    let dh = (s1 + ls2 * 1.5 - hc2 * 1.5) * (b * k) - (s1 - s3 * third + ls2 * 5.0 - ls4 * 8.5 + hc4 * 8.5 + hc2) * (b * si2 * 0.25)
        + -(ls2 * ci2 * b * 0.5);
    let dl = (c1 + lc2 * 1.5 + hs2 * 1.5) * (b * k) - (-c1 - c3 * third - hs2 * 5.0 - lc4 * 8.5 - hs4 * 8.5 + lc2) * (b * si2 * 0.25)
        + hs2 * ci2 * b * 0.5;
    let di = (-lc1 + hs1 + c2 + lc3 * third + hs3 * third) * (b * si * ci * 0.5);
    let dm = (ls1 * 1.75 - hc1 * 1.75) * (b * 2.0 * k) + (-(hc1 * part) - ls1 * part - hc3 * ninth + ls3 * ninth + s2 * 0.25) * (b * si2 * 3.0)
        + across * (b * ci2);
    [da * a, dh, dl, across * (-b * ci), di, dm]
}

fn tan(x: Second) -> Second {
    let t = crate::math::fast::tan(x.v);
    let slope = 1.0 + t * t;
    x.compose([t, slope, 2.0 * slope * t])
}

fn cube_root(x: Second) -> Second {
    let c = cbrt(x.v);
    x.compose([c, 1.0 / (3.0 * (c * c)), -1.0 / (4.5 * (c * c) * x.v)])
}

/// Kepler's equation as Orekit solves it here, with other rounding and other terms than for other orbits.
fn eccentric_anomaly(mean: Second, e: Second) -> Second {
    const K1: f64 = 3.0 * PI + 2.0;
    const K2: f64 = PI - 1.0;
    const K3: f64 = 6.0 * PI - 1.0;
    const A: f64 = 3.0 * K2 * K2 / K1;
    const B: f64 = K3 * K3 / (6.0 * K1);
    let m = Second { v: normalize_angle(mean.v, 0.0), ..mean };
    let mut x = if m.v.abs() < f64::MIN_POSITIVE { m } else if m.v.abs() < 1.0 / 6.0 { m + (cube_root(m * 6.0) - m) * e } else if m.v < 0.0 {
        let w = m.plus(PI);
        m + ((w * -A / w.plus(-B)).plus(-PI) - m) * e
    } else {
        let w = m.plus(-PI);
        m + ((w * A / w.plus(B)).plus(PI) - m) * e
    };
    let open = (-e).plus(1.0);
    let safe = open.v + x.v * x.v / 6.0 >= 0.1;
    for _ in 0..2 {
        let (s, c) = x.sin_cos();
        let bend = s * e;
        let (f, slope) = if safe { (x - bend - m, -(c * e).plus(-1.0)) } else {
            let half = (x * 0.5).sin_cos().0;
            (minus_e_sin(x, e) - m, half * half * (e * 2.0) + open)
        };
        let step = f * slope / (f * 0.5 * bend - slope * slope);
        let w = slope + step * 0.5 * (bend + step * bend * (1.0 / 3.0));
        let slope = slope + step * (bend + step * 0.5 * bend);
        x = x - (f - step * (slope - w)) / slope;
    }
    x.plus(mean.v - m.v)
}

/// x - e sin(x) without cancellation.
#[cold]
fn minus_e_sin(x: Second, e: Second) -> Second {
    let mut sum = x.sin_cos().0 * (-e).plus(1.0);
    let square = -x * x;
    let (mut term, mut d) = (x, 0.0);
    while !sum.v.is_nan() {
        d += 2.0;
        term = term * (square / Second::constant(d * (d + 1.0)));
        let last = sum.v;
        sum = sum - term;
        if sum.v.to_bits() == last.to_bits() { break; }
    }
    sum
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_small_difference_from_a_sine() {
        for (x, e) in [(0.5f64, 0.3f64), (1e-3, 0.999), (-0.2, 0.9)] {
            let found = minus_e_sin(Second::constant(x), Second::constant(e)).v;
            // x - sin(x) as a series
            let less = x.powi(3) / 6.0 - x.powi(5) / 120.0 + x.powi(7) / 5040.0 - x.powi(9) / 362880.0;
            let sure = (1.0 - e) * x.sin() + less;
            assert!((found / sure - 1.0).abs() < 1e-9, "{x} {e}: {found} {sure}");
        }
    }
}
