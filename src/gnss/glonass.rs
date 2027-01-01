//! Numerical propagation of GLONASS satellites, as their interface document describes it: central attraction, flattening of the
//! Earth, and the pull of the Moon and Sun, integrated with the classical Runge-Kutta method at a fixed step.
use super::StateMessage;
use crate::analytical::spread;
use crate::math::fast::{atan2, cos, sin_cos};
use crate::math::Vector3;
use crate::orbits::{convert_anomaly, Anomaly};
use crate::propagation::observed::Host;
use crate::propagation::{classical, Problem, Recording, Step};
use crate::time::{Date, DateTime, Epoch, Scale, TimeOffset, Utc};

pub(crate) const MU: f64 = 3.986004418e14;
const J2: f64 = 1.08262575e-3;
const RADIUS: f64 = 6378136.0;
const EARTH_RATE: f64 = 7.2921151467e-5;
/// As the interface document gives it.
#[allow(clippy::approx_constant)]
const PI: f64 = 3.14159265358979;

type State = [f64; 6];

/// How to propagate.
#[derive(Clone, Copy, Debug)]
pub struct Settings {
    /// Integration step (s).
    pub step: f64,
    /// Attraction of the Moon and the Sun (m^3/s^2), used for messages whose accelerations are all zero; the others give the
    /// acceleration caused by both bodies, which is then kept.
    pub moon: f64,
    pub sun: f64,
}

/// Earth-fixed states of every satellite at every date, in the frame PZ-90.11: `out` holds all dates of the first satellite, then
/// of the second and so on. Integration goes from the message to the first date, on to the second and so on, so dates should be in
/// order. NaN where that fails.
pub fn propagate(satellites: &[StateMessage], utc: &Utc, settings: Settings, dates: &[Epoch], out: &mut [State], threads: usize) {
    spread(satellites, out, dates.len(), threads, |satellite, out| {
        let mut days = Days::new(utc, satellite.date);
        let (mut now, mut y) = (satellite.date, initial(satellite, &mut days));
        let mut pull = Pull::new(satellite, &settings, &mut days);
        for (date, out) in dates.iter().zip(out) {
            if now != *date {
                y = integrate(&mut pull, &mut days, now, y, date.since(now), settings.step.abs());
                now = *date;
            }
            *out = to_fixed(satellite, &mut days, now, &y);
        }
    });
}

/// Day in the four-year intervals of GLONASS time (Moscow time), which are kept between calls.
struct Days<'a> { utc: &'a Utc, year: i32, start: Epoch, next: Epoch }

impl<'a> Days<'a> {
    fn new(utc: &'a Utc, near: Epoch) -> Self {
        let mut days = Self { utc, year: 0, start: near, next: near };
        days.locate(near);
        days
    }

    fn locate(&mut self, date: Epoch) {
        let moscow = date.0 + self.utc.offset_from_tai(date) + TimeOffset::new(3 * 3600 + 43200, 0);
        // the calendar is the same after 400 years, which keeps absurd dates within its range
        let day = moscow.seconds.div_euclid(86400).clamp(-700_000, 2_900_000);
        let year = Date::from_j2000_day(day as i32).year;
        self.year = 1996 + (year - 1996) / 4 * 4;
        // midnight in Moscow is 21:00 UTC
        let midnight = |year| DateTime::new(year - 1, 12, 31, 21, 0, 0.0).ok().map_or(Epoch(TimeOffset::NAN), |t| Scale::Utc(self.utc).to_epoch(&t));
        (self.start, self.next) = (midnight(self.year), midnight(self.year + 4));
    }

    /// Greenwich mean sidereal time (rad) at the start of the day, and the Julian date of that start.
    fn sidereal(&mut self, date: Epoch) -> (f64, f64) {
        if date.0 < self.start.0 || date.0 >= self.next.0 { self.locate(date); }
        // leap seconds since the start of the interval count, so that a day can start one second early
        let day = (date.since(self.start) / 86400.0) as i32 + 1;
        let jd = (1461 * ((self.year - 1996) / 4) + day) as f64 + 2450082.5;
        let days = jd - 2451545.0;
        let angle = 2.0 * PI * (0.7790572732640 + 1.00273781191135448 * days);
        // days over the seconds in a century, as in Orekit: this loses the precession, 0.3 degrees since 2000 (finding F34)
        let t = days / 3155760000.0;
        let t2 = t * t;
        let t3 = t2 * t;
        (angle + 7.03270726e-8 + t * 2.23603658710194e-2 + t2 * 6.7465784654e-6 - t3 * 2.1332e-12 - t2 * t2 * 1.452308e-10 - t2 * t3 * 1.784e-13, jd)
    }
}

fn initial(m: &StateMessage, days: &mut Days) -> State {
    let (s, c) = sin_cos(days.sidereal(m.date).0 + EARTH_RATE * (m.time - 10800.0));
    let [p, v, _] = m.state;
    let (x, y) = (p[0] * c - p[1] * s, p[0] * s + p[1] * c);
    [x, y, p[2], v[0] * c - v[1] * s - EARTH_RATE * y, v[0] * s + v[1] * c + EARTH_RATE * x, v[2]]
}

/// Like Orekit, this adds the time since the start of the first day to the sidereal time of the current day, which is wrong by
/// one degree per midnight in between (finding F31).
fn to_fixed(m: &StateMessage, days: &mut Days, date: Epoch, state: &State) -> State {
    let (s, c) = sin_cos(days.sidereal(date).0 + EARTH_RATE * (m.time + date.since(m.date) - 10800.0));
    let [x0, y0, z, vx, vy, vz] = *state;
    let (x, y) = (x0 * c + y0 * s, -x0 * s + y0 * c);
    [x, y, z, vx * c + vy * s + EARTH_RATE * y, -vx * s + vy * c - EARTH_RATE * x, vz]
}

/// Acceleration by the Moon and the Sun.
enum Pull {
    /// From the message; the last sidereal time and its result are kept.
    Broadcast { fixed: [f64; 3], turned: f64, last: (f64, [f64; 3]) },
    /// Unit vectors to both bodies when the message was sent, their distances, and their attraction.
    Bodies([([f64; 3], f64, f64); 2]),
}

impl Pull {
    fn new(m: &StateMessage, settings: &Settings, days: &mut Days) -> Self {
        if m.state[2] != [0.0; 3] {
            return Self::Broadcast { fixed: m.state[2], turned: EARTH_RATE * (m.time - 10800.0), last: (f64::NAN, [0.0; 3]) };
        }
        let jd = days.sidereal(m.date).1;
        let t = (jd + (m.time - 10800.0) / 86400.0 - 2451545.0) / 36525.0;
        let ((moon, moon_distance), (sun, sun_distance)) = (moon(t), sun(t));
        Self::Bodies([(moon, moon_distance, settings.moon), (sun, sun_distance, settings.sun)])
    }

    fn at(&mut self, days: &mut Days, date: Epoch, p: [f64; 3]) -> [f64; 3] {
        match self {
            Self::Broadcast { fixed: [x, y, z], turned, last } => {
                let sidereal = days.sidereal(date).0;
                if sidereal != last.0 {
                    let (s, c) = sin_cos(sidereal + *turned);
                    *last = (sidereal, [*x * c - *y * s, *x * s + *y * c, *z]);
                }
                last.1
            }
            Self::Bodies(bodies) => {
                let [a, b] = bodies.map(|(u, distance, mu)| {
                    let inverse = 1.0 / distance;
                    let g = mu * (inverse * inverse);
                    let d: [f64; 3] = std::array::from_fn(|k| u[k] - p[k] * inverse);
                    let square = Vector3::new(d[0], d[1], d[2]).norm_sq();
                    let cube = square.sqrt() * square;
                    std::array::from_fn::<_, 3, _>(|k| g * (d[k] / cube - u[k]))
                });
                std::array::from_fn(|k| a[k] + b[k])
            }
        }
    }
}

/// Sine and cosine of the true anomaly, and distance over semi-major axis.
fn on_ellipse(mean: f64, e: f64) -> (f64, f64, f64) {
    let x = convert_anomaly(Anomaly::Mean, mean, e, Anomaly::Eccentric);
    let (s, c) = sin_cos(x);
    let (sv, cv) = sin_cos(atan2((1.0 - e * e).sqrt() * s, c - e));
    (sv, cv, 1.0 - e * cos(x))
}

/// Direction and distance of the Moon, `t` in Julian centuries since 2000.
fn moon(t: f64) -> ([f64; 3], f64) {
    let t2 = t * t;
    let (se, ce) = sin_cos(0.4090926006 - 0.0002270711 * t);
    let (sg, cg) = sin_cos(1.4547885346 + 71.0176852437 * t - 0.0001801481 * t2);
    let (so, co) = sin_cos(2.1824391966 - 33.7570459536 * t + 0.0000362262 * t2);
    let mean = 2.3555557435 + 8328.6914257190 * t + 0.0001545547 * t2;
    let (si, ci) = sin_cos(0.0898041080);
    let (psi, eta) = (co * si, so * si);
    let star = 1.0 - co * co * (1.0 - ci);
    let e11 = so * co * (1.0 - ci);
    let e12 = 1.0 - so * so * (1.0 - ci);
    let (n11, n12) = (star * ce - psi * se, e11 * ce + eta * se);
    let (p11, p12) = (star * se + psi * ce, e11 * se - eta * ce);
    let (sv, cv, distance) = on_ellipse(mean, 0.054900489);
    let (s, c) = (sv * cg + cv * sg, cv * cg - sv * sg);
    ([e11 * s + e12 * c, n11 * s + n12 * c, p11 * s + p12 * c], 3.84385243e8 * distance)
}

/// Direction and distance of the Sun.
fn sun(t: f64) -> ([f64; 3], f64) {
    let t2 = t * t;
    let (se, ce) = sin_cos(0.4090926006 - 0.0002270711 * t);
    let (sw, cw) = sin_cos(-7.6281824375 + 0.0300101976 * t + 0.0000079741 * t2);
    let (sv, cv, distance) = on_ellipse(6.2400601269 + 628.3019551714 * t - 0.0000026820 * t2, 0.016719);
    let s = sv * cw + cv * sw;
    ([cv * cw - sv * sw, ce * s, se * s], 1.49598e11 * distance)
}

fn slope(pull: &mut Pull, days: &mut Days, date: Epoch, y: &State) -> State {
    let p = [y[0], y[1], y[2]];
    let r = Vector3::new(p[0], p[1], p[2]).norm();
    let inverse = 1.0 / r;
    let u = p.map(|x| x * inverse);
    let g = MU * (1.0 / (r * r));
    let ro = RADIUS * inverse;
    let flattening = -1.5 * J2 * g * ro * ro;
    let a = pull.at(days, date, p);
    let zz = 5.0 * u[2] * u[2];
    // Orekit adds to zeros, so that no zero is negative
    std::array::from_fn(|k| if k < 3 { 0.0 + y[k + 3] } else { 0.0 + u[k - 3] * (-g + flattening * (if k == 5 { 3.0 } else { 1.0 } - zz)) + a[k - 3] })
}

/// State a time `end` after `start`, NaN if the interval is too short or too long to integrate over.
fn integrate(pull: &mut Pull, days: &mut Days, start: Epoch, mut y: State, end: f64, step: f64) -> State {
    let bad = [f64::NAN; 6];
    let ulp = end.abs().next_up() - end.abs();
    // the limit on the number of steps is not in Orekit, which goes on for ever
    let steps = end.abs() / step;
    if steps.is_nan() || steps > 1e8 || end.abs() < 1000.0 * ulp || y.iter().any(|x| x.is_nan()) { return bad; }
    let (mut t, mut h) = (0.0, step.copysign(end));
    let past = |t: f64| if end > 0.0 { t >= end } else { t <= end };
    if past(h) { h = end; }
    let mut k0 = slope(pull, days, start, &y);
    loop {
        y = classical(t, &y, h, k0, |t, y| slope(pull, days, start.shifted(t), y)).0;
        if y.iter().any(|x| x.is_nan()) { return bad; }
        t += h;
        if (t - end).abs() < ulp { return y; }
        k0 = slope(pull, days, start.shifted(t), &y);
        if past(t + h) { h = end - t; }
    }
}

/// A satellite on its way from a date, with a mass that does not change.
pub(crate) struct Course<'a> { days: Days<'a>, pull: Pull, start: Epoch, pub recording: Option<Recording<7>> }

impl<'a> Course<'a> {
    pub fn new(message: &StateMessage, utc: &'a Utc, settings: &Settings, start: Epoch, keep: bool) -> Self {
        let mut days = Days::new(utc, message.date);
        Self { pull: Pull::new(message, settings, &mut days), days, start, recording: keep.then(Recording::default) }
    }
}

impl Problem<7> for Course<'_> {
    fn slope(&mut self, t: f64, &[x, y, z, vx, vy, vz, _]: &[f64; 7]) -> [f64; 7] {
        let [a, b, c, d, e, f] = slope(&mut self.pull, &mut self.days, self.start.shifted(t), &[x, y, z, vx, vy, vz]);
        [a, b, c, d, e, f, 0.0]
    }
    fn accepted(&mut self, step: &mut Step<7>) {
        let Some(mut recording) = self.recording.take() else { return };
        recording.accept(step, self);
        self.recording = Some(recording);
    }
}

impl Host<7> for Course<'_> {
    fn noted(&mut self, t: f64) { if let Some(r) = &mut self.recording { r.event(t); } }
    fn adopt(&mut self, new: &crate::propagator::State) -> Result<[f64; 7], crate::errors::Error> { Ok(new.row()) }
    fn resumed(&mut self, _: f64, _: &[f64; 7]) { if let Some(r) = &mut self.recording { r.cut(); } }
}

/// Inertial position and velocity when the message was sent.
pub(crate) fn sent(message: &StateMessage, utc: &Utc) -> State { initial(message, &mut Days::new(utc, message.date)) }

/// Earth-fixed ones for inertial ones at a date.
pub(crate) fn fixed(message: &StateMessage, utc: &Utc, date: Epoch, state: &State) -> State { to_fixed(message, &mut Days::new(utc, date), date, state) }
