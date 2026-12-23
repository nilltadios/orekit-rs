//! Measurements with their derivatives with respect to the state of the satellite. Their values are rounded differently from those
//! without derivatives, as in Orekit.
use super::{has_other_forces, ulp, Kind, Observer, Satellite, C, PER_C};
use crate::frames::dual::Timed;
use crate::frames::Earth;
use crate::geodetic;
use crate::lof::Number;
use crate::math::fast::normalize_angle;
use crate::math::gradient::{Gradient, Real, Triple};
use crate::math::quaternion::{apply, revert, turned};
use crate::math::{Rotation, Vector3};
use crate::time::Epoch;

pub(super) type G = Gradient<6>;
pub(super) type V = Triple<G>;

pub(super) fn number(v: f64) -> G { Gradient { v, d: [0.0; 6] } }
pub(super) fn quaternion(q: Rotation) -> [G; 4] { [q.q0, q.q1, q.q2, q.q3].map(number) }

/// A date that depends on the state: `shift` holds the derivatives (s) and has no value.
#[derive(Clone, Copy)]
pub(super) struct Moment { pub date: Epoch, shift: G }

impl Moment {
    fn later(self, dt: G) -> Self { Self { date: self.date.shifted(dt.v), shift: self.shift + Gradient { v: 0.0, ..dt } } }
    fn since(self, b: Self) -> G { self.shift - b.shift + number(self.date.since(b.date)) }
}

/// Position, velocity and acceleration, at a date.
#[derive(Clone, Copy)]
pub(super) struct Orbit { pub date: Moment, pub p: V, v: V, a: V, mu: f64 }

impl Orbit {
    pub fn of(s: &Satellite) -> Self {
        Self { date: Moment { date: s.date, shift: G::ZERO }, p: V::variables(0, s.position), v: V::variables(3, s.velocity), a: s.acceleration.into(), mu: s.mu }
    }
    pub fn shifted(self, dt: G) -> Option<Self> {
        let date = self.date.later(dt);
        if dt == G::ZERO { return Some(Self { date, ..self }); }
        let mu = number(self.mu);
        let (p, v) = two_body(self.p, self.v, mu, dt)?;
        let now = |v: V| { let [x, y, z] = v.0; Vector3::new(x.v, y.v, z.v) };
        if !has_other_forces(now(self.p), now(self.a), self.mu) { return Some(Self { date, p, v, a: Triple([G::ZERO; 3]), ..self }); }
        let r = self.p.norm();
        let other = self.a + self.p.scale(mu / (r.square() * r));
        let (q, w) = (other.scale(dt.square() / 2.0) + p, other.scale(dt) + v);
        let r2 = q.norm_sq();
        Some(Self { date, p: q, v: w, a: other + p.scale(-mu / (r2.sqrt() * r2)), ..self })
    }
    fn position(self, at: Moment) -> Option<V> { Some(self.shifted(at.since(self.date))?.p) }
    /// First to the date itself, then on by what depends on the state.
    fn at(self, date: Moment) -> Option<Self> {
        let whole = date.date.since_exact(self.date.date);
        let rest = date.since(self.date) - number(whole.to_f64());
        let there = self.shifted(number(whole.to_f64()))?;
        Self { date: Moment { date: self.date.date.shifted_exact(whole), ..self.date }, ..there }.shifted(rest)
    }
}

/// See [`crate::orbits::cartesian::shifted`].
fn two_body(p: V, v: V, mu: G, dt: G) -> Option<(V, V)> {
    let one = G::ONE;
    let r = p.norm();
    let a = r / (-(r * v.norm_sq() / mu) + number(2.0));
    let sigma = p.dot(v) / mu.sqrt();
    let c0 = -(r / a) + one;
    let (size, s, c) = if a.v >= 0.0 {
        let (s, c) = ellipse(sigma / a.sqrt(), c0, (mu / (a * a * a)).sqrt() * dt)?.sin_cos();
        (a, s, c)
    } else {
        let size = -a;
        let (s, c) = hyperbola(sigma / size.sqrt(), c0, (mu / (size * size * size)).sqrt() * dt)?.sinh_cosh();
        (size, s, c)
    };
    let less = -c + one;
    let f = -(a / r * less) + one;
    let g = a * sigma / mu.sqrt() * less + r * (size / mu).sqrt() * s;
    let q = V::combine([f, g], [p, v]);
    let r1 = q.norm();
    let (df, dg) = (-((mu * size).sqrt() / (r1 * r) * s), -(a / r1 * less) + one);
    Some((q, V::combine([df, dg], [p, v])))
}

fn solve(mut x: G, step: impl Fn(G) -> G) -> Option<G> {
    for _ in 0..50 {
        let d = step(x);
        x = x - d;
        if d.size() <= 1e-10 || d.is_small(x, 1e-13) { return Some(x); }
    }
    None
}

fn ellipse(s0: G, c0: G, mean: G) -> Option<G> {
    solve(mean, |x| {
        let (s, c) = x.sin_cos();
        (x + s0 * (-c + G::ONE) - c0 * s - mean) / (s0 * s - c0 * c + G::ONE)
    })
}

fn hyperbola(s0: G, c0: G, mean: G) -> Option<G> {
    let start = mean.sinh();
    let start = if start.v.abs() > 1.0e3 { number(1.0e3f64.copysign(mean.v)) } else { start };
    Some(solve(start, |s| {
        let c = (s * s + G::ONE).sqrt();
        (s.asinh() + s0 * (-c + G::ONE) - c0 * s + mean) / (c.inverse() - s0 * s / c - c0)
    })?.asinh())
}

/// See [`super::delay`].
fn delay(receiver: V, guess: Moment, offset: G, warm: bool, emitter: impl Fn(Moment) -> Option<V>) -> Option<G> {
    let (mut delay, mut previous) = (offset, G::ZERO);
    for count in usize::from(warm).. {
        if count != 0 && (count > 10 || (previous - delay).size() <= 2.0 * ulp(delay.v)) { break; }
        previous = delay;
        delay = emitter(guess.later(offset - delay))?.distance(receiver) * PER_C;
    }
    Some(delay)
}

/// A signal that arrives at a station.
#[derive(Clone, Copy)]
struct Signal { orbit: Orbit, date: Moment, receiver: V }

impl Signal {
    fn from(&self, guess: Moment, warm: bool) -> Option<G> { delay(self.receiver, guess, self.date.since(guess), warm, |d| self.orbit.position(d)) }

    fn first(&self) -> Option<G> {
        let distance = (self.receiver - self.orbit.position(self.date)?).norm();
        self.from(self.date.later(distance * -PER_C), false)
    }

    fn return_trip(&self, back: Moment, start: Option<Moment>, station: impl Fn(Moment) -> V) -> Option<[G; 2]> {
        let second = self.from(back, false)?;
        let relay = self.date.later(-second);
        let guess = start.unwrap_or(relay);
        Some([delay(self.orbit.position(relay)?, guess, relay.since(guess), false, |d| Some(station(d)))?, second])
    }

    fn sight(&self, guess: Moment) -> Option<V> { Some(self.orbit.position(self.date.later(-self.from(guess, true)?))? - self.receiver) }
}

impl Observer {
    /// Position and velocity in GCRF.
    fn moving(&self, earth: &Earth, date: Moment) -> (V, V) {
        let spin = earth.gcrf_to_itrf(date.date, None).inverse();
        let rate = V::from(spin.rate);
        let q = turned(quaternion(spin.rotation), rate.0, date.shift);
        let p = Triple(apply(q, V::from(self.origin).0));
        (p, Triple([G::ZERO; 3]) - rate.cross(p))
    }
}

/// The same as [`super::measure`], each number followed by its derivatives with respect to the position and velocity of the satellite.
pub fn measure_with_derivatives(kind: Kind, earth: &Earth, observer: &Observer, satellite: &Satellite, date: Epoch) -> Option<[[f64; 7]; 2]> {
    Some(estimate(kind, earth, observer, satellite, date)?.0)
}

/// The same, with the seconds from the date of the satellite's state to when the signal was there, first found without an estimate.
pub(crate) fn estimate(kind: Kind, earth: &Earth, observer: &Observer, satellite: &Satellite, date: Epoch) -> Option<([[f64; 7]; 2], f64)> {
    let still = |date: Epoch| Moment { date, shift: G::ZERO };
    let date = still(date);
    let orbit = Orbit::of(satellite);
    let (receiver, receiver_velocity) = observer.moving(earth, date);
    let signal = Signal { orbit, date, receiver };
    let station = |d: Moment| observer.moving(earth, d).0;
    let row = |x: G| { let [a, b, c, d, e, f] = x.d; [x.v, a, b, c, d, e, f] };
    let one = |x: G, there: Moment| Some(([row(x), [0.0; 7]], there.date.since(satellite.date)));
    let angles = |a: G, near: f64, b: G, there: Moment| Some(([row(a + number(normalize_angle(a.v, near) - a.v)), row(b)], there.date.since(satellite.date)));
    match kind {
        Kind::Range { two_way: false } => {
            let time = signal.first()?;
            one(time * C, date.later(-time))
        }
        Kind::Range { two_way: true } => {
            let [up, down] = signal.return_trip(date, None, station)?;
            one((up + down) * (C / 2.0), date.later(-down))
        }
        Kind::RangeRate { two_way: false } => {
            let emission = date.later(-signal.first()?);
            let there = orbit.at(date.later(-signal.from(emission, true)?))?;
            one((receiver_velocity - there.v).dot((receiver - there.p).normalize()), emission)
        }
        Kind::RangeRate { two_way: true } => {
            let [up, down] = signal.return_trip(date, None, station)?;
            let first = date.later(-down);
            let [up, down] = signal.return_trip(first, Some(first.later(-up)), station)?;
            let transit = date.later(-down);
            let there = orbit.at(transit)?;
            let (q, w) = observer.moving(earth, transit.later(-up));
            one(((receiver - there.p).normalize().dot(receiver_velocity - there.v) + (q - there.p).normalize().dot(w - there.v)) / 2.0, first)
        }
        Kind::AzimuthElevation { near } => {
            let emission = date.later(-signal.from(date, false)?);
            let itrf = quaternion(earth.gcrf_to_itrf(date.date, None).rotation);
            let back = revert(itrf);
            let [mut latitude, mut longitude, altitude] = geodetic::coordinates(&observer.ellipsoid, apply(itrf, receiver.0));
            latitude.v = normalize_angle(latitude.v, std::f64::consts::FRAC_PI_2);
            longitude.v = normalize_angle(longitude.v, 0.0);
            let receiver = Triple(apply(back, geodetic::position(&observer.ellipsoid, [latitude, longitude, altitude])));
            let sight = Signal { receiver, ..signal }.sight(emission)?.normalize();
            let ((sp, cp), (sl, cl)) = (latitude.sin_cos(), longitude.sin_cos());
            let along = |x: [G; 3]| sight.dot(Triple(apply(back, x)));
            let azimuth = along([-sl, cl, G::ZERO]).atan2(along([-(cl * sp), -(sl * sp), cp]));
            angles(azimuth, near, Real::asin(along([cl * cp, sl * cp, sp]) / sight.norm()), emission)
        }
        Kind::RaDec { near, axes } => {
            let axes = quaternion(axes);
            // Orekit takes the satellite in the other frame here but not the station; the result is an estimate only
            let guess = delay(receiver, date, G::ZERO, false, |d| Some(Triple(apply(axes, orbit.position(d)?.0))))?;
            let emission = date.later(-guess);
            let sight = Triple(apply(axes, signal.sight(emission)?.normalize().0));
            let [x, y, z] = sight.0;
            angles(y.atan2(x), near, Real::asin(z / sight.norm()), emission)
        }
    }
}


#[cfg(test)]
mod tests {
    use super::*;

    /// Values of signals between a satellite and a point that does not move.
    fn values(state: [f64; 6], a: Vector3, date: Epoch) -> [G; 4] {
        let still = |date: Epoch| Moment { date, shift: G::ZERO };
        let (p, v) = (Vector3::new(state[0], state[1], state[2]), Vector3::new(state[3], state[4], state[5]));
        let orbit = Orbit { date: still(Epoch::J2000), p: V::variables(0, p), v: V::variables(3, v), a: a.into(), mu: 3.986004415e14 };
        let receiver = V::from(Vector3::new(4e6, 4.9e6, 0.7e6));
        let signal = Signal { orbit, date: still(date), receiver };
        let [up, down] = signal.return_trip(still(date), None, |_| receiver).unwrap();
        let there = orbit.at(still(date).later(-down)).unwrap();
        let sight = signal.sight(still(date).later(-down)).unwrap().normalize();
        [(up + down) * C, there.v.dot(sight), sight.0[2], signal.first().unwrap() * C]
    }

    #[test]
    fn derivatives_match_differences() {
        for speed in [1.0, 1.6] {
            let state = [7e6, 0.0, 3e5, 0.0, 5e3 * speed, 5.5e3 * speed];
            for (seconds, a) in [(0.0, Vector3::ZERO), (-900.0, Vector3::ZERO), (2500.0, Vector3::ZERO), (-60.0, Vector3::new(-8.2, 0.03, -0.3))] {
                let date = Epoch::J2000.shifted(seconds);
                let middle = values(state, a, date);
                for i in 0..6 {
                    let h = if i < 3 { 10.0 } else { 0.1 };
                    let [low, high] = [-h, h].map(|h| { let mut s = state; s[i] += h; values(s, a, date) });
                    for k in 0..4 {
                        let slope = (high[k].v - low[k].v) / (2.0 * h);
                        let scale = middle[k].d.iter().skip(i / 3 * 3).take(3).fold(0.0, |m: f64, d| m.max(d.abs()));
                        assert!((slope - middle[k].d[i]).abs() < 1e-5 * scale, "{speed} {seconds} {i} {k}: {slope} {}", middle[k].d[i]);
                    }
                }
            }
        }
    }
}
