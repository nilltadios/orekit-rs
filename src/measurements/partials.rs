//! Measurements with their derivatives with respect to the state of the satellite. Their values are rounded differently from those
//! without derivatives, as in Orekit.
use super::{has_other_forces, oneway, ulp, Kind, Observer, Satellite, C, PER_C};
use crate::frames::dual::Timed;
use crate::frames::Earth;
use crate::geodetic;
use crate::lof::{from_axes, Axis, Number};
use crate::math::fast::normalize_angle;
use crate::math::gradient::{Gradient, Real, Triple};
use crate::math::quaternion::{apply, compose, revert, turned};
use crate::math::{Rotation, Vector3};
use crate::time::Epoch;
use std::array::from_fn;

/// Derivatives with respect to one state.
pub(super) type G = Gradient<6>;
pub(super) type V<const N: usize> = Triple<Gradient<N>>;

pub(super) fn number<const N: usize>(v: f64) -> Gradient<N> { Gradient { v, d: [0.0; N] } }
pub(super) fn quaternion<const N: usize>(q: Rotation) -> [Gradient<N>; 4] { [q.q0, q.q1, q.q2, q.q3].map(number) }

/// A date that depends on the state: `shift` holds the derivatives (s) and has no value.
#[derive(Clone, Copy)]
pub(super) struct Moment<const N: usize> { pub date: Epoch, pub shift: Gradient<N> }

impl<const N: usize> Moment<N> {
    /// One that does not depend on the state.
    pub fn still(date: Epoch) -> Self { Self { date, shift: Gradient::ZERO } }
    pub fn later(self, dt: Gradient<N>) -> Self { Self { date: self.date.shifted(dt.v), shift: self.shift + Gradient { v: 0.0, ..dt } } }
    pub fn since(self, b: Self) -> Gradient<N> { self.shift - b.shift + number(self.date.since(b.date)) }
}

/// Position, velocity and acceleration, at a date.
#[derive(Clone, Copy)]
pub(super) struct Orbit<const N: usize> { pub date: Moment<N>, pub p: V<N>, pub v: V<N>, a: V<N>, mu: f64 }

impl<const N: usize> Orbit<N> {
    /// The variables are position and velocity, from number `first`.
    pub fn of(s: &Satellite, first: usize) -> Self {
        Self { date: Moment::still(s.date), p: V::variables(first, s.position), v: V::variables(first + 3, s.velocity), a: s.acceleration.into(), mu: s.mu }
    }
    /// With the central attraction in the acceleration, also if none is given.
    pub fn whole(s: &Satellite, first: usize) -> Self { Self::of(&Satellite { acceleration: s.whole_acceleration(), ..*s }, first) }
    pub fn fixed(s: &Satellite) -> Self { Self { p: s.position.into(), v: s.velocity.into(), ..Self::whole(s, 0) } }
    pub fn shifted(self, dt: Gradient<N>) -> Option<Self> {
        let date = self.date.later(dt);
        if dt == Gradient::ZERO { return Some(Self { date, ..self }); }
        let mu = number(self.mu);
        let (p, v) = two_body(self.p, self.v, mu, dt)?;
        let now = |v: V<N>| { let [x, y, z] = v.0; Vector3::new(x.v, y.v, z.v) };
        if !has_other_forces(now(self.p), now(self.a), self.mu) { return Some(Self { date, p, v, a: Triple([Gradient::ZERO; 3]), ..self }); }
        let r = self.p.norm();
        let other = self.a + self.p.scale(mu / (r.square() * r));
        let (q, w) = (other.scale(dt.square() / 2.0) + p, other.scale(dt) + v);
        let r2 = q.norm_sq();
        Some(Self { date, p: q, v: w, a: other + p.scale(-mu / (r2.sqrt() * r2)), ..self })
    }
    pub fn position(self, at: Moment<N>) -> Option<V<N>> { Some(self.shifted(at.since(self.date))?.p) }
    /// Later with the same acceleration all the way, instead of on an orbit.
    pub fn straight(self, dt: Gradient<N>) -> Self {
        let position = Triple(from_fn(|i| Real::combine3([Gradient::ONE, dt, dt.square() * 0.5], [self.p.0[i], self.v.0[i], self.a.0[i]])));
        Self { date: self.date.later(dt), p: position, v: V::combine([Gradient::ONE, dt], [self.v, self.a]), ..self }
    }
    /// First to the date itself, then on by what depends on the state.
    pub fn at(self, date: Moment<N>) -> Option<Self> {
        let whole = date.date.since_exact(self.date.date);
        let rest = date.since(self.date) - number(whole.to_f64());
        let there = self.shifted(number(whole.to_f64()))?;
        Self { date: Moment { date: self.date.date.shifted_exact(whole), ..self.date }, ..there }.shifted(rest)
    }
}

/// See [`crate::orbits::cartesian::shifted`].
fn two_body<const N: usize>(p: V<N>, v: V<N>, mu: Gradient<N>, dt: Gradient<N>) -> Option<(V<N>, V<N>)> {
    let one = Gradient::ONE;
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

fn solve<const N: usize>(mut x: Gradient<N>, step: impl Fn(Gradient<N>) -> Gradient<N>) -> Option<Gradient<N>> {
    for _ in 0..50 {
        let d = step(x);
        x = x - d;
        if d.size() <= 1e-10 || d.is_small(x, 1e-13) { return Some(x); }
    }
    None
}

fn ellipse<const N: usize>(s0: Gradient<N>, c0: Gradient<N>, mean: Gradient<N>) -> Option<Gradient<N>> {
    solve(mean, |x| {
        let (s, c) = x.sin_cos();
        (x + s0 * (-c + Gradient::ONE) - c0 * s - mean) / (s0 * s - c0 * c + Gradient::ONE)
    })
}

fn hyperbola<const N: usize>(s0: Gradient<N>, c0: Gradient<N>, mean: Gradient<N>) -> Option<Gradient<N>> {
    let start = mean.sinh();
    let start = if start.v.abs() > 1.0e3 { number(1.0e3f64.copysign(mean.v)) } else { start };
    Some(solve(start, |s| {
        let c = (s * s + Gradient::ONE).sqrt();
        (s.asinh() + s0 * (-c + Gradient::ONE) - c0 * s + mean) / (c.inverse() - s0 * s / c - c0)
    })?.asinh())
}

/// See [`super::delay`].
pub(super) fn delay<const N: usize>(receiver: V<N>, guess: Moment<N>, offset: Gradient<N>, warm: bool, emitter: impl Fn(Moment<N>) -> Option<V<N>>) -> Option<Gradient<N>> {
    settle(receiver, offset, warm, |shift| emitter(guess.later(shift)))
}

/// See [`super::first`].
fn first<const N: usize>(receiver: V<N>, date: Moment<N>, emitter: impl Fn(Moment<N>) -> Option<V<N>>) -> Option<Gradient<N>> {
    let guess = date.later((receiver - emitter(date)?).norm() * -PER_C);
    delay(receiver, guess, date.since(guess), false, emitter)
}

/// See [`super::arrival`].
fn arrival<const N: usize>(emitter: V<N>, date: Moment<N>, receiver: impl Fn(Moment<N>) -> Option<V<N>>) -> Option<Gradient<N>> {
    let guess = date.later((receiver(date)? - emitter).norm() * PER_C);
    settle(emitter, guess.since(date), false, |shift| receiver(guess.later(-shift)))
}

/// See [`super::settle`].
fn settle<const N: usize>(end: V<N>, offset: Gradient<N>, warm: bool, other: impl Fn(Gradient<N>) -> Option<V<N>>) -> Option<Gradient<N>> {
    let (mut delay, mut previous) = (offset, Gradient::ZERO);
    for count in usize::from(warm).. {
        if count != 0 && (count > 10 || (previous - delay).size() <= 2.0 * ulp(delay.v)) { break; }
        previous = delay;
        delay = other(offset - delay)?.distance(end) * PER_C;
    }
    Some(delay)
}

/// See [`super::Signal`].
#[derive(Clone, Copy)]
pub(super) struct Signal<const N: usize> { pub orbit: Orbit<N>, pub date: Moment<N>, pub receiver: V<N> }

impl<const N: usize> Signal<N> {
    fn from(&self, guess: Moment<N>, warm: bool) -> Option<Gradient<N>> { delay(self.receiver, guess, self.date.since(guess), warm, |d| self.orbit.position(d)) }

    pub fn first(&self) -> Option<Gradient<N>> { first(self.receiver, self.date, |d| self.orbit.position(d)) }

    pub fn return_trip(&self, back: Moment<N>, start: Option<Moment<N>>, station: impl Fn(Moment<N>) -> Option<V<N>>) -> Option<[Gradient<N>; 2]> {
        let second = self.from(back, false)?;
        let relay = self.date.later(-second);
        let guess = start.unwrap_or(relay);
        Some([delay(self.orbit.position(relay)?, guess, relay.since(guess), false, station)?, second])
    }

    /// See [`super::Signal::turn_around`]; `orbit` has the central attraction in its acceleration.
    fn turn_around(&self, orbit: Orbit<N>, station: impl Fn(Moment<N>) -> Option<V<N>>, second: impl Fn(Moment<N>) -> Option<V<N>>) -> Option<[Gradient<N>; 4]> {
        let down = self.from(orbit.date, false)?;
        let dt = -down + number(self.date.date.since(orbit.date.date));
        let back = orbit.straight(dt);
        let up = first(back.p, back.date, &second)?;
        let turn = self.date.later(-(down + up));
        let out = Signal { date: turn, receiver: second(turn)?, ..*self }.from(back.date, false)?;
        let there = orbit.straight(dt - up - out);
        Some([down, up, out, first(there.p, there.date, station)?])
    }

    /// See [`super::Signal::passing`].
    fn passing(&self, second: impl Fn(Moment<N>) -> Option<V<N>>) -> Option<[Gradient<N>; 2]> {
        let time = self.first()?;
        let sent = self.date.later(-time);
        Some([time, arrival(self.orbit.position(sent)?, sent, second)?])
    }

    fn sight(&self, guess: Moment<N>) -> Option<V<N>> { Some(self.orbit.position(self.date.later(-self.from(guess, true)?))? - self.receiver) }
}

impl Observer {
    /// Position and velocity in GCRF.
    fn moving<const N: usize>(&self, earth: &Earth, date: Moment<N>) -> (V<N>, V<N>) {
        let spin = earth.gcrf_to_itrf(date.date, None).inverse();
        let rate = V::from(spin.rate);
        let q = turned(quaternion(spin.rotation), rate.0, date.shift);
        let p = Triple(apply(q, V::from(self.origin).0));
        (p, Triple([Gradient::ZERO; 3]) - rate.cross(p))
    }

    /// The position again, but by way of the frame of the station at its latitude, longitude and altitude, which is rounded differently.
    fn in_own_frame<const N: usize>(&self, earth: &Earth, date: Moment<N>) -> V<N> {
        let place = geodetic::normalized(geodetic::coordinates(&self.ellipsoid, V::from(self.origin).0));
        let ((sp, cp), (sl, cl)) = (place[0].sin_cos(), place[1].sin_cos());
        let (east, zenith) = (Axis([-sl, cl, Gradient::ZERO]), Axis([cl * cp, sl * cp, sp]));
        let south = east.cross(zenith).normalize();
        let axes = from_axes([east.normalize().0, south.opposite().0, south.cross(east).normalize().0]);
        let itrf = quaternion(earth.gcrf_to_itrf(date.date, None).rotation);
        Triple(apply(compose(revert(itrf), revert(axes)), apply(axes, geodetic::position(&self.ellipsoid, place))))
    }
}

/// The same as [`super::measure`], each number followed by its derivatives with respect to the position and velocity of the satellite.
pub fn measure_with_derivatives(kind: Kind, earth: &Earth, observer: &Observer, satellite: &Satellite, date: Epoch) -> Option<[[f64; 7]; 2]> {
    Some(estimate(kind, earth, observer, satellite, date)?.0)
}

/// The same, with the seconds from the date of the satellite's state to when the signal was there, first found without an estimate.
pub(crate) fn estimate(kind: Kind, earth: &Earth, observer: &Observer, satellite: &Satellite, date: Epoch) -> Option<([[f64; 7]; 2], f64)> {
    let date = Moment::still(date);
    let orbit = Orbit::of(satellite, 0);
    let (receiver, receiver_velocity) = observer.moving(earth, date);
    let signal = Signal { orbit, date, receiver };
    let place = |o: &Observer, d: Moment<6>| Some(o.moving(earth, d).0);
    let station = |d: Moment<6>| place(observer, d);
    let row = |x: G| { let [a, b, c, d, e, f] = x.d; [x.v, a, b, c, d, e, f] };
    let one = |x: G, there: Moment<6>| Some(([row(x), [0.0; 7]], there.date.since(satellite.date)));
    let angles = |a: G, near: f64, b: G, there: Moment<6>| Some(([row(a + number(normalize_angle(a.v, near) - a.v)), row(b)], there.date.since(satellite.date)));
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
            let place = geodetic::normalized(geodetic::coordinates(&observer.ellipsoid, apply(itrf, receiver.0)));
            let receiver = Triple(apply(back, geodetic::position(&observer.ellipsoid, place)));
            let sight = Signal { receiver, ..signal }.sight(emission)?.normalize();
            let ((sp, cp), (sl, cl)) = (place[0].sin_cos(), place[1].sin_cos());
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
        Kind::TurnAroundRange { second } => {
            let [down, up, out, start] = signal.turn_around(Orbit::whole(satellite, 0), station, |d| place(&second, d))?;
            let back = satellite.date.shifted(date.date.since(satellite.date) - down.v);
            one(((down + up) + (out + start)) * (0.5 * C), Moment::still(back.shifted(-up.v)))
        }
        Kind::BistaticRange { emitter } => {
            let [up, down] = signal.return_trip(date, None, |d| place(&emitter, d))?;
            one((down + up) * C, date.later(-down))
        }
        Kind::BistaticRangeRate { emitter } => {
            let place = |d: Moment<6>| place(&emitter, d);
            let [up, down] = signal.return_trip(date, None, place)?;
            let first = date.later(-down);
            let [up, down] = signal.return_trip(first, Some(first.later(-up)), place)?;
            let transit = date.later(-down);
            let there = orbit.at(transit)?;
            let (q, w) = emitter.moving(earth, transit.later(-up));
            one((receiver - there.p).normalize().dot(receiver_velocity - there.v) + (q - there.p).normalize().dot(w - there.v), first)
        }
        Kind::ArrivalTime { second } => {
            let [here, there] = signal.passing(|d| place(&second, d))?;
            one(here - there, date.later(-here))
        }
        Kind::ArrivalFrequency { second, frequency } => {
            let [here, there] = signal.passing(|d| place(&second, d))?;
            let sent = date.later(-here);
            let orbit = orbit.at(sent)?;
            let rate = |(q, w): (V<6>, V<6>)| (q - orbit.p).normalize().dot(w - orbit.v);
            one((rate((receiver, receiver_velocity)) - rate(second.moving(earth, sent.later(there)))) * (-frequency / C), sent)
        }
        Kind::Phase { wavelength, ambiguity } => {
            let time = Signal { receiver: observer.in_own_frame(earth, date), ..signal }.from(orbit.date, false)?;
            Some(([row(time * (C / wavelength) + number(ambiguity)), [0.0; 7]], date.date.since(satellite.date) - time.v))
        }
        Kind::OneWay(kind) => {
            let (time, sender, receiver) = oneway::way_with_derivatives(Orbit::whole(satellite, 0), date, station, |d| Some(observer.moving(earth, d)))?;
            one(kind.value(time, sender, receiver), orbit.date)
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Values of signals between a satellite and a point that does not move.
    fn values(state: [f64; 6], a: Vector3, date: Epoch) -> [G; 4] {
        let (p, v) = (Vector3::new(state[0], state[1], state[2]), Vector3::new(state[3], state[4], state[5]));
        let orbit = Orbit { date: Moment::still(Epoch::J2000), p: V::variables(0, p), v: V::variables(3, v), a: a.into(), mu: 3.986004415e14 };
        let receiver = V::from(Vector3::new(4e6, 4.9e6, 0.7e6));
        let signal = Signal { orbit, date: Moment::still(date), receiver };
        let [up, down] = signal.return_trip(Moment::still(date), None, |_| Some(receiver)).unwrap();
        let there = orbit.at(Moment::still(date).later(-down)).unwrap();
        let sight = signal.sight(Moment::still(date).later(-down)).unwrap().normalize();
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
