//! Ways around a target: places to visit one after the other, and orbits that stay close to it by themselves.
use super::{between, State, Target};
use crate::errors::{Error, Hipparchus, Orekit, Part};
use crate::lof::{Axes, Lof};
use crate::math::fast::{acos, asin, cos, hypot, normalize_angle, sin, sin_cos, TWO_PI};
use crate::math::{Convention, Rotation, Vector3};
use crate::orbits::{Anomaly, Elements, Keplerian};
use crate::time::Epoch;
use std::f64::consts::{FRAC_PI_2, PI};

const QSW: Lof = Lof { axes: Axes::Qsw, inertial: false };

fn waypoint(date: Epoch, position: Vector3) -> State { State { date, position, velocity: Vector3::ZERO } }

/// Moves waypoints from one frame around the target to another. An error if the axes are not defined.
pub fn in_frame(from: Lof, to: Lof, target: &Target, waypoints: &mut [State]) -> Result<(), Error> {
    for w in waypoints { *w = between(from, to, &target.at(w.date)?, *w)?; }
    Ok(())
}

/// Orekit's message for numbers that have to be above zero.
pub(super) fn positive(x: impl Into<Part> + PartialOrd + Default) -> Result<(), Error> { if x <= Default::default() { Err(Error::new(Orekit::NotStrictlyPositive, [x.into()])) } else { Ok(()) } }

/// Places on a straight line, at equal steps. The ends keep their velocities. An error for no places at all.
pub fn linear(first: State, last: State, count: i32) -> Result<Vec<State>, Error> {
    positive(count)?;
    let steps = (count - 1) as f64;
    let (time, hop) = (last.date.since(first.date) / steps, (last.position - first.position).scale(1.0 / steps));
    let between = (1..count - 1).map(|i| waypoint(first.date.shifted(i as f64 * time), first.position + hop.scale(i as f64)));
    Ok(std::iter::once(first).chain(between).chain([last]).collect())
}

/// A circle around a place in the axes QSW, which a chaser follows in many short hops.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Circle {
    pub center: Vector3, pub radius: f64, pub inclination: f64, pub node: f64,
    /// Time for one revolution (s).
    pub period: f64,
    /// Angle of the first point.
    pub start: f64,
    pub points: i32, pub revolutions: i32, pub retrograde: bool,
}

impl Circle {
    /// `points` on each revolution, and the first one again at the end. An error without points or revolutions, or if the radius or the period is not above zero.
    pub fn waypoints(&self, date: Epoch) -> Result<Vec<State>, Error> {
        positive(self.radius)?;
        positive(self.period)?;
        positive(self.points)?;
        positive(self.revolutions)?;
        let tilt = Rotation::from_axis_angle(-Vector3::PLUS_J, self.inclination, Convention::VectorOperator);
        let rotation = Rotation::from_axis_angle(Vector3::PLUS_K, self.node, Convention::VectorOperator).compose(tilt, Convention::VectorOperator);
        let (angle, time) = (TWO_PI / self.points as f64, self.period / self.points as f64);
        let mut places: Vec<_> = (0..self.points).map(|i| {
            let (s, c) = sin_cos(i as f64 * angle + self.start);
            rotation.apply(Vector3::PLUS_J.scale(-self.radius * c) + Vector3::PLUS_I.scale(self.radius * s)) + self.center
        }).collect();
        places.extend(places.first().copied());
        if self.retrograde { places.reverse(); }
        let first: Vec<_> = places.into_iter().enumerate().map(|(i, p)| waypoint(date.shifted(time * i as f64), p)).collect();
        let more = (1..self.revolutions).flat_map(|i| first[1..].iter().map(move |w| waypoint(w.date.shifted(i as f64 * self.period), w.position)));
        Ok(first.iter().copied().chain(more).collect())
    }
}

/// Drops along the radius: from `maneuver` the chaser flies to `turn` and comes back by itself, where an impulse sends it on the same way again.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TearDrop { pub mean_motion: f64, pub turn: f64, pub maneuver: f64, pub tolerance: f64, pub count: i32, pub iterations: u32 }

impl TearDrop {
    /// Time for one drop (s); an error if there is no such drop or it is not found.
    pub fn period(&self) -> Result<f64, Error> {
        if self.maneuver == 0.0 { return Err(Orekit::NullTeardropManeuverDistance.into()); }
        positive(self.count)?;
        if self.turn * self.maneuver > 0.0 && self.turn.abs() >= self.maneuver.abs() { return Err(Error::new(Orekit::InvalidTeardropTurnAroundDistance, [self.turn.into(), self.maneuver.into()])); }
        let x = self.turn / self.maneuver;
        let mut a = guess(x);
        for _ in 0..self.iterations {
            let (s, c) = (sin(a / 2.0), cos(a / 2.0));
            let (above, below) = (3.0 * a - 8.0 * s, 3.0 * a * c - 8.0 * s);
            let (rate, rate_below) = (3.0 - 4.0 * c, -c - 1.5 * a * s);
            let step = (above / below - x) / ((rate * below - above * rate_below) / (below * below));
            a -= step;
            if step.abs() <= self.tolerance { return Ok(a / self.mean_motion); }
        }
        Err(Error::new(Hipparchus::MaxCountExceeded, [self.iterations.into()]))
    }

    pub fn waypoints(&self, date: Epoch) -> Result<Vec<State>, Error> {
        let period = self.period()?;
        Ok((0..=self.count).map(|i| waypoint(date.shifted(i as f64 * period), Vector3::new(self.maneuver, 0.0, 0.0))).collect())
    }
}

/// Angle of a drop for a ratio of its ends, fitted with a pair of branch points of the exact function.
fn guess(ratio: f64) -> f64 {
    const SMOOTH: [f64; 3] = [1.3087603139825785, -60.84018940252832, 160.95745117258443];
    const REAL: [f64; 4] = [20.5790812735028, -61.64023550271561, -99.43665102189645, 12.858975326155097];
    const IMAGINARY: [f64; 4] = [10.217479701595186, 114.96040302455361, -97.54013557842165, -36.94864934754643];
    if ratio.is_nan() || ratio >= 1.0 { return PI; }
    let t = 1.0 / (2.0 - ratio);
    let x = t - 0.3954048238996641;
    let modulus = hypot(x, 0.06640133543139791);
    let (re, im) = (((modulus + x) / 2.0).sqrt(), ((modulus - x) / 2.0).sqrt());
    let mut power = 1.0;
    let mut sums = [0.0; 3];
    for k in 0..4 {
        if k < 3 { sums[0] += SMOOTH[k] * power; }
        sums[1] += REAL[k] * power;
        sums[2] += IMAGINARY[k] * power;
        power *= t;
    }
    (1.0 - t).sqrt() * (sums[0] + sums[1] * re + sums[2] * im)
}

/// Position and velocity of a chaser that flies around the target once per orbit, on an ellipse twice as long as high, in the inertial frame. It starts at a distance
/// behind the target; the way around may be inclined to the orbit.
pub fn football(target: &Target, date: Epoch, distance: f64, inclination: f64) -> Result<(Vector3, Vector3), Error> {
    let speed = distance / 2.0 * target.mean_motion();
    let mut velocity = Vector3::ZERO + Vector3::PLUS_I.scale(-speed);
    if inclination != 0.0 {
        velocity = Rotation::from_axis_angle(Vector3::PLUS_J, inclination, Convention::VectorOperator).apply(velocity).scale(1.0 / sin_cos(inclination).1);
    }
    let [p, v, a] = target.at(date)?.state();
    Ok(QSW.transform(p, v, a).inverse().position_velocity(Vector3::PLUS_J.scale(-distance), velocity))
}

/// Orbit of a chaser with the same perigee direction as the target: `[b, across, along, drift, phase]` are half of the height of its way around the target, the distance across the
/// orbit and along it, what it drifts per orbit (m), and the direction of the difference of inclination from perigee (rad).
pub fn coelliptic(target: &Keplerian, [b, across, along, drift, phase]: [f64; 5]) -> Keplerian {
    let truth = target.angle(Anomaly::True);
    let de = 2.0 * b / (2.0 * target.a);
    let tilt = across / target.a;
    let theta = phase + target.perigee;
    // the spherical triangle of the two orbits and the equator, drawn differently in each quadrant
    let quadrant = normalize_angle(theta, PI);
    let (beside, inclination) = if quadrant < FRAC_PI_2 { (theta, target.i) }
        else if quadrant < PI { (PI - theta, PI - target.i) }
        else if quadrant < 1.5 * PI { (theta - PI, PI - target.i) }
        else { (2.0 * PI - theta, target.i) };
    let third = acos(sin(tilt) * sin(inclination) * cos(beside) - cos(tilt) * cos(inclination));
    let i = if quadrant < FRAC_PI_2 || quadrant >= 1.5 * PI { PI - third } else { third };
    let alpha = asin(sin(tilt) * sin(beside) / sin(third));
    let node = if quadrant < PI { target.node + alpha } else { target.node - alpha };
    let anomaly = truth - (node - target.node) * cos(target.i) + 2.0 * de * sin(truth) + along / target.a;
    Keplerian { a: target.a + -drift / (3.0 * PI), e: target.e + de, i, perigee: target.perigee, node, anomaly, kind: Anomaly::True }
}
