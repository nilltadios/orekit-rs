//! How navigation satellites turn about the direction of the Earth to keep their solar panels towards the Sun. Near noon and
//! midnight of the orbit that would need a faster turn than the satellites can make, and each type has its own way out.
//! As in Orekit, the models remember the turns they have seen, so that an attitude can depend on the dates asked for before.
use crate::attitude::{Motion, State};
use crate::frames::dual::Timed;
use crate::lof::{keplerian_jerk, Axes, Lof};
use crate::math::fast::{acos, atan, atan2, cos, normalize_angle, sin, tan, to_radians};
use crate::math::gradient::{Real, Triple};
use crate::math::roots::{solve, surround};
use crate::math::second::Second;
use crate::math::Vector3;
use crate::time::Epoch;
use std::cell::Cell;
use std::cmp::Ordering;
use std::f64::consts::PI;

pub mod field;

const Y: State = State::fixed(Vector3::PLUS_J);
const DOWN: State = State::fixed(Vector3::new(0.0, 0.0, -1.0));
const TOLERANCE: f64 = 1.0e-9;
/// With the Sun closer to the plane of the orbit (rad), its side is the one where the turn started: 0.07 degrees.
const NEAR_PLANE: f64 = 0.0012217304763960308;

/// What ends at some date.
trait Last { fn last(&self) -> Epoch; }

/// A type of satellite. Yaw rates are in rad/s, and biases in rad.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Block {
    /// Always towards the Sun, as if the satellite could turn at any rate.
    Generic,
    GpsIIA { rate: f64, bias: f64 },
    GpsIIF { rate: f64, bias: f64 },
    GpsIIR { rate: f64 },
    Glonass { rate: f64 },
    /// Also BeiDou-3.
    Galileo { rate: f64 },
    /// Never turns.
    BeidouGeo,
    /// Second generation, in medium or inclined geosynchronous orbits: turns only while the Sun is far from the plane of the orbit.
    BeidouMeo,
}

/// Yaw rates (deg/s) of the satellites of block IIA by PRN number, from 1.
const RATES: [f64; 32] = [0.1211, 0.1339, 0.1230, 0.1233, 0.1180, 0.1266, 0.1269, 0.1033, 0.1278, 0.0978, 0.2000, 0.1990, 0.2000, 0.0815, 0.1303, 0.0838,
    0.1401, 0.1069, 0.0980, 0.1030, 0.1366, 0.1025, 0.1140, 0.1089, 0.1001, 0.1227, 0.1194, 0.1260, 0.1228, 0.1165, 0.0969, 0.1140];

impl Block {
    /// The model for a type as it is named in antenna files (`BLOCK IIR-M`), with the usual rates. Only the older GPS satellites
    /// need the number.
    pub fn from_name(name: &str, prn: usize) -> Option<Self> {
        let name: String = name.chars().filter(|c| !"-_ ".contains(*c)).collect();
        Some(match name.as_str() {
            "BLOCKI" | "BLOCKII" | "BLOCKIIA" => Self::GpsIIA { rate: to_radians(*RATES.get(prn.checked_sub(1)?)?), bias: to_radians(0.5) },
            "BLOCKIIRA" | "BLOCKIIRB" | "BLOCKIIRM" => Self::GpsIIR { rate: to_radians(0.2) },
            "BLOCKIIF" | "BLOCKIIIA" => Self::GpsIIF { rate: to_radians(0.11), bias: to_radians(-0.7) },
            "GLONASS" | "GLONASSM" | "GLONASSK1" | "GLONASSK2" => Self::Glonass { rate: to_radians(0.25) },
            "GALILEO0A" | "GALILEO0B" | "GALILEO1" | "GALILEO2" | "BEIDOU3I" | "BEIDOU3SISECM" | "BEIDOU3SICAST" | "BEIDOU3MCAST" | "BEIDOU3SMCAST"
                | "BEIDOU3MSECM" | "BEIDOU3GCAST" => Self::Galileo { rate: to_radians(0.203) },
            "BEIDOU2G" => Self::BeidouGeo,
            "BEIDOU2I" | "BEIDOU2M" => Self::BeidouMeo,
            "IRNSS1GEO" | "IRNSS2GEO" | "IRNSS1IGSO" | "QZSS" | "QZSS2A" | "QZSS2I" | "QZSS2G" => Self::Generic,
            _ => return None,
        })
    }

    /// Seconds after a turn in which the satellite may still be on its way to the usual attitude.
    fn margin(self) -> f64 { if matches!(self, Self::GpsIIA { .. } | Self::GpsIIF { .. } | Self::GpsIIR { .. }) { 1800.0 } else { 0.0 } }

    /// `None` where Orekit fails. `turn` is the known turn at this date, and is found or improved here.
    fn yaw(self, s: &Scene, turn: &mut Option<Turn>) -> Option<Yaw> {
        // how far (rad) satellites are from noon when they start to turn at noon and at midnight, there by default as far as at noon
        let (noon, night, rate) = match self {
            Self::Generic => return Some(Yaw::Usual),
            Self::BeidouGeo => return Some(Yaw::Still),
            Self::BeidouMeo => return s.far_from_sun(),
            Self::GpsIIA { rate, .. } | Self::GpsIIF { rate, .. } => (atan(s.rate / rate), Some(to_radians(180.0 - 13.25)), rate),
            Self::GpsIIR { rate } => (atan(s.rate / rate), None, rate),
            Self::Glonass { rate } => (s.glonass_noon(rate)?, Some(to_radians(180.0 - 14.20)), rate),
            Self::Galileo { rate } => (to_radians(15.0), None, rate),
        };
        let steepest = atan(s.rate / rate);
        if matches!(self, Self::Galileo { .. }) && !(s.beta.v.abs() < steepest) { return Some(Yaw::Usual); }
        let limits = (night.map_or(-cos(noon), cos), cos(noon));
        let inside = |turn: &Option<Turn>| turn.is_some_and(|t| t.holds(s.date));
        if !(s.cos < limits.0 || s.cos > limits.1 || inside(turn)) { return Some(Yaw::Usual); }

        let sunny = s.cos > 0.0;
        let half = match self {
            Self::Glonass { .. } | Self::Galileo { .. } if sunny => noon,
            Self::Galileo { .. } => s.along_orbit(noon)?,
            Self::GpsIIR { .. } => s.half_of_steep(noon)?,
            _ if sunny => s.half_of_steep(noon)?,
            _ => s.along_orbit(night? - PI)?,
        };
        let turn = s.estimate(turn, half, self.margin());
        if !turn.holds(s.date) { return Some(Yaw::Usual); }
        // with the Sun close to the plane of the orbit, its side is the one where the turn started
        let beta = if s.beta.v.abs() < to_radians(0.07) { s.beta_at(turn.start)? } else { s.beta.v };
        if matches!(self, Self::Galileo { .. }) { return Some(Yaw::Turning(s.smooth(beta, steepest, noon))); }

        let half = 0.5 * turn.duration * s.rate;
        let (first, last) = (yaw(beta, half.copysign(s.cos)), yaw(beta, half.copysign(-s.cos)));
        let slope = match self {
            Self::GpsIIA { bias, .. } if sunny && beta > 0.0 && beta < bias => rate.copysign(beta),
            Self::GpsIIF { bias, .. } if sunny && beta > bias && beta < 0.0 => rate.copysign(beta),
            _ if sunny => -rate.copysign(beta),
            Self::GpsIIA { .. } => rate,
            Self::GpsIIF { .. } => (last - first) / turn.duration,
            _ => rate.copysign(beta),
        };
        let angle = first + slope * s.date.since(turn.start);
        if matches!(self, Self::Glonass { .. }) {
            let over = !sunny && (last / angle < 0.0 || last / angle > 1.0);
            return Some(Yaw::Turning(if over { Second { v: last, d: 0.0, dd: 0.0 } } else { Second { v: angle, d: slope, dd: 0.0 } }));
        }
        Some(if s.still_turning(turn, angle, slope)? { Yaw::Turning(Second { v: angle, d: slope, dd: 0.0 }) } else { Yaw::Usual })
    }
}

enum Yaw {
    /// The solar panels towards the Sun.
    Usual,
    /// Fixed to the orbit.
    Still,
    Turning(Second),
}

/// The usual yaw at an angle from noon or midnight.
fn yaw(beta: f64, along: f64) -> f64 { atan2(-tan(beta), sin(along)) }

/// When a satellite turns, as far as the dates seen so far tell.
#[derive(Clone, Copy, Debug)]
struct Turn { start: Epoch, end: Epoch, margin: f64, duration: f64, trust: [f64; 2] }

impl Last for Turn { fn last(&self) -> Epoch { self.end.shifted(self.margin) } }

impl Turn {
    fn holds(&self, date: Epoch) -> bool { date.since(self.start) >= 0.0 && date.since(self.last()) <= 0.0 }

    /// Estimates from dates closer to the start or the end replace others.
    fn set_start(&mut self, start: Epoch, from: Epoch) {
        let distance = start.since(from).abs();
        if distance <= self.trust[0] { (self.start, self.trust[0], self.duration) = (start, distance, self.end.since(start)); }
    }
    fn set_end(&mut self, end: Epoch, from: Epoch) {
        let distance = end.since(from).abs();
        if distance <= self.trust[1] { (self.end, self.trust[1], self.duration) = (end, distance, end.since(self.start)); }
    }
}

/// Turns by their last dates in a red-black tree, the one of Java. The last dates change while they are in it (F111); which turn is
/// found after that depends on the shape of the tree. One without a length, whose dates are not numbers, is never found, but has its place at the end.
#[derive(Clone, Debug)]
struct Turns<T> { nodes: Vec<Node<T>>, root: Option<usize> }

impl<T> Default for Turns<T> { fn default() -> Self { Self { nodes: Vec::new(), root: None } } }

#[derive(Clone, Debug)]
struct Node<T> { turn: T, above: Option<usize>, below: [Option<usize>; 2], red: bool }

impl<T: Last> Turns<T> {
    /// The first turn that ends at a date or later.
    fn from(&self, date: Epoch) -> Option<usize> {
        let (mut at, mut found) = (self.root, None);
        while let Some(i) = at {
            match date.chronological().cmp(&self.nodes[i].turn.last().chronological()) {
                Ordering::Less => { found = at; at = self.nodes[i].below[0]; }
                Ordering::Greater => at = self.nodes[i].below[1],
                Ordering::Equal => return at,
            }
        }
        found
    }

    /// Does nothing if there is one with the same last date.
    fn insert(&mut self, turn: T) {
        let (mut at, mut above, mut side) = (self.root, None, 0);
        while let Some(i) = at {
            above = at;
            side = match turn.last().chronological().cmp(&self.nodes[i].turn.last().chronological()) { Ordering::Less => 0, Ordering::Greater => 1, Ordering::Equal => return };
            at = self.nodes[i].below[side];
        }
        let mut new = self.nodes.len();
        self.nodes.push(Node { turn, above, below: [None; 2], red: true });
        self.link(above, side, Some(new));
        while let Some(parent) = self.nodes[new].above.filter(|&p| self.nodes[p].red) {
            let Some(top) = self.nodes[parent].above else { break };
            let side = (self.nodes[top].below[1] == Some(parent)) as usize;
            self.nodes[top].red = true;
            if let Some(other) = self.nodes[top].below[1 - side].filter(|&o| self.nodes[o].red) {
                (self.nodes[parent].red, self.nodes[other].red) = (false, false);
                new = top;
            } else {
                let mut middle = parent;
                if self.nodes[parent].below[1 - side] == Some(new) { self.rotate(parent, side); (middle, new) = (new, parent); }
                self.nodes[middle].red = false;
                self.rotate(top, 1 - side);
            }
        }
        if let Some(root) = self.root { self.nodes[root].red = false; }
    }

    fn link(&mut self, above: Option<usize>, side: usize, node: Option<usize>) {
        if let Some(i) = node { self.nodes[i].above = above; }
        if let Some(i) = above { self.nodes[i].below[side] = node; } else { self.root = node; }
    }

    /// Moves a node down to a side.
    fn rotate(&mut self, node: usize, side: usize) {
        let above = self.nodes[node].above;
        let place = above.is_some_and(|i| self.nodes[i].below[1] == Some(node)) as usize;
        let Some(up) = self.nodes[node].below[1 - side] else { return };
        self.link(Some(node), 1 - side, self.nodes[up].below[side]);
        self.link(above, place, Some(up));
        self.link(Some(up), side, Some(node));
    }
}

/// The Sun and the satellite at a date.
struct Scene<'a> {
    date: Epoch, satellite: &'a dyn Fn(Epoch) -> Option<State>,
    /// The position of the Sun alone, whose last bits can differ from that of its motion.
    sun: &'a dyn Fn(Epoch) -> Option<Vector3>,
    /// Asked for the Sun once more, as Orekit does together with the satellite for all yaw angles that do not come from a turn. It
    /// can be elsewhere by then, since some frames remember the dates that they were asked for.
    again: Option<&'a dyn Fn(Epoch) -> Option<State>>,
    here: State, light: State,
    /// Cosine of the angle between both.
    cos: f64,
    /// Elevation of the Sun over the plane of the orbit, and the angle to noon or midnight, negative after it.
    beta: Second, delta: Second,
    /// Of the satellite on its orbit (rad/s).
    rate: f64,
}

impl<'a> Scene<'a> {
    fn new(date: Epoch, satellite: &'a dyn Fn(Epoch) -> Option<State>, light: State, sun: &'a dyn Fn(Epoch) -> Option<Vector3>, again: Option<&'a dyn Fn(Epoch) -> Option<State>>) -> Option<Self> {
        let here = satellite(date)?;
        let State { position: p, velocity: v, acceleration: a } = here;
        let momentum = p.cross(v);
        if momentum.norm() == 0.0 || light.position.norm() == 0.0 { return None; }
        let moving = |s: State| Triple(Second::vector(s.position, s.velocity, s.acceleration));
        let (to_sun, to_satellite) = (moving(light), moving(here));
        let normal = to_satellite.cross(Triple(Second::vector(v, a, keplerian_jerk(p, v, a))));
        let cos = to_sun.dot(to_satellite) / (to_sun.norm() * to_satellite.norm());
        let beta = -to_sun.angle(normal);
        let beta = Second { v: beta.v + 0.5 * PI, ..beta };
        let delta = ((if cos.v <= 0.0 { -cos } else { cos }) / beta.sin_cos().1).acos();
        let delta = Timed::copysign(delta, -delta.d);
        Some(Self { date, satellite, sun, again, here, light, cos: cos.v, beta, delta, rate: momentum.scale(1.0 / p.norm_sq()).norm() })
    }

    fn beta_at(&self, date: Epoch) -> Option<f64> {
        let State { position: p, velocity: v, .. } = (self.satellite)(date)?;
        let (sun, momentum) = ((self.sun)(date)?, p.cross(v));
        // Orekit throws an exception for the angle from a vector without length
        if sun.norm() * momentum.norm() == 0.0 { return None; }
        Some(0.5 * PI - sun.angle(momentum))
    }

    /// The angle along the orbit from noon or midnight, for the angle between the satellite and there.
    fn along_orbit(&self, angle: f64) -> Option<f64> { Some(acos(cos(angle) / cos(self.beta_at(self.date)?))) }

    /// Half of a turn that starts when the usual yaw gets too fast.
    fn half_of_steep(&self, noon: f64) -> Option<f64> {
        let beta = self.beta_at(self.date)?.abs();
        Some(beta * (noon / beta - 1.0).sqrt())
    }

    fn glonass_noon(&self, rate: f64) -> Option<f64> {
        let steepest = atan(self.rate / rate);
        let beta = self.beta_at(self.date)?;
        if !(beta.abs() < steepest) { return Some(steepest); }
        let excess = |end: f64| {
            let along = self.rate * end / rate;
            end - 0.5 * (yaw(beta, along) - yaw(beta, -along)).abs()
        };
        let [a, b] = surround(excess, to_radians(75.0), [0.0, PI], 1.0, u32::MAX)?;
        Some(self.rate * solve(excess, a, b, 1.0e-8, 50)? / rate)
    }

    fn estimate<'t>(&self, turn: &'t mut Option<Turn>, half: f64, margin: f64) -> &'t mut Turn {
        let [start, end] = [self.delta.v - half, self.delta.v + half].map(|a| self.date.shifted(a / self.rate));
        if let Some(t) = turn {
            t.set_start(start, self.date);
            t.set_end(end, self.date);
        }
        turn.get_or_insert_with(|| Turn { start, end, margin, duration: end.since(start),
            trust: [start.since(self.date).abs(), end.shifted(margin).since(self.date).abs()] })
    }

    /// Whether a satellite with this yaw and yaw rate has yet to reach the usual yaw. Also finds when it does.
    fn still_turning(&self, turn: &mut Turn, angle: f64, slope: f64) -> Option<bool> {
        let end = turn.end.since(self.date);
        let lost = Cell::new(false);
        // the rate at which it gets closer, zero where both agree or are opposite
        let approach = |dt: f64| {
            let date = self.date.shifted(dt);
            let (Some(light), Some(State { position: p, velocity: v, .. })) = ((self.sun)(date), (self.satellite)(date)) else { lost.set(true); return f64::NAN };
            let aside = p.cross(light.cross(p));
            // with the Sun exactly above or below there is no yaw to reach, which is an error in Orekit
            if aside == Vector3::ZERO { lost.set(true); }
            let wanted = aside.normalize();
            let (s, c) = crate::math::fast::sin_cos(angle + dt * slope);
            let (up, normal) = (p.normalize(), p.cross(v).normalize());
            let x = Vector3::combine([-s, -c], [normal, up.cross(normal)]);
            wanted.dot(up.scale(-slope).cross(x))
        };
        let around = 2.0 * PI / slope.abs();
        let from = turn.start.since(self.date).min(end - 60.0);
        let mut found = surround(approach, end, [from, (from + around).max(end + 60.0)], around / 100.0, 100)?;
        if approach(found[0]) <= 0.0 {
            found = surround(approach, 0.5 * (found[0] + found[1] + around), [found[1], found[1] + around], around / 100.0, 100)?;
        }
        let dt = solve(approach, found[0], found[1], 1.0e-3, 100)?;
        // Orekit stops at the first date for which there is no state or no yaw
        if lost.get() { return None; }
        turn.set_end(self.date.shifted(dt), self.date);
        Some(dt > 0.0)
    }

    /// The turn of a Galileo satellite, which follows a Sun that keeps away from the plane of the orbit.
    fn smooth(&self, side: f64, steepest: f64, limit: f64) -> Second {
        let (sin_beta, cos_beta) = self.beta.sin_cos();
        let kept = sin(steepest).copysign(side);
        let along = self.delta.sin_cos().0 * 1f64.copysign(-self.cos * self.delta.d) * cos_beta;
        let less = |a: Second| Second { v: a.v - kept, ..a };
        let weight = (Real::abs(along) * (<Second as Real>::constant(PI) / sin(limit))).sin_cos().1;
        ((less(-sin_beta) + less(sin_beta) * weight) * 0.5).atan2(along)
    }

    /// Satellites that turn only while the Sun is far from the plane of the orbit, and change when their yaw is that of the orbit.
    fn far_from_sun(&self) -> Option<Yaw> {
        let (to_still, to_usual) = (to_radians(4.1), to_radians(3.9));
        let beta = self.beta_at(self.date)?;
        let change = beta - self.beta_at(self.date.shifted(-(2.0 * PI / self.rate)))?;
        let from_midnight = self.along_orbit(PI - acos(self.cos))?;
        let from_midnight = if self.here.velocity.dot(self.light.position) >= 0.0 { from_midnight } else { -from_midnight };
        if beta.abs() <= to_still - change.abs() { return Some(Yaw::Still); }
        if beta.abs() > to_usual + change.abs() { return Some(Yaw::Usual); }
        let closing = beta * change <= 0.0;
        if closing && beta.abs() >= to_still { return Some(Yaw::Usual); }
        if !closing && beta.abs() <= to_usual { return Some(Yaw::Still); }
        let since = normalize_angle(from_midnight - 0.5 * PI, PI) / self.rate;
        let then = self.beta_at(self.date.shifted(-since))?.abs();
        Some(if then <= if closing { to_still } else { to_usual } { Yaw::Still } else { Yaw::Usual })
    }

    fn attitude(&self, yaw: Yaw) -> Option<Motion> {
        let State { position: p, velocity: v, acceleration: a } = self.here;
        match yaw {
            Yaw::Usual => {
                let (here, light) = match self.again { Some(sun) => ((self.satellite)(self.date)?, sun(self.date)?), None => (self.here, self.light) };
                Motion::aligning([here.normalize(), light.cross(here).normalize()], [DOWN, Y], TOLERANCE)
            }
            Yaw::Still => {
                let s = if self.again.is_some() { (self.satellite)(self.date)? } else { self.here };
                Some(Lof { axes: Axes::LvlhCcsds, inertial: false }.motion(s.position, s.velocity, s.acceleration))
            }
            Yaw::Turning(yaw) => {
                let r2 = p.norm_sq();
                let jerk = Vector3::combine([-3.0 * p.dot(v) / r2, -a.norm() / r2.sqrt()], [a, v]);
                let normal = self.here.cross(State { position: v, velocity: a, acceleration: jerk });
                let (s, c) = yaw.sin_cos();
                let across = |s: f64, c: f64| Vector3::new(-s, -c, 0.0);
                let normal_axis = State { position: across(s.v, c.v), velocity: across(s.d, c.d), acceleration: across(s.dd, c.dd) };
                Motion::aligning([self.here.normalize(), normal.normalize()], [DOWN, normal_axis], TOLERANCE)
            }
        }
    }
}

/// The attitudes of one satellite, with the turns seen so far.
#[derive(Clone, Debug)]
pub struct Steering { block: Block, turns: Turns<Turn> }

impl Steering {
    pub fn new(block: Block) -> Self { Self { block, turns: Turns::default() } }

    /// Attitude relative to the inertial frame in which `satellite` and `sun` give the states around a date. `None` where they give
    /// none, and where Orekit finds no attitude.
    pub fn attitude(&mut self, date: Epoch, satellite: &dyn Fn(Epoch) -> Option<State>, sun: &dyn Fn(Epoch) -> Option<State>) -> Option<Motion> {
        self.follow(date, Scene::new(date, satellite, sun(date)?, &|date| Some(sun(date)?.position), None)?)
    }

    /// The same where the position of the Sun is also computed alone, as in frames that are not aligned with GCRF.
    pub(crate) fn seen(&mut self, date: Epoch, satellite: &dyn Fn(Epoch) -> Option<State>, sun: &dyn Fn(Epoch) -> Option<State>, sun_place: &dyn Fn(Epoch) -> Option<Vector3>) -> Option<Motion> {
        self.follow(date, Scene::new(date, satellite, sun(date)?, sun_place, Some(sun))?)
    }

    fn follow(&mut self, date: Epoch, scene: Scene<'_>) -> Option<Motion> {
        let known = self.turns.from(date).filter(|&i| self.turns.nodes[i].turn.holds(date));
        let mut turn = known.map(|i| self.turns.nodes[i].turn);
        let motion = self.block.yaw(&scene, &mut turn).and_then(|yaw| scene.attitude(yaw));
        if let Some(turn) = turn {
            if let Some(i) = known { self.turns.nodes[i].turn = turn; } else if motion.is_some() { self.turns.insert(turn); }
        }
        motion
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const RATE: f64 = 1.4585e-4;

    /// A circular orbit whose plane is `beta` away from the Sun, at noon at the date zero.
    fn orbit(beta: f64) -> impl Fn(Epoch) -> Option<State> {
        let (toward, across) = (Vector3::new(beta.cos(), 0.0, -beta.sin()), Vector3::PLUS_J);
        move |date| {
            let (s, c) = (RATE * date.since(Epoch::J2000)).sin_cos();
            let r = 26_560e3;
            let p = Vector3::combine([r * c, r * s], [toward, across]);
            Some(State { position: p, velocity: Vector3::combine([-r * RATE * s, r * RATE * c], [toward, across]), acceleration: p.scale(-RATE * RATE) })
        }
    }
    fn sun(_: Epoch) -> Option<State> { Some(State::fixed(Vector3::new(1.5e11, 0.0, 0.0))) }

    #[test]
    fn all_types_look_down_and_turn_no_faster_than_they_can() {
        for (name, limit) in [("BLOCK IIA", 0.1211), ("BLOCK IIR-M", 0.2), ("BLOCK IIF", 0.11), ("GLONASS-M", 0.25), ("GALILEO-2", 0.203), ("BEIDOU-2M", 0.01), ("BEIDOU-2G", 0.01)] {
            let (mut law, orbit) = (Steering::new(Block::from_name(name, 1).unwrap()), orbit(0.004));
            let mut fastest = 0.0_f64;
            for i in 0..1440 {
                let date = Epoch::J2000.shifted(30.0 * i as f64);
                let motion = law.attitude(date, &orbit, &sun).unwrap();
                let down = motion.rotation.apply(-orbit(date).unwrap().position.normalize());
                assert!((down - Vector3::PLUS_K).norm() < 1e-13, "{name}");
                fastest = fastest.max(motion.rate.z.abs());
            }
            // the turn of Galileo is not the fastest at its middle
            assert!(fastest < to_radians(limit) * 1.2 + RATE, "{name}: {}", fastest.to_degrees());
        }
        assert_eq!(Block::from_name("BLOCK IIA", 33), None);
        assert_eq!(Block::from_name("SPUTNIK", 1), None);
    }

    /// Without a margin a turn ends at its last moment, not a second later.
    #[test]
    fn the_ends_of_a_turn_belong_to_it() {
        let at = |t: f64| Epoch::J2000.shifted(t);
        let turn = Turn { start: at(0.0), end: at(100.0), margin: 50.0, duration: 100.0, trust: [0.0; 2] };
        assert_eq!([-0.5, 0.0, 150.0, 150.5].map(|t| turn.holds(at(t))), [false, true, true, false]);
    }

    /// Neither a satellite that falls straight down nor a light at the centre gives a plane to turn in.
    #[test]
    fn a_plane_needs_a_motion_and_a_light() {
        let state = |p: Vector3, v: Vector3| State { position: p, velocity: v, acceleration: p.scale(-1e-8) };
        let (round, down) = (state(Vector3::new(2.6e7, 0.0, 0.0), Vector3::new(0.0, 3.9e3, 1.0)), state(Vector3::new(2.6e7, 0.0, 0.0), Vector3::new(3.9e3, 0.0, 0.0)));
        let (far, here) = (state(Vector3::new(1e10, 1.5e11, 0.0), Vector3::ZERO), state(Vector3::ZERO, Vector3::ZERO));
        let scene = |satellite: State, light: State| { let of = |_| Some(satellite); Scene::new(Epoch::J2000, &of, light, &|_| None, None).is_some() };
        assert_eq!([scene(round, far), scene(down, far), scene(round, here)], [true, false, false]);
    }
}
