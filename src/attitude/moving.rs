//! Attitudes with their rate and acceleration, for states in an inertial frame.
use super::central;
use crate::ccsds::Motion;
use crate::ellipsoid::{Ellipsoid, Geodetic};
use crate::errors::{Error, Hipparchus, Orekit};
use crate::frames::dual::Timed;
use crate::frames::Spin;
use crate::geodetic;
use crate::lof::{from_axes, keplerian_jerk, Axis, Number};
use crate::math::fast::atan2;
use crate::math::hermite::Hermite;
use crate::math::matrix::least_squares;
use crate::math::quaternion::{apply, revert, turned};
use crate::math::second::Second;
use crate::math::vector::linear_combination;
use crate::math::{Convention, Rotation, Vector3};
use crate::time::TimeOffset;
use std::array::from_fn;

/// How far a rate may be from both of the vectors it follows, relative to their size.
const TOLERANCE: f64 = 1.0e-9;

/// Position, velocity and acceleration, or any vector with its first two derivatives.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct State { pub position: Vector3, pub velocity: Vector3, pub acceleration: Vector3 }

impl State {
    pub const fn fixed(position: Vector3) -> Self { Self { position, velocity: Vector3::ZERO, acceleration: Vector3::ZERO } }

    /// From this one to another.
    pub fn to(self, end: Self) -> Self {
        Self { position: end.position - self.position, velocity: end.velocity - self.velocity, acceleration: end.acceleration - self.acceleration }
    }

    pub fn normalize(self) -> Self {
        let k = 1.0 / self.position.norm();
        let (u, v, w) = (self.position.scale(k), self.velocity.scale(k), self.acceleration.scale(k));
        let (uv, v2, uw) = (u.dot(v), v.dot(v), u.dot(w));
        Self { position: u, velocity: Vector3::combine([1.0, -uv], [v, u]), acceleration: Vector3::combine([1.0, -2.0 * uv, 3.0 * uv * uv - v2 - uw], [w, v, u]) }
    }

    pub fn cross(self, b: Self) -> Self {
        let ((p, v, a), (q, w, c)) = ((self.position, self.velocity, self.acceleration), (b.position, b.velocity, b.acceleration));
        Self {
            position: p.cross(q), velocity: Vector3::combine([1.0, 1.0], [p.cross(w), v.cross(q)]),
            acceleration: Vector3::combine([1.0, 2.0, 1.0], [p.cross(c), v.cross(w), a.cross(q)]),
        }
    }

    pub(super) fn numbers(self) -> [Second; 3] { Second::vector(self.position, self.velocity, self.acceleration) }
    /// The direction of the position as it moves.
    pub(super) fn direction(self) -> [Second; 3] { Axis(self.numbers()).normalize().0 }
    pub(super) fn parts(self) -> [Vector3; 3] { [self.position, self.velocity, self.acceleration] }
    /// Later, with constant acceleration.
    pub(super) fn after(self, dt: f64) -> Self {
        let Self { position: p, velocity: v, acceleration: a } = self;
        Self { position: Vector3::combine([1.0, dt, 0.5 * dt * dt], [p, v, a]), velocity: Vector3::combine([1.0, dt], [v, a]), acceleration: a }
    }
}

impl From<[Vector3; 3]> for State { fn from([position, velocity, acceleration]: [Vector3; 3]) -> Self { Self { position, velocity, acceleration } } }

impl From<[Second; 3]> for State {
    fn from([x, y, z]: [Second; 3]) -> Self {
        let part = |f: fn(Second) -> f64| Vector3::new(f(x), f(y), f(z));
        Self { position: part(|c| c.v), velocity: part(|c| c.d), acceleration: part(|c| c.dd) }
    }
}

impl Motion {
    /// The same state seen from the frame that turns like this.
    pub fn apply(self, s: State) -> State {
        let Self { rotation, rate, acceleration } = self;
        let position = rotation.apply(s.position);
        let across = rate.cross(position);
        let velocity = rotation.apply(s.velocity) - across;
        State {
            position, velocity,
            acceleration: Vector3::combine([1.0, -2.0, -1.0, -1.0], [rotation.apply(s.acceleration), rate.cross(velocity), rate.cross(across), acceleration.cross(position)]),
        }
    }

    /// The motion that takes the directions `u` to the directions `v`, all moving. An error if no rate and acceleration do.
    pub fn aligning(u: [State; 2], v: [State; 2], tolerance: f64) -> Result<Self, Error> {
        let rotation = Rotation::aligning(u.map(|u| u.position), v.map(|v| v.position));
        let axes = v.map(|v| v.position);
        let rate = turning(axes, from_fn(|i| rotation.apply(u[i].velocity) - v[i].velocity), tolerance)?;
        let acceleration = turning(axes, from_fn(|i| Vector3::combine([1.0, -2.0, -1.0, -1.0],
            [rotation.apply(u[i].acceleration), rate.cross(v[i].velocity), rate.cross(rate.cross(v[i].position)), v[i].acceleration])), tolerance)?;
        Ok(Self { rotation, rate, acceleration })
    }
}

/// The vector whose cross products with `v` are `c`.
fn turning(v: [Vector3; 2], c: [Vector3; 2], tolerance: f64) -> Result<Vector3, Error> {
    let squares = v.map(Vector3::norm_sq);
    let sizes = squares.map(f64::sqrt);
    // Orekit goes on with directions that are not numbers
    if sizes.iter().any(|s| s.is_nan()) { return Ok(Vector3::new(f64::NAN, f64::NAN, f64::NAN)); }
    let threshold = tolerance * f64::max(sizes[0], sizes[1]);
    let [a, b] = v;
    let mut columns = [[0.0, -a.z, a.y, 0.0, -b.z, b.y], [a.z, 0.0, -a.x, b.z, 0.0, -b.x], [-a.y, a.x, 0.0, -b.y, b.x, 0.0]];
    let mut found = [0.0; 3];
    let found = if least_squares(&mut columns, &mut [c[0].x, c[0].y, c[0].z, c[1].x, c[1].y, c[1].z], &mut found, threshold) {
        Vector3::new(found[0], found[1], found[2])
    } else {
        let wanted = c.map(Vector3::norm);
        if wanted.iter().all(|&n| n <= threshold) { return Ok(Vector3::ZERO); }
        if (0..2).any(|i| sizes[i] <= threshold && wanted[i] >= threshold) { return Err(too_large(wanted[usize::from(!(sizes[0] <= threshold && wanted[0] >= threshold))])); }
        if !(a.cross(b).norm() <= threshold && squares[0] > threshold) { return Err(Hipparchus::SingularMatrix.into()); }
        a.cross(c[0]).scale(1.0 / squares[0])
    };
    for i in 0..2 {
        let off = found.cross(v[i]).distance(c[i]);
        if off > threshold { return Err(too_large(off)); }
    }
    Ok(found)
}

/// Something that had to be zero.
#[cold]
pub(crate) fn too_large(size: f64) -> Error { Error::new(Hipparchus::NumberTooLarge, [size.into(), 0.into()]) }

/// A point of the Earth, or one that depends on where the satellite is.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Target {
    /// Earth-fixed.
    Point(Vector3),
    /// Of the ellipsoid, in the direction of its centre.
    Centre(Ellipsoid),
    /// Of the ellipsoid, right below. Its motion is only known for a satellite with an acceleration.
    Nadir(Ellipsoid),
}

impl Target {
    /// The rotation to Z towards the target and the velocity in the XZ plane, computed alone; an error for a satellite at the target. `to_earth` leads to the Earth-fixed frame.
    pub(super) fn pointing(&self, p: Vector3, v: Vector3, to_earth: Rotation) -> Result<Rotation, Error> {
        let target = to_earth.apply_inverse(match self {
            Self::Point(target) => *target,
            Self::Centre(e) => central(e, to_earth.apply(p)),
            Self::Nadir(e) => e.below(to_earth.apply(p)),
        });
        if (target - p).norm() == 0.0 { return Err(Orekit::SatelliteCollidedWithTarget.into()); }
        let sight = (target - p).normalize();
        let side = sight.cross(v);
        Some(super::pointing(target, p, v)).filter(|q| !q.q0.is_nan() || side.norm() != 0.0 && span([sight, side.normalize()])).ok_or_else(super::no_axes)
    }

    /// Where the target of a satellite is, in the inertial frame. `earth` leads to the Earth-fixed frame.
    pub fn state(&self, satellite: State, earth: Spin) -> Result<State, Error> {
        let turning = Motion::uniform(earth.rotation, earth.rate);
        Ok(match self {
            Self::Point(p) => turning.revert().apply(State::fixed(*p)),
            Self::Centre(e) => turning.revert().apply(towards_centre(e, turning.apply(satellite))),
            Self::Nadir(_) if satellite.acceleration == Vector3::ZERO => return Err(Error::refused("the point below moves in a way that is only known for a satellite with an acceleration")),
            Self::Nadir(e) => {
                let q = earth_quaternion(earth);
                apply(revert(q), geodetic::moving_below(e, apply(q, satellite.numbers()))).into()
            }
        })
    }
}

/// When [`seen`] looks, relative to its date.
pub fn sight_shifts() -> [TimeOffset; 3] { [TimeOffset::new(-1, 900_000_000_000_000_000), TimeOffset::new(0, 0), TimeOffset::new(0, 100_000_000_000_000_000)] }

/// Where an axis of the satellite, `direction`, meets the ellipsoid (`LofOffsetPointing`), in the inertial frame. Everything is given for
/// 0.1 s earlier, for the date itself and for 0.1 s later: the position, the rotation to the satellite and the Earth. An error if it
/// looks past the Earth.
pub fn seen(ellipsoid: &Ellipsoid, direction: Vector3, positions: [Vector3; 3], rotations: [Rotation; 3], earth: [Spin; 3]) -> Result<State, Error> {
    let mut table = Hermite::<3, 3>::new();
    for (i, dt) in sight_shifts().map(TimeOffset::to_f64).into_iter().enumerate() {
        let from = -rotations[i].apply(-positions[i]);
        let turn = rotations[i].revert().compose(earth[i].rotation, Convention::FrameTransform);
        let p = meets(ellipsoid, turn.apply(direction), turn.apply(from))?;
        table.add(dt, &[[p.x, p.y, p.z]]);
    }
    Ok(Motion::uniform(earth[1].rotation, earth[1].rate).revert().apply(middle(&table)))
}

/// The point of the ellipsoid that is seen in a direction, all in its frame. An error if there is none.
pub(super) fn meets(ellipsoid: &Ellipsoid, sight: Vector3, from: Vector3) -> Result<Vector3, Error> {
    let along = Vector3::combine([1.0, Ellipsoid::WGS84.radius], [from, sight]) - from;
    let size = along.norm_sq();
    let p = ellipsoid.crossing(Vector3::combine([1.0, -from.dot(along) / size], [from, along]), along.scale(1.0 / size.sqrt()), from).ok_or(Orekit::AttitudePointingLawDoesNotPointToGround)?;
    let g = 1.0 - ellipsoid.flattening;
    let place = Geodetic::normalized(atan2(p.z, g * g * (p.x * p.x + p.y * p.y).sqrt()), atan2(p.y, p.x), 0.0);
    let p = ellipsoid.position(&place);
    if (p - from).dot(sight) < 0.0 { Err(Orekit::AttitudePointingLawDoesNotPointToGround.into()) } else { Ok(p) }
}

/// How something moves at the date zero of a table of its positions.
pub(super) fn middle<const N: usize>(table: &Hermite<N, 3>) -> State { table.at_zero::<3>().map(|[x, y, z]| Vector3::new(x, y, z)).into() }

/// See [`central`].
pub(super) fn towards_centre(e: &Ellipsoid, s: State) -> State {
    let size = Vector3::new(e.radius, e.radius, e.radius * (1.0 - e.flattening));
    let over = |a: Vector3| [a.x / size.x, a.y / size.y, a.z / size.z];
    let (u, v, w) = (over(s.position), over(s.velocity), over(s.acceleration));
    let d2 = u[0] * u[0] + u[1] * u[1] + u[2] * u[2];
    let d = d2.sqrt();
    let d1 = linear_combination(u, v) / d;
    let slope = -d1 / d2;
    let second = (linear_combination(u, w) + v[0] * v[0] + v[1] * v[1] + v[2] * v[2] - d1 * d1) / d;
    let bend = (2.0 * d1 * d1 - d * second) / (d * d2);
    let k = 1.0 / d;
    State {
        position: central(e, s.position), velocity: Vector3::combine([k, slope], [s.velocity, s.position]),
        acceleration: Vector3::combine([k, 2.0 * slope, bend], [s.acceleration, s.velocity, s.position]),
    }
}

const Y: State = State::fixed(Vector3::PLUS_J);
const Z: State = State::fixed(Vector3::PLUS_K);

/// Z towards a target, with the velocity of the satellite in the XZ plane.
pub fn facing(satellite: State, target: State) -> Result<Motion, Error> {
    let State { position: p, velocity: v, acceleration: a } = satellite;
    let sight = satellite.to(target);
    if sight.position.norm() == 0.0 { return Err(Orekit::SatelliteCollidedWithTarget.into()); }
    let r2 = p.norm_sq();
    let jerk = Vector3::combine([-3.0 * p.dot(v) / r2, -a.norm() / r2.sqrt()], [a, v]);
    let normal = sight.cross(State { position: v, velocity: a, acceleration: jerk }).normalize();
    Motion::aligning([sight.normalize(), normal], [Z, Y], TOLERANCE)
}

/// The same with the velocity of the target relative to the ground in the XZ plane, so that images are not skewed. For a
/// target that stays where it is, rounding alone decides how the satellite turns about Z, as in Orekit.
pub fn compensated(satellite: State, target: State, earth: Spin) -> Result<Motion, Error> {
    let from_earth = Motion::uniform(earth.rotation, earth.rate).revert();
    let sliding = from_earth.revert().apply(target);
    over_ground(satellite.to(target), sliding, from_earth)
}

/// The same for the way from the satellite to the target, the motion of the latter on the ground, and the turn from there.
pub(super) fn over_ground(sight: State, sliding: State, from_earth: Motion) -> Result<Motion, Error> {
    let v = from_earth.rotation.apply(sliding.velocity);
    let a = Vector3::combine([1.0, -1.0], [from_earth.rotation.apply(sliding.acceleration), from_earth.rate.cross(v)]);
    let normal = sight.cross(State { position: v, velocity: a, acceleration: Vector3::ZERO }).normalize();
    Motion::aligning([sight.normalize(), normal.normalize()], [Z, Y], TOLERANCE)
}

/// Turns the attitude `base` about Z until the Sun is in the plane of Z and `phasing`, a direction of the satellite.
pub fn steered(base: Motion, satellite: State, sun: State, phasing: Vector3) -> Result<Motion, Error> {
    let normal = Z.cross(base.apply(satellite.to(sun)));
    let phasing = State::fixed(Vector3::PLUS_K.cross(phasing).normalize());
    Ok(Motion::aligning([Z, normal.normalize()], [Z, phasing], TOLERANCE)?.after(base))
}

/// The direction `pointing` of the satellite towards a body, and `phasing` as close as possible to the inertial direction `sky`.
/// The acceleration is left at zero, as in Orekit.
pub fn celestial(satellite: State, body: State, sky: Vector3, pointing: Vector3, phasing: Vector3) -> Motion {
    let State { position: p, velocity, .. } = satellite.to(body);
    let rate = p.cross(velocity).scale(1.0 / p.dot(p));
    let across = p.cross(sky);
    let compensation = -rate.cross(sky).dot(across) / across.norm_sq();
    let rotation = Rotation::aligning([p, sky], [pointing, phasing]);
    Motion::uniform(rotation, rotation.apply(Vector3::combine([1.0, compensation], [rate, p])))
}

/// An attitude that also turns about an axis of the satellite, by `rate` (rad/s) for `elapsed` seconds.
pub fn spinning(base: Motion, axis: Vector3, rate: f64, elapsed: f64) -> Motion {
    let turn = Rotation::from_axis_angle(axis, rate * elapsed, Convention::FrameTransform);
    Motion::uniform(turn, axis.scale(rate / axis.norm())).after(base)
}

/// Whether axes can follow two directions that are numbers. Orekit fails for some along one line, and also for some so long that the square of their product is infinite, or if the first has no length and the other is no number.
pub(super) fn span([a, b]: [Vector3; 2]) -> bool {
    let across = a.cross(b);
    across.norm() != 0.0 && across.normalize().cross(a).norm() != 0.0 && a.norm() != 0.0
}

/// What an axis of the satellite can point at.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Direction { Sun, Earth, Nadir, North, East, Velocity, Momentum }

impl Direction {
    pub const ALL: [Self; 7] = [Self::Sun, Self::Earth, Self::Nadir, Self::North, Self::East, Self::Velocity, Self::Momentum];

    /// The direction at one date, computed alone. Orekit fails for one without a length.
    pub(super) fn now(self, p: Vector3, v: Vector3, sun: Vector3, ellipsoid: &Ellipsoid, to_earth: Rotation) -> Result<Vector3, Error> {
        self.at_once(p, v, || sun, |axis| to_earth.apply_inverse(axis(&ellipsoid.geodetic(to_earth.apply(p)))))
    }

    /// The same, given how to find the Sun and an axis at the place on the ground below.
    pub(super) fn at_once(self, p: Vector3, v: Vector3, sun: impl FnOnce() -> Vector3, ground: impl FnOnce(fn(&Geodetic) -> Vector3) -> Vector3) -> Result<Vector3, Error> {
        let along = |v: Vector3| if v.norm() == 0.0 { Err(super::no_axes()) } else { Ok(v.normalize()) };
        match self {
            Self::Sun => along(sun() - p),
            Self::Earth => along(-p),
            Self::Velocity => along(v),
            Self::Momentum => along(p.cross(v)),
            Self::Nadir => Ok(ground(|g| -g.zenith())),
            Self::North => Ok(ground(Geodetic::north)),
            Self::East => Ok(ground(Geodetic::east)),
        }
    }

    fn numbers(self, s: State, sun: State, ellipsoid: &Ellipsoid, earth: Spin) -> [Second; 3] {
        let q = earth_quaternion(earth);
        let ground = |axis: fn(Second, Second, Second, Second) -> [Second; 3]| {
            let p = apply(q, s.numbers());
            let ((sp, cp), (sl, cl)) = (geodetic::latitude(ellipsoid, p).sin_cos(), geodetic::longitude(p).sin_cos());
            apply(revert(q), axis(sp, cp, sl, cl))
        };
        match self {
            Self::Sun => s.to(sun).direction(),
            Self::Nadir => ground(|sp, cp, sl, cl| [-(cl * cp), -(sl * cp), -sp]),
            Self::North => ground(|sp, cp, sl, cl| [-(cl * sp), -(sl * sp), cp]),
            Self::East => ground(|_, _, sl, cl| [-sl, cl, Second::ZERO]),
            Self::Earth | Self::Velocity | Self::Momentum => self.own(s),
        }
    }

    /// Those that only the motion of the satellite decides.
    pub(super) fn own(self, s: State) -> [Second; 3] {
        let velocity = Axis(Second::vector(s.velocity, s.acceleration, keplerian_jerk(s.position, s.velocity, s.acceleration)));
        match self {
            Self::Velocity => velocity.normalize().0,
            Self::Momentum => Axis(s.numbers()).cross(velocity).normalize().0,
            _ => Axis(s.numbers()).opposite().normalize().0,
        }
    }
}

/// The first axis of the satellite along the first direction, and the second as close as possible to the second.
pub fn aligned(satellite: State, sun: State, ellipsoid: &Ellipsoid, earth: Spin, axes: [Vector3; 2], directions: [Direction; 2]) -> Motion {
    along(axes, directions.map(|d| d.numbers(satellite, sun, ellipsoid, earth)))
}

/// The same for two directions as they move.
pub(super) fn along(axes: [Vector3; 2], [first, second]: [[Second; 3]; 2]) -> Motion {
    let triad = |a: [Second; 3], b: [Second; 3]| {
        let (a, b) = (Axis(a), Axis(b));
        let c = a.cross(b).normalize();
        [a.normalize().0, c.cross(a).normalize().0, c.0]
    };
    let u = triad(first, second);
    let v = triad(axes[0].fixed(), axes[1].fixed());
    Motion::of(from_axes(from_fn(|i| from_fn(|j| u[0][j] * v[0][i] + u[1][j] * v[1][i] + u[2][j] * v[2][i]))))
}

impl Vector3 { fn fixed(self) -> [Second; 3] { Second::vector(self, Self::ZERO, Self::ZERO) } }

/// Quaternion to the Earth-fixed frame, turning at the rate of its date.
fn earth_quaternion(earth: Spin) -> [Second; 4] {
    let q = earth.rotation;
    turned([q.q0, q.q1, q.q2, q.q3].map(Second::constant), earth.rate.fixed(), Second { v: 0.0, d: 1.0, dd: 0.0 })
}

#[cfg(test)]
mod tests {
    use super::*;

    const EARTH: Ellipsoid = Ellipsoid { radius: 6_378_137.0, flattening: 1.0 / 298.257 };

    /// A circular orbit, and the Earth-fixed frame, some seconds later.
    fn at(t: f64) -> (State, Spin) {
        let (r, n, turn) = (7e6, 1.078e-3, 7.292e-5);
        let (s, c) = (n * t + 0.4).sin_cos();
        let (x, y) = (Vector3::PLUS_I, Vector3::new(0.0, 0.3, 0.953_939_201_416_945_7));
        let p = Vector3::combine([r * c, r * s], [x, y]);
        let v = Vector3::combine([-r * n * s, r * n * c], [x, y]);
        let q = Rotation::from_axis_angle(Vector3::PLUS_K, turn * t, Convention::FrameTransform);
        (State { position: p, velocity: v, acceleration: p.scale(-n * n) }, Spin { rotation: q, rate: Vector3::new(0.0, 0.0, turn) })
    }

    #[test]
    fn rates_are_those_of_the_rotation() {
        let ground = Vector3::new(5.9e6, 2.4e6, 0.5e6);
        let sun = State::fixed(Vector3::new(1.2e11, 0.8e11, 0.3e11));
        let laws: [fn(State, State, Spin, State) -> Result<Motion, Error>; 3] = [|s, t, _, _| facing(s, t), |s, t, earth, _| compensated(s, t, earth),
            |s, t, _, sun| steered(facing(s, t)?, s, sun, Vector3::PLUS_I)];
        for target in [Target::Point(ground), Target::Centre(EARTH), Target::Nadir(EARTH)] {
            for (k, law) in laws.iter().enumerate() {
                // a point that stays where it is gives no direction for yaw compensation
                if k == 1 && target == Target::Point(ground) { continue; }
                let motion = |t: f64| { let (s, earth) = at(t); law(s, target.state(s, earth).unwrap(), earth, sun).unwrap() };
                let (now, h) = (motion(0.0), 0.01);
                let (s, earth) = at(0.0);
                let sight = target.state(s, earth).unwrap().position - s.position;
                let off = (now.rotation.apply(sight.normalize()) - Vector3::PLUS_K).norm();
                assert!(off < 1e-14, "{target:?}, law {k}: {off}");
                // where the motion leads in a short time, against the attitude then
                let (later, guess) = (motion(h), now.shifted(h));
                let error = later.rotation.compose(guess.rotation.revert(), Convention::VectorOperator).angle();
                assert!(error < 1e-10, "{target:?}, law {k}: {error}");
                assert!((later.rate - guess.rate).norm() < 1e-8, "{target:?}, law {k}");
            }
        }
    }

    #[test]
    fn impossible_attitudes_are_refused() {
        let (s, earth) = at(0.0);
        assert!(facing(s, State::fixed(s.position)).is_err());
        assert!(Target::Nadir(EARTH).state(State { acceleration: Vector3::ZERO, ..s }, earth).is_err());
        // two directions whose angle changes cannot follow two that keep theirs
        let moving = State { velocity: Vector3::PLUS_I, ..State::fixed(Vector3::PLUS_J) };
        assert!(Motion::aligning([State::fixed(Vector3::PLUS_I), moving], [State::fixed(Vector3::PLUS_I), State::fixed(Vector3::PLUS_J)], 1e-9).is_err());
    }

    #[test]
    fn axes_follow_their_directions() {
        let (s, earth) = at(0.0);
        let q = aligned(s, State::fixed(Vector3::PLUS_I.scale(1.5e11)), &EARTH, earth, [Vector3::PLUS_K, Vector3::PLUS_I], [Direction::Earth, Direction::Velocity]).rotation;
        assert!((q.apply(-s.position.normalize()) - Vector3::PLUS_K).norm() < 1e-14);
        assert!((q.apply(s.velocity.normalize()) - Vector3::PLUS_I).norm() < 1e-14);
    }
}
