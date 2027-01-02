//! Rotations with their rate and acceleration, and the ways in which attitude messages write them.
use super::dump::Columns;
use crate::attitude::State;
use crate::ephemeris::window;
use crate::math::hermite::Hermite;
use crate::math::second::Second;
use crate::math::taylor::Taylor;
use crate::math::vector::linear_combination;
use crate::math::{fast, Convention, Rotation, Vector3};
use crate::time::Epoch;
use std::f64::consts::{FRAC_PI_2, PI, TAU};
use std::ops::{Add, Mul, Neg, Sub};

/// A value with `N` time derivatives, 2 at most, rounded like Hipparchus' numbers of the same sort.
#[derive(Clone, Copy, Debug)]
struct Jet<const N: usize>([f64; 3]);

impl<const N: usize> Jet<N> {
    fn constant(v: f64) -> Self { Self([v, 0.0, 0.0]) }
    fn value(self) -> f64 { self.0[0] }
    /// The derivatives that exist, without those that would cost time for nothing.
    fn with(v: f64, first: impl FnOnce() -> f64, second: impl FnOnce() -> f64) -> Self {
        Self([v, if N > 0 { first() } else { 0.0 }, if N > 1 { second() } else { 0.0 }])
    }
    /// A function of this number, given its value and derivatives.
    fn compose(self, f: [f64; 3]) -> Self {
        let [_, d, dd] = self.0;
        Self::with(f[0], || f[1] * d, || linear_combination([f[1], f[2]], [dd, d * d]))
    }
    fn square(self) -> Self {
        let [v, d, dd] = self.0;
        Self::with(v * v, || 2.0 * v * d, || 2.0 * (v * dd + d * d))
    }
    fn sqrt(self) -> Self {
        let [v, d, dd] = self.0;
        let s = v.sqrt();
        if N < 2 { return Self::with(s, || (1.0 / (2.0 * s)) * d, || 0.0); }
        let twice = 2.0 * s;
        let first = d / twice;
        Self([s, first, (dd - 2.0 * first * first) / twice])
    }
    fn reciprocal(self) -> Self {
        let [v, d, dd] = self.0;
        let inv = 1.0 / v;
        let inv2 = inv * inv;
        Self::with(inv, || -d * inv2, || linear_combination([2.0 * d, -v], [d, dd]) * (inv * inv2))
    }
    fn divide(self, b: Self) -> Self {
        let ([v, d, dd], [w, e, ee]) = (self.0, b.0);
        let inv = 1.0 / w;
        let inv2 = inv * inv;
        Self::with(v * inv, || linear_combination([d, -v], [w, e]) * inv2,
            || linear_combination([dd, -2.0 * d, 2.0 * v, -v], [w * w, w * e, e * e, w * ee]) * (inv * inv2))
    }
    fn sin_cos(self) -> (Self, Self) {
        let (s, c) = fast::sin_cos(self.value());
        (self.compose([s, c, -s]), self.compose([c, -s, -c]))
    }
    fn asin(self) -> Self {
        let v = self.value();
        if N < 2 { return self.compose([fast::asin(v), 1.0 / (1.0 - v * v).sqrt(), 0.0]); }
        let inv = 1.0 / (1.0 - v * v);
        let s = inv.sqrt();
        self.compose([fast::asin(v), s, s * v * inv])
    }
    fn acos(self) -> Self {
        let v = self.value();
        if N < 2 { return self.compose([fast::acos(v), -1.0 / (1.0 - v * v).sqrt(), 0.0]); }
        let inv = 1.0 / (1.0 - v * v);
        let s = -inv.sqrt();
        self.compose([fast::acos(v), s, s * v * inv])
    }
    fn atan2(self, x: Self) -> Self {
        let ([v, d, _], [w, e, _]) = (self.0, x.0);
        let angle = fast::atan2(v, w);
        if N < 2 { return Self::with(angle, || linear_combination([w, -e], [d, v]) * (1.0 / (v * v + w * w)), || 0.0); }
        let ratio = if w != 0.0 { self.divide(x) } else { -x.divide(self) };
        let r = ratio.value();
        let inv = 1.0 / (1.0 + r * r);
        let [_, first, second] = ratio.compose([0.0, inv, -2.0 * r * inv * inv]).0;
        Self([angle, first, second])
    }
    fn with_sign(self, sign: f64) -> Self { if self.value().is_sign_negative() == (sign.is_sign_negative() && !sign.is_nan()) { self } else { -self } }
    fn minus(self, a: f64) -> Self { Self([self.0[0] - a, self.0[1], self.0[2]]) }
    /// Length of the part of a unit vector across an axis.
    fn across(a: Self, b: Self) -> Self { (a.square() + b.square()).sqrt() }
}

impl<const N: usize> Add for Jet<N> { type Output = Self; fn add(self, b: Self) -> Self { Self(std::array::from_fn(|i| self.0[i] + b.0[i])) } }
impl<const N: usize> Sub for Jet<N> { type Output = Self; fn sub(self, b: Self) -> Self { Self(std::array::from_fn(|i| self.0[i] - b.0[i])) } }
impl<const N: usize> Neg for Jet<N> { type Output = Self; fn neg(self) -> Self { Self(self.0.map(|v| -v)) } }
impl<const N: usize> Mul<f64> for Jet<N> { type Output = Self; fn mul(self, a: f64) -> Self { Self(self.0.map(|v| v * a)) } }
impl<const N: usize> Mul for Jet<N> {
    type Output = Self;
    fn mul(self, b: Self) -> Self {
        let ([v, d, dd], [w, e, ee]) = (self.0, b.0);
        Self::with(v * w, || linear_combination([d, v], [w, e]), || linear_combination([dd, 2.0 * d, v], [w, e, ee]))
    }
}

/// Whether the angle to an axis can be told.
fn far<const N: usize>(s: Jet<N>, c: Jet<N>) -> bool { s.value() * s.value() + c.value() * c.value() > 1.0e-30 }

/// Order of three rotations around the axes of a frame, by the numbers of these axes.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Order([usize; 3]);

impl Order {
    const ZXZ: Self = Self([2, 0, 2]);
    pub(crate) const XYZ: Self = Self([0, 1, 2]);

    /// From a name such as "ZYX".
    pub fn new(name: &str) -> Option<Self> {
        let mut axes = name.bytes().map(|c| c.wrapping_sub(b'X') as usize).filter(|a| *a < 3);
        Some(Self([axes.next()?, axes.next()?, axes.next()?]))
    }

    pub fn axis(self, i: usize) -> usize { self.0[i] }
}

/// Quaternion with derivatives.
#[derive(Clone, Copy, Debug)]
struct Turn<const N: usize>([Jet<N>; 4]);

impl<const N: usize> Turn<N> {
    fn normalized(q: [Jet<N>; 4]) -> Self {
        let inv = (q[0].square() + q[1].square() + q[2].square() + q[3].square()).sqrt().reciprocal();
        Self(q.map(|c| inv * c))
    }

    /// From angles around the axes of the frame as it turns.
    fn from_angles(order: Order, angles: [Jet<N>; 3]) -> Self {
        let [a, b, c] = std::array::from_fn(|i| {
            let axis: [Jet<N>; 3] = std::array::from_fn(|k| Jet::constant(if k == order.0[i] { 1.0 } else { 0.0 }));
            let norm = (axis[0].square() + axis[1].square() + axis[2].square()).sqrt();
            let (s, c) = (angles[i] * 0.5).sin_cos();
            let k = s.divide(norm);
            Self([c, k * axis[0], k * axis[1], k * axis[2]])
        });
        let inner = c.after(b.0, |x, y| y * x);
        inner.after(a.0, |x, y| y * x)
    }

    /// This turn after another one, whose components are jets or numbers.
    fn after<R: Copy>(self, r: [R; 4], times: impl Fn(Jet<N>, R) -> Jet<N>) -> Self {
        let q = |i: usize, j: usize| times(self.0[i], r[j]);
        Self([
            q(0, 0) - (q(1, 1) + q(2, 2) + q(3, 3)), q(0, 1) + q(1, 0) + (q(3, 2) - q(2, 3)), q(0, 2) + q(2, 0) + (q(1, 3) - q(3, 1)),
            q(0, 3) + q(3, 0) + (q(2, 1) - q(1, 2)),
        ])
    }

    fn revert(self) -> Self { let [a, b, c, d] = self.0; Self([-a, b, c, d]) }

    /// Turns a unit vector along an axis; `sign` is -1 for the inverse turn.
    fn axis(self, axis: usize, sign: f64) -> [Jet<N>; 3] {
        let [q0, q1, q2, q3] = self.0;
        let m = if sign < 0.0 { -q0 } else { q0 };
        let [x, y, z] = std::array::from_fn(|k| if k == axis { 1.0 } else { 0.0 });
        let s = q1 * x + q2 * y + q3 * z;
        [((m * (m * x - (q2 * z - q3 * y)) + s * q1) * 2.0).minus(x), ((m * (m * y - (q3 * x - q1 * z)) + s * q2) * 2.0).minus(y),
            ((m * (m * z - (q1 * y - q2 * x)) + s * q3) * 2.0).minus(z)]
    }

    /// The inverse of [`Self::from_angles`].
    fn angles(self, order: Order) -> [Jet<N>; 3] {
        const SAFE: f64 = 0.999;
        let [first, second, third] = order.0;
        let last = if first == third { 3 - first - second } else { third };
        // whether the axes follow each other like x, y and z
        let sign = if (first + 1) % 3 == second { 1.0 } else { -1.0 };
        let (column, row) = (self.axis(first, 1.0), self.axis(third, -1.0));
        let zero = Jet::constant(0.0);
        if first != third {
            let (s, c) = (row[second] * -sign, row[last]);
            if !far(s, c) {
                let middle = self.axis(second, 1.0);
                return [zero, Jet::constant(PI * 0.5).with_sign((row[first] * sign).value()), (middle[first] * sign).atan2(middle[second])];
            }
            let v = row[first];
            let angle = if v.value() < -SAFE { -Jet::across(row[second], row[last]).acos() }
                else if v.value() > SAFE { Jet::across(row[second], row[last]).acos() } else { v.asin() };
            return [s.atan2(c), angle * sign, (column[second] * -sign).atan2(column[first])];
        }
        let (s, c) = (row[second], row[last] * -sign);
        let v = row[first];
        if !far(s, c) {
            let middle = self.axis(second, 1.0);
            let angle = (middle[last] * -sign).atan2(middle[second]) * 1.0f64.copysign(v.value());
            return [angle, if v.value() > 0.0 { zero } else { Jet::constant(PI) }, zero];
        }
        let angle = if v.value() < -SAFE { -(Jet::across(row[second], row[last]).asin() - Jet::constant(PI)) }
            else if v.value() > SAFE { Jet::across(row[second], row[last]).asin() } else { v.acos() };
        [s.atan2(c), angle, column[second].atan2(column[last] * sign)]
    }
}

fn jets(v: Vector3) -> [f64; 3] { [v.x, v.y, v.z] }

pub(super) fn from_angles(order: Order, angles: [f64; 3]) -> Rotation {
    let [q0, q1, q2, q3] = Turn::<0>::from_angles(order, angles.map(Jet::constant)).0.map(Jet::value);
    Rotation::new(q0, q1, q2, q3)
}

/// The angles of a rotation with their derivatives.
pub(crate) fn angles_of(q: [Second; 4], order: Order) -> [Second; 3] {
    Turn::<2>(q.map(|q| Jet([q.v, q.d, q.dd]))).angles(order).map(|Jet([v, d, dd])| Second { v, d, dd })
}

fn angles(q: Rotation, order: Order) -> [f64; 3] { Turn::<0>([q.q0, q.q1, q.q2, q.q3].map(Jet::constant)).angles(order).map(Jet::value) }

/// How a frame turns at a date: rotation, rate (rad/s) and acceleration, the last two in the turned frame.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Motion { pub rotation: Rotation, pub rate: Vector3, pub acceleration: Vector3 }

impl Motion {
    pub fn still(rotation: Rotation) -> Self { Self::uniform(rotation, Vector3::ZERO) }
    pub fn uniform(rotation: Rotation, rate: Vector3) -> Self { Self { rotation, rate, acceleration: Vector3::ZERO } }

    pub fn to_array(self) -> [f64; 10] {
        let Self { rotation: q, rate: r, acceleration: a } = self;
        [q.q0, q.q1, q.q2, q.q3, r.x, r.y, r.z, a.x, a.y, a.z]
    }

    /// The first values of [`Self::to_array`], the others being zero.
    pub fn from_slice(v: &[f64]) -> Self {
        let at = |i: usize| v.get(i).copied().unwrap_or(0.0);
        Self { rotation: Rotation::new(at(0), at(1), at(2), at(3)), rate: Vector3::new(at(4), at(5), at(6)), acceleration: Vector3::new(at(7), at(8), at(9)) }
    }

    pub fn revert(self) -> Self {
        Self { rotation: self.rotation.revert(), rate: -self.rotation.apply_inverse(self.rate), acceleration: -self.rotation.apply_inverse(self.acceleration) }
    }

    /// This motion after another one.
    pub fn after(self, b: Self) -> Self {
        let (rate, acceleration) = (self.rotation.apply(b.rate), self.rotation.apply(b.acceleration));
        Self {
            rotation: self.rotation.compose(b.rotation, Convention::VectorOperator), rate: self.rate + rate,
            acceleration: Vector3::combine([1.0, 1.0, -1.0], [self.acceleration, acceleration, self.rate.cross(rate)]),
        }
    }

    /// The motion some seconds later if its acceleration, or its rate if that is zero, stays the same.
    pub fn shifted(self, dt: f64) -> Self {
        let turn = |axis: Vector3, angle: f64| Rotation::from_axis_angle(axis, angle, Convention::FrameTransform);
        let (rate, acceleration) = (self.rate.norm(), self.acceleration.norm());
        let first = if rate == 0.0 { Rotation::IDENTITY } else { turn(self.rate, rate * dt) };
        let linear = Self::uniform(first.compose(self.rotation, Convention::VectorOperator), self.rate);
        if acceleration == 0.0 { return linear; }
        Self { rotation: turn(self.acceleration, 0.5 * acceleration * dt * dt), rate: self.acceleration.scale(dt), acceleration: self.acceleration }.after(linear)
    }

    /// The motion that takes a moving vector to another one, by the shortest way at each date. `None` if one of them is zero.
    pub fn turning(from: State, to: State) -> Option<Self> {
        let [u, v] = [from, to].map(|s| [jets(s.position), jets(s.velocity), jets(s.acceleration)]).map(|d| std::array::from_fn(|i| Taylor([d[0][i], d[1][i], d[2][i]])));
        let size = Taylor::norm(u) * Taylor::norm(v);
        if size.0[0] == 0.0 { return None; }
        let dot = Taylor::sum(u, v);
        let q = if dot.0[0] < (2.0e-15 - 1.0) * size.0[0] {
            let w = Taylor::orthogonal(u);
            [Taylor::ZERO, -w[0], -w[1], -w[2]]
        } else {
            let q0 = ((dot / size + Taylor::ONE) * 0.5).sqrt();
            let k = Taylor::ONE / (q0 * size * 2.0);
            let cross = |i: usize, j: usize| k * Taylor::sum([v[i], -v[j]], [u[j], u[i]]);
            [q0, cross(1, 2), cross(2, 0), cross(0, 1)]
        };
        Some(Self::from_turn(Turn::<2>(q.map(|q| Jet(q.0)))))
    }

    /// The constant rate that leads from one rotation to another in some seconds.
    pub fn rate_between(start: Rotation, end: Rotation, dt: f64) -> Vector3 {
        let change = start.compose(end.revert(), Convention::VectorOperator);
        change.axis(Convention::VectorOperator).scale(change.angle() / dt)
    }

    /// Modified Rodrigues vector, or that of the opposite quaternion if `sign` is -1, and its first two derivatives.
    pub fn modified_rodrigues(self, sign: f64) -> [[f64; 3]; 3] { let [r, d, dd] = self.rodrigues(sign); [r, d, dd.map(|c| 2.0 * c)] }

    /// The motion for such a vector.
    pub fn from_modified_rodrigues([r, d, dd]: [[f64; 3]; 3]) -> Self { Self::from_rodrigues([r, d, dd]) }

    /// Quaternion and its first and second derivatives.
    fn derivatives(self, sign: f64) -> [[f64; 4]; 3] {
        let Self { rotation, rate: o, acceleration: a } = self;
        let [q0, q1, q2, q3] = [rotation.q0, rotation.q1, rotation.q2, rotation.q3].map(|q| sign * q);
        let d = [[-q1, -q2, -q3], [q0, -q3, q2], [q3, q0, -q1], [-q2, q1, q0]].map(|q| 0.5 * linear_combination(q, jets(o)));
        let second = [
            -0.5 * linear_combination([q1, q2, q3, d[1], d[2], d[3]], [a.x, a.y, a.z, o.x, o.y, o.z]),
            0.5 * linear_combination([q0, q2, -q3, d[0], d[2], -d[3]], [a.x, a.z, a.y, o.x, o.z, o.y]),
            0.5 * linear_combination([q0, q3, -q1, d[0], d[3], -d[1]], [a.y, a.x, a.z, o.y, o.x, o.z]),
            0.5 * linear_combination([q0, q1, -q2, d[0], d[1], -d[2]], [a.z, a.y, a.x, o.z, o.y, o.x]),
        ];
        [[q0, q1, q2, q3], d, second]
    }

    fn turn<const N: usize>(self) -> Turn<N> {
        let [q, d, dd] = self.derivatives(1.0);
        Turn(std::array::from_fn(|i| Jet([q[i], if N > 0 { d[i] } else { 0.0 }, if N > 1 { dd[i] } else { 0.0 }])))
    }

    fn from_turn<const N: usize>(q: Turn<N>) -> Self {
        let at = |n: usize| q.0.map(|c| c.0[n]);
        let [q0, q1, q2, q3] = at(0);
        Self {
            rotation: Rotation::new(q0, q1, q2, q3), rate: if N > 0 { rate(at(0), at(1)) } else { Vector3::ZERO },
            acceleration: if N > 1 { rate(at(0), at(2)) } else { Vector3::ZERO },
        }
    }

    /// The motion for the first derivatives of the components of a quaternion, the scalar one first.
    pub fn from_quaternion_rate(q: Rotation, d: [f64; 4]) -> Self {
        Self::from_turn(Turn::<1>([[q.q0, d[0], 0.0], [q.q1, d[1], 0.0], [q.q2, d[2], 0.0], [q.q3, d[3], 0.0]].map(Jet)))
    }

    /// The motion for the first derivatives of the angles of a rotation.
    pub fn from_angle_rates(q: Rotation, order: Order, d: [f64; 3]) -> Self {
        let a = angles(q, order);
        Self::from_turn(Turn::<1>::from_angles(order, std::array::from_fn(|i| Jet([a[i], d[i], 0.0]))))
    }

    /// The numbers that an ACM would give for this motion with these values of `ATT_TYPE` and `RATE_TYPE`, in SI units and radians. None if a kind is unknown or without numbers, or an order is missing.
    pub fn elements(self, attitude: &str, rate: &str, order: Option<Order>) -> Option<Vec<f64>> {
        let q = self.rotation;
        let mut out = match attitude {
            "QUATERNION" => vec![q.q1, q.q2, q.q3, q.q0],
            "EULER_ANGLES" => angles(q, order?).to_vec(),
            "DCM" => { let m = q.matrix(); (0..9).map(|i| m[i % 3][i / 3]).collect() }
            _ => return None,
        };
        match rate {
            "ANGVEL" => out.extend(jets(self.rate)),
            "Q_DOT" => { let q = self.turn::<1>().0; out.extend([1, 2, 3, 0].map(|i| q[i].0[1])); }
            "EULER_RATE" => out.extend(self.turn::<1>().angles(order?).map(|a| a.0[1])),
            "NONE" => {}
            _ => return None,
        }
        Some(out)
    }

    /// The motion of a rotation with its derivatives.
    pub(crate) fn of(q: [Second; 4]) -> Self {
        let now = q.map(|q| q.v);
        Self { rotation: Rotation::new(now[0], now[1], now[2], now[3]), rate: rate(now, q.map(|q| q.d)), acceleration: rate(now, q.map(|q| q.dd)) }
    }

    /// Modified Rodrigues vector, or that of the opposite quaternion if `sign` is -1, and its derivatives; the last one is halved.
    fn rodrigues(self, sign: f64) -> [[f64; 3]; 3] {
        let [q, d, dd] = self.derivatives(sign);
        let inv = 1.0 / (1.0 + q[0]);
        let r: [f64; 3] = std::array::from_fn(|i| inv * q[i + 1]);
        let first: [f64; 3] = std::array::from_fn(|i| linear_combination([inv, -inv * r[i]], [d[i + 1], d[0]]));
        [r, first, std::array::from_fn(|i| 0.5 * linear_combination([inv, -2.0 * inv * d[0], -inv * r[i]], [dd[i + 1], first[i], dd[0]]))]
    }

    fn from_rodrigues(r: [[f64; 3]; 3]) -> Self {
        let squared = r[0][0] * r[0][0] + r[0][1] * r[0][1] + r[0][2] * r[0][2];
        let k = 2.0 / (1.0 + squared);
        let q0 = k - 1.0;
        let [q1, q2, q3] = r[0].map(|c| k * c);
        let k2 = k * k;
        let d0 = -k2 * linear_combination(r[0], r[1]);
        let [d1, d2, d3] = std::array::from_fn(|i| k * r[1][i] + r[0][i] * d0);
        let dd0 = (1.0 - q0) / k * d0 * d0 - k2 * linear_combination(r[0], r[2]) - (d1 * d1 + d2 * d2 + d3 * d3);
        let [dd1, dd2, dd3] = std::array::from_fn(|i| linear_combination([k, 2.0 * r[1][i], r[0][i]], [r[2][i], d0, dd0]));
        let q = [q0, q1, q2, q3];
        Self { rotation: Rotation::new(q0, q1, q2, q3), rate: rate(q, [d0, d1, d2, d3]), acceleration: rate(q, [dd0, dd1, dd2, dd3]) }
    }

    /// Hermite interpolation, which uses the rotations of the samples, their rates if `conditions` is 2, and also their accelerations
    /// if it is 3. None if two samples have the same date.
    pub fn interpolate(samples: &[Sample], conditions: usize) -> Option<Self> {
        match samples.len() * conditions {
            ..=8 => interpolate::<8>(samples, conditions),
            ..=32 => interpolate::<32>(samples, conditions),
            ..=MOST_CONDITIONS => interpolate::<MOST_CONDITIONS>(samples, conditions),
            _ => None,
        }
    }
}

/// A motion given `dt` seconds after the wanted date and `gap` seconds after the sample before it.
#[derive(Clone, Copy)]
pub struct Sample { pub dt: f64, pub gap: f64, pub motion: Motion }

/// Motions at some dates, in the order of a message.
#[derive(Clone, Debug)]
pub struct Series {
    pub epochs: Vec<Epoch>,
    /// The first `width` numbers of [`Motion::to_array`] for each date; the others are zero.
    pub values: Vec<f64>,
    pub width: usize,
    /// Dates and values by date if the message has them in another order.
    sorted: Option<(Vec<Epoch>, Vec<f64>)>,
}

impl Series {
    pub fn new(epochs: Vec<Epoch>, values: Vec<f64>, width: usize) -> Self {
        let sorted = (!epochs.is_sorted_by_key(|e| e.chronological())).then(|| {
            let mut order: Vec<usize> = (0..epochs.len()).collect();
            order.sort_by_key(|&i| epochs[i].chronological());
            (order.iter().map(|&i| epochs[i]).collect(), order.iter().flat_map(|&i| &values[i * width..(i + 1) * width]).copied().collect())
        });
        Self { epochs, values, width, sorted }
    }

    pub fn motion(&self, i: usize) -> Motion { Motion::from_slice(&self.values[i * self.width..(i + 1) * self.width]) }

    pub(super) fn columns(&self) -> Columns<'_> { Columns { epochs: &self.epochs, kinds: &[], values: &self.values, width: self.width } }

    /// Interpolates through the `samples` motions around a date; None outside of the dates.
    pub fn at(&self, date: Epoch, samples: usize, with_rates: bool) -> Result<Option<Motion>, String> {
        let (epochs, values) = self.sorted.as_ref().map_or((&self.epochs, &self.values), |(e, v)| (e, v));
        let Some(near) = window(epochs, samples, date, |e| *e) else { return Ok(None) };
        let first = (near.as_ptr() as usize - epochs.as_ptr() as usize) / size_of::<Epoch>();
        let rows = values[first * self.width..].chunks_exact(self.width);
        let mut samples = [Sample { dt: 0.0, gap: 0.0, motion: Motion::from_slice(&[]) }; MOST_CONDITIONS / 2];
        let samples = samples.get_mut(..near.len()).ok_or("too many attitudes")?;
        let mut previous = near[0];
        for ((s, &epoch), row) in samples.iter_mut().zip(near).zip(rows) {
            *s = Sample { dt: epoch.since(date), gap: epoch.since(previous), motion: Motion::from_slice(row) };
            previous = epoch;
        }
        Ok(Motion::interpolate(samples, 1 + with_rates as usize))
    }
}

/// Limit for the number of samples used at once, times that of the conditions for each.
pub const MOST_CONDITIONS: usize = 256;

fn interpolate<const N: usize>(samples: &[Sample], conditions: usize) -> Option<Motion> {
    let n = samples.len();
    if samples.windows(2).any(|w| w[1].gap == 0.0) { return None; }
    // keeps clear of the singularity of the Rodrigues vectors
    let step = 2.0 * PI / n as f64;
    let threshold = f64::min(-(1.0 - 1.0e-4), -fast::cos(step / 4.0));
    // the mean rate is taken off first
    let mean = if conditions > 1 {
        samples.iter().fold(Vector3::ZERO, |sum, s| sum + s.motion.rate).scale(1.0 / n as f64)
    } else {
        let sum = samples.windows(2).fold(Vector3::ZERO, |sum, w| sum + rate_between(w[0].motion.rotation, w[1].motion.rotation, w[1].gap));
        sum.scale(1.0 / (n - 1) as f64)
    };
    let mut offset = Motion::uniform(Rotation::IDENTITY, mean);
    'attempts: for _ in 0..n + 2 {
        let mut table = Hermite::<N, 3>::new();
        let (mut sign, mut previous) = (1.0, Rotation::IDENTITY);
        for &Sample { dt, motion, .. } in samples {
            let fixed = motion.after(offset.shifted(dt).revert());
            let (q, p) = (fixed.rotation, previous);
            let dot = linear_combination([q.q0, q.q1, q.q2, q.q3], [p.q0, p.q1, p.q2, p.q3]);
            sign = 1.0f64.copysign(dot * sign);
            previous = q;
            if q.q0 * sign < threshold {
                offset = offset.after(Motion::still(Rotation::from_axis_angle(Vector3::PLUS_I, step, Convention::VectorOperator)));
                continue 'attempts;
            }
            table.add(dt, &fixed.rodrigues(sign)[..conditions]);
        }
        return Some(Motion::from_rodrigues(table.at_zero::<3>()).after(offset));
    }
    None
}

fn rate_between(start: Rotation, end: Rotation, dt: f64) -> Vector3 {
    let turn = start.compose(end.revert(), Convention::VectorOperator);
    turn.axis(Convention::VectorOperator).scale(turn.angle() / dt)
}

/// Rate from a quaternion and its derivative, or acceleration from the second derivative.
fn rate([q0, q1, q2, q3]: [f64; 4], d: [f64; 4]) -> Vector3 {
    let [x, y, z] = [[-q1, q0, q3, -q2], [-q2, -q3, q0, q1], [-q3, q2, -q1, q0]].map(|q| 2.0 * linear_combination(q, d));
    Vector3::new(x, y, z)
}

/// What the columns of an attitude message are, by the names in Orekit.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Kind { Quaternion, QuaternionDerivative, QuaternionEulerRates, QuaternionRate, Euler, EulerDerivative, EulerRate, Spin, Nutation, Momentum }

/// How a message gives attitudes.
#[derive(Clone, Copy, Debug)]
pub struct Layout {
    pub kind: Kind,
    /// Whether the scalar part of a quaternion comes first.
    pub scalar_first: bool,
    /// Whether the rotation goes from the outer frame to the spacecraft.
    pub to_body: bool,
    pub order: Option<Order>,
    /// Whether rates are along the axes of the spacecraft.
    pub body_rate: bool,
}

/// Texts of the message and names in Orekit.
pub const KINDS: &[(&str, &str)] = &[
    ("QUATERNION", "QUATERNION"), ("QUATERNION/DERIVATIVE", "QUATERNION_DERIVATIVE"), ("QUATERNION/RATE", "QUATERNION_EULER_RATES"),
    ("QUATERNION/ANGVEL", "QUATERNION_ANGVEL"), ("EULER_ANGLE", "EULER_ANGLE"), ("EULER_ANGLE/RATE", "EULER_ANGLE_DERIVATIVE"),
    ("EULER_ANGLE/DERIVATIVE", "EULER_ANGLE_DERIVATIVE"), ("EULER_ANGLE/ANGVEL", "EULER_ANGLE_ANGVEL"), ("SPIN", "SPIN"), ("SPIN/NUTATION", "SPIN_NUTATION"),
    ("SPIN/NUTATION_MOM", "SPIN_NUTATION_MOMENTUM"),
];

const MISSING_ORDER: &str = "EULER_ROT_SEQ is missing";

impl Kind {
    pub fn new(name: &str) -> Option<Self> {
        Some(match name {
            "QUATERNION" => Self::Quaternion, "QUATERNION_DERIVATIVE" => Self::QuaternionDerivative, "QUATERNION_EULER_RATES" => Self::QuaternionEulerRates,
            "QUATERNION_ANGVEL" => Self::QuaternionRate, "EULER_ANGLE" => Self::Euler, "EULER_ANGLE_DERIVATIVE" => Self::EulerDerivative,
            "EULER_ANGLE_ANGVEL" => Self::EulerRate, "SPIN" => Self::Spin, "SPIN_NUTATION" => Self::Nutation, "SPIN_NUTATION_MOMENTUM" => Self::Momentum,
            _ => return None,
        })
    }

    /// SI values of the units of the columns.
    pub fn units(self) -> &'static [f64] {
        const D: f64 = crate::units::DEGREE;
        match self {
            Self::Quaternion => &[1.0; 4],
            Self::QuaternionDerivative => &[1.0; 8],
            Self::QuaternionEulerRates | Self::QuaternionRate => &[1.0, 1.0, 1.0, 1.0, D, D, D],
            Self::Euler => &[D; 3],
            Self::EulerDerivative | Self::EulerRate => &[D; 6],
            Self::Spin => &[D; 4],
            Self::Nutation => &[D, D, D, D, D, 1.0, D],
            Self::Momentum => &[D; 7],
        }
    }

    /// Whether Orekit interpolates with the rates.
    pub fn has_rates(self) -> bool { !matches!(self, Self::Quaternion | Self::Euler | Self::Spin) }

    /// How many values of a motion are not always zero.
    pub fn width(self) -> usize { match self { Self::Quaternion | Self::Euler => 4, Self::Nutation | Self::Momentum => 10, _ => 7 } }
}

impl Layout {
    fn quaternion(&self, c: &[f64]) -> Rotation {
        if self.scalar_first { Rotation::normalized(c[0], c[1], c[2], c[3]) } else { Rotation::normalized(c[3], c[0], c[1], c[2]) }
    }

    /// Motion of the spacecraft with respect to the outer frame, from as many values as the kind has units.
    pub fn motion(&self, c: &[f64]) -> Result<Motion, String> {
        if c.len() != self.kind.units().len() { return Err(format!("{} values instead of {}", c.len(), self.kind.units().len())); }
        let order = || self.order.ok_or(MISSING_ORDER);
        let jet = |i: usize, j: usize| Jet::<1>([c[i], c[j], 0.0]);
        let rate = |i: usize, q: Rotation| { let r = Vector3::new(c[i], c[i + 1], c[i + 2]); if self.body_rate { r } else { q.apply(r) } };
        // some are inverted before their rates are computed, others after
        let turn = |q: Turn<1>| Motion::from_turn(if self.to_body { q } else { q.revert() });
        let motion = |m: Motion| if self.to_body { m } else { m.revert() };
        Ok(match self.kind {
            Kind::Quaternion => Motion::still(if self.to_body { self.quaternion(c) } else { self.quaternion(c).revert() }),
            Kind::QuaternionDerivative => {
                let i = if self.scalar_first { [0, 1, 2, 3] } else { [3, 0, 1, 2] };
                turn(Turn::normalized(i.map(|i| jet(i, i + 4))))
            }
            Kind::QuaternionEulerRates => {
                motion(Motion::from_angle_rates(self.quaternion(c), order()?, [c[4], c[5], c[6]]))
            }
            Kind::QuaternionRate => { let q = self.quaternion(c); motion(Motion::uniform(q, rate(4, q))) }
            Kind::Euler => { let q = from_angles(order()?, [c[0], c[1], c[2]]); Motion::still(if self.to_body { q } else { q.revert() }) }
            Kind::EulerDerivative => turn(Turn::from_angles(order()?, [jet(0, 3), jet(1, 4), jet(2, 5)])),
            Kind::EulerRate => { let q = from_angles(order()?, [c[0], c[1], c[2]]); motion(Motion::uniform(q, rate(3, q))) }
            Kind::Spin => motion(Motion::uniform(spin(c), Vector3::new(0.0, 0.0, c[3]))),
            Kind::Nutation => {
                let ((sn, cn), (sp, cp)) = (fast::sin_cos(c[4]), fast::sin_cos(c[6]));
                let start = spin(c);
                let momentum = start.apply_inverse(Vector3::new(sn * cp, -sn * sp, cn));
                motion(precession(start, momentum, TAU / c[5], c[3]))
            }
            Kind::Momentum => {
                let ((sa, ca), (sd, cd)) = (fast::sin_cos(c[4]), fast::sin_cos(c[5]));
                motion(precession(spin(c), Vector3::new(ca * cd, sa * cd, sd), c[6], c[3]))
            }
        })
    }

    /// The values a message gives for a motion, the inverse of [`Self::motion`]; returns how many there are.
    pub fn values(&self, m: Motion) -> Result<([f64; 8], usize), String> {
        let mut out = [0.0; 8];
        let order = || self.order.ok_or(MISSING_ORDER);
        let c = if self.to_body { m } else { m.revert() };
        let scalar = if self.scalar_first { [0, 1, 2, 3] } else { [3, 0, 1, 2] };
        let turn = || { let q = m.turn::<1>(); if self.to_body { q } else { q.revert() } };
        let still = if self.to_body { m.rotation } else { m.rotation.revert() };
        let rate = || if self.body_rate { c.rate } else { c.rotation.apply_inverse(c.rate) };
        match self.kind {
            Kind::Quaternion | Kind::QuaternionRate => {
                for (i, q) in scalar.into_iter().zip([still.q0, still.q1, still.q2, still.q3]) { out[i] = q; }
                if self.kind == Kind::QuaternionRate { out[4..7].copy_from_slice(&jets(rate())); }
            }
            Kind::QuaternionDerivative => for (i, q) in scalar.into_iter().zip(turn().0) { (out[i], out[i + 4]) = (q.0[0], q.0[1]); },
            Kind::QuaternionEulerRates => {
                let q = turn();
                for (i, q) in scalar.into_iter().zip(q.0) { out[i] = q.value(); }
                for (o, a) in out[4..].iter_mut().zip(q.angles(order()?)) { *o = a.0[1]; }
            }
            Kind::Euler => out[..3].copy_from_slice(&angles(still, order()?)),
            Kind::EulerDerivative => for (i, a) in turn().angles(order()?).into_iter().enumerate() { (out[i], out[i + 3]) = (a.0[0], a.0[1]); },
            Kind::EulerRate => {
                out[..3].copy_from_slice(&angles(c.rotation, order()?));
                out[3..6].copy_from_slice(&jets(rate()));
            }
            Kind::Spin => { out[..3].copy_from_slice(&spin_values(c.rotation)); out[3] = m.rate.z; }
            Kind::Nutation | Kind::Momentum => {
                out[..3].copy_from_slice(&spin_values(c.rotation));
                let turn = c.turn::<2>();
                let p = Precession::new(turn.axis(2, -1.0))?;
                let to_outer = Rotation::between(Vector3::PLUS_K, p.axis);
                let [_, _, a] = turn.after([to_outer.q0, to_outer.q1, to_outer.q2, to_outer.q3], |x, y| x * y).angles(Order::ZXZ);
                out[3] = a.0[1];
                let last = if self.kind == Kind::Nutation { [p.angle, TAU / p.velocity, a.value() - FRAC_PI_2] } else { [p.axis.alpha(), p.axis.delta(), p.velocity] };
                out[4..7].copy_from_slice(&last);
            }
        }
        Ok((out, self.kind.units().len()))
    }
}

/// Rotation to a spacecraft whose Z axis has a right ascension and declination, turned by an angle around it.
fn spin(c: &[f64]) -> Rotation { from_angles(Order::ZXZ, [FRAC_PI_2 + c[0], FRAC_PI_2 - c[1], c[2]]) }

fn spin_values(q: Rotation) -> [f64; 3] {
    let axis = q.apply_inverse(Vector3::PLUS_K);
    let (alpha, delta) = (axis.alpha(), axis.delta());
    let phase = q.compose(spin(&[alpha, delta, 0.0]).revert(), Convention::VectorOperator);
    [alpha, delta, phase.angle().copysign(phase.axis(Convention::FrameTransform).z)]
}

/// A spinning body that turns around its angular momentum.
fn precession(start: Rotation, momentum: Vector3, velocity: f64, spin: f64) -> Motion {
    let aligned = Rotation::between(momentum, Vector3::PLUS_K);
    let [a, b, c] = angles(start.compose(aligned.revert(), Convention::VectorOperator), Order::ZXZ);
    let turn = Turn::<2>::from_angles(Order::ZXZ, [Jet([a, velocity, 0.0]), Jet([b, 0.0, 0.0]), Jet([c, spin, 0.0])]);
    Motion::from_turn(turn.after([aligned.q0, aligned.q1, aligned.q2, aligned.q3], |x, y| x * y))
}

/// Cone on which an axis moves.
struct Precession { axis: Vector3, angle: f64, velocity: f64 }

impl Precession {
    fn new(spin: [Jet<2>; 3]) -> Result<Self, String> {
        let vector = |v: [Jet<2>; 3], n: usize| Vector3::new(v[0].0[n], v[1].0[n], v[2].0[n]);
        let norm = (spin[0].square() + spin[1].square() + spin[2].square()).sqrt();
        if norm.value() == 0.0 { return Ok(Self { axis: Vector3::PLUS_K, angle: 0.0, velocity: 0.0 }); }
        let inv = norm.reciprocal();
        let unit = spin.map(|c| c * inv);
        let (axis, first) = (vector(unit, 0), vector(unit, 1));
        let speed2 = first.norm_sq();
        if speed2 == 0.0 { return Ok(Self { axis, angle: 0.0, velocity: 0.0 }); }
        if vector(spin, 2).norm_sq() == 0.0 { return Err("the precession cannot be found without accelerations".into()); }
        let speed = speed2.sqrt();
        let across = axis.cross(first.scale(1.0 / speed));
        let angle = fast::atan2(speed2, vector(unit, 2).dot(across));
        let (s, c) = fast::sin_cos(angle);
        Ok(Self { axis: Vector3::combine([c, s], [axis, across]), angle, velocity: speed / s })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn names_of_axes() { assert_eq!((Order::new("[X~Y-WZ"), Order::new("XY")), (Some(Order([0, 1, 2])), None)); }

    /// With rates, many samples take the same way as few of them.
    #[test]
    fn many_samples_keep_their_rates() {
        let turning = |t: f64| Motion { rotation: Rotation::new((0.05 * t).cos(), 0.0, 0.0, (0.05 * t).sin()), rate: Vector3::new(0.0, 0.0, 0.1), acceleration: Vector3::ZERO };
        let samples: Vec<_> = (0..20).map(|i| Sample { dt: 0.1 * f64::from(i) - 0.95, gap: 0.1, motion: turning(0.1 * f64::from(i) - 0.95) }).collect();
        // rates that do not fit their rotations show whether they count
        let wrong: Vec<_> = samples.iter().map(|s| Sample { motion: Motion { rate: Vector3::new(0.0, 0.0, 0.3), ..s.motion }, ..*s }).collect();
        let found = [&samples, &wrong].map(|s| Motion::interpolate(s, 2).unwrap().rate.z);
        assert!((found[0] - 0.1).abs() < 1e-6 && (found[0] - found[1]).abs() > 1e-3, "{found:?}");
    }

    /// Values of Hipparchus, see `tools/UnitValues.java`.
    #[test]
    fn inverse_cosine_of_java() {
        let wanted: [[u64; 3]; 4] = [
            [0x3ff5_27ea_70e0_4bfd, 0xbff0_81dc_87db_0957, 0xbfd1_4a18_ed77_ddd7],
            [0x3ff1_e0f7_9689_7f11, 0xbff1_cc4c_e547_8e0a, 0xbfe3_4acc_40dd_c6a9],
            [0x3fec_3530_0cfa_9c6e, 0xbff4_bbd6_5cd4_3895, 0xbff6_24c9_235f_af4a],
            [0x3fe4_7c31_8380_67aa, 0xbffa_c93f_e788_9f9f, 0xc00e_1ace_02c2_0743],
        ];
        for (v, wanted) in [0.246, 0.438, 0.636, 0.802].into_iter().zip(wanted) { assert_eq!(Jet::<2>([v, 1.0, 0.0]).acos().0.map(f64::to_bits), wanted); }
    }
}
