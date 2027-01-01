//! Navigation satellites with derivatives, as `FieldGnssPropagator`.
use super::formula::{Analytical, Formula};
use super::laws::AlongFrame;
use super::state::DEFAULT_MASS;
use super::{Error, Extra, FieldLaw, FieldPath, FieldState, Provider};
use crate::analytical::Rejected;
use crate::ccsds::Motion;
use crate::coordinates::{FieldPlace, Triple};
use crate::frames::dual::Timed;
use crate::frames::{Chain, FieldTransform, FieldTree, Frame, FullTransform, Tree};
use crate::gnss::refit::Orbiting;
use crate::gnss::{Broadcast, Details, GnssDate, System, SPEED_OF_LIGHT};
use crate::lof::Number;
use crate::math::field_gradient::{solve, FieldGradient};
use crate::math::gradient::Real;
use crate::math::scalar::{Derivative2, Scalar};
use crate::math::Vector3;
use crate::orbits::field::FieldOrbit;
use crate::orbits::smooth::anomaly_on;
use crate::orbits::Anomaly;
use crate::propagation::Variables;
use crate::time::{Dated, Epoch, FieldEpoch};
use std::array::from_fn;
use std::sync::Arc;

/// What a [`Broadcast`] says about the orbit, with derivatives. Its reference date has none.
#[derive(Clone, Copy, Debug)]
pub struct FieldBroadcast<T> {
    pub system: System,
    pub toe: GnssDate,
    /// Central attraction (m^3/s^2).
    pub mu: T,
    /// Semi-major axis, eccentricity, inclination, argument of perigee, node (from the Greenwich meridian at the start of the week) and mean anomaly.
    pub elements: [T; 6],
    /// Rates of the semi-major axis, inclination and node.
    pub rates: [T; 3],
    /// Correction of the mean motion and its rate.
    pub motion: [T; 2],
    /// Cosine and sine terms, in twice the latitude argument, of the latitude argument, radius and inclination.
    pub harmonics: [[T; 2]; 3],
}

impl<T: Scalar> From<&Broadcast> for FieldBroadcast<T> {
    fn from(b: &Broadcast) -> Self {
        Self { system: b.system, toe: b.toe, mu: T::from(b.system.mu()), elements: b.elements.map(T::from), rates: b.rates.map(T::from), motion: b.motion.map(T::from), harmonics: b.harmonics.map(|h| h.map(T::from)) }
    }
}

/// So close (m, m/s) do elements have to come to a state.
const NEAR: [f64; 2] = [1.0e-6, 1.0e-9];

impl<T: Scalar> FieldBroadcast<T> {
    /// Earth-fixed position, velocity and acceleration so many seconds after the reference date. As in Orekit only the Keplerian elements count with their derivatives here, all others by their
    /// values (finding F427).
    fn place(&self, after: T) -> FieldPlace<T> {
        type Second<T> = Derivative2<<T as Scalar>::Part>;
        let plus = |x: Second<T>, c: T::Part| Derivative2 { v: x.v + c, ..x };
        let known = |c: T| T::Part::from(c.value());
        let earth_rate = self.system.earth_rate();
        let ([a, e, i, perigee, node, mean], mu) = (self.elements.map(T::part), self.mu.part());
        let ([a_rate, i_rate, node_rate], [dn, dn_rate]) = (self.rates.map(known), self.motion.map(known));

        let t = Second::<T>::variable(after.part());
        let size = Real::abs(a);
        let n = plus(plus(t.times(dn_rate * 0.5), dn), (size.inverse() * mu).sqrt() / size);
        let fixed_e = Second::<T>::fixed(e);
        let turned = |from, x, to| anomaly_on(false, from, x, fixed_e, to).unwrap_or(Second::<T>::from(f64::NAN));
        let x = turned(Anomaly::Mean, plus(t * n, mean), Anomaly::Eccentric);
        let latitude = plus(turned(Anomaly::Eccentric, x, Anomaly::True), perigee);
        let (s2, c2) = (latitude * 2.0).sin_cos();
        let [latitude_wave, radius_wave, i_wave] = self.harmonics.map(|[c, s]| c2.times(known(c)) + s2.times(known(s)));
        let (su, cu) = (latitude + latitude_wave).sin_cos();
        let r = (Scalar::cos(x) * -fixed_e + 1.0) * plus(t.times(a_rate), a) + radius_wave;
        let (si, ci) = (plus(t.times(i_rate), i) + i_wave).sin_cos();
        let (x, y) = (cu * r, su * r);
        let (sn, cn) = plus(t.times(node_rate - earth_rate), node - T::Part::from(self.toe.seconds) * earth_rate).sin_cos();
        let p = [x * cn - y * sn * ci, x * sn + y * cn * ci, y * si];
        let part = |f: fn(&Second<T>) -> T::Part| Triple(from_fn(|i| T::whole(f(&p[i]))));
        FieldPlace { position: part(|x| x.v), velocity: part(|x| x.d), acceleration: part(|x| x.dd) }
    }

    /// Seconds since the nearest repetition of the reference date.
    fn after(&self, at: &FieldEpoch<T>) -> T {
        let (cycle, mut t) = (self.system.cycle(), at.since(&self.toe.date.into()));
        if t.value().is_infinite() { return T::from(f64::NAN); }
        while t.value() > 0.5 * cycle { t = t - cycle; }
        while t.value() < -0.5 * cycle { t = t + cycle; }
        t
    }

    /// Other elements with the same corrections and reference date, so that the satellite has the position and velocity of this state. As without derivatives it has them at the reference date, not at
    /// that of the state (finding F266).
    pub fn through(&self, tree: &FieldTree<'_, T>, path: &FieldPath<T>, fixed: Frame) -> Result<Self, Error> {
        let FieldPath::Orbit(orbit, frame) = path else { return Err(Error::Path) };
        let frozen = Frozen::new(tree.plain(), *frame, fixed, orbit.at.date);
        let there = orbit.stamped().ok().ok_or(Error::Orbit)?.place;
        let target = if orbit.at.has_zero_field() { FieldTransform::fixed(&FullTransform::IDENTITY.inverse().then(&frozen.0.then(&FullTransform::IDENTITY))) }
            else { FieldTransform::IDENTITY.inverse().then(&FieldTransform::fixed(&frozen.0).then(&FieldTransform::IDENTITY)) }.apply(there);
        let from_earth = FieldTransform::fixed(&frozen.from_earth(tree.plain(), *frame, fixed, self.toe.date));

        let mut elements = self.first_guess(target.position, target.velocity, orbit.mu)?;
        if (elements[0] * (-elements[1] + 1.0)).value() < 0.0 { return Err(Rejected::ConicMismatch.into()); }
        type Partial<T> = FieldGradient<<T as Scalar>::Part, 6>;
        let known = |c: T| Partial::<T>::from(c.value());
        for _ in 0..100 {
            let varied = FieldBroadcast::<Partial<T>> {
                system: self.system, toe: self.toe, mu: FieldGradient::fixed(orbit.mu.part()), elements: from_fn(|i| FieldGradient::variable(i, elements[i].part())),
                rates: self.rates.map(known), motion: self.motion.map(known), harmonics: self.harmonics.map(|h| h.map(known)),
            };
            let now = from_earth.apply(varied.place(Partial::<T>::ZERO));
            let now: [Partial<T>; 6] = from_fn(|i| if i < 3 { now.position.0[i] } else { now.velocity.0[i - 3] });
            let wanted: [T; 6] = from_fn(|i| if i < 3 { target.position.0[i] } else { target.velocity.0[i - 3] });
            let rest: [T; 6] = from_fn(|i| wanted[i] - T::whole(now[i].v));
            let step = solve(from_fn(|j| from_fn(|i| T::whole(now[i].d[j]))), rest, 1.0e-12).ok_or(Rejected::Singular)?;
            let mut factor = 1.0;
            elements = loop {
                let next: [T; 6] = from_fn(|i| elements[i] + step[i] * factor);
                if next[0].value() < 0.0 || next[1].value() < 0.0 || next[1].value() >= 1.0 { factor *= 0.5; } else { break next; }
            };
            let length = |r: &[T]| (r[0].value() * r[0].value() + r[1].value() * r[1].value() + r[2].value() * r[2].value()).sqrt();
            if length(&rest[..3]) < NEAR[0] && length(&rest[3..]) < NEAR[1] { break; }
        }
        Ok(Self { mu: orbit.mu, elements, ..*self })
    }

    /// Elements that take position and velocity in the stopped frame for an orbit without corrections of its rates.
    fn first_guess(&self, p: Triple<T>, v: Triple<T>, mu: T) -> Result<[T; 6], Error> {
        let [[uc, us], _, [ic, is]] = self.harmonics;
        let r = p.norm();
        let normal = p.cross(v).normalize();
        let Triple([x, y, z]) = normal;
        let i = normal.angle_to_fixed(Vector3::PLUS_K).ok_or(Error::Orbit)?;
        let q = x.hypot(y);
        let (c, s) = (-y / q, x / q);
        let u = ((p.0[1] * c - p.0[0] * s) / z).atan2(p.0[0] * c + p.0[1] * s);
        let mut latitude = u;
        for _ in 0..100 {
            let last = latitude;
            let (s2, c2) = (latitude * 2.0).sin_cos();
            latitude = u - (c2 * uc + s2 * us);
            if (latitude - last).value().abs() <= 1.0e-12 { break; }
        }
        let (s2, c2) = (latitude * 2.0).sin_cos();
        let node = s.atan2(c) + self.system.earth_rate() * self.toe.seconds;
        let ratio = r * v.norm_sq() / mu;
        let a = r / (-ratio + 2.0);
        let (ec, es) = (ratio - 1.0, p.dot(v) / (mu * a).sqrt());
        let (e, x) = (ec.hypot(es), es.atan2(ec));
        Ok([a, e, i - (c2 * ic + s2 * is), latitude - x, node, x - e * Scalar::sin(x)])
    }
}

/// A whole message or almanac with derivatives, as `FieldGnssOrbitalElements` and all that extend it: the orbit, and what its receiver needs beside that.
#[derive(Clone, Copy, Debug)]
pub struct FieldMessage<T> {
    pub orbit: FieldBroadcast<T>,
    /// Clock offset, rate and half the acceleration.
    pub clock: [T; 3],
    /// As in [`Broadcast`]: the usual group delay, those of single signals, the accuracy, and the health, which changes only in messages of Galileo.
    pub tgd: T, pub delays: [T; 2], pub accuracy: T, pub health: T,
    /// As in [`Details`].
    pub corrections: [T; 6],
    /// All that has no derivatives, among it the reference dates; the numbers above count, not those that stand here.
    pub broadcast: Broadcast, pub details: Details,
}

/// How many numbers beside the elements [`FieldMessage::parameters`] has.
pub const PARAMETERS: usize = 14;

impl<T: Scalar> FieldMessage<T> {
    /// A message without derivatives (`toField` for a field).
    pub fn fixed(broadcast: &Broadcast, details: &Details) -> Self {
        let b = broadcast;
        Self { orbit: b.into(), clock: b.clock.map(T::from), tgd: T::from(b.tgd), delays: b.delays.map(T::from), accuracy: T::from(b.accuracy), health: T::from(b.health), corrections: details.corrections.map(T::from), broadcast: *b, details: *details }
    }

    /// The corrections of the orbit and the clock terms (`toArray` without the time): the rate of the semi-major axis, the correction of the mean motion and its rate, the rates of inclination and node, the
    /// harmonics and the clock.
    pub fn parameters(&self) -> [T; PARAMETERS] {
        let FieldBroadcast { rates: [a, i, node], motion: [n, n_rate], harmonics: [u, r, w], .. } = self.orbit;
        let [c0, c1, c2] = self.clock;
        [a, n, n_rate, i, node, u[0], u[1], r[0], r[1], w[0], w[1], c0, c1, c2]
    }

    /// The same message with other elements, attraction and parameters, in the order of [`Self::parameters`], and all other numbers changed by a function (`toField` for an orbit).
    pub fn with<U: Scalar>(&self, elements: [U; 6], mu: U, parameters: [U; PARAMETERS], change: impl Fn(T) -> U) -> FieldMessage<U> {
        let [a, n, n_rate, i, node, uc, us, rc, rs, ic, is, c0, c1, c2] = parameters;
        FieldMessage {
            orbit: FieldBroadcast { system: self.orbit.system, toe: self.orbit.toe, mu, elements, rates: [a, i, node], motion: [n, n_rate], harmonics: [[uc, us], [rc, rs], [ic, is]] },
            clock: [c0, c1, c2], tgd: change(self.tgd), delays: self.delays.map(&change), accuracy: change(self.accuracy),
            health: if self.broadcast.system == System::Galileo { change(self.health) } else { U::from(self.health.value()) }, corrections: self.corrections.map(&change), broadcast: self.broadcast, details: self.details,
        }
    }

    /// The message without its derivatives, with its attraction (`toNonField`).
    pub fn plain(&self) -> (Orbiting, Details) {
        let o = &self.orbit;
        let message = Broadcast {
            toe: o.toe, elements: o.elements.map(T::value), rates: o.rates.map(T::value), motion: o.motion.map(T::value), harmonics: o.harmonics.map(|h| h.map(T::value)), clock: self.clock.map(T::value),
            tgd: self.tgd.value(), delays: self.delays.map(T::value), accuracy: self.accuracy.value(), health: self.health.value(), ..self.broadcast
        };
        (Orbiting { message, mu: o.mu.value() }, Details { corrections: self.corrections.map(T::value), ..self.details })
    }

    /// What the clock of a satellite with this position and velocity needs (s): the polynomial, the relativistic effect of the eccentricity and the group delay (`FieldClockCorrectionsProvider`). As in Orekit the
    /// polynomial counts from the reference date of the orbit, and not from that of the clock as without derivatives (finding F470).
    pub fn clock_corrections(&self, at: &FieldEpoch<T>, place: &FieldPlace<T>) -> [T; 3] {
        let dt = self.orbit.after(at);
        let [c0, c1, c2] = self.clock;
        [c0 + dt * (c1 + dt * c2), place.position.dot(place.velocity) * (-2.0 / (SPEED_OF_LIGHT * SPEED_OF_LIGHT)), self.tgd]
    }
}

/// As [`FieldMessage::clock_corrections`], under this name, for a propagator.
pub struct ClockCorrections<T> { pub message: FieldMessage<T>, pub name: String }

impl<T: Scalar> Provider<T> for ClockCorrections<T> {
    fn name(&self) -> &str { &self.name }
    fn data(&self, state: &FieldState<T>) -> Result<Extra<T>, Error> {
        let place = state.path.stamped().ok_or(Error::Orbit)?.place;
        Ok(Extra::Numbers(self.message.clock_corrections(&state.at(), &place).to_vec()))
    }
}

/// The Earth-fixed frame stopped at a date, as seen from the frame of a state.
struct Frozen(FullTransform);

impl Frozen {
    fn new(tree: &Tree<'_>, frame: Frame, fixed: Frame, date: Epoch) -> Self {
        let FullTransform { translation, turn, .. } = tree.transform(frame, fixed, date);
        Self(FullTransform { translation, turn: Motion::still(turn.rotation), ..FullTransform::IDENTITY })
    }

    /// The way from the moving Earth-fixed frame at another date, over the frame above both.
    fn from_earth(&self, tree: &Tree<'_>, frame: Frame, fixed: Frame, date: Epoch) -> FullTransform {
        let (common, step) = (tree.common(fixed, frame), tree.steps::<FullTransform>(fixed, frame, date));
        let down = |mut from: Frame, mut way: FullTransform| {
            while from != common { way = step(from).then(&way); from = tree.parent(from).unwrap_or(Tree::GCRF); }
            way
        };
        down(fixed, FullTransform::IDENTITY).inverse().then(&down(frame, self.0.then(&FullTransform::IDENTITY)))
    }
}

/// A satellite that moves by the elements of a message. A new state changes them for all dates.
#[derive(Clone, Copy, Debug)]
pub struct Navigation<T> { message: FieldBroadcast<T>, inertial: Frame, fixed: Frame, mass: T }

impl<T: Scalar> Navigation<T> { pub fn message(&self) -> &FieldBroadcast<T> { &self.message } }

impl<T: Scalar> Formula<T> for Navigation<T> {
    const MASS_OF_FIRST: bool = true;
    fn frame(&self) -> Option<Frame> { Some(self.inertial) }
    fn path(&self, tree: &FieldTree<'_, T>, at: &FieldEpoch<T>) -> Result<FieldPath<T>, Error> {
        let place = tree.transform::<FieldTransform<T>>(self.fixed, self.inertial, at)?.apply(self.message.place(self.message.after(at)));
        let orbit = FieldOrbit::from_place(Variables::Keplerian(Anomaly::Eccentric), place, *at, self.message.mu).ok().ok_or(Error::Orbit)?;
        FieldPath::on_orbit(tree.plain(), orbit, self.inertial)
    }
    fn mass(&self, _: &FieldTree<'_, T>, _: &FieldEpoch<T>) -> Result<T, Error> { Ok(self.mass) }
    fn reset(&mut self, tree: &FieldTree<'_, T>, law: &dyn FieldLaw<T>, state: &FieldState<T>) -> Result<FieldState<T>, Error> {
        self.message = self.message.through(tree, &state.path, self.fixed)?;
        let new = self.start(tree, law, state.mass)?;
        self.mass = state.mass;
        Ok(new)
    }
    fn reset_from(&mut self, tree: &FieldTree<'_, T>, law: &dyn FieldLaw<T>, state: &FieldState<T>, _: bool) -> Result<Option<FieldState<T>>, Error> { self.reset(tree, law, state).map(Some) }
}

impl<T: Scalar> Navigation<T> {
    /// The state at the reference date.
    fn start(&self, tree: &FieldTree<'_, T>, law: &dyn FieldLaw<T>, mass: T) -> Result<FieldState<T>, Error> {
        let at = self.message.toe.date.into();
        let path = self.path(tree, &at)?;
        let attitude = law.attitude(tree, &path, &at, self.inertial)?;
        FieldState::new(tree.plain(), path, attitude, mass)
    }
}

impl<'t, 'l, T: Scalar> Analytical<'t, 'l, T, Navigation<T>> {
    /// From a message on, with the axes of the inertial frame as attitude and 1000 kg.
    pub fn navigation(tree: &'t FieldTree<'t, T>, message: FieldBroadcast<T>, inertial: Frame, fixed: Frame) -> Result<Self, Error> {
        Self::navigation_with(tree, message, inertial, fixed, AlongFrame(inertial), T::from(DEFAULT_MASS))
    }

    /// The same with an attitude law and a mass (kg).
    pub fn navigation_with(tree: &'t FieldTree<'t, T>, message: FieldBroadcast<T>, inertial: Frame, fixed: Frame, law: impl FieldLaw<T> + 'l, mass: T) -> Result<Self, Error> {
        let formula = Navigation { message, inertial, fixed, mass };
        let state = formula.start(tree, &law, mass)?;
        Ok(Self::with(tree, formula, Arc::new(law), state))
    }

    /// From a state on, whose mass it takes, with the corrections and the reference date of a message.
    pub fn navigation_from(tree: &'t FieldTree<'t, T>, state: &FieldState<T>, message: &FieldBroadcast<T>, fixed: Frame, law: impl FieldLaw<T> + 'l) -> Result<Self, Error> {
        Self::navigation_with(tree, message.through(tree, &state.path, fixed)?, state.path.frame(), fixed, law, state.mass)
    }
}
