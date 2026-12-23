//! Derivatives of the accelerations. They go through the same operations as Orekit's, which differ in places from those
//! of the accelerations themselves.
use super::super::gravity::{Gravity, GravityWork, HessianWork};
use super::super::maneuvers::Burn;
use super::super::sunlight::Sunlight;
use super::super::C2;
use super::{pointing, Parameter};
use crate::atmosphere::{msis::Seasons, Drag};
use crate::attitude::Attitude;
use crate::frames::Spin;
use crate::lof::Number;
use crate::math::gradient::{Gradient, Real, Triple};
use crate::math::{Convention, Rotation, Vector3};
use crate::time::Epoch;
use std::array::from_fn;

/// What to do along with adding up the accelerations: nothing, or adding up their derivatives. The accelerations that
/// come cheaper together with their derivatives are computed here.
pub(crate) trait Along {
    /// Acceleration by a field with coefficients `cs`, at the inertial position `p`; `q` leads to the Earth-fixed frame.
    fn field(&mut self, field: &Gravity, cs: &[[f64; 2]], q: Rotation, p: Vector3, work: &mut GravityWork) -> Vector3 {
        q.apply_inverse(field.acceleration_with(cs, q.apply(p), work))
    }
    fn drag(&mut self, drag: &Drag, date: Epoch, [p, v]: [Vector3; 2], mass: f64, spin: &Spin, seasons: &mut Seasons) -> Vector3 {
        drag.acceleration(date, p, v, mass, spin, seasons)
    }
    fn third_body(&mut self, _p: Vector3, _body: Vector3, _gm: f64) {}
    fn relativity(&mut self, _p: Vector3, _v: Vector3, _gm: f64) {}
    fn sunlight(&mut self, _light: &Sunlight, _p: Vector3, _sun: Vector3, _q: Rotation, _mass: f64) {}
    /// Thrust of burn number `i`; `to_earth` leads to the Earth-fixed frame, if its attitude depends on that.
    fn thrust(&mut self, _i: usize, _burn: &Burn, _state: [Vector3; 2], _mass: f64, _to_earth: Rotation) {}
    /// Attraction of the central body.
    fn central(&mut self, _p: Vector3, _mu: f64) {}
    /// Another acceleration, given with its derivatives with respect to position, velocity and a parameter.
    fn add_partials(&mut self, _parameter: Parameter, _a: impl FnOnce() -> Triple<Gradient<7>>) {}
    /// Change of an acceleration with time.
    fn add_epoch(&mut self, _d: impl FnOnce() -> [f64; 3]) {}
}

impl Along for () {}

/// Sums of the derivatives of the accelerations.
pub(super) struct Partials<'a> {
    parameters: &'a [Parameter],
    /// With respect to position and velocity, a row for each component.
    pub factor: [[f64; 6]; 3],
    /// With respect to the parameters.
    pub columns: [[f64; 3]; 16],
    /// With respect to time.
    pub epoch: [f64; 3],
    /// Whether the shadow of the Earth is taken as if the inertial position of the satellite were Earth-fixed, which Orekit does for derivatives
    /// of an `AbsolutePVCoordinates` (NEW-5).
    pub unturned: bool,
    work: HessianWork,
}

impl<'a> Partials<'a> {
    pub fn new(parameters: &'a [Parameter], unturned: bool) -> Self { Self { parameters, factor: [[0.0; 6]; 3], columns: [[0.0; 3]; 16], epoch: [0.0; 3], unturned, work: HessianWork::default() } }

    pub fn reset(&mut self) {
        self.factor = [[0.0; 6]; 3];
        self.columns = [[0.0; 3]; 16];
        self.epoch = [0.0; 3];
    }

    /// Adds an acceleration whose first `S` variables are position (and velocity), and the last one `parameter`.
    fn add<const S: usize, const N: usize>(&mut self, a: Triple<Gradient<N>>, parameter: Parameter) {
        for (row, a) in self.factor.iter_mut().zip(&a.0) { for i in 0..S { row[i] += a.d[i]; } }
        self.add_column(parameter, || a.0.map(|a| a.d[N - 1]));
    }

    fn add_column(&mut self, parameter: Parameter, d: impl FnOnce() -> [f64; 3]) {
        if let Some(k) = self.parameters.iter().position(|&p| p == parameter) {
            for (sum, d) in self.columns[k].iter_mut().zip(d()) { *sum += d; }
        }
    }
}

impl Along for Partials<'_> {
    fn add_partials(&mut self, parameter: Parameter, a: impl FnOnce() -> Triple<Gradient<7>>) { self.add::<6, 7>(a(), parameter); }
    fn add_epoch(&mut self, d: impl FnOnce() -> [f64; 3]) { for (sum, d) in self.epoch.iter_mut().zip(d()) { *sum += d; } }

    fn field(&mut self, field: &Gravity, cs: &[[f64; 2]], q: Rotation, p: Vector3, work: &mut GravityWork) -> Vector3 {
        let (a, jacobian) = field.acceleration_and_jacobian(cs, q.apply(p), work, &mut self.work);
        let a = q.apply_inverse(a);
        let r = q.matrix();
        let half: [[f64; 3]; 3] = from_fn(|i| from_fn(|j| r[0][i] * jacobian[0][j] + r[1][i] * jacobian[1][j] + r[2][i] * jacobian[2][j]));
        for (row, half) in self.factor.iter_mut().zip(&half) {
            for j in 0..3 { row[j] += half[0] * r[0][j] + half[1] * r[1][j] + half[2] * r[2][j]; }
        }
        self.add_column(Parameter::CentralAttraction, || [a.x / field.mu, a.y / field.mu, a.z / field.mu]);
        a
    }

    /// The density changes with position only, by differences over 1 m as in Orekit.
    fn drag(&mut self, drag: &Drag, date: Epoch, [p, v]: [Vector3; 2], mass: f64, spin: &Spin, seasons: &mut Seasons) -> Vector3 {
        let fixed = spin.position(p);
        let density = drag.density(date, fixed, spin, seasons);
        let axes = [Vector3::PLUS_I, Vector3::PLUS_J, Vector3::PLUS_K];
        let slopes = axes.map(|e| drag.density(date, fixed + e, spin, seasons) - density);
        let fixed_axes = axes.map(|e| spin.position(e));
        let mut rho = Gradient::<7>::constant(density);
        for (d, e) in rho.d.iter_mut().zip(fixed_axes) { *d = slopes[0] * e.x + slopes[1] * e.y + slopes[2] * e.z; }
        // the air turns with the Earth: its velocity is linear in the position
        let back = spin.inverse();
        let wind = back.position_velocity(fixed, Vector3::ZERO).1 - v;
        let winds = fixed_axes.map(|e| back.position_velocity(e, Vector3::ZERO).1);
        let part = |v: f64, of: fn(Vector3) -> f64| Gradient { v, d: from_fn(|i| if i < 3 { of(winds[i]) } else if i < 6 { -of(axes[i - 3]) } else { 0.0 }) };
        let relative = Triple([part(wind.x, |v| v.x), part(wind.y, |v| v.y), part(wind.z, |v| v.z)]);
        let coefficient = Gradient::variable(6, drag.coefficient);
        let k = relative.norm() * (rho * coefficient * (drag.area / 2.0)) / Gradient::constant(mass);
        self.add::<6, 7>(relative.scale(k), Parameter::DragCoefficient);
        drag.push(density, fixed, v, mass, spin)
    }

    fn third_body(&mut self, p: Vector3, body: Vector3, gm: f64) {
        let to_body = Triple::from(body) - Triple::<Gradient<3>>::variables(0, p);
        let r2 = to_body.norm_sq();
        let r2_earth = body.norm_sq();
        let k = [(r2 * r2.sqrt()).inverse() * gm, Gradient::constant(-(1.0 / (r2_earth * r2_earth.sqrt()) * gm))];
        let a = Triple::combine(k, [to_body, body.into()]);
        for (row, a) in self.factor.iter_mut().zip(&a.0) { for i in 0..3 { row[i] += a.d[i]; } }
    }

    fn relativity(&mut self, p: Vector3, v: Vector3, gm: f64) {
        let (p, v) = (Triple::<Gradient<7>>::variables(0, p), Triple::variables(3, v));
        let gm = Gradient::variable(6, gm);
        let r2 = p.norm_sq();
        let r = r2.sqrt();
        let k = [r.inverse() * 4.0 * gm - v.norm_sq(), p.dot(v) * 4.0];
        let a = Triple::combine(k, [p, v]).scale((r2 * r * C2).inverse() * gm);
        self.add::<6, 7>(a, Parameter::CentralAttraction);
    }

    fn sunlight(&mut self, light: &Sunlight, p: Vector3, sun: Vector3, q: Rotation, mass: f64) {
        let from_sun = Triple::<Gradient<4>>::variables(0, p) - sun.into();
        // the Earth-fixed position is linear in the inertial one
        let turn = if self.unturned { Rotation::IDENTITY } else { q };
        let fixed = turn.apply(p);
        let axes = [Vector3::PLUS_I, Vector3::PLUS_J, Vector3::PLUS_K].map(|e| turn.apply(e));
        let part = |v: f64, of: fn(Vector3) -> f64| Gradient { v, d: from_fn(|i| if i < 3 { of(axes[i]) } else { 0.0 }) };
        let fixed = Triple([part(fixed.x, |v| v.x), part(fixed.y, |v| v.y), part(fixed.z, |v| v.z)]);
        let a = Sunlight::flux(from_sun, &light.angles_of(fixed, q.apply(sun).into())).scale(Gradient::variable(3, light.reflection) * (1.0 / mass * light.area));
        self.add::<3, 4>(a, Parameter::ReflectionCoefficient);
    }

    fn thrust(&mut self, i: usize, burn: &Burn, [p, v]: [Vector3; 2], mass: f64, to_earth: Rotation) {
        let vector = Triple::from(burn.unit).scale(Gradient::<7>::variable(6, burn.nominal));
        let norm = vector.norm();
        let rotation = match &burn.attitude {
            Attitude::Local(axes, offset) => {
                let local = axes.quaternion(Triple::variables(0, p).0, Triple::variables(3, v).0);
                let at = |of: &dyn Fn(Gradient<7>) -> f64| { let [a, b, c, d] = local.map(of); offset.compose(Rotation::new(a, b, c, d), Convention::VectorOperator) };
                let value = at(&|g| g.v);
                let d: [Rotation; 7] = from_fn(|i| at(&|g| g.d[i]));
                let part = |of: fn(&Rotation) -> f64| Gradient { v: of(&value), d: from_fn(|i| of(&d[i])) };
                [part(|q| q.q0), part(|q| q.q1), part(|q| q.q2), part(|q| q.q3)]
            }
            Attitude::Fixed(q) => [q.q0, q.q1, q.q2, q.q3].map(Gradient::constant),
            Attitude::Nadir(earth) => pointing::quaternion(earth, true, p, v, to_earth),
            Attitude::Centre(earth) => pointing::quaternion(earth, false, p, v, to_earth),
        };
        let a = if norm.v == 0.0 { vector.scale(Gradient::constant(1.0 / mass)).rotate_back(rotation) }
            else { vector.normalize().rotate_back(rotation).scale(norm / Gradient::constant(mass)) };
        self.add::<6, 7>(a, Parameter::Thrust(i));
    }

    fn central(&mut self, p: Vector3, mu: f64) {
        let p = Triple::<Gradient<4>>::variables(0, p);
        let r2 = p.norm_sq();
        self.add::<3, 4>(p.scale(-((r2.sqrt() * r2).inverse() * Gradient::variable(3, mu))), Parameter::CentralAttraction);
    }
}
