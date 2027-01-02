//! Derivatives of the accelerations. They go through the same operations as Orekit's, which differ in places from those
//! of the accelerations themselves.
use super::super::gravity::{Gravity, GravityWork, HessianWork};
use super::super::maneuvers::Burn;
use super::super::sunlight::Sunlight;
use super::super::C2;
use super::{air, pointing, Parameter};
use crate::atmosphere::{msis::Seasons, Drag};
use crate::attitude::Attitude;
use crate::bodies::Body;
use crate::forces::{Force, Ground, Satellite, Varied};
use crate::frames::Spin;
use crate::lof::Number;
use crate::math::gradient::{Gradient, Triple};
use crate::math::{vector::linear_combination, Rotation, Vector3};
use std::array::from_fn;

/// What to do along with adding up the accelerations: nothing, or adding up their derivatives. The accelerations that
/// come cheaper together with their derivatives are computed here.
pub(crate) trait Along {
    /// Acceleration by a field with the central attraction `mu` and coefficients `cs`, at the inertial position `p`; `q` leads to the Earth-fixed frame.
    fn field(&mut self, field: &Gravity, mu: f64, cs: &[[f64; 2]], q: Rotation, p: Vector3, work: &mut GravityWork) -> Vector3 {
        q.apply_inverse(field.acceleration_by(mu, cs, q.apply(p), work))
    }
    fn drag(&mut self, drag: &Drag, s: &Satellite, ground: &Ground, seasons: &mut Seasons) -> Vector3 {
        match s.seen {
            None => drag.acceleration(s.date, s.p, s.v, s.mass, &ground.spin, seasons),
            Some(_) => { let (density, wind) = ground.air(&drag.atmosphere, &drag.ellipsoid, s, seasons); drag.pushed(density, wind, s.mass) }
        }
    }
    /// `moving` gives the velocity of the body.
    fn third_body(&mut self, _p: Vector3, _body: Option<Body>, _at: Vector3, _gm: f64, _moving: impl FnOnce() -> Vector3) {}
    fn relativity(&mut self, _p: Vector3, _v: Vector3, _gm: f64) {}
    fn sunlight(&mut self, _light: &Sunlight, _p: Vector3, _sun: Vector3, _q: Rotation, _mass: f64) {}
    /// Thrust of burn number `i`; `to_earth` leads to the Earth-fixed frame, if its attitude depends on that.
    fn thrust(&mut self, _i: usize, _burn: &Burn, _s: &Satellite, _to_earth: Rotation) {}
    /// Less common force number `i` on a satellite with this attitude. An engine burns.
    fn more(&mut self, _i: usize, _force: &Force, _s: &Satellite, _attitude: &Attitude, _ground: &Ground, _seasons: &mut Seasons) {}
    /// Attraction of the central body.
    fn central(&mut self, _p: Vector3, _mu: f64) {}
    /// Another acceleration, given with its derivatives with respect to position, velocity and a parameter.
    fn add_partials(&mut self, _parameter: Parameter, _a: impl FnOnce() -> Triple<Gradient<7>>) {}
    /// Change of an acceleration with time.
    fn add_epoch(&mut self, _d: impl FnOnce() -> [f64; 3]) {}
}

impl Along for () {}

/// Sums of the derivatives of the accelerations.
pub(in crate::propagation) struct Partials<'a, const P: usize = 16> {
    parameters: &'a [Parameter],
    /// With respect to position and velocity, a row for each component.
    pub factor: [[f64; 6]; 3],
    /// With respect to the parameters.
    pub columns: [[f64; 3]; P],
    /// How the rate of change of the mass changes with the parameters.
    pub flow: [f64; P],
    /// With respect to time.
    pub epoch: [f64; 3],
    /// Whether the shadow of the Earth is taken as if the inertial position of the satellite were Earth-fixed, which Orekit does for derivatives
    /// of an `AbsolutePVCoordinates` (F233).
    pub unturned: bool,
    /// Whether Orekit has derivatives by the mass too, as in orbit determination.
    pub with_mass: bool,
    /// Whether attitudes are found with their rates, as Orekit does for derivatives by the date of the start.
    pub whole: bool,
    /// Whether a satellite was found inside a body that hides the Sun, or an engine's attitude has no derivatives there, which ends a propagation in Orekit.
    pub inside: bool,
    work: HessianWork,
}

impl<'a, const P: usize> Partials<'a, P> {
    pub fn new(parameters: &'a [Parameter], unturned: bool) -> Self { Self { parameters, factor: [[0.0; 6]; 3], columns: [[0.0; 3]; P], flow: [0.0; P], epoch: [0.0; 3], unturned, with_mass: false, whole: parameters.contains(&Parameter::Epoch), inside: false, work: HessianWork::default() } }

    /// With the rates of attitudes.
    pub fn whole(self) -> Self { Self { whole: true, ..self } }

    pub fn reset(&mut self) {
        self.factor = [[0.0; 6]; 3];
        self.columns = [[0.0; 3]; P];
        self.flow = [0.0; P];
        self.epoch = [0.0; 3];
    }

    /// Those with respect to the last parameter.
    pub fn last(&self) -> &[f64; 3] { &self.columns[self.parameters.len() - 1] }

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

    fn add_varied<const N: usize>(&mut self, force: usize, model: &Force, s: &Satellite, law: &Attitude, ground: &Ground, seasons: &mut Seasons) {
        let attitude = if model.oriented() { pointing::turning(law, s, ground.spin.rotation, self.whole) } else { [Gradient::ZERO; 4] };
        let x = Varied::<N> { at: s, p: Triple::variables(0, s.p), v: Triple::variables(3, s.v), attitude, parameters: self.parameters, force, with_mass: self.with_mass };
        let Some(Triple(a)) = model.varied(&x, ground, seasons) else { return };
        self.inside |= s.seen.is_some_and(|seen| a[0].v.is_nan() && model.ends_inside() || model.law().is_some_and(|law| seen.over_pole(law, s.p)));
        for (row, a) in self.factor.iter_mut().zip(&a) { for (sum, d) in row.iter_mut().zip(a.d) { *sum += d; } }
        for (k, column) in self.columns[..self.parameters.len()].iter_mut().enumerate() { for (sum, a) in column.iter_mut().zip(&a) { *sum += a.d[6 + k]; } }
        if let Force::Engine(e) = model {
            // Orekit does not ask for the others, for which an engine without thrust gives NaN
            let flow = e.flow_varied(&x);
            for (k, p) in self.parameters.iter().enumerate() { if e.has(force, *p) { self.flow[k] += flow.d[6 + k]; } }
        }
    }
}

/// Derivatives of the acceleration by one less common force with respect to position and velocity, a row for each component, and then with respect
/// to each parameter.
pub fn of_force(parameters: &[Parameter], number: usize, force: &Force, s: &Satellite, attitude: &Attitude, ground: &Ground, seasons: &mut Seasons) -> ([[f64; 6]; 3], [[f64; 3]; super::MOST_PARAMETERS]) {
    let mut partials = Partials::<{ super::MOST_PARAMETERS }>::new(parameters, false);
    partials.more(number, force, s, attitude, ground, seasons);
    (partials.factor, partials.columns)
}

impl<const P: usize> Along for Partials<'_, P> {
    fn add_partials(&mut self, parameter: Parameter, a: impl FnOnce() -> Triple<Gradient<7>>) { self.add::<6, 7>(a(), parameter); }
    fn add_epoch(&mut self, d: impl FnOnce() -> [f64; 3]) { for (sum, d) in self.epoch.iter_mut().zip(d()) { *sum += d; } }

    fn field(&mut self, field: &Gravity, mu: f64, cs: &[[f64; 2]], q: Rotation, p: Vector3, work: &mut GravityWork) -> Vector3 {
        let (a, jacobian) = field.acceleration_and_jacobian(mu, cs, q.apply(p), work, &mut self.work);
        let a = q.apply_inverse(a);
        let r = q.matrix();
        let half: [[f64; 3]; 3] = from_fn(|i| from_fn(|j| r[0][i] * jacobian[0][j] + r[1][i] * jacobian[1][j] + r[2][i] * jacobian[2][j]));
        for (row, half) in self.factor.iter_mut().zip(&half) {
            for j in 0..3 { row[j] += half[0] * r[0][j] + half[1] * r[1][j] + half[2] * r[2][j]; }
        }
        self.add_column(Parameter::CentralAttraction, || [a.x / mu, a.y / mu, a.z / mu]);
        a
    }

    fn drag(&mut self, drag: &Drag, s: &Satellite, ground: &Ground, seasons: &mut Seasons) -> Vector3 {
        let (Satellite { date, p, v, mass, .. }, spin) = (*s, &ground.spin);
        let elsewhere = s.seen.and(ground.near.moving);
        let fixed = if elsewhere.is_some() { ground.down().position(p) } else { spin.position(p) };
        let formulas = self.with_mass && [Parameter::DragCoefficient, Parameter::DragFactor].iter().all(|p| self.parameters.contains(p));
        let (rho, density, relative) = match elsewhere {
            None if formulas => {
                // as for [`Force::Air`] (F226)
                let place = Triple::<Gradient<3>>::variables(0, p).0;
                let rho = air::widened(drag.atmosphere.density_with_derivatives_in_gcrf(drag.earth, &drag.ellipsoid, date.into(), place, spin, seasons));
                (rho, drag.density(date, fixed, spin, seasons), air::wind(fixed, v, spin))
            }
            None => { let rho = air::density::<7>(|p| drag.density(date, p, spin, seasons), fixed, spin); (rho, rho.v, air::wind(fixed, v, spin)) }
            Some(back) => {
                let turn = Spin { rotation: ground.down().rotation, ..Spin::IDENTITY };
                let rho = air::density::<7>(|p| ground.density(&drag.atmosphere, &drag.ellipsoid, s, p, seasons), fixed, &turn);
                (rho, rho.v, air::wind_through(&back, p, v))
            }
        };
        let coefficient = Gradient::variable(6, drag.coefficient) * drag.factor;
        let k = relative.norm() * (rho * coefficient * (drag.area / 2.0)) / Gradient::constant(mass);
        self.add::<6, 7>(relative.scale(k), Parameter::DragCoefficient);
        self.add_column(Parameter::DragFactor, || {
            let relative = Triple(relative.0.map(|c| Gradient::<1>::constant(c.v)));
            let k = relative.norm() * (Gradient::constant(rho.v) * (Gradient::variable(0, drag.factor) * drag.coefficient) * (drag.area / 2.0)) / Gradient::constant(mass);
            relative.scale(k).0.map(|a| a.d[0])
        });
        self.add_column(Parameter::Mass, || {
            let k = Gradient::constant((relative.norm() * (rho * coefficient * (drag.area / 2.0))).v) / Gradient::<1>::variable(0, mass);
            relative.0.map(|c| (Gradient::constant(c.v) * k).d[0])
        });
        if elsewhere.is_some() { drag.pushed(density, Vector3::new(relative.0[0].v, relative.0[1].v, relative.0[2].v), mass) } else { drag.push(density, fixed, v, mass, spin) }
    }

    fn third_body(&mut self, p: Vector3, which: Option<Body>, body: Vector3, gm: f64, moving: impl FnOnce() -> Vector3) {
        let to_body = Triple::from(body) - Triple::<Gradient<3>>::variables(0, p);
        let r2 = to_body.norm_sq();
        let r2_earth = body.norm_sq();
        let k = [(r2 * r2.sqrt()).inverse() * gm, Gradient::constant(-(1.0 / (r2_earth * r2_earth.sqrt()) * gm))];
        let a = Triple::combine(k, [to_body, body.into()]);
        for (row, a) in self.factor.iter_mut().zip(&a.0) { for i in 0..3 { row[i] += a.d[i]; } }
        if let Some(which) = which { self.add_column(Parameter::Attraction(which), || {
            let gm = Gradient::<1>::variable(0, gm);
            let k = [gm * (1.0 / (r2.v * r2.v.sqrt())), -(gm * (1.0 / (r2_earth * r2_earth.sqrt())))];
            Triple::combine(k, [Triple(to_body.0.map(|c| Gradient::constant(c.v))), body.into()]).0.map(|a| a.d[0])
        }); }
        self.add_column(Parameter::Epoch, || {
            let (body, v) = (Triple::<Gradient<3>>::variables(0, body), moving());
            let to_body = body - p.into();
            let [sat, earth] = [to_body, body].map(|r| { let r2 = r.norm_sq(); r.scale((r2 * r2.sqrt()).inverse()) });
            from_fn(|i| {
                let d: [f64; 3] = from_fn(|k| linear_combination([gm, -gm], [sat.0[i].d[k], earth.0[i].d[k]]));
                d[0] * v.x + d[1] * v.y + d[2] * v.z
            })
        });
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
        let flux = Sunlight::flux(from_sun, &light.angles_of(fixed, q.apply(sun).into()));
        self.add::<3, 4>(flux.scale(Gradient::variable(3, light.reflection) * (1.0 / mass * light.factor * light.area)), Parameter::ReflectionCoefficient);
        self.add_column(Parameter::LightFactor, || {
            let factor = Gradient::<1>::variable(0, light.factor) * (1.0 / mass) * light.area * light.reflection;
            flux.0.map(|f| (Gradient::constant(f.v) * factor).d[0])
        });
        self.add_column(Parameter::Mass, || {
            let factor = Gradient::<1>::variable(0, mass).inverse() * light.factor * light.area * light.reflection;
            flux.0.map(|f| (Gradient::constant(f.v) * factor).d[0])
        });
    }

    fn thrust(&mut self, i: usize, burn: &Burn, s: &Satellite, to_earth: Rotation) {
        let Some(law) = &burn.attitude else { return };
        let [thrust, flow] = burn.parameters(i);
        if let Some(k) = self.parameters.iter().position(|&p| p == flow) { self.flow[k] += 1.0; }
        self.inside |= s.seen.is_some_and(|seen| seen.over_pole(law, s.p));
        let mass = s.mass;
        let vector = Triple::from(burn.unit).scale(Gradient::<7>::variable(6, burn.nominal));
        let norm = vector.norm();
        let rotation = pointing::turning(law, s, to_earth, self.whole && burn.own);
        if norm.v == 0.0 { return self.add::<6, 7>(vector.scale(Gradient::constant(1.0 / mass)).rotate_back(rotation), thrust); }
        let direction = vector.normalize().rotate_back(rotation);
        self.add::<6, 7>(direction.scale(norm / Gradient::constant(mass)), thrust);
        self.add_column(Parameter::Mass, || {
            let k = Gradient::constant(norm.v) / Gradient::<1>::variable(0, mass);
            direction.0.map(|c| (Gradient::constant(c.v) * k).d[0])
        });
    }

    fn more(&mut self, i: usize, force: &Force, s: &Satellite, attitude: &Attitude, ground: &Ground, seasons: &mut Seasons) {
        match self.parameters.len() {
            0 | 1 => self.add_varied::<7>(i, force, s, attitude, ground, seasons),
            2..=4 => self.add_varied::<10>(i, force, s, attitude, ground, seasons),
            5..=16 => self.add_varied::<22>(i, force, s, attitude, ground, seasons),
            _ => self.add_varied::<{ 6 + super::whole::MOST }>(i, force, s, attitude, ground, seasons),
        }
    }

    fn central(&mut self, p: Vector3, mu: f64) {
        let p = Triple::<Gradient<4>>::variables(0, p);
        let r2 = p.norm_sq();
        self.add::<3, 4>(p.scale(-((r2.sqrt() * r2).inverse() * Gradient::variable(3, mu))), Parameter::CentralAttraction);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Values of Orekit, see `tools/UnitValues.java`.
    #[test]
    fn derivatives_of_relativity_of_java() {
        let wanted: [[u64; 7]; 4] = [
            [0xbcfc_7217_faa1_5e89, 0xbcdf_f1d5_3336_7d8a, 0x3cb4_a0bf_223c_4adf, 0xbd49_846c_04c5_b407, 0xbd75_7697_e22d_6402, 0xbd4c_81a4_27b7_c6eb, 0x3b58_e43b_ec19_98ae],
            [0xbcf2_fde5_1ed1_ae4d, 0xbce7_21d0_da53_0bc4, 0x3cb2_e76d_1d76_56d9, 0xbd58_c8be_429a_a631, 0xbd75_317d_1a8a_d007, 0xbd56_a666_fcff_d854, 0x3b53_a4df_8826_b62d],
            [0xbce4_e8b4_cc41_82f7, 0xbce6_a10d_0a85_6754, 0x3c83_c1de_cbec_7550, 0xbd60_d4ad_52e1_0b90, 0xbd74_ead5_ddcf_1dbd, 0xbd59_7d78_350d_5676, 0x3b4c_68ab_59d1_cfce],
            [0xbcd2_a05c_6742_cb01, 0xbce2_a87a_c71d_cee3, 0xbcb1_49d7_de4f_77ba, 0xbd63_7266_6719_a973, 0xbd74_787d_e6dc_537a, 0xbd58_9cf4_9d07_9917, 0x3b43_69a1_4ad5_72d9],
        ];
        for (i, wanted) in wanted.into_iter().enumerate() {
            let k = (i + 1) as f64;
            let (p, v) = (Vector3::new(7.0e6 + 1.1e5 * k, 1.2e6 * k, -3.0e5 * k), Vector3::new(-1100.0 * k, 6.9e3, 1.3e3 * k));
            let mut partials = Partials::<1>::new(&[Parameter::CentralAttraction], false);
            partials.relativity(p, v, 3.986004415e14);
            let [x, y, z, vx, vy, vz] = partials.factor[0];
            assert_eq!([x, y, z, vx, vy, vz, partials.columns[0][0]].map(f64::to_bits), wanted);
        }
    }
}
