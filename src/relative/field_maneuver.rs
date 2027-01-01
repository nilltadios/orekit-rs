//! Relative motion maneuvers, forced trajectories, and natural circumnavigation with derivatives:
//! Orekit's `FieldAbstractRelativeManeuver`, `FieldClohessyWiltshireManeuver`,
//! `FieldYamanakaAnkersenManeuver`, `FieldRelativeManeuverComputer`, `FieldCWTheory`,
//! `FieldYATheory`, `FieldCircularMotion`, `FieldLinearMotion`, `FieldTearDropMotion`,
//! `FieldCustomMotion`, `FieldCWNaturalCircumnavigation`, and
//! `FieldCoEllipticNaturalCircumnavigation`.
use crate::coordinates::{FieldPlace, FieldRotation, StampedPlace, Triple};
use crate::errors::{Error, Hipparchus, Orekit};
use crate::frames::Chain;
use crate::lof::Lof;
use crate::math::fast;
use crate::math::scalar::Scalar;
use crate::math::{Convention, Vector3};
use crate::orbits::field::{FieldElements, FieldOrbit};
use crate::orbits::Anomaly;
use crate::propagation::Variables;
use crate::relative::field::{
    cw_rendezvous, ya_rendezvous, FieldClohessyWiltshireProvider, FieldYamanakaAnkersenProvider,
    CW_LOF, YA_LOF,
};
use crate::time::FieldEpoch;
use super::paths::positive;
use std::f64::consts::{FRAC_PI_2, PI, TAU};

/// Standard gravity constant matching Orekit's `Constants.G0_STANDARD_GRAVITY` (m/s^2).
pub const G0_STANDARD_GRAVITY: f64 = 9.80665;

/// `FieldVector3D.scalarMultiply(T)`: multiplies each component on the right (`c * a`) to preserve
/// IEEE-754 signed zeros and derivative rounding identically to Hipparchus.
#[inline]
fn scale_v<T: Scalar>(v: Triple<T>, a: T) -> Triple<T> {
    Triple(v.0.map(|c| c * a))
}

/// Which relative motion theory (`FieldCWTheory` or `FieldYATheory`) governs a maneuver or transfer.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum FieldRelativeTheoryKind {
    ClohessyWiltshire,
    YamanakaAnkersen,
}

impl FieldRelativeTheoryKind {
    /// Native local orbital frame of the theory (`QSW` for CW, `LVLH_CCSDS` for YA).
    pub const fn lof(self) -> Lof {
        match self {
            Self::ClohessyWiltshire => CW_LOF,
            Self::YamanakaAnkersen => YA_LOF,
        }
    }
}

/// Either a Clohessy-Wiltshire or Yamanaka-Ankersen field relative motion provider.
#[derive(Clone, Debug)]
pub enum FieldRelativeProviderKind<T> {
    ClohessyWiltshire(FieldClohessyWiltshireProvider<T>),
    YamanakaAnkersen(FieldYamanakaAnkersenProvider<T>),
}

impl<T: Scalar> FieldRelativeProviderKind<T> {
    pub fn kind(&self) -> FieldRelativeTheoryKind {
        match self {
            Self::ClohessyWiltshire(_) => FieldRelativeTheoryKind::ClohessyWiltshire,
            Self::YamanakaAnkersen(_) => FieldRelativeTheoryKind::YamanakaAnkersen,
        }
    }

    pub fn lof(&self) -> Lof {
        self.kind().lof()
    }

    pub fn target_orbit(&self) -> &FieldOrbit<T> {
        match self {
            Self::ClohessyWiltshire(p) => p.target_orbit(),
            Self::YamanakaAnkersen(p) => p.target_orbit(),
        }
    }

    pub fn initial_chaser_lof(&self) -> StampedPlace<T> {
        match self {
            Self::ClohessyWiltshire(p) => p.initial_chaser_lof(),
            Self::YamanakaAnkersen(p) => p.initial_chaser_lof(),
        }
    }

    pub fn extract_chaser_pvt(&self, target_state: &FieldOrbit<T>) -> Result<StampedPlace<T>, Error> {
        match self {
            Self::ClohessyWiltshire(p) => Ok(p.extract_chaser_pvt(target_state)),
            Self::YamanakaAnkersen(p) => p.extract_chaser_pvt(target_state),
        }
    }

    pub fn extract_chaser_pvt_inertial(&self, target_state: &FieldOrbit<T>) -> Result<StampedPlace<T>, Error> {
        match self {
            Self::ClohessyWiltshire(p) => p.extract_chaser_pvt_inertial(target_state),
            Self::YamanakaAnkersen(p) => p.extract_chaser_pvt_inertial(target_state),
        }
    }
}

/// Impulsive relative maneuver matching Orekit's `FieldAbstractRelativeManeuver`,
/// `FieldClohessyWiltshireManeuver`, and `FieldYamanakaAnkersenManeuver`.
#[derive(Clone, Debug)]
pub struct FieldRelativeManeuver<T> {
    /// Dates carried by the trigger (empty for a non-date trigger or 0-date detector,
    /// length 1 for a single-date `FieldDateDetector`, length > 1 for multi-date detectors).
    pub trigger_dates: Vec<FieldEpoch<T>>,
    /// Velocity increment in the provider's local orbital frame.
    pub delta_v: Triple<T>,
    /// Theory / LOF associated with the maneuver.
    pub theory: FieldRelativeTheoryKind,
    /// Propagation direction recorded by [`Self::init`].
    pub forward: bool,
}

impl<T: Scalar> FieldRelativeManeuver<T> {
    /// Builds a maneuver triggered at a single date (`FieldDateDetector(date)`).
    pub fn single_date(date: FieldEpoch<T>, delta_v: Triple<T>, theory: FieldRelativeTheoryKind) -> Self {
        Self { trigger_dates: vec![date], delta_v, theory, forward: false }
    }

    /// Initializes propagation direction, matching `FieldAbstractRelativeManeuver.init(s0, t)`.
    pub fn init(&mut self, s0_date: &FieldEpoch<T>, target_date: &FieldEpoch<T>) {
        self.forward = target_date.since(s0_date).value() >= 0.0;
    }

    /// Applies the maneuver at `old_state`, resetting `provider`'s initial chaser PVT (and for
    /// Yamanaka-Ankersen, resetting its target orbit's true anomaly), matching
    /// `FieldAbstractRelativeManeuver.Handler.resetState`.
    ///
    /// Returns the updated chaser LOF PVT (zero acceleration) at `old_state.at`.
    pub fn reset_state(
        &self,
        provider: &mut FieldRelativeProviderKind<T>,
        old_state: &FieldOrbit<T>,
    ) -> Result<StampedPlace<T>, Error> {
        let chaser = provider.extract_chaser_pvt(old_state)?;
        let sign = if self.forward { 1.0 } else { -1.0 };
        let [vx, vy, vz] = chaser.place.velocity.0;
        let [dvx, dvy, dvz] = self.delta_v.0;
        let new_vel = Triple([vx + dvx * sign, vy + dvy * sign, vz + dvz * sign]);
        let updated = FieldPlace::new(chaser.place.position, new_vel).at(old_state.at);
        match provider {
            FieldRelativeProviderKind::ClohessyWiltshire(p) => {
                p.set_initial_chaser_lof(updated);
            }
            FieldRelativeProviderKind::YamanakaAnkersen(p) => {
                p.set_initial_chaser_lof(updated);
                let nu = old_state.convert(Variables::Keplerian(Anomaly::True))?.angle(Anomaly::True)?;
                p.set_target_true_anomaly(nu)?;
            }
        }
        Ok(updated)
    }
}

/// Converts a list of waypoints from `from_lof` to `output_lof` along `target_orbit`,
/// matching `FieldAbstractForcedMotion.waypoints(LOF, FieldOrbit)`.
pub fn waypoints_in_lof<T: Scalar>(
    waypoints: &[StampedPlace<T>],
    from_lof: Lof,
    output_lof: Lof,
    target_orbit: &FieldOrbit<T>,
) -> Result<Vec<StampedPlace<T>>, Error> {
    let mut out = Vec::with_capacity(waypoints.len());
    for w in waypoints {
        let pv_target = target_orbit.place_at(&w.at)?.place;
        out.push(from_lof.field_place_in(output_lof, &pv_target, w.place)?.at(w.at));
    }
    Ok(out)
}

/// Circular forced relative motion in `QSW`, matching Orekit's `FieldCircularMotion`.
#[derive(Clone, Copy, Debug)]
pub struct FieldCircularMotion<T> {
    pub start_date: FieldEpoch<T>,
    pub center_offset: Triple<T>,
    pub radius: T,
    pub inclination: T,
    pub raan: T,
    pub orbit_duration: T,
    pub points_on_orbit: i32,
    pub number_of_revolutions: i32,
    pub start_angle: T,
    pub retrograde: bool,
}

impl<T: Scalar> FieldCircularMotion<T> {
    /// Validates parameters and constructs a circular forced motion (an error where Orekit throws).
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        start_date: FieldEpoch<T>,
        center_offset: Triple<T>,
        radius: T,
        inclination: T,
        raan: T,
        orbit_duration: T,
        points_on_orbit: i32,
        number_of_revolutions: i32,
        start_angle: T,
        retrograde: bool,
    ) -> Result<Self, Error> {
        positive(radius.value())?;
        positive(orbit_duration.value())?;
        positive(points_on_orbit)?;
        positive(number_of_revolutions)?;
        Ok(Self {
            start_date,
            center_offset,
            radius,
            inclination,
            raan,
            orbit_duration,
            points_on_orbit,
            number_of_revolutions,
            start_angle,
            retrograde,
        })
    }

    pub const fn lof(&self) -> Lof {
        CW_LOF
    }

    /// Position of a point on the in-plane circle in QSW, matching `FieldCircularMotion.circularPosition`.
    pub fn circular_position(point_radius: T, angle: T) -> Triple<T> {
        let r_bar = Triple::fixed(Vector3::PLUS_I);
        let v_bar = Triple::fixed(Vector3::PLUS_J);
        scale_v(v_bar, (-point_radius) * Scalar::cos(angle))
            + scale_v(r_bar, point_radius * Scalar::sin(angle))
    }

    /// Rotation applied to the in-plane circle in QSW, matching `FieldCircularMotion.rotationInLof`.
    pub fn rotation_in_lof(point_inclination: T, point_raan: T) -> Result<FieldRotation<T>, Error> {
        let v_bar = Triple::fixed(Vector3::PLUS_J);
        let local_vertical = Triple::fixed(Vector3::PLUS_K);
        let inclination_rotation = FieldRotation::from_axis_angle(
            v_bar.times(-1.0),
            point_inclination,
            Convention::VectorOperator,
        )?;
        let raan_rotation = FieldRotation::from_axis_angle(
            local_vertical,
            point_raan,
            Convention::VectorOperator,
        )?;
        Ok(raan_rotation.compose(inclination_rotation, Convention::VectorOperator))
    }

    /// Waypoints in `QSW`, matching `FieldCircularMotion.waypoints()`.
    pub fn waypoints(&self) -> Result<Vec<StampedPlace<T>>, Error> {
        let n = self.points_on_orbit as usize;
        let angle_step = T::from(PI) * 2.0 / (self.points_on_orbit as f64);
        let time_step = self.orbit_duration / (self.points_on_orbit as f64);
        let rotation = Self::rotation_in_lof(self.inclination, self.raan)?;

        let mut points = Vec::with_capacity(n + 1);
        for i in 0..n {
            let pos = Self::circular_position(self.radius, angle_step * (i as f64) + self.start_angle);
            let final_pos = rotation.apply(pos) + self.center_offset;
            points.push(FieldPlace::new(final_pos, Triple::ZERO));
        }
        points.push(points[0]);
        if self.retrograde {
            points.reverse();
        }

        let mut waypoints = Vec::with_capacity(1 + n * (self.number_of_revolutions as usize));
        for (i, p) in points.into_iter().enumerate() {
            waypoints.push(p.at(self.start_date.shifted_by(time_step * (i as f64))));
        }

        if self.number_of_revolutions > 1 {
            let first_rev_len = waypoints.len();
            let mut rev_points = Vec::with_capacity((first_rev_len - 1) * ((self.number_of_revolutions - 1) as usize));
            for i in 1..self.number_of_revolutions {
                for w in &waypoints[1..first_rev_len] {
                    let waypoint_date = w.at.shifted_by(self.orbit_duration * (i as f64));
                    rev_points.push(FieldPlace::new(w.place.position, w.place.velocity).at(waypoint_date));
                }
            }
            waypoints.extend(rev_points);
        }
        Ok(waypoints)
    }

    pub fn waypoints_in(&self, output_lof: Lof, target_orbit: &FieldOrbit<T>) -> Result<Vec<StampedPlace<T>>, Error> {
        waypoints_in_lof(&self.waypoints()?, self.lof(), output_lof, target_orbit)
    }
}

/// Linear forced relative motion, matching Orekit's `FieldLinearMotion`.
#[derive(Clone, Copy, Debug)]
pub struct FieldLinearMotion<T> {
    pub initial_pvt: StampedPlace<T>,
    pub number_of_points: i32,
    pub final_pvt: StampedPlace<T>,
    pub lof: Lof,
}

impl<T: Scalar> FieldLinearMotion<T> {
    /// Validates parameters (`number_of_points >= 1`), an error where Orekit throws.
    pub fn new(
        initial_pvt: StampedPlace<T>,
        number_of_points: i32,
        final_pvt: StampedPlace<T>,
        lof: Lof,
    ) -> Result<Self, Error> {
        positive(number_of_points)?;
        Ok(Self { initial_pvt, number_of_points, final_pvt, lof })
    }

    pub const fn lof(&self) -> Lof {
        self.lof
    }

    /// Waypoints in `self.lof`, matching `FieldLinearMotion.waypoints()`.
    pub fn waypoints(&self) -> Vec<StampedPlace<T>> {
        let mut list = Vec::with_capacity((self.number_of_points.max(2)) as usize);
        list.push(self.initial_pvt);
        if self.number_of_points > 1 {
            let denom = (self.number_of_points - 1) as f64;
            let time_step = self.final_pvt.at.since(&self.initial_pvt.at) / denom;
            let hop_length = (self.final_pvt.place.position - self.initial_pvt.place.position).times(1.0 / denom);
            for i in 1..(self.number_of_points - 1) {
                let at = self.initial_pvt.at.shifted_by(time_step * (i as f64));
                let pos = self.initial_pvt.place.position + hop_length.times(i as f64);
                list.push(FieldPlace::new(pos, Triple::ZERO).at(at));
            }
        }
        list.push(self.final_pvt);
        list
    }

    pub fn waypoints_in(&self, output_lof: Lof, target_orbit: &FieldOrbit<T>) -> Result<Vec<StampedPlace<T>>, Error> {
        waypoints_in_lof(&self.waypoints(), self.lof, output_lof, target_orbit)
    }
}

/// Teardrop forced relative motion in `QSW`, matching Orekit's `FieldTearDropMotion`.
#[derive(Clone, Copy, Debug)]
pub struct FieldTearDropMotion<T> {
    pub target_mean_motion: T,
    pub turn_around_distance: T,
    pub maneuver_distance: T,
    pub number_of_orbits: i32,
    pub injection_date: FieldEpoch<T>,
    pub tolerance: f64,
    pub max_iterations: i32,
}

impl<T: Scalar> FieldTearDropMotion<T> {
    pub const DEFAULT_TOLERANCE: f64 = 1.0e-12;
    pub const DEFAULT_MAX_ITERATIONS: i32 = 1000;

    /// Validates parameters matching `TearDropMotion.checkParameters`.
    pub fn new(
        target_mean_motion: T,
        turn_around_distance: T,
        maneuver_distance: T,
        number_of_orbits: i32,
        injection_date: FieldEpoch<T>,
    ) -> Result<Self, Error> {
        Self::with_settings(
            target_mean_motion,
            turn_around_distance,
            maneuver_distance,
            number_of_orbits,
            injection_date,
            Self::DEFAULT_TOLERANCE,
            Self::DEFAULT_MAX_ITERATIONS,
        )
    }

    pub fn with_settings(
        target_mean_motion: T,
        turn_around_distance: T,
        maneuver_distance: T,
        number_of_orbits: i32,
        injection_date: FieldEpoch<T>,
        tolerance: f64,
        max_iterations: i32,
    ) -> Result<Self, Error> {
        let turn_r = turn_around_distance.value();
        let man_r = maneuver_distance.value();
        if man_r == 0.0 {
            return Err(Orekit::NullTeardropManeuverDistance.into());
        }
        positive(number_of_orbits)?;
        if turn_r * man_r > 0.0 && turn_r.abs() >= man_r.abs() {
            return Err(Error::new(Orekit::InvalidTeardropTurnAroundDistance, [turn_r.into(), man_r.into()]));
        }
        Ok(Self {
            target_mean_motion,
            turn_around_distance,
            maneuver_distance,
            number_of_orbits,
            injection_date,
            tolerance,
            max_iterations,
        })
    }

    pub fn with_tolerance(self, tolerance: f64) -> Self {
        Self { tolerance, ..self }
    }

    pub fn with_max_iterations(self, max_iterations: i32) -> Self {
        Self { max_iterations, ..self }
    }

    pub const fn lof(&self) -> Lof {
        CW_LOF
    }

    fn seed(v: T) -> T {
        const SEED_T_RE: f64 = 0.3954048238996641;
        const SEED_T_IM: f64 = 0.06640133543139791;
        const SEED_COEFFICIENTS: [f64; 11] = [
            1.3087603139825785, -60.84018940252832, 160.95745117258443,
            20.5790812735028, -61.64023550271561, -99.43665102189645, 12.858975326155097,
            10.217479701595186, 114.96040302455361, -97.54013557842165, -36.94864934754643,
        ];
        if !(v.value() < 1.0) {
            return T::from(PI);
        }
        let t = (-v + 2.0).inverse();
        let x = t - SEED_T_RE;
        let modulus = (x.square() + SEED_T_IM * SEED_T_IM).sqrt();
        let re_sqrt = ((modulus + x) / 2.0).sqrt();
        let im_sqrt = ((modulus - x) / 2.0).sqrt();
        let mut power = T::ONE;
        let mut smooth = T::ZERO;
        let mut real = T::ZERO;
        let mut imaginary = T::ZERO;
        for k in 0..4 {
            if k < 3 {
                smooth = smooth + power * SEED_COEFFICIENTS[k];
            }
            real = real + power * SEED_COEFFICIENTS[3 + k];
            imaginary = imaginary + power * SEED_COEFFICIENTS[7 + k];
            power = power * t;
        }
        (-t + 1.0).sqrt() * (smooth + real * re_sqrt + imaginary * im_sqrt)
    }

    fn function(a: T, x_target: T) -> T {
        let sin = Scalar::sin(a / 2.0);
        let cos = Scalar::cos(a / 2.0);
        (a * 3.0 - sin * 8.0) / (a * 3.0 * cos - sin * 8.0) - x_target
    }

    fn derivative(a: T) -> T {
        let sin = Scalar::sin(a / 2.0);
        let cos = Scalar::cos(a / 2.0);
        let numerator = a * 3.0 - sin * 8.0;
        let denominator = a * 3.0 * cos - sin * 8.0;
        let numerator_derivative = cos * -4.0 + 3.0;
        let denominator_derivative = -cos - a * sin * 1.5;
        (numerator_derivative * denominator - numerator * denominator_derivative) / denominator.square()
    }

    /// Computes duration of one teardrop orbit (s), matching `FieldTearDropMotion.computeRelativeOrbitalPeriod`.
    pub fn compute_relative_orbital_period(&self) -> Result<T, Error> {
        let x_target = self.turn_around_distance / self.maneuver_distance;
        let mut a = Self::seed(x_target);
        for _ in 0..self.max_iterations {
            let step = Self::function(a, x_target) / Self::derivative(a);
            a = a - step;
            if step.value().abs() <= self.tolerance {
                return Ok(a / self.target_mean_motion);
            }
        }
        Err(Error::new(Hipparchus::MaxCountExceeded, [self.max_iterations.into()]))
    }

    /// Waypoints in `QSW`, matching `FieldTearDropMotion.waypoints()`.
    pub fn waypoints(&self) -> Result<Vec<StampedPlace<T>>, Error> {
        let period = self.compute_relative_orbital_period()?;
        let pv = FieldPlace::new(Triple([self.maneuver_distance, T::ZERO, T::ZERO]), Triple::ZERO);
        let mut waypoints = Vec::with_capacity((self.number_of_orbits + 1) as usize);
        for i in 0..=self.number_of_orbits {
            waypoints.push(pv.at(self.injection_date.shifted_by(period * (i as f64))));
        }
        Ok(waypoints)
    }

    pub fn waypoints_in(&self, output_lof: Lof, target_orbit: &FieldOrbit<T>) -> Result<Vec<StampedPlace<T>>, Error> {
        waypoints_in_lof(&self.waypoints()?, self.lof(), output_lof, target_orbit)
    }
}

/// Custom forced relative motion, matching Orekit's `FieldCustomMotion`.
#[derive(Clone, Debug)]
pub struct FieldCustomMotion<T> {
    pub pv_coordinates: Vec<StampedPlace<T>>,
    pub lof: Lof,
}

impl<T: Scalar> FieldCustomMotion<T> {
    pub fn new(pv_coordinates: Vec<StampedPlace<T>>, lof: Lof) -> Self {
        Self { pv_coordinates, lof }
    }

    pub const fn lof(&self) -> Lof {
        self.lof
    }

    /// Waypoints with velocities and accelerations zeroed, matching `FieldCustomMotion.waypoints()`.
    pub fn waypoints(&self) -> Vec<StampedPlace<T>> {
        self.pv_coordinates
            .iter()
            .map(|pv| FieldPlace::new(pv.place.position, Triple::ZERO).at(pv.at))
            .collect()
    }

    pub fn waypoints_in(&self, output_lof: Lof, target_orbit: &FieldOrbit<T>) -> Result<Vec<StampedPlace<T>>, Error> {
        waypoints_in_lof(&self.waypoints(), self.lof, output_lof, target_orbit)
    }
}

/// Natural circumnavigation trajectory, matching Orekit's `FieldAbstractNaturalCircumnavigation`,
/// `FieldCWNaturalCircumnavigation`, and `FieldCoEllipticNaturalCircumnavigation`.
#[derive(Clone, Debug)]
pub struct FieldNaturalCircumnavigation<T> {
    target_orbit: FieldOrbit<T>,
    chaser_orbit: FieldOrbit<T>,
    relative_chaser_pvt: StampedPlace<T>,
}

impl<T: Scalar> FieldNaturalCircumnavigation<T> {
    fn from_orbits(target_orbit: FieldOrbit<T>, chaser_orbit: FieldOrbit<T>) -> Result<Self, Error> {
        let injection_date = chaser_orbit.at;
        let target_pv = target_orbit.place_at(&injection_date)?.place;
        let chaser_pv = chaser_orbit.place()?;
        let relative_chaser_pvt = CW_LOF
            .field_transform(&target_pv)?
            .apply(chaser_pv)
            .at(injection_date);
        Ok(Self { target_orbit, chaser_orbit, relative_chaser_pvt })
    }

    /// Clohessy-Wiltshire natural circumnavigation (`FieldCWNaturalCircumnavigation`).
    ///
    /// Copies Orekit's `if (inclination.getReal() != 0.0)` guard (see `F374` in
    /// `docs/UPSTREAM-FINDINGS.md`), which skips the inclination rotation and drops
    /// `d(velocity)/d(inclination)` when `inclination` has real value 0.
    pub fn cw(
        target_orbit: FieldOrbit<T>,
        start_date: FieldEpoch<T>,
        distance_along_v_bar: T,
        inclination: T,
    ) -> Result<Self, Error> {
        let r_bar = Triple::fixed(Vector3::PLUS_I);
        let v_bar = Triple::fixed(Vector3::PLUS_J);
        let injection_position = scale_v(v_bar, -distance_along_v_bar);
        let delta_v = (distance_along_v_bar / 2.0) * target_orbit.mean_motion();

        let mut velocity_after_man = scale_v(r_bar, -delta_v);
        if inclination.value() != 0.0 {
            let rotation = FieldRotation::from_axis_angle(v_bar, inclination, Convention::VectorOperator)?;
            velocity_after_man = scale_v(rotation.apply(velocity_after_man), Scalar::cos(inclination).inverse());
        }

        let relative_chaser_pvt = FieldPlace::new(injection_position, velocity_after_man).at(start_date);
        let target_pv = target_orbit.place_at(&start_date)?.place;
        let inertial_place = CW_LOF
            .field_transform(&target_pv)?
            .inverse()
            .apply(relative_chaser_pvt.place);
        let chaser_orbit = FieldOrbit::from_place(Variables::Cartesian, inertial_place, start_date, target_orbit.mu)?;
        Self::from_orbits(target_orbit, chaser_orbit)
    }

    /// Co-elliptic natural circumnavigation (`FieldCoEllipticNaturalCircumnavigation`).
    /// `target_orbit` must be Keplerian (`Variables::Keplerian(_)`).
    pub fn coelliptic(
        target_orbit: FieldOrbit<T>,
        semi_minor_axis: T,
        x_plane_offset: T,
        v_bar_offset: T,
        drift_per_orbit: T,
        x_plane_i_vector_phase: T,
    ) -> Result<Self, Error> {
        if !matches!(target_orbit.variables, Variables::Keplerian(_)) {
            return Err(Error::refused("a target without Keplerian elements"));
        }
        let [a, e, inc, pa, raan, _] = target_orbit.values;
        let true_anomaly = target_orbit.angle(Anomaly::True)?;

        let delta_a = (-drift_per_orbit) / (3.0 * PI);
        let chaser_a = a + delta_a;

        let delta_e = (semi_minor_axis * 2.0) / (a * 2.0);
        let chaser_e = e + delta_e;

        let delta_i = x_plane_offset / a;
        let theta = x_plane_i_vector_phase + pa;
        let mut chaser_raan = T::ZERO;
        let mut chaser_i = T::ZERO;
        let pi = T::ONE * PI;

        let theta_switch = fast::normalize_angle(theta.value(), PI);
        if theta_switch < FRAC_PI_2 {
            let b = inc;
            // Right-associated `sin(deltaI) * (sin(B) * cos(theta))`, matching Orekit line 107.
            let c = (Scalar::sin(delta_i) * (Scalar::sin(b) * Scalar::cos(theta))
                - Scalar::cos(delta_i) * Scalar::cos(b))
            .acos();
            chaser_i = pi - c;
            let alpha = (Scalar::sin(delta_i) * Scalar::sin(theta) / Scalar::sin(c)).asin();
            chaser_raan = raan + alpha;
        } else if theta_switch < PI {
            let gamma = pi - theta;
            let b = pi - inc;
            let c = (Scalar::sin(delta_i) * Scalar::sin(b) * Scalar::cos(gamma)
                - Scalar::cos(delta_i) * Scalar::cos(b))
            .acos();
            chaser_i = c;
            let alpha = (Scalar::sin(delta_i) * Scalar::sin(gamma) / Scalar::sin(c)).asin();
            chaser_raan = raan + alpha;
        } else if theta_switch < 1.5 * PI {
            let gamma = theta - pi;
            let b = pi - inc;
            let c = (Scalar::sin(delta_i) * Scalar::sin(b) * Scalar::cos(gamma)
                - Scalar::cos(delta_i) * Scalar::cos(b))
            .acos();
            chaser_i = c;
            let alpha = (Scalar::sin(delta_i) * Scalar::sin(gamma) / Scalar::sin(c)).asin();
            chaser_raan = raan - alpha;
        } else if theta_switch <= TAU {
            let gamma = pi * 2.0 - theta;
            let b = inc;
            let c = (Scalar::sin(delta_i) * Scalar::sin(b) * Scalar::cos(gamma)
                - Scalar::cos(delta_i) * Scalar::cos(b))
            .acos();
            chaser_i = pi - c;
            let alpha = (Scalar::sin(delta_i) * Scalar::sin(gamma) / Scalar::sin(c)).asin();
            chaser_raan = raan - alpha;
        }

        let fx_plane_center = true_anomaly - (chaser_raan - raan) * Scalar::cos(inc);
        let delta_f_in_plane_center = delta_e * 2.0 * Scalar::sin(true_anomaly);
        let delta_f_v_bar_offset = v_bar_offset / a;
        let chaser_true_anomaly = fx_plane_center + delta_f_in_plane_center + delta_f_v_bar_offset;

        let chaser_orbit = FieldOrbit::new(
            FieldElements {
                variables: Variables::Keplerian(Anomaly::True),
                values: [chaser_a, chaser_e, chaser_i, pa, chaser_raan, chaser_true_anomaly],
            },
            target_orbit.at,
            target_orbit.mu,
        )?;
        Self::from_orbits(target_orbit, chaser_orbit)
    }

    pub fn chaser_orbit(&self) -> &FieldOrbit<T> {
        &self.chaser_orbit
    }

    /// Chaser PVT relative to target in `output_lof` at the injection date,
    /// matching `FieldAbstractNaturalCircumnavigation.getChaserRelativePVCoordinates`.
    pub fn chaser_relative_pv(&self, output_lof: Lof) -> Result<StampedPlace<T>, Error> {
        let injection_date = self.relative_chaser_pvt.at;
        let target_pv = self.target_orbit.place_at(&injection_date)?.place;
        Ok(
            CW_LOF
                .field_place_in(output_lof, &target_pv, self.relative_chaser_pvt.place)?
                .at(injection_date),
        )
    }
}

/// Impulsive maneuver in an inertial frame, matching the output of
/// `FieldRelativeManeuverComputer.convertToImpulseManeuver` (`FieldImpulseManeuver`).
#[derive(Clone, Copy, Debug)]
pub struct FieldInertialImpulse<T> {
    pub date: FieldEpoch<T>,
    pub delta_v: Triple<T>,
    pub isp: T,
    pub v_exhaust: T,
    pub frame_id: i32,
}

/// Computes the sequence of relative maneuvers realizing `waypoints` (expressed in `waypoints_lof`),
/// matching `FieldRelativeManeuverComputer.forcedManeuvers`, `FieldCWTheory`, and `FieldYATheory`.
///
/// For `FieldRelativeProviderKind::YamanakaAnkersen`, mirrors `FieldYATheory.rendezVous` by calling
/// `ya_provider.set_target_orbit(target_orbit.clone())` on each transfer leg.
pub fn forced_maneuvers<T: Scalar>(
    initial_velocity: Triple<T>,
    lof_in: Lof,
    target_orbit: &FieldOrbit<T>,
    provider: &mut FieldRelativeProviderKind<T>,
    waypoints: &[StampedPlace<T>],
    waypoints_lof: Lof,
) -> Result<Vec<FieldRelativeManeuver<T>>, Error> {
    let first = *waypoints.first().ok_or_else(|| Error::unchecked("no waypoints"))?;
    let first_date = first.at;
    let pv_target = target_orbit.place_at(&first_date)?.place;
    let position_in = waypoints_lof
        .field_place_in(lof_in, &pv_target, FieldPlace::new(first.place.position, Triple::ZERO))?
        .position;
    let theory_kind = provider.kind();
    let theory_lof = theory_kind.lof();
    let mut velocity_before_maneuver = lof_in
        .field_place_in(theory_lof, &pv_target, FieldPlace::new(position_in, initial_velocity))?
        .velocity;

    let mut maneuvers = Vec::with_capacity(waypoints.len().saturating_sub(1));
    for i in 0..waypoints.len().saturating_sub(1) {
        let [v0, vf] = match provider {
            FieldRelativeProviderKind::ClohessyWiltshire(_) => {
                cw_rendezvous(waypoints[i], waypoints[i + 1], waypoints_lof, target_orbit)?
            }
            FieldRelativeProviderKind::YamanakaAnkersen(ya) => {
                ya.set_target_orbit(target_orbit.clone());
                ya_rendezvous(waypoints[i], waypoints[i + 1], waypoints_lof, target_orbit)?
            }
        };
        let delta_v = v0 - velocity_before_maneuver;
        maneuvers.push(FieldRelativeManeuver::single_date(waypoints[i].at, delta_v, theory_kind));
        velocity_before_maneuver = vf;
    }
    Ok(maneuvers)
}

/// Converts relative maneuvers into inertial impulse maneuvers, matching
/// `FieldRelativeManeuverComputer.convertToImpulseManeuver`.
///
/// An error if `frame`, of which the number is only handed on, is not `pseudo_inertial`, or if any maneuver does not carry exactly one
/// trigger date, or if transforming to inertial fails.
pub fn convert_to_impulse_maneuver<T: Scalar>(
    maneuvers: &[FieldRelativeManeuver<T>],
    frame: &str,
    pseudo_inertial: bool,
    frame_id: i32,
    target: &FieldOrbit<T>,
    isp: T,
) -> Result<Vec<FieldInertialImpulse<T>>, Error> {
    if !pseudo_inertial {
        return Err(Error::new(Orekit::NonPseudoInertialFrame, [frame.into()]));
    }
    let mut impulses = Vec::with_capacity(maneuvers.len());
    for m in maneuvers {
        if m.trigger_dates.len() != 1 {
            return Err(Error::new(Orekit::MultiDateRelativeManeuverTrigger, [m.trigger_dates.len().into()]));
        }
        let date = m.trigger_dates[0];
        let target_pv = target.place_at(&date)?.place;
        let delta_v = m
            .theory
            .lof()
            .field_transform(&target_pv)?
            .inverse()
            .at_rest()
            .vector(m.delta_v);
        impulses.push(FieldInertialImpulse {
            date,
            delta_v,
            isp,
            v_exhaust: isp * G0_STANDARD_GRAVITY,
            frame_id,
        });
    }
    Ok(impulses)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::math::gradient::Gradient;
    use crate::time::Epoch;

    #[test]
    fn field_forced_maneuvers_and_natural_circumnavigation_derivatives() {
        type G = Gradient<2>;
        const MU: f64 = 3.986004415e14;
        let t0 = Epoch::J2000;
        let target = FieldOrbit::new(
            FieldElements {
                variables: Variables::Keplerian(Anomaly::True),
                values: [G::variable(0, 7.1e6), G::from(0.0), G::from(0.9), G::from(0.2), G::from(0.5), G::from(0.4)],
            },
            t0.into(),
            G::from(MU),
        )
        .unwrap();

        // Circular motion -> forced CW maneuvers -> apply maneuver 0 -> reaches waypoint 1
        let circle = FieldCircularMotion::new(
            t0.into(),
            Triple([G::from(0.0), G::from(100.0), G::from(0.0)]),
            G::variable(1, 200.0),
            G::from(0.3),
            G::from(0.5),
            G::from(3600.0),
            4,
            1,
            G::from(0.1),
            false,
        )
        .unwrap();
        let wps = circle.waypoints().unwrap();
        assert_eq!(wps.len(), 5);
        let init_v = Triple([G::from(0.1), G::from(-0.2), G::from(0.05)]);
        let mut prov = FieldRelativeProviderKind::ClohessyWiltshire(
            FieldClohessyWiltshireProvider::new(target.clone(), FieldPlace::new(wps[0].place.position, init_v).at(wps[0].at)),
        );
        let mut mans = forced_maneuvers(init_v, CW_LOF, &target, &mut prov, &wps, circle.lof()).unwrap();
        assert_eq!(mans.len(), 4);
        mans[0].init(&wps[0].at, &wps[1].at);
        mans[0].reset_state(&mut prov, &target).unwrap();
        let target_at_1 = crate::relative::field::shifted_target(&target, &wps[1].at).unwrap();
        let reached = prov.extract_chaser_pvt(&target_at_1).unwrap();
        assert!((reached.place.position - wps[1].place.position).norm().v < 1e-8);

        // Convert to inertial impulse and check v_exhaust = isp * g0
        let imp = convert_to_impulse_maneuver(&mans, "GCRF", true, 0, &target, G::variable(0, 300.0)).unwrap();
        assert_eq!(imp.len(), 4);
        assert!((imp[0].v_exhaust.v - 300.0 * G0_STANDARD_GRAVITY).abs() < 1e-12);
        assert!((imp[0].v_exhaust.d[0] - G0_STANDARD_GRAVITY).abs() < 1e-12);

        // Natural circumnavigation F374 behavior: inclination = 0 with d/di = 1 drops derivative
        let nat_zero = FieldNaturalCircumnavigation::cw(target.clone(), t0.into(), G::from(500.0), G::variable(1, 0.0)).unwrap();
        let nat_eps = FieldNaturalCircumnavigation::cw(target.clone(), t0.into(), G::from(500.0), G::variable(1, 1e-9)).unwrap();
        let pv_zero = nat_zero.chaser_relative_pv(CW_LOF).unwrap();
        let pv_eps = nat_eps.chaser_relative_pv(CW_LOF).unwrap();
        assert_eq!(pv_zero.place.velocity.0[2].d[1], 0.0);
        assert!((pv_eps.place.velocity.0[2].d[1] - 250.0 * target.mean_motion().v).abs() < 1e-9);
    }
}
