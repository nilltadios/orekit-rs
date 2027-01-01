//! Relative motion of a chaser close to a target with derivatives: Orekit's `FieldClohessyWiltshire*`,
//! `FieldYamanakaAnkersen*`, `FieldAbstractRelativeProvider`, and Hipparchus `FieldQRDecomposition`.
use crate::collision::field::frames::{mat_add, mat_mul, mat_scale, mat_sub, mat_vec, same_frame_place};
use crate::coordinates::{FieldPlace, StampedPlace, Triple};
use crate::errors::{Error, Hipparchus};
use crate::frames::Chain;
use crate::lof::{Axes, Lof};
use crate::math::scalar::Scalar;
use crate::orbits::field::{Element, FieldElements, FieldOrbit};
use crate::orbits::Anomaly;
use crate::propagation::Variables;
use crate::time::{Epoch, FieldEpoch};
use std::array::from_fn;

/// Local orbital frame of Clohessy-Wiltshire relative motion (`LOFType.QSW`).
pub const CW_LOF: Lof = Lof { axes: Axes::Qsw, inertial: false };

/// Local orbital frame of Yamanaka-Ankersen relative motion (`LOFType.LVLH_CCSDS`).
pub const YA_LOF: Lof = Lof { axes: Axes::LvlhCcsds, inertial: false };

/// Householder QR decomposition of a square field matrix, matching Hipparchus `FieldQRDecomposition`
/// and its `FieldSolver.getInverse()` (with default threshold `0.0`).
#[derive(Clone, Debug)]
pub struct FieldQr<T, const N: usize> {
    qrt: [[T; N]; N],
    r_diag: [T; N],
}

impl<T: Scalar, const N: usize> FieldQr<T, N> {
    /// Decomposes `matrix` in transposed Householder form (`FieldQRDecomposition(matrix)`).
    pub fn new(matrix: [[T; N]; N]) -> Self {
        let mut qrt: [[T; N]; N] = from_fn(|col| from_fn(|row| matrix[row][col]));
        let mut r_diag = [T::ZERO; N];
        for minor in 0..N {
            let mut x_norm_sq = T::ZERO;
            for row in minor..N {
                x_norm_sq = x_norm_sq + qrt[minor][row].square();
            }
            let a = if qrt[minor][minor].value() > 0.0 {
                -x_norm_sq.sqrt()
            } else {
                x_norm_sq.sqrt()
            };
            r_diag[minor] = a;
            if !a.is_zero() {
                qrt[minor][minor] = qrt[minor][minor] - a;
                let denom = a * qrt[minor][minor];
                for col in minor + 1..N {
                    let mut alpha = T::ZERO;
                    for row in minor..N {
                        alpha = alpha - qrt[col][row] * qrt[minor][row];
                    }
                    alpha = alpha / denom;
                    for row in minor..N {
                        qrt[col][row] = qrt[col][row] - alpha * qrt[minor][row];
                    }
                }
            }
        }
        Self { qrt, r_diag }
    }

    /// Whether the decomposed matrix is non-singular (`FieldSolver.isNonSingular()` with threshold 0).
    pub fn is_non_singular(&self) -> bool {
        self.r_diag.iter().all(|d| !(d.value().abs() <= 0.0))
    }

    /// Matrix inverse matching `FieldQRDecomposition.getSolver().getInverse()` (for `N <= 36`).
    /// Refused if any diagonal element of `R` is zero (or NaN, matching Hipparchus? Note Hipparchus checks `abs(d.getReal()) <= 0.0`).
    pub fn inverse(&self) -> Result<[[T; N]; N], Error> {
        for d in &self.r_diag {
            if d.value().abs() <= 0.0 {
                return Err(Hipparchus::SingularMatrix.into());
            }
        }
        let mut y: [[T; N]; N] = from_fn(|r| from_fn(|c| if r == c { T::ONE } else { T::ZERO }));
        // Apply Householder transforms to solve Q * y = I
        for minor in 0..N {
            let factor = (self.r_diag[minor] * self.qrt[minor][minor]).inverse();
            let mut alpha = [T::ZERO; N];
            for row in minor..N {
                let d = self.qrt[minor][row];
                for k in 0..N {
                    alpha[k] = alpha[k] + d * y[row][k];
                }
            }
            for k in 0..N {
                alpha[k] = alpha[k] * factor;
            }
            for row in minor..N {
                let d = self.qrt[minor][row];
                for k in 0..N {
                    y[row][k] = y[row][k] + alpha[k] * d;
                }
            }
        }
        // Solve upper-triangular system R * x = y
        for j in (0..N).rev() {
            let factor = self.r_diag[j].inverse();
            for k in 0..N {
                y[j][k] = y[j][k] * factor;
            }
            for i in 0..j {
                let r_ij = self.qrt[j][i];
                for k in 0..N {
                    y[i][k] = y[i][k] - y[j][k] * r_ij;
                }
            }
        }
        Ok(y)
    }
}

/// Shifts a target orbit to `date`, matching `FieldOrbit.getPVCoordinates(date, frame)` and
/// `FieldYamanakaAnkersenRendezVous.shiftedTarget`.
pub(crate) fn shifted_target<T: Scalar>(target: &FieldOrbit<T>, date: &FieldEpoch<T>) -> Result<FieldOrbit<T>, Error> {
    let time_offset = date.date.since_exact(target.at.date);
    let field_shift = date.since(&target.at) - time_offset.to_f64();
    target.shifted_exact(time_offset)?.shifted_by(field_shift)
}

fn col3<T: Copy>(v: Triple<T>) -> [[T; 1]; 3] {
    [[v.0[0]], [v.0[1]], [v.0[2]]]
}

fn uncol3<T: Copy>(c: [[T; 1]; 3]) -> Triple<T> {
    Triple([c[0][0], c[1][0], c[2][0]])
}

/// The 4 3x3 sub-matrices of the Clohessy-Wiltshire state transition matrix with derivatives,
/// matching Orekit's `FieldClohessyWiltshireEquations` and `FieldClohessyWiltshireMatrices`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FieldClohessyWiltshireMatrices<T> {
    pub time_since_epoch: T,
    pub phi_rr: [[T; 3]; 3],
    pub phi_rv: [[T; 3]; 3],
    pub phi_vr: [[T; 3]; 3],
    pub phi_vv: [[T; 3]; 3],
}

impl<T: Scalar> FieldClohessyWiltshireMatrices<T> {
    /// Computes the 4 sub-matrices at `time_since_epoch` for a circular target with `mean_motion`,
    /// matching `FieldClohessyWiltshireEquations.computeMatrices`.
    pub fn compute(time_since_epoch: T, mean_motion: T) -> Self {
        let nt = mean_motion * time_since_epoch;
        let (sin_nt, cos_nt) = nt.sin_cos();

        let phi_rr = [
            [cos_nt * -3.0 + 4.0, T::ZERO, T::ZERO],
            [(sin_nt - nt) * 6.0, T::ONE, T::ZERO],
            [T::ZERO, T::ZERO, cos_nt],
        ];
        let phi_rv = [
            [sin_nt / mean_motion, (T::ONE - cos_nt) * 2.0 / mean_motion, T::ZERO],
            [(cos_nt - 1.0) * 2.0 / mean_motion, (sin_nt * 4.0 - nt * 3.0) / mean_motion, T::ZERO],
            [T::ZERO, T::ZERO, sin_nt / mean_motion],
        ];
        let phi_vr = [
            [mean_motion * sin_nt * 3.0, T::ZERO, T::ZERO],
            [mean_motion * (cos_nt - 1.0) * 6.0, T::ZERO, T::ZERO],
            [T::ZERO, T::ZERO, -(sin_nt * mean_motion)],
        ];
        let phi_vv = [
            [cos_nt, sin_nt * 2.0, T::ZERO],
            [sin_nt * -2.0, cos_nt * 4.0 - 3.0, T::ZERO],
            [T::ZERO, T::ZERO, cos_nt],
        ];
        Self { time_since_epoch, phi_rr, phi_rv, phi_vr, phi_vv }
    }

    /// `FieldClohessyWiltshireMatrices.transform(FieldPVCoordinates)`.
    pub fn transform_place(&self, pv: FieldPlace<T>) -> FieldPlace<T> {
        let pos0 = col3(pv.position);
        let vel0 = col3(pv.velocity);
        let pos1 = uncol3(mat_add(&mat_mul(&self.phi_rr, &pos0), &mat_mul(&self.phi_rv, &vel0)));
        let vel1 = uncol3(mat_add(&mat_mul(&self.phi_vr, &pos0), &mat_mul(&self.phi_vv, &vel0)));
        FieldPlace::new(pos1, vel1)
    }

    /// `FieldClohessyWiltshireMatrices.transform(TimeStampedFieldPVCoordinates)`.
    pub fn transform_stamped(&self, pvt: StampedPlace<T>) -> StampedPlace<T> {
        StampedPlace {
            at: pvt.at.shifted_by(self.time_since_epoch),
            place: self.transform_place(FieldPlace::new(pvt.place.position, pvt.place.velocity)),
        }
    }
}

/// Relative motion provider using Clohessy-Wiltshire equations with derivatives,
/// matching Orekit's `FieldClohessyWiltshireProvider`.
#[derive(Clone, Debug)]
pub struct FieldClohessyWiltshireProvider<T> {
    target_orbit: FieldOrbit<T>,
    initial_chaser_lof: StampedPlace<T>,
    mean_motion: T,
}

impl<T: Scalar> FieldClohessyWiltshireProvider<T> {
    /// Builds a provider with an all-zero chaser PVT dated J2000, matching `FieldClohessyWiltshireProvider(targetOrbit)`.
    pub fn from_target(target_orbit: FieldOrbit<T>) -> Self {
        let mean_motion = target_orbit.mean_motion();
        Self {
            target_orbit,
            initial_chaser_lof: StampedPlace { at: FieldEpoch::from(Epoch::J2000), place: FieldPlace::ZERO },
            mean_motion,
        }
    }

    /// Builds a provider from a target orbit and an initial chaser PVT already in the target's QSW LOF.
    pub fn new(target_orbit: FieldOrbit<T>, initial_chaser_lof: StampedPlace<T>) -> Self {
        let mean_motion = target_orbit.mean_motion();
        Self { target_orbit, initial_chaser_lof, mean_motion }
    }

    /// Builds a provider from a target orbit and an initial chaser PVT in the target's inertial frame.
    pub fn from_inertial(target_orbit: FieldOrbit<T>, initial_chaser_inertial: StampedPlace<T>) -> Result<Self, Error> {
        let chaser_date = initial_chaser_inertial.at;
        let pv_inertial = same_frame_place(initial_chaser_inertial.place, chaser_date.has_zero_field());
        let target_pv = target_orbit.place_at(&chaser_date)?.place;
        let initial_chaser_lof = CW_LOF.field_transform(&target_pv)?.apply(pv_inertial).at(chaser_date);
        Ok(Self::new(target_orbit, initial_chaser_lof))
    }

    pub fn lof(&self) -> Lof { CW_LOF }
    pub fn target_orbit(&self) -> &FieldOrbit<T> { &self.target_orbit }
    pub fn initial_chaser_lof(&self) -> StampedPlace<T> { self.initial_chaser_lof }

    pub fn set_initial_chaser_lof(&mut self, initial_chaser_lof: StampedPlace<T>) {
        self.initial_chaser_lof = initial_chaser_lof;
    }

    pub fn set_target_orbit(&mut self, target_orbit: FieldOrbit<T>) {
        self.mean_motion = target_orbit.mean_motion();
        self.target_orbit = target_orbit;
    }

    /// Chaser PVT in the target's QSW LOF at the date of `target_state`, matching `extractChaserPVT(targetState)`.
    pub fn extract_chaser_pvt(&self, target_state: &FieldOrbit<T>) -> StampedPlace<T> {
        let dt = target_state.at.since(&self.initial_chaser_lof.at);
        FieldClohessyWiltshireMatrices::compute(dt, self.mean_motion).transform_stamped(self.initial_chaser_lof)
    }

    /// Chaser PVT in the target's inertial frame, matching `extractChaserPVT(targetState, targetState.getFrame())`.
    pub fn extract_chaser_pvt_inertial(&self, target_state: &FieldOrbit<T>) -> Result<StampedPlace<T>, Error> {
        let chaser_lof = self.extract_chaser_pvt(target_state);
        let lof_to_inertial = CW_LOF.field_transform(&target_state.place()?)?.inverse();
        let pv_inertial = lof_to_inertial.apply(chaser_lof.place);
        Ok(same_frame_place(pv_inertial, target_state.at.has_zero_field()).at(chaser_lof.at))
    }
}

/// Two-impulse Clohessy-Wiltshire rendezvous solver with derivatives,
/// matching Orekit's `FieldClohessyWiltshireRendezVous.computeRendezVous`.
///
/// Returns `[initial_velocity, terminal_velocity]` in the target's QSW LOF, or an error if `phi_rv` is singular
/// or a frame transform / orbit shift fails.
pub fn cw_rendezvous<T: Scalar>(
    initial: StampedPlace<T>,
    final_: StampedPlace<T>,
    waypoints_lof: Lof,
    target_orbit: &FieldOrbit<T>,
) -> Result<[Triple<T>; 2], Error> {
    let to_qsw = |pvt: StampedPlace<T>| -> Result<StampedPlace<T>, Error> {
        if waypoints_lof == CW_LOF {
            return Ok(pvt);
        }
        let target_pv = target_orbit.place_at(&pvt.at)?.place;
        Ok(waypoints_lof.field_place_in(CW_LOF, &target_pv, pvt.place)?.at(pvt.at))
    };
    let init_lof = to_qsw(initial)?;
    let final_lof = to_qsw(final_)?;

    let mean_motion = target_orbit.mean_motion();
    let dt = final_lof.at.since(&init_lof.at);
    let cw = FieldClohessyWiltshireMatrices::compute(dt, mean_motion);
    let phi_rv_inv = FieldQr::new(cw.phi_rv).inverse()?;

    let p0 = col3(init_lof.place.position);
    let pf = col3(final_lof.place.position);
    let sub = mat_sub(&pf, &mat_mul(&cw.phi_rr, &p0));
    let v0_col = mat_mul(&phi_rv_inv, &sub);
    let v1_col = mat_add(&mat_mul(&cw.phi_vr, &p0), &mat_mul(&cw.phi_vv, &v0_col));
    Ok([uncol3(v0_col), uncol3(v1_col)])
}

/// In-plane (4x4) and out-of-plane (2x2) Yamanaka-Ankersen state transition matrices in tilde coordinates,
/// matching Orekit's `FieldYamanakaAnkersenEquations` and `FieldYamanakaAnkersenMatrices`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FieldYamanakaAnkersenMatrices<T> {
    pub time_since_epoch: T,
    pub target_true_anomaly: T,
    pub in_plane: [[T; 4]; 4],
    pub out_plane: [[T; 2]; 2],
}

impl<T: Scalar> FieldYamanakaAnkersenMatrices<T> {
    /// Computes the Yamanaka-Ankersen state transition matrices, matching
    /// `FieldYamanakaAnkersenEquations.computeMatrices`.
    pub fn compute(
        time_since_epoch: T,
        target_a: T,
        target_e: T,
        target_initial_theta: T,
        target_theta: T,
        mu: T,
    ) -> Self {
        let rho_fn = |theta: T| target_e * Scalar::cos(theta) + 1.0;
        let c_fn = |theta: T| rho_fn(theta) * Scalar::cos(theta);
        let s_fn = |theta: T| rho_fn(theta) * Scalar::sin(theta);
        let cp_fn = |theta: T| (Scalar::sin(theta) + target_e * Scalar::sin(theta * 2.0)) * -1.0;
        let sp_fn = |theta: T| Scalar::cos(theta) + target_e * Scalar::cos(theta * 2.0);

        let e2 = target_e.powi(2);
        let p = target_a * (T::ONE - e2);
        let k2 = (mu / p.powi(3)).sqrt();
        let j = k2 * time_since_epoch;

        let rho = rho_fn(target_theta);
        let c = c_fn(target_theta);
        let s = s_fn(target_theta);
        let cp = cp_fn(target_theta);
        let sp = sp_fn(target_theta);

        let rho0 = rho_fn(target_initial_theta);
        let c0 = c_fn(target_initial_theta);
        let s0 = s_fn(target_initial_theta);

        let delta = target_theta - target_initial_theta;
        let rho_delta = rho_fn(delta);
        let c_delta = c_fn(delta);
        let s_delta = s_fn(delta);

        let phi_theta = [
            [T::ZERO + 1.0, c * -1.0 + (c * -1.0) / rho, s + s / rho, rho.powi(2) * j * 3.0],
            [T::ZERO, s, c, target_e * s * j * -3.0 + 2.0],
            [T::ZERO, s * 2.0, c * 2.0 - target_e, (target_e * s * j * -2.0 + 1.0) * 3.0],
            [T::ZERO, sp, cp, (target_e * -3.0) * (sp * j + s / rho.powi(2))],
        ];

        let phi_inv_theta0 = [
            [
                e2 * -1.0 + 1.0,
                target_e * s0 * 3.0 / rho0 + target_e * s0 * 3.0 / rho0.powi(2),
                target_e * s0 * -1.0 + target_e * s0 * -1.0 / rho0,
                target_e * c0 * -1.0 + 2.0,
            ],
            [
                T::ZERO,
                s0 * -3.0 / rho0 + s0 * -3.0 * (target_e / rho0).powi(2),
                s0 + s0 / rho0,
                c0 - target_e * 2.0,
            ],
            [
                T::ZERO,
                (c0 / rho0 + target_e) * -3.0,
                c0 + c0 / rho0 + target_e,
                s0 * -1.0,
            ],
            [
                T::ZERO,
                rho0 * 3.0 + e2 + -1.0,
                rho0.powi(2) * -1.0,
                target_e * s0,
            ],
        ];

        let scale = (T::ZERO + 1.0) / (e2 * -1.0 + 1.0);
        let in_plane = mat_scale(&mat_mul(&phi_theta, &phi_inv_theta0), scale);

        let out_plane = [
            [c_delta / rho_delta, s_delta / rho_delta],
            [(s_delta / rho_delta) * -1.0, c_delta / rho_delta],
        ];

        Self { time_since_epoch, target_true_anomaly: target_theta, in_plane, out_plane }
    }

    /// `FieldYamanakaAnkersenMatrices.transform(FieldPVCoordinates, ...)`.
    pub fn transform_place(
        &self,
        pv: FieldPlace<T>,
        initial_true_anomaly: T,
        true_anomaly: T,
        eccentricity: T,
        sma: T,
        mu: T,
    ) -> FieldPlace<T> {
        let p = sma * (T::ONE - eccentricity.powi(2));
        let k2 = (mu / p.powi(3)).sqrt();

        let (sin_nu0, cos_nu0) = initial_true_anomaly.sin_cos();
        let rho0 = eccentricity * cos_nu0 + 1.0;
        let (sin_nu, cos_nu) = true_anomaly.sin_cos();
        let rho = eccentricity * cos_nu + 1.0;

        let pos_tilde0 = pv.position.0.map(|x| x * rho0);
        let f_pos = eccentricity * -1.0 * sin_nu0;
        let f_vel = T::ONE / (k2 * rho0);
        let vel_tilde0: [T; 3] = from_fn(|i| pv.position.0[i] * f_pos + pv.velocity.0[i] * f_vel);

        let xz_coord = mat_vec(&self.in_plane, [pos_tilde0[0], pos_tilde0[2], vel_tilde0[0], vel_tilde0[2]]);
        let y_coord = mat_vec(&self.out_plane, [pos_tilde0[1], vel_tilde0[1]]);

        let pos_tilde = [xz_coord[0], y_coord[0], xz_coord[1]];
        let vel_tilde = [xz_coord[2], y_coord[1], xz_coord[3]];

        let pos1 = pos_tilde.map(|x| x / rho);
        let k2_e_sin = k2 * eccentricity * sin_nu;
        let k2_rho = k2 * rho;
        let vel1: [T; 3] = from_fn(|i| pos_tilde[i] * k2_e_sin + vel_tilde[i] * k2_rho);
        FieldPlace::new(Triple(pos1), Triple(vel1))
    }

    /// `FieldYamanakaAnkersenMatrices.transform(TimeStampedFieldPVCoordinates, ...)`.
    pub fn transform_stamped(
        &self,
        pvt: StampedPlace<T>,
        initial_true_anomaly: T,
        true_anomaly: T,
        eccentricity: T,
        sma: T,
        mu: T,
    ) -> StampedPlace<T> {
        StampedPlace {
            at: pvt.at.shifted_by(self.time_since_epoch),
            place: self.transform_place(
                FieldPlace::new(pvt.place.position, pvt.place.velocity),
                initial_true_anomaly,
                true_anomaly,
                eccentricity,
                sma,
                mu,
            ),
        }
    }
}

/// Relative motion provider using Yamanaka-Ankersen equations with derivatives,
/// matching Orekit's `FieldYamanakaAnkersenProvider`.
#[derive(Clone, Debug)]
pub struct FieldYamanakaAnkersenProvider<T> {
    target_orbit: FieldOrbit<T>,
    initial_chaser_lof: StampedPlace<T>,
}

impl<T: Scalar> FieldYamanakaAnkersenProvider<T> {
    /// Builds a provider with an all-zero chaser PVT dated J2000, matching `FieldYamanakaAnkersenProvider(targetOrbit)`.
    pub fn from_target(target_orbit: FieldOrbit<T>) -> Self {
        Self {
            target_orbit,
            initial_chaser_lof: StampedPlace { at: FieldEpoch::from(Epoch::J2000), place: FieldPlace::ZERO },
        }
    }

    /// Builds a provider from a target orbit and an initial chaser PVT already in the target's LVLH_CCSDS LOF.
    pub fn new(target_orbit: FieldOrbit<T>, initial_chaser_lof: StampedPlace<T>) -> Self {
        Self { target_orbit, initial_chaser_lof }
    }

    /// Builds a provider from a target orbit and an initial chaser PVT in the target's inertial frame.
    pub fn from_inertial(target_orbit: FieldOrbit<T>, initial_chaser_inertial: StampedPlace<T>) -> Result<Self, Error> {
        let chaser_date = initial_chaser_inertial.at;
        let pv_inertial = same_frame_place(initial_chaser_inertial.place, chaser_date.has_zero_field());
        let target_pv = target_orbit.place_at(&chaser_date)?.place;
        let initial_chaser_lof = YA_LOF.field_transform(&target_pv)?.apply(pv_inertial).at(chaser_date);
        Ok(Self::new(target_orbit, initial_chaser_lof))
    }

    pub fn lof(&self) -> Lof { YA_LOF }
    pub fn target_orbit(&self) -> &FieldOrbit<T> { &self.target_orbit }
    pub fn initial_chaser_lof(&self) -> StampedPlace<T> { self.initial_chaser_lof }

    pub fn set_initial_chaser_lof(&mut self, initial_chaser_lof: StampedPlace<T>) {
        self.initial_chaser_lof = initial_chaser_lof;
    }

    pub fn set_target_orbit(&mut self, target_orbit: FieldOrbit<T>) {
        self.target_orbit = target_orbit;
    }

    /// Replaces the provider's target orbit with the same Keplerian orbit at `true_anomaly`,
    /// matching `FieldYamanakaAnkersenProvider.setTargetTrueAnomaly`.
    pub fn set_target_true_anomaly(&mut self, true_anomaly: T) -> Result<(), Error> {
        let orb = self.target_orbit.convert(Variables::Keplerian(Anomaly::True))?;
        let [a, e, i, pa, raan, _] = orb.values;
        self.target_orbit = FieldOrbit::new(
            FieldElements { variables: Variables::Keplerian(Anomaly::True), values: [a, e, i, pa, raan, true_anomaly] },
            orb.at,
            orb.mu,
        )?;
        Ok(())
    }

    /// Chaser PVT in the target's LVLH_CCSDS LOF at the date of `target_state`,
    /// matching `FieldYamanakaAnkersenProvider.extractChaserPVT(targetState)`.
    pub fn extract_chaser_pvt(&self, target_state: &FieldOrbit<T>) -> Result<StampedPlace<T>, Error> {
        let dt = target_state.at.since(&self.initial_chaser_lof.at);
        let a = target_state.get(Element::SemiMajorAxis)?;
        let e = target_state.get(Element::Eccentricity)?;
        let initial_nu = self.target_orbit.convert(Variables::Keplerian(Anomaly::True))?.angle(Anomaly::True)?;
        let nu = target_state.convert(Variables::Keplerian(Anomaly::True))?.angle(Anomaly::True)?;
        let mu = target_state.mu;
        let ya = FieldYamanakaAnkersenMatrices::compute(dt, a, e, initial_nu, nu, mu);
        Ok(ya.transform_stamped(self.initial_chaser_lof, initial_nu, nu, e, a, mu))
    }

    /// Chaser PVT in the target's inertial frame, matching `extractChaserPVT(targetState, targetState.getFrame())`.
    pub fn extract_chaser_pvt_inertial(&self, target_state: &FieldOrbit<T>) -> Result<StampedPlace<T>, Error> {
        let chaser_lof = self.extract_chaser_pvt(target_state)?;
        let lof_to_inertial = YA_LOF.field_transform(&target_state.place()?)?.inverse();
        let pv_inertial = lof_to_inertial.apply(chaser_lof.place);
        Ok(same_frame_place(pv_inertial, target_state.at.has_zero_field()).at(chaser_lof.at))
    }
}

/// Two-impulse Yamanaka-Ankersen rendezvous solver with derivatives,
/// matching Orekit's `FieldYamanakaAnkersenRendezVous.computeRendezVous`.
///
/// Returns `[initial_velocity, terminal_velocity]` in the target's LVLH_CCSDS LOF, or an error if the
/// out-of-plane or in-plane system is singular or a shift/conversion fails.
pub fn ya_rendezvous<T: Scalar>(
    initial: StampedPlace<T>,
    final_: StampedPlace<T>,
    waypoints_lof: Lof,
    target_orbit: &FieldOrbit<T>,
) -> Result<[Triple<T>; 2], Error> {
    let initial_target = shifted_target(target_orbit, &initial.at)?;
    let final_target = shifted_target(target_orbit, &final_.at)?;

    let to_lvlh = |pvt: StampedPlace<T>, shifted: &FieldOrbit<T>| -> Result<StampedPlace<T>, Error> {
        if waypoints_lof == YA_LOF {
            return Ok(pvt);
        }
        Ok(waypoints_lof.field_place_in(YA_LOF, &shifted.place()?, pvt.place)?.at(pvt.at))
    };
    let init_lof = to_lvlh(initial, &initial_target)?;
    let final_lof = to_lvlh(final_, &final_target)?;

    let dt = final_lof.at.since(&init_lof.at);

    let initial_kep = initial_target.convert(Variables::Keplerian(Anomaly::True))?;
    let initial_nu = initial_kep.angle(Anomaly::True)?;
    let final_kep = final_target.convert(Variables::Keplerian(Anomaly::True))?;
    let final_nu = final_kep.angle(Anomaly::True)?;

    let a = final_kep.values[0];
    let e = final_kep.values[1];
    let mu = final_kep.mu;

    let ya = FieldYamanakaAnkersenMatrices::compute(dt, a, e, initial_nu, final_nu, mu);

    let p = a * (T::ONE - e.powi(2));
    let k2 = (mu / p.powi(3)).sqrt();

    let (sin_nu, cos_nu) = final_nu.sin_cos();
    let (sin_nu0, cos_nu0) = initial_nu.sin_cos();

    let rho = e * cos_nu + 1.0;
    let rho0 = e * cos_nu0 + 1.0;
    let k2_rho = k2 * rho;
    let k2_rho0 = k2 * rho0;
    let k2_e_sin_nu = k2 * e * sin_nu;
    let e_sin_nu0 = e * sin_nu0;

    let inv_k2_rho0 = T::ONE / k2_rho0;
    let inv_rho = T::ONE / rho;
    let neg_e_sin_nu0 = e_sin_nu0 * -1.0;

    let out_tr = [
        [rho0, T::ZERO],
        [neg_e_sin_nu0, inv_k2_rho0],
    ];
    let out_inv = [
        [inv_rho, T::ZERO],
        [k2_e_sin_nu, k2_rho],
    ];
    let in_tr = [
        [rho0, T::ZERO, T::ZERO, T::ZERO],
        [T::ZERO, rho0, T::ZERO, T::ZERO],
        [neg_e_sin_nu0, T::ZERO, inv_k2_rho0, T::ZERO],
        [T::ZERO, neg_e_sin_nu0, T::ZERO, inv_k2_rho0],
    ];
    let in_inv = [
        [inv_rho, T::ZERO, T::ZERO, T::ZERO],
        [T::ZERO, inv_rho, T::ZERO, T::ZERO],
        [k2_e_sin_nu, T::ZERO, k2_rho, T::ZERO],
        [T::ZERO, k2_e_sin_nu, T::ZERO, k2_rho],
    ];

    let [x0, y0, z0] = init_lof.place.position.0;
    let [xf, yf, zf] = final_lof.place.position.0;

    let delta_nu = final_nu - initial_nu;
    let sin_delta_nu = Scalar::sin(delta_nu);
    let vy0 = k2_rho0 * (rho * yf - (Scalar::cos(delta_nu) + e * cos_nu) * y0) / sin_delta_nu;

    let vyf = mat_vec(&mat_mul(&mat_mul(&out_inv, &ya.out_plane), &out_tr), [y0, vy0])[1];

    let transfer = mat_mul(&in_inv, &mat_mul(&ya.in_plane, &in_tr));
    let [d11, d12, d13, d14] = transfer[0];
    let [d21, d22, d23, d24] = transfer[1];
    let det = d23 * d14 - d24 * d13;

    if sin_delta_nu.value() == 0.0 || det.value() == 0.0 {
        return Err(Hipparchus::SingularMatrix.into());
    }

    let vx0 = (d14 * zf + (((d24 * d11 - d21 * d14) * x0 + (d24 * d12 - d22 * d14) * z0) - d24 * xf)) / det;
    let vz0 = ((d23 * xf - d13 * zf) + (d13 * d21 - d11 * d23) * x0 + (d13 * d22 - d12 * d23) * z0) / det;

    let xz_f = mat_vec(&transfer, [x0, z0, vx0, vz0]);
    Ok([Triple([vx0, vy0, vz0]), Triple([xz_f[2], vyf, xz_f[3]])])
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::math::gradient::Gradient;
    use crate::math::Vector3;

    #[test]
    fn field_cw_and_ya_roundtrip_and_derivatives() {
        type G = Gradient<2>;
        const MU: f64 = 3.986004415e14;
        let t0 = Epoch::J2000;
        // Circular target for CW
        let circ_orbit = |a: f64| {
            FieldOrbit::new(
                FieldElements { variables: Variables::Keplerian(Anomaly::True), values: [a, 0.0, 0.8, 0.3, 0.5, 0.2] },
                t0.into(),
                MU,
            ).unwrap()
        };
        let a0 = 7.0e6;
        let dt0 = 900.0;
        let target_g = FieldOrbit::new(
            FieldElements {
                variables: Variables::Keplerian(Anomaly::True),
                values: [G::variable(0, a0), G::from(0.0), G::from(0.8), G::from(0.3), G::from(0.5), G::from(0.2)],
            },
            t0.into(),
            G::from(MU),
        ).unwrap();
        let p0 = StampedPlace { at: t0.into(), place: FieldPlace::fixed([Vector3::new(100.0, -500.0, 40.0), Vector3::ZERO, Vector3::ZERO]) };
        let pf = StampedPlace {
            at: FieldEpoch::from(t0).shifted_by(G::variable(1, dt0)),
            place: FieldPlace::fixed([Vector3::new(10.0, -20.0, 5.0), Vector3::ZERO, Vector3::ZERO]),
        };
        let [v0, vf] = cw_rendezvous(p0, pf, CW_LOF, &target_g).unwrap();
        // Propagating from (p0, v0) over dt0 must arrive at (pf, vf)
        let prov = FieldClohessyWiltshireProvider::new(target_g.clone(), FieldPlace::new(p0.place.position, v0).at(p0.at));
        let arrived = prov.extract_chaser_pvt(&shifted_target(&target_g, &pf.at).unwrap());
        assert!((arrived.place.position - pf.place.position).norm().v < 1e-9);
        assert!((arrived.place.velocity - vf).norm().v < 1e-11);
        // Check derivative of v0.x w.r.t. semi-major axis and transfer duration against finite differences
        let h_a = 1.0;
        let h_t = 1e-3;
        let plain_cw = |a: f64, dt: f64| {
            let o = circ_orbit(a);
            let s0 = StampedPlace { at: t0.into(), place: FieldPlace::fixed([Vector3::new(100.0, -500.0, 40.0), Vector3::ZERO, Vector3::ZERO]) };
            let sf = StampedPlace { at: FieldEpoch::from(t0).shifted_by(dt), place: FieldPlace::fixed([Vector3::new(10.0, -20.0, 5.0), Vector3::ZERO, Vector3::ZERO]) };
            cw_rendezvous(s0, sf, CW_LOF, &o).unwrap()[0].0[0]
        };
        let dv_da = (plain_cw(a0 + h_a, dt0) - plain_cw(a0 - h_a, dt0)) / (2.0 * h_a);
        let dv_dt = (plain_cw(a0, dt0 + h_t) - plain_cw(a0, dt0 - h_t)) / (2.0 * h_t);
        assert!((v0.0[0].d[0] - dv_da).abs() < 1e-11, "{} vs {}", v0.0[0].d[0], dv_da);
        assert!((v0.0[0].d[1] - dv_dt).abs() < 1e-9, "{} vs {}", v0.0[0].d[1], dv_dt);

        // Eccentric target for YA
        let target_ya = FieldOrbit::new(
            FieldElements {
                variables: Variables::Keplerian(Anomaly::True),
                values: [G::from(1.2e7), G::variable(0, 0.35), G::from(0.9), G::from(0.4), G::from(1.1), G::from(0.6)],
            },
            t0.into(),
            G::from(MU),
        ).unwrap();
        let [yv0, yvf] = ya_rendezvous(p0, pf, YA_LOF, &target_ya).unwrap();
        let ya_prov = FieldYamanakaAnkersenProvider::new(target_ya.clone(), FieldPlace::new(p0.place.position, yv0).at(p0.at));
        let ya_arr = ya_prov.extract_chaser_pvt(&shifted_target(&target_ya, &pf.at).unwrap()).unwrap();
        assert!((ya_arr.place.position - pf.place.position).norm().v < 1e-7);
        assert!((ya_arr.place.velocity - yvf).norm().v < 1e-9);
    }
}
