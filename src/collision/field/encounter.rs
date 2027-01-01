//! 2D short-term encounter definition, encounter frames, and state covariance with derivatives:
//! Orekit's `FieldShortTermEncounter2DDefinition`, `DefaultEncounterLOF`, `ValsecchiEncounterFrame`,
//! `EncounterLOF`, `FieldStateCovariance` (type and frame conversions), and CDM probability with derivatives.
use super::{FieldEncounter, FieldIntegrator, FieldProbability};
use crate::ccsds::Cdm;
use crate::collision::{Conjunction, Method, Passage, Plane, Turn, TNW};
use crate::covariance::{convert_at, Place, Representation};
use crate::errors::{Error, Hipparchus, Orekit};
use crate::frames::{Earth, Spin, Transform};
use super::frames::{mat_add, mat_mul, mat_mul_t, mat_t_mul, same_frame_only_pv, same_frame_position, still};
use crate::frames::{Chain, FieldTransform};
use crate::lof::{Axes, Lof};
use crate::math::field_lu::FieldLu;
use crate::math::field_rotation::FieldRotation;
use crate::math::field_vector::Triple;
use crate::math::gradient::Real;
use crate::math::matrix::{transform_covariance as plain_transform_covariance, Matrix6};
use crate::math::scalar::Scalar;
use crate::math::{Rotation, Vector3};
use crate::orbits::field::FieldOrbit;
use crate::orbits::{Anomaly, Orbit};
use crate::propagation::Variables;
use crate::time::{Epoch, FieldEpoch};
use std::array::from_fn;
use std::f64::consts::FRAC_PI_2;
use crate::coordinates::FieldPlace;

/// Default threshold below which covariance cross-terms are considered zero (m^2), matching
/// `FieldShortTermEncounter2DDefinition.DEFAULT_ZERO_THRESHOLD`.
pub const DEFAULT_ZERO_THRESHOLD: f64 = 1e-15;

/// Default tolerance on reference and other TCA difference (s), matching
/// `AbstractShortTermEncounter2DPOCMethod.DEFAULT_TCA_DIFFERENCE_TOLERANCE`.
pub const DEFAULT_TCA_TOLERANCE: f64 = 1e-6;

/// Transforms a 6x6 covariance matrix `C` by a 6x6 Jacobian `J`: `J * (C * J^T)`,
/// matching Hipparchus `j.multiply(c.multiplyTransposed(j))`.
pub fn transform_covariance<T: Scalar>(j: &[[T; 6]; 6], cov: &[[T; 6]; 6]) -> [[T; 6]; 6] {
    mat_mul(j, &mat_mul_t(cov, j))
}

/// Encounter local orbital frame with derivatives: Orekit's `DefaultEncounterLOF` and `ValsecchiEncounterFrame`.
///
/// Always treated as quasi-inertial (`EncounterLOF.isQuasiInertial() == true`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FieldEncounterLof<T> {
    pub plane: Plane,
    /// Position and velocity of the other (non-origin) object in the common inertial frame.
    pub other: FieldPlace<T>,
}

impl<T: Scalar> FieldEncounterLof<T> {
    pub fn new(plane: Plane, other: FieldPlace<T>) -> Self { Self { plane, other } }

    /// Axis normal to the collision plane (`PLUS_K` for `Default`, `PLUS_J` for `Valsecchi`).
    pub fn axis_normal(&self) -> Triple<T> {
        match self.plane {
            Plane::Default => Triple::fixed(Vector3::PLUS_K),
            Plane::Valsecchi => Triple::fixed(Vector3::PLUS_J),
        }
    }

    /// 2x3 projection matrix from the encounter frame onto the collision plane.
    pub fn projection_matrix(&self) -> [[T; 3]; 2] {
        match self.plane {
            Plane::Default => [[T::ONE, T::ZERO, T::ZERO], [T::ZERO, T::ONE, T::ZERO]],
            Plane::Valsecchi => [[T::ONE, T::ZERO, T::ZERO], [T::ZERO, T::ZERO, T::ONE]],
        }
    }

    /// Rotation from the inertial frame to this encounter frame, matching
    /// `DefaultEncounterLOF.rotationFromInertial` and `ValsecchiEncounterFrame.rotationFromInertial`.
    pub fn rotation_from_inertial(&self, origin: FieldPlace<T>) -> Result<FieldRotation<T>, Error> {
        match self.plane {
            Plane::Default => {
                let z_axis = (self.other.velocity - origin.velocity).unit()?;
                let y_axis = z_axis.cross(self.other.position - origin.position);
                Ok(FieldRotation::aligning([y_axis, z_axis], [Triple::fixed(Vector3::PLUS_J), Triple::fixed(Vector3::PLUS_K)])?)
            }
            Plane::Valsecchi => {
                let x_axis = origin.velocity.cross(self.other.velocity).unit()?;
                let y_axis = (self.other.velocity - origin.velocity).unit()?;
                Ok(FieldRotation::aligning([x_axis, y_axis], [Triple::fixed(Vector3::PLUS_I), Triple::fixed(Vector3::PLUS_J)])?)
            }
        }
    }

    /// Transform from the inertial frame to this encounter frame (quasi-inertial).
    pub fn transform_from_inertial(&self, origin: FieldPlace<T>) -> Result<FieldTransform<T>, Error> {
        Ok(still(-origin.position, self.rotation_from_inertial(origin)?))
    }

    /// Transform from this encounter frame to the inertial frame.
    pub fn transform_to_inertial(&self, origin: FieldPlace<T>) -> Result<FieldTransform<T>, Error> {
        self.transform_from_inertial(origin).map(|t| t.inverse())
    }

    /// Transform from a standard local orbital frame `from` to this encounter frame,
    /// matching `LOF.transformFromLOFInToLOFOut(from, encounterFrame, date, origin)`.
    pub fn transform_from_lof(&self, from: Lof, origin: FieldPlace<T>) -> Result<FieldTransform<T>, Error> {
        let to_inertial = from.field_transform(&origin).map(|t| t.inverse())?;
        let inertial_to_self = self.transform_from_inertial(origin)?;
        Ok(to_inertial.then(&inertial_to_self))
    }

    /// Transform from this encounter frame to a standard local orbital frame `to`.
    pub fn transform_to_lof(&self, to: Lof, origin: FieldPlace<T>) -> Result<FieldTransform<T>, Error> {
        let to_inertial = self.transform_to_inertial(origin)?;
        let inertial_to_target = to.field_transform(&origin)?;
        Ok(to_inertial.then(&inertial_to_target))
    }

    /// The change from the inertial frame to this one at `origin`, without derivatives.
    fn plain_transform(&self, origin: &Orbit) -> Result<Transform, Error> {
        encounter_transform(self.plane, [self.other.position.plain(), self.other.velocity.plain()], [origin.position, origin.velocity])
    }

    /// Projects a 3x3 matrix expressed in this encounter frame onto the 2D collision plane: `P * (M * P^T)`.
    pub fn project_matrix(&self, matrix: &[[T; 3]; 3]) -> [[T; 2]; 2] {
        let p = self.projection_matrix();
        mat_mul(&p, &mat_mul_t(matrix, &p))
    }

    /// Projects a 3D vector expressed in this encounter frame onto the 2D collision plane: `P * v`.
    pub fn project_vector(&self, vector: Triple<T>) -> [T; 2] {
        let p = self.projection_matrix();
        let col = [[vector.0[0]], [vector.0[1]], [vector.0[2]]];
        let out = mat_mul(&p, &col);
        [out[0][0], out[1][0]]
    }
}

/// Frame and parameter representation of a [`FieldStateCovariance`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum FieldCovarianceFrame<T> {
    /// Inertial frame of the associated orbit, with Cartesian coordinates or orbital elements.
    Inertial(Variables),
    /// Standard local orbital frame (`LOFType`, Cartesian).
    Local(Lof),
    /// Encounter local orbital frame (`EncounterLOF`, Cartesian).
    Encounter(FieldEncounterLof<T>),
}

/// 6x6 state covariance matrix with derivatives, matching Orekit's `FieldStateCovariance`
/// for type changes and frame changes between the orbit's inertial frame, `LOFType`, and `EncounterLOF`.
#[derive(Clone, Copy, Debug)]
pub struct FieldStateCovariance<T> {
    pub matrix: [[T; 6]; 6],
    pub epoch: FieldEpoch<T>,
    pub frame: FieldCovarianceFrame<T>,
}

impl<T: Scalar> FieldStateCovariance<T> {
    pub fn in_inertial(matrix: [[T; 6]; 6], epoch: FieldEpoch<T>, variables: Variables) -> Self {
        Self { matrix, epoch, frame: FieldCovarianceFrame::Inertial(variables) }
    }

    pub fn in_lof(matrix: [[T; 6]; 6], epoch: FieldEpoch<T>, lof: Lof) -> Self {
        Self { matrix, epoch, frame: FieldCovarianceFrame::Local(lof) }
    }

    pub fn in_encounter(matrix: [[T; 6]; 6], epoch: FieldEpoch<T>, encounter: FieldEncounterLof<T>) -> Self {
        Self { matrix, epoch, frame: FieldCovarianceFrame::Encounter(encounter) }
    }

    /// Lifts a plain 6x6 covariance in a LOF to constant field elements, matching `Fieldifier.fieldify`.
    pub fn fixed_lof(matrix: &Matrix6, epoch: Epoch, lof: Lof) -> Self {
        Self::in_lof(from_fn(|i| from_fn(|j| T::from(matrix[i][j]))), epoch.into(), lof)
    }

    /// Converts the covariance to another orbit parameter / angle representation in the inertial frame,
    /// matching `FieldStateCovariance.changeCovarianceType`.
    ///
    /// An error if defined in a LOF with a non-Cartesian target, or if an orbit conversion or Jacobian fails.
    pub fn change_type(&self, orbit: &FieldOrbit<T>, target: Variables) -> Result<Self, Error> {
        match self.frame {
            FieldCovarianceFrame::Local(_) | FieldCovarianceFrame::Encounter(_) => {
                if target == Variables::Cartesian { Ok(*self) } else { Err(Orekit::CannotChangeCovarianceTypeIfDefinedInLof.into()) }
            }
            FieldCovarianceFrame::Inertial(in_vars) => {
                if in_vars == target {
                    return Ok(*self);
                }
                let out_angle = target.angle().unwrap_or(Anomaly::Mean);
                let in_angle = in_vars.angle().unwrap_or(Anomaly::Mean);
                let d_o_d_c = orbit.convert(target)?.jacobian(out_angle)?;
                let d_c_d_i = orbit.convert(in_vars)?.jacobian_by_elements(in_angle)?;
                let d_o_d_i = mat_mul(&d_o_d_c, &d_c_d_i);
                let output = transform_covariance(&d_o_d_i, &self.matrix);
                Ok(Self::in_inertial(output, self.epoch, target))
            }
        }
    }

    /// Changes the covariance frame to a standard `Lof`, matching `FieldStateCovariance.changeCovarianceFrame(orbit, lofOut)`.
    pub fn change_frame_to_lof(&self, orbit: &FieldOrbit<T>, lof_out: Lof) -> Result<Self, Error> {
        match self.frame {
            FieldCovarianceFrame::Local(lof_in) => {
                if lof_in == lof_out {
                    return Ok(*self);
                }
                let jac = lof_in.field_transform_to(lof_out, &orbit.place()?)?.kinematic().jacobian();
                Ok(Self::in_lof(transform_covariance(&jac, &self.matrix), self.epoch, lof_out))
            }
            FieldCovarianceFrame::Encounter(enc_in) => {
                let jac = enc_in.transform_to_lof(lof_out, orbit.place()?)?.kinematic().jacobian();
                Ok(Self::in_lof(transform_covariance(&jac, &self.matrix), self.epoch, lof_out))
            }
            FieldCovarianceFrame::Inertial(_) => {
                let cartesian = self.change_type(orbit, Variables::Cartesian)?.matrix;
                let jac = lof_out.field_transform(&orbit.place()?)?.kinematic().jacobian();
                Ok(Self::in_lof(transform_covariance(&jac, &cartesian), self.epoch, lof_out))
            }
        }
    }

    /// Changes the covariance frame to an encounter frame, matching `FieldStateCovariance.changeCovarianceFrame(orbit, encounterFrame)`.
    ///
    /// Nothing changes if the covariance is already in this very frame, which the caller must say with `same`: Orekit asks whether both are
    /// one object. To a frame that was only made from the same state, it converts the covariance, which rounds.
    pub fn change_frame_to_encounter(&self, orbit: &FieldOrbit<T>, enc_out: FieldEncounterLof<T>, same: bool) -> Result<Self, Error> {
        match self.frame {
            FieldCovarianceFrame::Encounter(_) if same => Ok(*self),
            FieldCovarianceFrame::Local(lof_in) => {
                let jac = enc_out.transform_from_lof(lof_in, orbit.place()?)?.kinematic().jacobian();
                Ok(Self::in_encounter(transform_covariance(&jac, &self.matrix), self.epoch, enc_out))
            }
            FieldCovarianceFrame::Encounter(enc_in) => {
                let pv = orbit.place()?;
                let jac = enc_in.transform_to_inertial(pv)?.then(&enc_out.transform_from_inertial(pv)?).kinematic().jacobian();
                Ok(Self::in_encounter(transform_covariance(&jac, &self.matrix), self.epoch, enc_out))
            }
            FieldCovarianceFrame::Inertial(_) => {
                let cartesian = self.change_type(orbit, Variables::Cartesian)?.matrix;
                let jac = enc_out.transform_from_inertial(orbit.place()?)?.kinematic().jacobian();
                Ok(Self::in_encounter(transform_covariance(&jac, &cartesian), self.epoch, enc_out))
            }
        }
    }

    /// Changes the covariance frame to the inertial frame of `orbit`, matching
    /// `FieldStateCovariance.changeCovarianceFrame(orbit, orbit.getFrame())`.
    ///
    /// As in Orekit, if the covariance is already in that inertial frame, it is returned unchanged with its
    /// existing parameter representation (even if non-Cartesian).
    pub fn change_frame_to_inertial(&self, orbit: &FieldOrbit<T>) -> Result<Self, Error> {
        match self.frame {
            FieldCovarianceFrame::Inertial(_) => Ok(*self),
            FieldCovarianceFrame::Local(lof_in) => {
                let jac = lof_in.field_transform(&orbit.place()?).map(|t| t.inverse())?.kinematic().jacobian();
                Ok(Self::in_inertial(transform_covariance(&jac, &self.matrix), self.epoch, Variables::Cartesian))
            }
            FieldCovarianceFrame::Encounter(enc_in) => {
                let jac = enc_in.transform_to_inertial(orbit.place()?)?.kinematic().jacobian();
                Ok(Self::in_inertial(transform_covariance(&jac, &self.matrix), self.epoch, Variables::Cartesian))
            }
        }
    }

    /// Extracts the plain `f64` 6x6 matrix, matching `FieldStateCovariance.toStateCovariance()`.
    pub fn plain_matrix(&self) -> Matrix6 {
        from_fn(|i| from_fn(|j| self.matrix[i][j].value()))
    }
}

/// 2D short-term encounter definition with derivatives, matching Orekit's `FieldShortTermEncounter2DDefinition`.
#[derive(Clone, Debug)]
pub struct FieldShortTermEncounter2D<T> {
    pub tca: FieldEpoch<T>,
    pub reference: FieldOrbit<T>,
    pub reference_covariance: FieldStateCovariance<T>,
    pub other: FieldOrbit<T>,
    pub other_covariance: FieldStateCovariance<T>,
    pub combined_radius: T,
    pub encounter_frame: FieldEncounterLof<T>,
}

impl<T: Scalar> FieldShortTermEncounter2D<T> {
    /// Creates an encounter definition from two orbits (in the same inertial frame), their covariances, combined radius,
    /// encounter frame type, and TCA difference tolerance.
    ///
    /// An error if `reference.at` and `other.at` differ by at least `tca_tolerance`, or if `other`'s PV cannot be computed.
    pub fn new(
        reference: FieldOrbit<T>,
        reference_covariance: FieldStateCovariance<T>,
        other: FieldOrbit<T>,
        other_covariance: FieldStateCovariance<T>,
        combined_radius: T,
        plane: Plane,
        tca_tolerance: f64,
    ) -> Result<Self, Error> {
        if !reference.at.is_close_to(&other.at, tca_tolerance) {
            return Err(Orekit::DifferentTimeOfClosestApproach.into());
        }
        let other_pv = other.place()?;
        let tca = reference.at;
        let encounter_frame = FieldEncounterLof::new(plane, other_pv);
        Ok(Self {
            tca,
            reference,
            reference_covariance,
            other,
            other_covariance,
            combined_radius,
            encounter_frame,
        })
    }

    /// Creates an encounter definition from individual object radii (`reference_radius + other_radius`).
    #[allow(clippy::too_many_arguments)]
    pub fn with_radii(
        reference: FieldOrbit<T>,
        reference_covariance: FieldStateCovariance<T>,
        reference_radius: T,
        other: FieldOrbit<T>,
        other_covariance: FieldStateCovariance<T>,
        other_radius: T,
        plane: Plane,
        tca_tolerance: f64,
    ) -> Result<Self, Error> {
        Self::new(reference, reference_covariance, other, other_covariance, reference_radius + other_radius, plane, tca_tolerance)
    }

    /// Creates an encounter definition from a parsed CCSDS Conjunction Data Message, lifting the states and RTN covariances
    /// to constant field elements and using `combined_radius`, matching `AbstractShortTermEncounter2DPOCMethod.compute(Cdm, T, double)`.
    ///
    /// `attractions` are those of the bodies that the message names as `ORBIT_CENTER` of its two objects (m^3/s^2), which Orekit takes
    /// from the ephemerides of the planets. A message without such an entry means the Earth. The probabilities do not depend on it.
    pub fn from_cdm(cdm: &Cdm, earth: &Earth, attractions: [f64; 2], combined_radius: T, plane: Plane) -> Result<Self, Error> {
        let tca = cdm.relative.date("TCA").ok_or_else(|| Error::unchecked("no time of closest approach"))?;
        let conj = Conjunction::from_message(cdm, earth)?;
        let make_orbit = |i: usize| -> Result<FieldOrbit<T>, Error> {
            let p = conj.places[i];
            let orbit = Orbit::new(Variables::Cartesian, [p.position.x, p.position.y, p.position.z, p.velocity.x, p.velocity.y, p.velocity.z], attractions[i])?;
            Ok(FieldOrbit::fixed(&orbit, tca)?)
        };
        let ref_orbit = make_orbit(0)?;
        let other_orbit = make_orbit(1)?;
        let rtn = Lof { axes: Axes::Qsw, inertial: true };
        let ref_cov = FieldStateCovariance::fixed_lof(&conj.covariances[0], tca, rtn);
        let other_cov = FieldStateCovariance::fixed_lof(&conj.covariances[1], tca, rtn);
        Self::new(ref_orbit, ref_cov, other_orbit, other_cov, combined_radius, plane, DEFAULT_TCA_TOLERANCE)
    }

    /// `computeOtherRelativeToReferencePVInReferenceInertial()`.
    pub fn relative_pv(&self) -> Result<FieldPlace<T>, Error> {
        let ref_pv = self.reference.place()?;
        let other_pv = same_frame_only_pv(self.other.place()?, self.reference.at.has_zero_field());
        Ok(FieldPlace::new(other_pv.position - ref_pv.position, other_pv.velocity - ref_pv.velocity))
    }

    fn ref_inertial_to_tnw(&self) -> Result<FieldTransform<T>, Error> {
        Ok(Lof { axes: Axes::Tnw, inertial: false }.field_transform(&self.reference.place()?)?)
    }

    fn ref_tnw_to_encounter(&self) -> Result<FieldTransform<T>, Error> {
        self.encounter_frame.transform_from_lof(Lof { axes: Axes::Tnw, inertial: true }, self.reference.place()?)
    }

    /// `computeReferenceInertialToCollisionPlaneProjectionMatrix()`.
    pub fn projection_matrix_from_inertial(&self) -> Result<[[T; 3]; 2], Error> {
        let t = self.ref_inertial_to_tnw()?.at_rest().then(&self.ref_tnw_to_encounter()?.at_rest());
        let rot = t.rotation.matrix();
        let proj = self.encounter_frame.projection_matrix();
        Ok(mat_mul(&proj, &rot))
    }

    /// `computeCombinedCovarianceInReferenceTNW()`.
    pub fn combined_covariance_in_tnw(&self) -> Result<FieldStateCovariance<T>, Error> {
        const TNW_INERTIAL: Lof = Lof { axes: Axes::Tnw, inertial: true };
        let ref_cov_tnw = self.reference_covariance.change_frame_to_lof(&self.reference, TNW_INERTIAL)?.matrix;
        // Mirrors Orekit's F91 behavior: if other_covariance is already in the inertial frame, change_frame_to_inertial
        // returns its raw matrix untouched, which is then wrapped as Cartesian in the reference frame.
        let other_cov_ref_mat = self.other_covariance.change_frame_to_inertial(&self.other)?.matrix;
        let other_cov_ref = FieldStateCovariance::in_inertial(other_cov_ref_mat, self.tca, Variables::Cartesian);
        let other_cov_tnw = other_cov_ref.change_frame_to_lof(&self.reference, TNW_INERTIAL)?.matrix;
        Ok(FieldStateCovariance::in_lof(mat_add(&ref_cov_tnw, &other_cov_tnw), self.tca, TNW_INERTIAL))
    }

    /// `computeCombinedCovarianceInEncounterFrame()`.
    pub fn combined_covariance_in_encounter(&self) -> Result<FieldStateCovariance<T>, Error> {
        self.combined_covariance_in_tnw()?.change_frame_to_encounter(&self.reference, self.encounter_frame, false)
    }

    /// `computeProjectedCombinedPositionalCovarianceMatrix()`.
    pub fn projected_covariance(&self) -> Result<[[T; 2]; 2], Error> {
        let full = self.combined_covariance_in_encounter()?.matrix;
        let pos: [[T; 3]; 3] = from_fn(|i| from_fn(|j| full[i][j]));
        Ok(self.encounter_frame.project_matrix(&pos))
    }

    /// `computeProjectedAndDiagonalizedCombinedPositionalCovarianceMatrix()`.
    pub fn projected_and_diagonalized_covariance(&self) -> Result<[[T; 2]; 2], Error> {
        let cov = self.projected_covariance()?;
        let (sx2, sy2, cross) = (cov[0][0], cov[1][1], cov[0][1]);
        let recurrent = (((sx2 - sy2) * 0.5).powi(2) + cross.square()).sqrt();
        let eig_x = (sx2 + sy2) * 0.5 - recurrent;
        let eig_y = (sx2 + sy2) * 0.5 + recurrent;
        Ok([[eig_x, T::ZERO], [T::ZERO, eig_y]])
    }

    /// `computeOtherPositionInCollisionPlane()`.
    pub fn other_position_in_plane(&self) -> Result<[T; 2], Error> {
        let other_in_ref = same_frame_position(self.other.position()?, self.other.at.has_zero_field());
        let in_tnw = self.ref_inertial_to_tnw()?.at_rest().position(other_in_ref);
        let in_enc = self.ref_tnw_to_encounter()?.at_rest().position(in_tnw);
        Ok(self.encounter_frame.project_vector(in_enc))
    }

    /// `computeEncounterPlaneRotationMatrix(zeroThreshold)`.
    pub fn encounter_plane_rotation_matrix(&self, zero_threshold: f64) -> Result<[[T; 2]; 2], Error> {
        let cov = self.projected_covariance()?;
        let (sx2, sy2, cross) = (cov[0][0], cov[1][1], cov[0][1]);
        let correlation = cross / (sx2 * sy2).sqrt();
        let theta = if Real::abs(cross).value() > zero_threshold {
            let recurrent = (sy2 - sx2) / (cross * 2.0);
            (recurrent - correlation.sign() * (recurrent.powi(2) + 1.0).sqrt()).atan()
        } else if (sx2 - sy2).value() > 0.0 {
            T::from(FRAC_PI_2)
        } else {
            T::ZERO
        };
        let cos_t = Scalar::cos(theta);
        let sin_t = Scalar::sin(theta);
        Ok([[cos_t, sin_t], [-sin_t, cos_t]])
    }

    /// `computeOtherPositionInRotatedCollisionPlane(zeroThreshold)`.
    pub fn other_position_in_rotated_plane(&self, zero_threshold: f64) -> Result<[T; 2], Error> {
        let pos = self.other_position_in_plane()?;
        let rot = self.encounter_plane_rotation_matrix(zero_threshold)?;
        let out = mat_mul(&rot, &[[pos[0]], [pos[1]]]);
        Ok([out[0][0], out[1][0]])
    }

    /// `computeMissDistance()`.
    pub fn miss_distance(&self) -> Result<T, Error> {
        let ref_p = self.reference.position()?;
        let other_p = same_frame_position(self.other.position()?, self.other.at.has_zero_field());
        Ok((other_p - ref_p).norm())
    }

    /// `computeSquaredMahalanobisDistance(zeroThreshold)`.
    pub fn squared_mahalanobis_distance(&self, zero_threshold: f64) -> Result<T, Error> {
        let pos = self.other_position_in_rotated_plane(zero_threshold)?;
        let diag = self.projected_and_diagonalized_covariance()?;
        let inv = FieldLu::new(diag).ok_or(Hipparchus::SingularMatrix)?.inverse();
        let p_col = [[pos[0]], [pos[1]]];
        let inv_p = mat_mul(&inv, &p_col);
        let p_row = [[pos[0], pos[1]]];
        Ok(mat_mul(&p_row, &inv_p)[0][0])
    }

    /// `computeMahalanobisDistance(zeroThreshold)`.
    pub fn mahalanobis_distance(&self, zero_threshold: f64) -> Result<T, Error> {
        Ok(self.squared_mahalanobis_distance(zero_threshold)?.sqrt())
    }

    /// `computeCoppolaEncounterDuration()`.
    pub fn coppola_duration(&self) -> Result<T, Error> {
        let alpha_c = T::from(5.864);
        let full = self.combined_covariance_in_encounter()?.matrix;
        let pos_cov: [[T; 3]; 3] = from_fn(|i| from_fn(|j| full[i][j]));

        let proj = self.encounter_frame.projection_matrix();
        let n_vec = self.encounter_frame.axis_normal();
        let n_col = [[n_vec.0[0]], [n_vec.0[1]], [n_vec.0[2]]];
        let cov_n = mat_mul(&pos_cov, &n_col);
        let off_plane = mat_mul(&proj, &cov_n);

        let density = self.encounter_frame.project_matrix(&pos_cov);
        let density_inv = FieldLu::new(density).ok_or(Hipparchus::SingularMatrix)?.inverse();

        let b_t = mat_t_mul(&off_plane, &density_inv);
        let b = [[b_t[0][0]], [b_t[0][1]]];
        let recurrent = mat_t_mul(&b, &b)[0][0];

        let sigma_sq_normal = mat_t_mul(&n_col, &cov_n)[0][0];
        let sigma_v = (sigma_sq_normal - mat_t_mul(&b, &off_plane)[0][0]).sqrt();

        let rel_v = self.relative_pv()?.velocity.norm();
        Ok((alpha_c * sigma_v * (2.0 * 2.0f64.sqrt()) + self.combined_radius * ((recurrent + 1.0).sqrt() + recurrent.sqrt())) / rel_v)
    }

    /// Extracts the 5 diagonalized B-plane parameters (`xm, ym, sigmaX, sigmaY, radius`) fed to 2D probability methods.
    pub fn encounter_parameters(&self, zero_threshold: f64) -> Result<FieldEncounter<T>, Error> {
        let [x, y] = self.other_position_in_rotated_plane(zero_threshold)?;
        let diag = self.projected_and_diagonalized_covariance()?;
        Ok(FieldEncounter { x, y, sigma_x: diag[0][0].sqrt(), sigma_y: diag[1][1].sqrt(), radius: self.combined_radius })
    }

    /// Probability of collision by `method` with Orekit's default settings, matching
    /// `AbstractShortTermEncounter2DPOCMethod.compute(FieldShortTermEncounter2DDefinition, double)`.
    pub fn probability(&self, method: Method, zero_threshold: f64) -> Result<FieldProbability<T>, Error> {
        self.encounter_parameters(zero_threshold)?.probability(method)
    }

    /// `Laas2015(accuracy, max_terms).compute(encounter, zeroThreshold)`.
    pub fn laas(&self, accuracy: f64, max_terms: i32, zero_threshold: f64) -> Result<FieldProbability<T>, Error> {
        self.encounter_parameters(zero_threshold)?.laas(accuracy, max_terms)
    }

    /// `Patera2005.compute(encounter, customIntegrator, customMaxNbOfEval, zeroThreshold)`.
    pub fn patera_with(&self, integrator: FieldIntegrator, max_eval: i32, zero_threshold: f64) -> Result<FieldProbability<T>, Error> {
        self.encounter_parameters(zero_threshold)?.patera_with(integrator, max_eval)
    }

    /// Plain encounter without derivatives, and the sum of the radii (m), matching `FieldShortTermEncounter2DDefinition.toEncounter()`.
    ///
    /// As in Orekit (see `F373` in `docs/UPSTREAM-FINDINGS.md`), this always uses `Plane::Default` and
    /// `DEFAULT_TCA_TOLERANCE` regardless of `self.encounter_frame` or the original tolerance: an error if the dates differ by more.
    ///
    /// Orekit makes this encounter in any case, and fails only when something is asked that it does not define. Without a
    /// plane of the collision (at one place or with one velocity), or with covariances that cannot be converted, only the
    /// miss distance is a number, all else is an error.
    pub fn to_encounter(&self) -> Result<(Passage, f64), Error> {
        if !self.reference.at.is_close_to(&self.other.at, DEFAULT_TCA_TOLERANCE) {
            return Err(Orekit::DifferentTimeOfClosestApproach.into());
        }
        let (_, reference) = self.reference.plain()?;
        let (_, other) = self.other.plain()?;
        let turn = plain_turn(&reference, &other);
        let relative = Place {
            position: other.position - reference.position,
            velocity: other.velocity - reference.velocity,
            acceleration: Vector3::ZERO,
        };
        let covariance = self.plain_covariance(&reference, &other, &turn);
        let seen = turn.clone().and_then(|(place, turn)| turn.seen(reference.mu, &place, other.position));
        Ok((Passage { covariance, seen, relative, projection: turn.and_then(|(place, turn)| turn.projection(reference.mu, &place)) }, self.combined_radius.value()))
    }

    /// Covariance of the relative position in the default encounter frame, without derivatives.
    fn plain_covariance(&self, reference: &Orbit, other: &Orbit, turn: &Result<(Place, Turn), Error>) -> Result<[[f64; 3]; 3], Error> {
        const CARTESIAN: Representation = Representation::Inertial(Variables::Cartesian);
        let (c1, c2) = (self.reference_covariance.plain_matrix(), self.other_covariance.plain_matrix());
        let place = Place { position: reference.position, velocity: reference.velocity, acceleration: reference.acceleration()? };
        let mut combined = match self.reference_covariance.frame {
            FieldCovarianceFrame::Inertial(v) => convert_at(&c1, reference, Representation::Inertial(v), Representation::Local(TNW))?,
            FieldCovarianceFrame::Local(l) => convert_at(&c1, reference, Representation::Local(l), Representation::Local(TNW))?,
            FieldCovarianceFrame::Encounter(e) => plain_transform_covariance(&e.plain_transform(reference)?.inverse().then(&place.transform(TNW, reference.mu)?).jacobian(), &c1),
        };
        let inertial = match self.other_covariance.frame {
            FieldCovarianceFrame::Inertial(_) => c2,
            FieldCovarianceFrame::Local(l) => convert_at(&c2, other, Representation::Local(l), CARTESIAN)?,
            FieldCovarianceFrame::Encounter(e) => plain_transform_covariance(&e.plain_transform(other)?.inverse().jacobian(), &c2),
        };
        let other_tnw = convert_at(&inertial, reference, CARTESIAN, Representation::Local(TNW))?;
        for (c, o) in combined.as_flattened_mut().iter_mut().zip(other_tnw.as_flattened()) {
            *c += o;
        }

        let (_, Turn { change, .. }) = turn.as_ref().map_err(Error::clone)?;
        let combined = plain_transform_covariance(&change.jacobian(), &combined);
        Ok(from_fn(|i| from_fn(|j| combined[i][j])))
    }
}

/// The first satellite, and how the default encounter frame lies in its local orbital frame.
fn plain_turn(reference: &Orbit, other: &Orbit) -> Result<(Place, Turn), Error> {
    let place = Place { position: reference.position, velocity: reference.velocity, acceleration: reference.acceleration()? };
    let turn = Turn::new(reference.mu, &place, &Place { position: other.position, velocity: other.velocity, acceleration: Vector3::ZERO }, Plane::Default)?;
    Ok((place, turn))
}

/// Change from the inertial frame to the encounter frame at `origin` with an object at this position and velocity, without derivatives.
/// An error without a relative velocity, or if it is along the line between them (`Default`) or the velocities are parallel (`Valsecchi`).
pub(crate) fn encounter_transform(plane: Plane, [position, velocity]: [Vector3; 2], [origin, speed]: [Vector3; 2]) -> Result<Transform, Error> {
    const NO_AXIS: Hipparchus = Hipparchus::CannotNormalizeAZeroNormVector;
    let unit = |v: Vector3| if v.norm_sq() == 0.0 { Err(NO_AXIS) } else { Ok(v.normalize()) };
    let along = unit(velocity - speed)?;
    let rotation = match plane {
        Plane::Default => {
            let y_axis = along.cross(position - origin);
            if y_axis.norm_sq() == 0.0 {
                return Err(NO_AXIS.into());
            }
            Rotation::aligning([y_axis, along], [Vector3::PLUS_J, Vector3::PLUS_K])
        }
        Plane::Valsecchi => Rotation::aligning([unit(speed.cross(velocity))?, along], [Vector3::PLUS_I, Vector3::PLUS_J]),
    };
    Ok(Transform { translation: -origin, velocity: Vector3::ZERO, spin: Spin { rotation, rate: Vector3::ZERO } })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::lof::Number;
    use crate::math::gradient::Gradient;
    use crate::orbits::field::FieldElements;

    #[test]
    fn encounter_derivatives_match_finite_differences() {
        type G = Gradient<2>;
        const MU: f64 = 3.986004415e14;
        let tca = Epoch::J2000;
        let build = |dx: f64, radius: f64| {
            let p1 = Vector3::new(7.0e6, 0.0, 0.0);
            let v1 = Vector3::new(0.0, 7500.0, 100.0);
            let p2 = Vector3::new(7.0e6 + dx, 15.0, -8.0);
            let v2 = Vector3::new(100.0, -7500.0, 200.0);
            let o1 = FieldOrbit::from_place(Variables::Cartesian, FieldPlace::fixed([p1, v1, Vector3::ZERO]), tca.into(), MU).unwrap();
            let o2 = FieldOrbit::from_place(Variables::Cartesian, FieldPlace::fixed([p2, v2, Vector3::ZERO]), tca.into(), MU).unwrap();
            let cov = |s: f64| {
                let mut m = [[0.0; 6]; 6];
                m[0][0] = s * s;
                m[1][1] = 2.5 * s * s;
                m[2][2] = 1.8 * s * s;
                m[0][1] = 0.3 * s * s;
                m[1][0] = 0.3 * s * s;
                m[3][3] = 1.0;
                m[4][4] = 1.0;
                m[5][5] = 1.0;
                m
            };
            let rtn = Lof { axes: Axes::Qsw, inertial: true };
            FieldShortTermEncounter2D::new(
                o1, FieldStateCovariance::in_lof(cov(40.0), tca.into(), rtn),
                o2, FieldStateCovariance::in_lof(cov(30.0), tca.into(), rtn),
                radius, Plane::Default, DEFAULT_TCA_TOLERANCE,
            ).unwrap()
        };
        let (dx0, r0) = (20.0, 10.0);
        let p1 = FieldPlace::fixed([Vector3::new(7.0e6, 0.0, 0.0), Vector3::new(0.0, 7500.0, 100.0), Vector3::ZERO]);
        let p2 = FieldPlace {
            position: Triple([G::from(7.0e6) + G::variable(0, dx0), G::from(15.0), G::from(-8.0)]),
            velocity: Triple::fixed(Vector3::new(100.0, -7500.0, 200.0)),
            acceleration: Triple::ZERO,
        };
        let o1 = FieldOrbit::from_place(Variables::Cartesian, p1, tca.into(), G::from(MU)).unwrap();
        let o2 = FieldOrbit::from_place(Variables::Cartesian, p2, tca.into(), G::from(MU)).unwrap();
        let cov = |s: f64| {
            let mut m = [[G::ZERO; 6]; 6];
            m[0][0] = G::from(s * s);
            m[1][1] = G::from(2.5 * s * s);
            m[2][2] = G::from(1.8 * s * s);
            m[0][1] = G::from(0.3 * s * s);
            m[1][0] = G::from(0.3 * s * s);
            m[3][3] = G::ONE;
            m[4][4] = G::ONE;
            m[5][5] = G::ONE;
            m
        };
        let rtn = Lof { axes: Axes::Qsw, inertial: true };
        let enc = FieldShortTermEncounter2D::new(
            o1, FieldStateCovariance::in_lof(cov(40.0), tca.into(), rtn),
            o2, FieldStateCovariance::in_lof(cov(30.0), tca.into(), rtn),
            G::variable(1, r0), Plane::Default, DEFAULT_TCA_TOLERANCE,
        ).unwrap();
        let prob = enc.probability(Method::Chan1997, DEFAULT_ZERO_THRESHOLD).unwrap().value;
        let dur = enc.coppola_duration().unwrap();
        let h = 1e-4;
        let dp_dx = (build(dx0 + h, r0).probability(Method::Chan1997, DEFAULT_ZERO_THRESHOLD).unwrap().value
            - build(dx0 - h, r0).probability(Method::Chan1997, DEFAULT_ZERO_THRESHOLD).unwrap().value) / (2.0 * h);
        let dp_dr = (build(dx0, r0 + h).probability(Method::Chan1997, DEFAULT_ZERO_THRESHOLD).unwrap().value
            - build(dx0, r0 - h).probability(Method::Chan1997, DEFAULT_ZERO_THRESHOLD).unwrap().value) / (2.0 * h);
        let dd_dr = (build(dx0, r0 + h).coppola_duration().unwrap() - build(dx0, r0 - h).coppola_duration().unwrap()) / (2.0 * h);
        assert!((prob.d[0] - dp_dx).abs() < 1e-9);
        assert!((prob.d[1] - dp_dr).abs() < 1e-9);
        assert!((dur.d[1] - dd_dr).abs() < 1e-9);
        // Check covariance type roundtrip on a Keplerian orbit
        let kep = FieldOrbit::new(
            FieldElements { variables: Variables::Keplerian(Anomaly::Mean), values: [7.2e6, 0.02, 0.9, 0.4, 1.2, 0.7].map(G::from) },
            tca.into(), G::from(MU),
        ).unwrap();
        let c_in = FieldStateCovariance::in_inertial(cov(10.0), tca.into(), Variables::Cartesian);
        let c_kep = c_in.change_type(&kep, Variables::Keplerian(Anomaly::True)).unwrap();
        let c_back = c_kep.change_type(&kep, Variables::Cartesian).unwrap();
        for i in 0..6 {
            for j in 0..6 {
                let diff = (c_back.matrix[i][j].v - c_in.matrix[i][j].v).abs();
                let tol = 1e-6 * (1.0 + c_in.matrix[i][j].v.abs());
                assert!(diff < tol, "({i},{j}): got {} vs {}, diff {diff}", c_back.matrix[i][j].v, c_in.matrix[i][j].v);
            }
        }
    }
}
