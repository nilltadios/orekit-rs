//! Correction of a Lambert transfer for forces that differ from those of two-body motion.
use super::shooting::Lu;
use crate::math::matrix::{inverse, multiply, Matrix6, IDENTITY};
use crate::math::Vector3;
use crate::propagation::{propagate_with_partials, Failure, Forces, Steps, Variables};
use crate::time::Epoch;

/// Two positions to join in a fixed time, and how to look for the velocity at the first one.
pub struct Correction {
    pub dates: [Epoch; 2],
    pub positions: [Vector3; 2],
    pub mass: f64,
    /// Largest miss in each coordinate that counts as reached (m).
    pub tolerance: f64,
    pub max_iterations: u32,
    /// Smallest element to divide by when solving the equations.
    pub singular: f64,
}

/// Velocities at both ends, after a number of corrections.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Corrected { pub velocities: [Vector3; 2], pub iterations: u32 }

impl Correction {
    /// Starts with a guess of the velocity. `None` if the iterations do not lead to the second position.
    pub fn solve(&self, forces: &Forces, variables: Variables, mut velocity: Vector3, steps: &Steps<7>) -> Result<Option<Corrected>, Failure> {
        let ([start, end], [p, target]) = (self.dates, self.positions);
        for iterations in 0..self.max_iterations {
            let state = [p.x, p.y, p.z, velocity.x, velocity.y, velocity.z, self.mass];
            let y = variables.from_cartesian(&state, forces.mu).ok_or(Failure::Singular)?;
            let elements = |jacobian: Option<Matrix6>| jacobian.and_then(|j| inverse(&j, f64::MIN_POSITIVE)).ok_or(Failure::Singular);
            let cartesian = variables == Variables::Cartesian;
            let jacobian = if cartesian { IDENTITY } else { variables.jacobian_from_cartesian(p, velocity, forces.mu).ok_or(Failure::Singular)? };
            let first = if cartesian { IDENTITY } else { elements(Some(jacobian))? };
            let mut last = None;
            propagate_with_partials(forces, variables, start, &y, &first, &[], end, steps, &[], |_, _, _| {}, |y, t| last = Some((*y, t.matrix())))?;
            let (y, matrix) = last.ok_or(Failure::Singular)?;
            let [x, y1, z, vx, vy, vz, _] = variables.to_cartesian(&y, forces.mu).ok_or(Failure::Singular)?;
            let miss = Vector3::new(x, y1, z) - target;
            if [miss.x, miss.y, miss.z].iter().all(|c| c.abs() <= self.tolerance) {
                return Ok(Some(Corrected { velocities: [velocity, Vector3::new(vx, vy, vz)], iterations }));
            }
            let matrix = if cartesian { matrix } else { multiply(&multiply(&elements(variables.jacobian(&y, forces.mu))?, &matrix), &jacobian) };
            let block = [0, 1, 2].map(|i| [matrix[i][3], matrix[i][4], matrix[i][5]]);
            let [[x], [y], [z]] = Lu::new(block, self.singular).ok_or(Failure::Singular)?.solve([[-miss.x], [-miss.y], [-miss.z]]);
            velocity = Vector3::new(x, y, z) + velocity;
        }
        Ok(None)
    }
}
