//! Math kernel: elementary functions, vectors and rotations with Hipparchus' exact rounding.
// FastMath writes these constants out in digits; so does this copy.
#[allow(clippy::approx_constant)]
pub mod differences;
pub mod elliptic;
pub mod field_elliptic;
pub(crate) mod exact;
pub mod fast;
pub mod field_gradient;
pub mod field_line;
pub mod field_lu;
pub(crate) mod field_roots;
pub mod field_rotation;
pub mod field_vector;
pub mod eigen;
pub mod gradient;
pub mod hermite;
#[allow(clippy::approx_constant)]
pub mod lanes;
pub mod line;
pub mod levenberg_marquardt;
pub mod matrix;
pub(crate) mod quaternion;
pub mod polynomial;
pub mod roots;
pub mod rotation;
pub mod plain;
pub mod scalar;
pub mod sexagesimal;
pub mod special;
pub(crate) mod second;
pub mod sphere;
pub(crate) mod taylor;
mod tables;
pub(crate) mod third;
pub mod vector;

pub use rotation::{Convention, Rotation};
pub use vector::Vector3;

/// Refuses values that do not grow from each to the next, as Hipparchus does.
pub(crate) fn rising(all: &[f64]) -> Result<(), crate::errors::Error> {
    let Some(i) = (1..all.len()).find(|&i| all[i] <= all[i - 1]) else { return Ok(()) };
    Err(crate::errors::Error::new(crate::errors::Hipparchus::NotStrictlyIncreasingSequence, [all[i].into(), all[i - 1].into(), i.into(), (i - 1).into()]))
}
