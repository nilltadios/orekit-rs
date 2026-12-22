//! Math kernel: elementary functions, vectors and rotations with Hipparchus' exact rounding.
// FastMath writes these constants out in digits; so does this copy.
#[allow(clippy::approx_constant)]
pub mod fast;
pub mod gradient;
pub mod hermite;
#[allow(clippy::approx_constant)]
pub mod lanes;
pub mod matrix;
pub mod roots;
pub mod rotation;
mod tables;
pub mod vector;

pub use rotation::{Convention, Rotation};
pub use vector::Vector3;
