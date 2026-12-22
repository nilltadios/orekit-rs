//! Math kernel: elementary functions, vectors and rotations with Hipparchus' exact rounding.
pub mod fast;
pub mod lanes;
pub mod rotation;
mod tables;
pub mod vector;

pub use rotation::{Convention, Rotation};
pub use vector::Vector3;
