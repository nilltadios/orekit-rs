//! Math kernel: elementary functions, vectors and rotations with Hipparchus' exact rounding.
pub mod fast;
pub mod hermite;
pub mod lanes;
pub mod roots;
pub mod rotation;
mod tables;
pub mod vector;

pub use rotation::{Convention, Rotation};
pub use vector::Vector3;
