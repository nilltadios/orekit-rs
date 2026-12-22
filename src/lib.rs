//! Dependency-free Rust port of parts of Orekit.
//!
//! Results are bit-identical to Java Orekit (with Hipparchus 5.0) unless a function says otherwise.
//! `bridge/` holds the Java side, which calls this crate in-process and checks that claim.
pub mod math;
pub mod bodies;
pub mod ffi;
pub mod frames;
pub mod orbits;
pub mod propagation;
pub mod time;
pub mod tle;
