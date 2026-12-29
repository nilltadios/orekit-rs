//! Angles in degrees, minutes and seconds, as Orekit's `SexagesimalAngle`.
use super::fast::{to_degrees, to_radians};

/// Its size is in the other parts, and its sign apart, so that angles between zero and minus one degree keep it.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Sexagesimal { pub sign: i32, pub degrees: i32, pub minutes: i32, pub seconds: f64 }

impl Sexagesimal {
    /// From an angle in rad. The seconds are not rounded.
    pub fn new(angle: f64) -> Self {
        let d = to_degrees(angle.abs());
        let degrees = d.floor() as i32;
        let m = (d - degrees as f64) * 60.0;
        let minutes = m.floor() as i32;
        Self { sign: if angle < 0.0 { -1 } else { 1 }, degrees, minutes, seconds: (m - minutes as f64) * 60.0 }
    }

    /// The angle in rad.
    pub fn angle(self) -> f64 { to_radians(self.sign as f64 * (self.degrees as f64 + (self.minutes as f64 + self.seconds / 60.0) / 60.0)) }
}
