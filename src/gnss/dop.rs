//! Dilution of precision: how the directions to navigation satellites spread errors of ranges into errors of position and time (`DOPComputer`).
use crate::errors::{Error, Hipparchus, Orekit};
use crate::math::fast::{atan2, TWO_PI};
use crate::math::matrix::solve;
use crate::math::Vector3;
use std::array::from_fn;

/// The number of satellites in view, and the dilution of precision: geometric, of position, horizontal, vertical, and of time. The latter are
/// not numbers if fewer than four satellites are in view.
#[derive(Clone, Copy, Debug, PartialEq)]
#[repr(C)]
pub struct Dop { pub satellites: f64, pub geometric: f64, pub position: f64, pub horizontal: f64, pub vertical: f64, pub time: f64 }

impl Dop {
    /// From positions of satellites as seen from a place, with axes to the east, north and zenith ([`Station::local`]), and the lowest elevation
    /// for each azimuth from 0 to 2 pi. An error for fewer than four satellites, or if all directions are on a cone.
    ///
    /// [`Station::local`]: crate::ground::Station::local
    pub fn new(positions: &[Vector3], lowest: impl Fn(f64) -> f64) -> Result<Self, Error> {
        if positions.len() < 4 { return Err(Error::new(Orekit::NotEnoughGnssForDop, [positions.len().into(), 4.into()])); }
        let in_view = |p: &&Vector3| { let azimuth = atan2(p.x, p.y); p.delta() > lowest(if azimuth < 0.0 { azimuth + TWO_PI } else { azimuth }) };
        let rows: Vec<[f64; 4]> = positions.iter().filter(in_view).map(|p| { let d = p.normalize(); [d.x, d.y, d.z, -1.0] }).collect();
        let satellites = rows.len() as f64;
        if rows.len() < 4 { return Ok(Self { satellites, geometric: f64::NAN, position: f64::NAN, horizontal: f64::NAN, vertical: f64::NAN, time: f64::NAN }); }
        let mut normal: [[f64; 4]; 4] = from_fn(|i| from_fn(|j| rows.iter().fold(0.0, |sum, r| sum + r[i] * r[j])));
        let mut inverse: [[f64; 4]; 4] = from_fn(|i| from_fn(|j| if i == j { 1.0 } else { 0.0 }));
        if !solve(&mut normal, &mut inverse, 0.0) { return Err(Hipparchus::SingularMatrix.into()); }
        let [x, y, z, t] = from_fn(|i| inverse[i][i]);
        Ok(Self { satellites, geometric: (x + y + z + t).sqrt(), position: (x + y + z).sqrt(), horizontal: (x + y).sqrt(), vertical: z.sqrt(), time: t.sqrt() })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn regular_directions() {
        // three on the horizon and one overhead
        let at = |a: f64| Vector3::new(a.sin(), a.cos(), 0.0);
        let third = std::f64::consts::TAU / 3.0;
        let mut positions = vec![at(0.0), at(third), at(2.0 * third), Vector3::PLUS_K];
        let d = Dop::new(&positions, |_| -0.1).unwrap();
        for (dop, square) in [(d.horizontal, 4.0 / 3.0), (d.vertical, 4.0 / 3.0), (d.time, 1.0 / 3.0), (d.geometric, 3.0)] { assert!((dop * dop - square).abs() < 1e-14); }
        assert!(Dop::new(&positions, |_| 0.1).unwrap().geometric.is_nan());
        positions.pop();
        assert!(Dop::new(&positions, |_| -0.1).unwrap_err().is(Orekit::NotEnoughGnssForDop));
        positions = vec![Vector3::PLUS_K; 4];
        assert!(Dop::new(&positions, |_| -0.1).unwrap_err().is(Hipparchus::SingularMatrix));
    }
}
