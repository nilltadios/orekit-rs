//! Which measurements to keep, as Orekit's `ElevationFilter` and `ResidualFilter`.
use super::{measure, Kind, Observer, Satellite};
use crate::frames::Earth;
use crate::ground::Station;
use crate::time::Epoch;

/// Whether no satellite is below an elevation (rad) at the date of its own state, which may differ from that of the measurement.
pub fn is_above(threshold: f64, earth: &Earth, station: &Station, satellites: &[Satellite]) -> bool {
    // written like this for numbers that are not
    !satellites.iter().any(|s| station.after(earth.gcrf_to_itrf(s.date, None).rotation).elevation(s.position) - threshold < 0.0)
}

/// Whether observed values differ from those that the satellite should give by no more than `limits`. `None` if its orbit cannot be followed.
pub fn is_close(observed: [f64; 2], limits: [f64; 2], kind: Kind, earth: &Earth, observer: &Observer, satellite: &Satellite, date: Epoch) -> Option<bool> {
    let expected = measure(kind, earth, observer, satellite, date)?;
    Some(!(0..2).any(|i| (observed[i] - expected[i]).abs() > limits[i]))
}
