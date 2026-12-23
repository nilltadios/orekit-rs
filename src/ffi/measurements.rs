//! Measurements from stations.
use super::Context;
use crate::ellipsoid::Ellipsoid;
use crate::math::{Rotation, Vector3};
use crate::measurements::{measure, Kind, Observer, Satellite};
use crate::time::Epoch;
use std::slice;

/// A measurement of a satellite in GCRF: `kind` 0 range, 1 range rate, 2 azimuth and elevation, 3 right ascension and declination.
#[repr(C)]
pub struct Measurement { kind: i32, two_way: i32, date: Epoch, state_date: Epoch, state: [f64; 6], station: [f64; 3], near: f64, axes: [f64; 4] }

/// The values of `n` measurements, two numbers each, which are not numbers where Orekit finds no orbit. Returns 1 for an unknown kind.
/// # Safety
/// `items` and `out` must point to `n` items each.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_measure(ctx: &Context, radius: f64, flattening: f64, mu: f64, n: usize, items: *const Measurement, out: *mut [f64; 2]) -> i32 {
    let (items, out) = unsafe { (slice::from_raw_parts(items, n), slice::from_raw_parts_mut(out, n)) };
    for (m, o) in items.iter().zip(out) {
        let (two_way, near, q) = (m.two_way != 0, m.near, m.axes);
        let kind = match m.kind {
            0 => Kind::Range { two_way }, 1 => Kind::RangeRate { two_way }, 2 => Kind::AzimuthElevation { near },
            3 => Kind::RaDec { near, axes: Rotation::new(q[0], q[1], q[2], q[3]) },
            _ => return 1,
        };
        let observer = Observer::new(Ellipsoid { radius, flattening }, m.station[0], m.station[1], m.station[2]);
        let s = &m.state;
        let satellite = Satellite { date: m.state_date, position: Vector3::new(s[0], s[1], s[2]), velocity: Vector3::new(s[3], s[4], s[5]), mu };
        *o = measure(kind, &ctx.earth, &observer, &satellite, m.date).unwrap_or([f64::NAN; 2]);
    }
    0
}
