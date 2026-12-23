//! Measurements from stations.
use super::Context;
use crate::ellipsoid::Ellipsoid;
use crate::math::{Rotation, Vector3};
use crate::measurements::{measure, measure_with_derivatives, Kind, Observer, Satellite};
use crate::time::Epoch;

/// A measurement of a satellite in GCRF: `kind` 0 range, 1 range rate, 2 azimuth and elevation, 3 right ascension and declination.
#[repr(C)]
pub struct Measurement { kind: i32, two_way: i32, pub(super) date: Epoch, state_date: Epoch, state: [f64; 9], station: [f64; 3], near: f64, axes: [f64; 4] }

impl Measurement {
    pub(super) fn kind(&self) -> Option<Kind> {
        let (two_way, near, q) = (self.two_way != 0, self.near, self.axes);
        Some(match self.kind {
            0 => Kind::Range { two_way }, 1 => Kind::RangeRate { two_way }, 2 => Kind::AzimuthElevation { near },
            3 => Kind::RaDec { near, axes: Rotation::new(q[0], q[1], q[2], q[3]) },
            _ => return None,
        })
    }
    pub(super) fn observer(&self, earth: Ellipsoid) -> Observer { Observer::new(earth, self.station[0], self.station[1], self.station[2]) }
}

/// The values of `n` measurements, two numbers each, which are not numbers where Orekit finds no orbit. Or in `partials`, each
/// value followed by its derivatives with respect to the position and velocity. Returns 1 for an unknown kind.
/// # Safety
/// `items` must point to `n` items, and so must `partials`, or `out` if that is null.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_measure(ctx: &Context, radius: f64, flattening: f64, mu: f64, n: usize, items: *const Measurement, out: *mut [f64; 2],
    partials: *mut [[f64; 7]; 2]) -> i32 {
    for i in 0..n {
        let m = unsafe { &*items.add(i) };
        let Some(kind) = m.kind() else { return 1 };
        let observer = m.observer(Ellipsoid { radius, flattening });
        let s = &m.state;
        let satellite = Satellite { date: m.state_date, position: Vector3::new(s[0], s[1], s[2]), velocity: Vector3::new(s[3], s[4], s[5]), acceleration: Vector3::new(s[6], s[7], s[8]), mu };
        if partials.is_null() {
            unsafe { *out.add(i) = measure(kind, &ctx.earth, &observer, &satellite, m.date).unwrap_or([f64::NAN; 2]) };
        } else {
            unsafe { *partials.add(i) = measure_with_derivatives(kind, &ctx.earth, &observer, &satellite, m.date).unwrap_or([[f64::NAN; 7]; 2]) };
        }
    }
    0
}
