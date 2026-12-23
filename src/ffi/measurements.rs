//! Measurements from stations.
use super::Context;
use crate::ellipsoid::Ellipsoid;
use crate::math::{Rotation, Vector3};
use crate::ground::Station;
use crate::measurements::{is_above, is_close, measure, measure_with_derivatives, Kind, Observer, Satellite};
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
    fn satellite(&self, mu: f64) -> Satellite {
        let s = &self.state;
        Satellite { date: self.state_date, position: Vector3::new(s[0], s[1], s[2]), velocity: Vector3::new(s[3], s[4], s[5]), acceleration: Vector3::new(s[6], s[7], s[8]), mu }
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
        let satellite = m.satellite(mu);
        if partials.is_null() {
            unsafe { *out.add(i) = measure(kind, &ctx.earth, &observer, &satellite, m.date).unwrap_or([f64::NAN; 2]) };
        } else {
            unsafe { *partials.add(i) = measure_with_derivatives(kind, &ctx.earth, &observer, &satellite, m.date).unwrap_or([[f64::NAN; 7]; 2]) };
        }
    }
    0
}

/// Which of `n` measurements to keep: those whose satellite is not below the elevation `threshold` (rad) if `limits` is null, or else those whose `observed`
/// values differ from the expected ones by no more than their two `limits`. `keep` gets 1 or 0, or -1 where Orekit finds no orbit. Returns 1 for an unknown kind.
/// # Safety
/// `items` and `keep` must point to `n` items, and so must `observed` and `limits` unless they are null.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_filter_measurements(ctx: &Context, radius: f64, flattening: f64, mu: f64, n: usize, items: *const Measurement, threshold: f64, observed: *const [f64; 2],
    limits: *const [f64; 2], keep: *mut i32) -> i32 {
    for i in 0..n {
        let m = unsafe { &*items.add(i) };
        let (Some(kind), earth) = (m.kind(), Ellipsoid { radius, flattening }) else { return 1 };
        let kept = if limits.is_null() { Some(is_above(threshold, &ctx.earth, &Station::new(&earth, m.station[0], m.station[1], m.station[2]), &[m.satellite(mu)])) }
            else { is_close(unsafe { *observed.add(i) }, unsafe { *limits.add(i) }, kind, &ctx.earth, &m.observer(earth), &m.satellite(mu), m.date) };
        unsafe { *keep.add(i) = kept.map_or(-1, i32::from) };
    }
    0
}
