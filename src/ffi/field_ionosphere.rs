//! Delays in the ionosphere with derivatives for the Java side.
use super::earth_models::Given;
use super::field_weather::{arrival, perhaps};
use super::fields::{for_kind, Numbers, Results, Row};
use super::Context;
use crate::coordinates::Triple;
use crate::ellipsoid::field::FieldGeodetic;
use crate::ellipsoid::{Ellipsoid, Geodetic};
use crate::ionosphere::{field_slant, Source};
use crate::math::Vector3;
use crate::troposphere::FieldArrival;
use super::slice;

/// A place (latitude, longitude and altitude) and what the date is shifted by, azimuth and elevation, the content of a layer, an Earth-fixed position, both ends of a signal seen from its base, a second place, and
/// an ionization level with a third place.
const GIVEN: usize = 4 + 2 + 1 + 3 + 6 + 3 + 4;
/// Whether there are delays from the position to a fixed one, those at two frequencies, and the same for a delay between both ends, for what the model tells at the first place, and for a density by NeQuick.
const RESULTS: usize = 3 + 2 + 2 + 2;

/// What has no derivatives: the other Earth-fixed position, the base of the signal and two frequencies (Hz).
#[repr(C)]
pub struct Fixed { position: Vector3, base: Geodetic, frequencies: [f64; 2] }

/// How many numbers [`orekit_rs_field_ionosphere`] takes (`what` 0) and gives (1) for each item.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_field_ionosphere_count(what: i32) -> usize { [GIVEN, RESULTS].get(what as usize).copied().unwrap_or(0) }

/// Delays for `n` signals, each by a source of its own. At the first place Klobuchar's model tells a delay, a layer how much longer the way through it is, and NeQuick the content up to the second place; others tell
/// nothing, and only NeQuick has densities. NeQuick is not asked for the second frequency. Returns 1 if a source cannot be used.
/// # Safety
/// The arrays must have as many items as said, with as many numbers in each as [`orekit_rs_field_ionosphere_count`] says, and the sources must point to what they need.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_field_ionosphere(ctx: &Context, kind: i32, n: usize, x: *const f64, dates: *const [i64; 2], sources: *const Given, radius: f64, flattening: f64, fixed: *const Fixed,
        out: *mut f64) -> i32 {
    unsafe fn all<T: Row>(ctx: &Context, n: usize, x: *const f64, dates: *const [i64; 2], sources: *const Given, earth: Ellipsoid, fixed: *const Fixed, out: *mut f64) -> i32 {
        let [given, results] = [GIVEN, RESULTS].map(|size| size * T::SIZE);
        let (x, dates) = unsafe { (slice::from_raw_parts(x, n * given), slice::from_raw_parts(dates, n)) };
        let (sources, fixed) = unsafe { (slice::from_raw_parts(sources, n), slice::from_raw_parts(fixed, n)) };
        for (i, out) in unsafe { slice::from_raw_parts_mut(out, n * results) }.chunks_exact_mut(results).enumerate() {
            let (mut r, mut x) = (Results(out), Numbers(&x[i * given..][..given]));
            let Fixed { position, base, frequencies } = fixed[i];
            let FieldArrival { date, point, .. }: FieldArrival<T> = arrival(ctx, dates[i], &mut x);
            let ([azimuth, elevation, content], moving, ends): (_, _, [_; 2]) = (x.some(), Triple(x.some()), [Triple(x.some()), Triple(x.some())]);
            let [latitude, longitude, altitude]: [T; 3] = x.some();
            let satellite = FieldGeodetic::normalized(latitude, longitude, altitude);
            let (level, place) = (x.next(), x.some());
            let Ok(message) = (unsafe { sources[i].message() }) else { return 1 };
            let Some(source) = (unsafe { sources[i].source(message.as_ref()) }) else { return 1 };
            let source = source.with(|_| content);
            let none = T::from(f64::NAN);
            let first = source.field_delay(&earth, &date, moving, position, frequencies[0]);
            let second = if let Source::NeQuick(..) = source { Some(none) } else { source.field_delay(&earth, &date, moving, position, frequencies[1]) };
            perhaps(first.zip(second).map(|(a, b)| [a, b]), &mut r);
            perhaps(source.field_path_delay(&earth, &date, &base, ends, frequencies[0]).map(|d| [d]), &mut r);
            perhaps(match source {
                Source::Klobuchar(k) => Some(k.field_delay(&date, &point, azimuth, elevation, frequencies[0])),
                Source::Layer { height, .. } => Some(field_slant(elevation, 6371e3, height)),
                Source::NeQuick(m, utc) => m.field_content(&m.day(utc, date.date), &point, &satellite),
                _ => Some(none),
            }.map(|v| [v]), &mut r);
            perhaps(if let Source::NeQuick(m, utc) = source { m.field_density_at_level(&m.day(utc, date.date), level, place) } else { Some(none) }.map(|v| [v]), &mut r);
            r.end();
        }
        0
    }
    unsafe { for_kind!(kind, all(ctx, n, x, dates, sources, Ellipsoid { radius, flattening }, fixed, out)) }
}
