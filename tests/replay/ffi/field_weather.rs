//! Weather with derivatives for the Java side.
use super::environment::humidity;
use super::field_frames::epoch;
use super::fields::{for_kind, Numbers, Results, Row};
use super::troposphere::GivenAir;
use super::Context;
use crate::ellipsoid::field::FieldGeodetic;
use crate::troposphere::{Air, Climate, FieldArrival, Weather};
use super::slice;

/// A place (latitude, longitude and altitude) and what the date is shifted by, weather, and a relative humidity.
const GIVEN: usize = 4 + 6 + 1;
/// Weather from the source, the coefficients and gradients of a grid; the pressure of water vapour, and the weather brought to the altitude of the place. Before each is whether there is a result.
const RESULTS: usize = 7 + 3 + 5 + 2 + 7;

/// How many numbers [`orekit_rs_field_weather`] takes (`what` 0) and gives (1) for each item.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_field_weather_count(what: i32) -> usize { [GIVEN, RESULTS].get(what as usize).copied().unwrap_or(0) }

pub(super) fn arrival<'a, T: Row>(ctx: &'a Context, date: [i64; 2], x: &mut Numbers) -> FieldArrival<'a, T> {
    let [latitude, longitude, altitude, shift] = x.some();
    FieldArrival { utc: &ctx.earth.utc, date: crate::time::FieldEpoch::from(epoch(date)).shifted_by(shift), point: FieldGeodetic::normalized(latitude, longitude, altitude) }
}

/// 1 and the numbers, or 0 and as many that are none.
pub(super) fn perhaps<T: Row, const N: usize>(all: Option<[T; N]>, r: &mut Results) {
    r.put(if all.is_some() { T::ONE } else { T::ZERO });
    r.all(all.unwrap_or([T::from(f64::NAN); N]));
}

fn weather<T: Row>(w: Option<Weather<T>>, r: &mut Results) {
    perhaps(w.map(|w| [w.altitude, w.pressure, w.temperature, w.vapor, w.mean_temperature, w.decrease]), r);
}

/// Weather for `n` places and dates, each from a source of its own, and what is computed from given weather with the formula `humidity` of the source. Returns 1 if something is unknown.
/// # Safety
/// The arrays must have as many items as said, with as many numbers in each as [`orekit_rs_field_weather_count`] says, and the sources must point to what they need.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_field_weather(ctx: &Context, kind: i32, n: usize, x: *const f64, dates: *const [i64; 2], sources: *const GivenAir, out: *mut f64) -> i32 {
    unsafe fn all<T: Row>(ctx: &Context, n: usize, x: *const f64, dates: *const [i64; 2], sources: *const GivenAir, out: *mut f64) -> i32 {
        let [given, results] = [GIVEN, RESULTS].map(|size| size * T::SIZE);
        let (x, dates, sources) = unsafe { (slice::from_raw_parts(x, n * given), slice::from_raw_parts(dates, n), slice::from_raw_parts(sources, n)) };
        for (i, out) in unsafe { slice::from_raw_parts_mut(out, n * results) }.chunks_exact_mut(results).enumerate() {
            let (mut r, mut x) = (Results(out), Numbers(&x[i * given..][..given]));
            let a: FieldArrival<T> = arrival(ctx, dates[i], &mut x);
            let (Some(air), Some(humidity)) = (unsafe { sources[i].air(None) }, humidity(sources[i].humidity)) else { return 1 };
            weather(air.field_at(&a), &mut r);
            // other sources have no coefficients
            let none = T::from(f64::NAN);
            let climate = if let Air::Gpt(grid) = air { grid.field_at(a.utc, &a.date, &a.point) } else { Some(Climate { weather: Weather::fixed(&Weather::standard()), a: [none; 2], gradients: [none; 4] }) };
            perhaps(climate.map(|c| c.a), &mut r);
            let without = matches!(air, Air::Gpt(grid) if !grid.has_gradients());
            perhaps(climate.map(|c| c.gradients).or(without.then_some([none; 4])), &mut r);
            let [altitude, pressure, temperature, vapor, mean_temperature, decrease] = x.some();
            let given = Weather { altitude, pressure, temperature, vapor, mean_temperature, decrease };
            perhaps(humidity.field_vapor(pressure, temperature, x.next()).map(|v| [v]), &mut r);
            weather(given.field_at_altitude(a.point.altitude, humidity), &mut r);
            r.end();
        }
        0
    }
    unsafe { for_kind!(kind, all(ctx, n, x, dates, sources, out)) }
}
