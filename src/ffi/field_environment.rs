//! Air density and the geoid with derivatives for the Java side.
use super::environment::{dtm2000_indices, jacchia_bowman_indices};
use super::field_frames::epoch;
use super::field_weather::perhaps;
use super::fields::{for_kind, Numbers, Results, Row};
use super::Context;
use crate::atmosphere::gradient::{dtm2000, field_wind, jb2008};
use crate::atmosphere::msis::Seasons;
use crate::atmosphere::{jacchia_bowman, Activities, Atmosphere, Known, SpaceWeather};
use crate::bodies::Ephemeris;
use crate::ccsds::Motion;
use crate::ellipsoid::field::FieldGeodetic;
use crate::ellipsoid::Ellipsoid;
use crate::frames::{between, Chain, FieldKinematicTransform, FieldStaticTransform, FieldTransform, FullTransform};
use crate::geoid::Geoid;
use crate::math::field_line::FieldLine;
use crate::math::Vector3;
use crate::propagation::GravityWork;
use crate::time::FieldEpoch;
use super::slice;

/// What the date is shifted by, a position, a place, a modified Julian day with the longitude and latitude of the Sun, an hour angle, and two points of a line with one close to it.
const GIVEN: usize = 1 + 3 + 3 + 3 + 1 + 9;
/// The density at the position, those of JB2008 and DTM2000 at the place, each after whether there is one; the velocity of the air; both ways over the geoid, and where the line meets it.
const RESULTS: usize = 2 + 2 + 2 + 3 + 3 + 3 + 4;

/// What has no derivatives: the model as in [`super::environment::orekit_rs_density_gradient`], whether the positions are in GCRF, a day of the year, the indices of JB2006 and JB2008, the settings of the
/// models without any, and both magnetic indices of DTM2000, which has the first two others in common with JB2008.
#[repr(C)]
pub struct Sky { model: i32, inertial: i32, day: i64, indices: [f64; 9], settings: [f64; 3], kp: [f64; 2] }

/// The two frames of the comparison: the one that turns with the Earth is right below GCRF.
const GCRF: bool = false;
const EARTH: bool = true;
/// The change between them as Orekit's tree of frames gives it. It joins each way with the change that does nothing, which adds zeros: the inverse of `down` alone has
/// derivatives of -0.0 in its rate where Orekit has 0.0, and once in some 100,000 derivatives of the velocity of the air at a fixed place this shows.
fn in_tree<C: Chain>(from: bool, to: bool, down: C) -> C { between(from, to, |frame| (frame == EARTH).then_some(GCRF), |_| down) }

/// How many numbers [`orekit_rs_field_environment`] takes (`what` 0) and gives (1) for each item.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_field_environment_count(what: i32) -> usize { [GIVEN, RESULTS].get(what as usize).copied().unwrap_or(0) }

/// Air density and points over the geoid for `n` items. JB2008 and DTM2000 at the place take the same indices as the model. Returns 1 for an unknown model.
/// # Safety
/// The arrays must have as many items as said, with as many numbers in each as [`orekit_rs_field_environment_count`] says.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_field_environment(ctx: &Context, ephemeris: &Ephemeris, weather: &SpaceWeather, geoid: &Geoid, kind: i32, n: usize, x: *const f64, dates: *const [i64; 2], skies: *const Sky,
        radius: f64, flattening: f64, out: *mut f64) -> i32 {
    #[allow(clippy::too_many_arguments)]
    unsafe fn all<T: Row>(ctx: &Context, ephemeris: &Ephemeris, weather: &SpaceWeather, geoid: &Geoid, n: usize, x: *const f64, dates: *const [i64; 2], skies: *const Sky, ellipsoid: Ellipsoid, out: *mut f64) -> i32 {
        let [given, results] = [GIVEN, RESULTS].map(|size| size * T::SIZE);
        let (x, dates, skies) = unsafe { (slice::from_raw_parts(x, n * given), slice::from_raw_parts(dates, n), slice::from_raw_parts(skies, n)) };
        let (mut seasons, mut work) = (Seasons::default(), GravityWork::default());
        for (i, out) in unsafe { slice::from_raw_parts_mut(out, n * results) }.chunks_exact_mut(results).enumerate() {
            let (mut r, mut x) = (Results(out), Numbers(&x[i * given..][..given]));
            let Sky { model, inertial, day, indices, settings: k, kp } = &skies[i];
            let (jacchia, dtm) = (jacchia_bowman_indices(indices), dtm2000_indices(&[indices[0], indices[1], kp[0], kp[1]]));
            let inertial = *inertial != 0;
            let date = FieldEpoch::<T>::from(epoch(dates[i])).shifted_by(x.next());
            let p = x.vector();
            let [latitude, longitude, altitude]: [T; 3] = x.some();
            let place = FieldGeodetic::normalized(latitude, longitude, altitude);
            let ([mjd, sun_longitude, sun_latitude, hour_angle], [first, second, close]) = (x.some(), [x.vector(), x.vector(), x.vector()]);
            let atmosphere = match model {
                0 | 1 => {
                    let version = if *model == 0 { jacchia_bowman::Version::Jb2006 } else { jacchia_bowman::Version::Jb2008 };
                    Atmosphere::JacchiaBowman { version, ephemeris, activity: Known::Always(jacchia) }
                }
                2 => Atmosphere::Dtm2000 { ephemeris, activity: Known::Always(dtm) },
                3 => Atmosphere::HarrisPriester { ephemeris, exponent: k[0] },
                4 => Atmosphere::Exponential { density: k[0], altitude: k[1], scale: k[2] },
                5 => Atmosphere::Nrlmsise00(Activities::Measured(weather)),
                _ => return 1,
            };
            // the frame of the comparison, which turns with a constant rate around each date
            let spin = ctx.earth.gcrf_to_itrf(date.date, None);
            let still = FieldTransform::fixed(&FullTransform { turn: Motion { rotation: spin.rotation, rate: spin.rate, acceleration: Vector3::ZERO }, ..FullTransform::IDENTITY });
            let turn = if date.has_zero_field() { still } else { still.shifted_by(date.shift) };
            let (away, fixed) = (turn.kinematic(), turn.at_rest());
            let to_earth = if date.has_zero_field() { FieldStaticTransform::fixed(&in_tree(GCRF, EARTH, fixed.plain())) } else { in_tree(GCRF, EARTH, fixed) };
            let density = if inertial { atmosphere.field_density_in_gcrf(&ctx.earth, &ellipsoid, &date, p, &to_earth, &mut seasons) }
                else { atmosphere.field_density(&ctx.earth, &ellipsoid, &date, p, &to_earth, &mut seasons) };
            perhaps(density.map(|d| [d]), &mut r);
            perhaps(jb2008(&ctx.earth.utc, mjd, [sun_longitude, sun_latitude], &place, &jacchia).map(|d| [d]), &mut r);
            let season = crate::atmosphere::dtm2000::Season::new(*day as i32);
            perhaps(dtm2000(&season, &place, hour_angle, &dtm).map(|d| [d]), &mut r);
            // without derivatives Orekit takes the plain change of frame, which has other signs of zero
            let to = if inertial { GCRF } else { EARTH };
            r.vector(field_wind(&if date.has_zero_field() { FieldKinematicTransform::fixed(&in_tree(EARTH, to, away.plain())) } else { in_tree(EARTH, to, away) }, p));
            let over = geoid.field_geodetic(if inertial { to_earth.position(p) } else { p }, &mut work);
            r.all([over.latitude, over.longitude, over.altitude]);
            r.vector(geoid.field_position(&place, &mut work));
            let line = FieldLine::through(first, second);
            perhaps(line.and_then(|l| geoid.field_intersection(&l, close, inertial.then_some(&to_earth), &mut work)).map(|p| [p.latitude, p.longitude, p.altitude]), &mut r);
            r.end();
        }
        0
    }
    unsafe { for_kind!(kind, all(ctx, ephemeris, weather, geoid, n, x, dates, skies, Ellipsoid { radius, flattening }, out)) }
}
