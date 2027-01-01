//! Messages written piece by piece or from other files. All functions that return a text give null if there is nothing to say, or an error message in the
//! place of the text, both to be read with `orekit_rs_ccsds_text_length` and `orekit_rs_ccsds_text_take`.
use super::ccsds::{style, times, Text};
use super::ephemeris::{copy_text, Kind};
use super::errors::said;
use super::Context;
use crate::ccsds::{File, Motion, Source, Span, Stream};
use crate::ellipsoid::Ellipsoid;
use crate::errors::Error;
use crate::ephemeris::Point;
use crate::time::Epoch;
use std::ptr::null_mut;
use super::slice;

fn boxed(text: Result<String, Error>) -> *mut Text { Box::into_raw(Box::new(text.map_err(said))) }

fn problem(done: Result<(), Error>) -> *mut Text { match done { Ok(()) => null_mut(), Err(e) => boxed(Err(e)) } }

fn ellipsoid([radius, flattening]: [f64; 2]) -> Option<Ellipsoid> { (!radius.is_nan()).then_some(Ellipsoid { radius, flattening }) }

unsafe fn text<'a>(from: *const u8, len: usize) -> Option<&'a str> { if from.is_null() { None } else { std::str::from_utf8(unsafe { slice::from_raw_parts(from, len) }).ok() } }

/// Starts a message like the template, an OEM, OCM or AEM, in one of the formats of `orekit_rs_ccsds_write`, for data from a file between two `dates`, or, if
/// that is null, for data that are computed. `body` has the equatorial radius (m) and the flattening for geodetic coordinates, or NaN. `mission` may be null, see `ccsds::Times`. Returns null on failure, with the reason in `message` and its length.
/// # Safety
/// `dates` must be null or point to two dates, `message` must point to `room` bytes, and the context must outlive the stream.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_stream_new(ctx: &'static Context, template: &File, format: i32, body: &[f64; 2], mission: Option<&Epoch>, dates: *const [Epoch; 2],
    message: *mut u8, room: usize, message_len: &mut usize) -> *mut Stream<'static> {
    let (style, times, body) = (style(format, 0.0), times(ctx, mission), ellipsoid(*body));
    let made = match unsafe { dates.as_ref() } { None => Stream::new(template, style, times, body), Some(d) => Stream::of_file(template, style, times, body, *d) };
    match made {
        Ok(stream) => Box::into_raw(Box::new(stream)),
        Err(e) => { *message_len = unsafe { copy_text(&said(e), message, room) }.min(room); null_mut() }
    }
}

/// # Safety
/// `stream` must come from `orekit_rs_stream_new` and not be used afterwards.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_stream_free(stream: *mut Stream<'static>) { if !stream.is_null() { drop(unsafe { Box::from_raw(stream) }); } }

/// Dates of a segment, points for one interpolation, negative if the data do not come from a file, and gravitational parameter (m³/s²).
#[repr(C)]
pub struct Bounds { start: Epoch, stop: Epoch, samples: i64, mu: f64 }

/// Starts a segment with the name of its frame, or null for that of the template, and that of the interpolation of attitudes, or null.
/// # Safety
/// `frame` and `method` must be null or point to as many bytes as their lengths say.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_stream_start(stream: &mut Stream<'static>, bounds: &Bounds, frame: *const u8, frame_len: usize, method: *const u8, method_len: usize) -> *mut Text {
    let (frame, method) = unsafe { (text(frame, frame_len), text(method, method_len)) };
    problem(stream.start(&Span { frame, start: bounds.start, stop: bounds.stop, samples: (bounds.samples >= 0).then_some(bounds.samples), method, mu: bounds.mu }))
}

/// Adds `n` states.
/// # Safety
/// `points` must point to `n` states.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_stream_points(stream: &mut Stream<'static>, n: usize, points: *const Point, accelerations: i32) -> *mut Text {
    problem(stream.points(unsafe { slice::from_raw_parts(points, n) }, accelerations != 0))
}

/// Adds `n` attitudes: quaternion with the scalar first, rate (rad/s) and acceleration.
/// # Safety
/// `epochs` must point to `n` dates and `motions` to `n` times 10 numbers.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_stream_attitudes(stream: &mut Stream<'static>, n: usize, epochs: *const Epoch, motions: *const [f64; 10]) -> *mut Text {
    let (epochs, motions) = unsafe { (slice::from_raw_parts(epochs, n), slice::from_raw_parts(motions, n)) };
    problem(stream.attitudes(epochs.iter().zip(motions).map(|(e, m)| (*e, Motion::from_slice(m)))))
}

#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_stream_end(stream: &mut Stream<'static>) -> *mut Text { problem(stream.end()) }

/// The text since the last call.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_stream_take(stream: &mut Stream<'static>) -> *mut Text { boxed(stream.take()) }

/// The rest of the text; the stream does not exist any more.
/// # Safety
/// `stream` must come from `orekit_rs_stream_new` and not be used afterwards.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_stream_close(stream: *mut Stream<'static>) -> *mut Text {
    if stream.is_null() { return std::ptr::null_mut(); }
    boxed(unsafe { Box::from_raw(stream) }.close())
}

/// A whole message like the template with the data of its satellite in an OEM or AEM, or else in the ephemeris file `other`.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_stream_whole(ctx: &Context, template: &File, message: Option<&File>, other: Option<&Kind>, format: i32, body: &[f64; 2], mission: Option<&Epoch>, mu: f64) -> *mut Text {
    let source = match (message, other) {
        (Some(File::Oem(m)), _) => Source::Oem(m),
        (Some(File::Aem(m)), _) => Source::Attitudes(m),
        (None, Some(Kind::Oem(m))) => Source::Oem(m),
        (None, Some(file)) => Source::Orbits(file.file()),
        _ => return boxed(Err(Error::refused("the data must come from an OEM, an AEM or another ephemeris file"))),
    };
    boxed(Stream::whole(template, source, style(format, 0.0), times(ctx, mission), ellipsoid(*body), mu))
}
