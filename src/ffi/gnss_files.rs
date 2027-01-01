//! Files with GNSS observations and what goes with them. All kinds share one handle: small things are given as text, large tables in place.
use super::errors::{keep, said};
use crate::errors::Error;
use super::Context;
use crate::gnss::antenna::AntennaFile;
use crate::gnss::clock::ClockFile;
use crate::gnss::combination::{Combination, Combined};
use crate::gnss::custom::{Definitions, Measured, ScaleOf, Signal, TypeOf};
use crate::gnss::observation::{uncompress_as, Observations};
use crate::gnss::sinex::{BiasFile, Sinex};
use crate::gnss::{push_decimal, push_scientific, NavigationFile, ObsType, ReceiverClock, Records};
use crate::math::Vector3;
use crate::reading::Reading;
use crate::time::{Epoch, TimeOffset};
use super::slice;

pub enum GnssFile { Observations(Box<Observations>), Clocks(Box<ClockFile>), Antennas(AntennaFile), Stations(Box<Sinex>), Biases(Box<BiasFile>), Navigation(Box<NavigationFile>) }

/// Types of observations and time scales that a program defines itself, as text with a line for each and tabs between the fields:
/// - `type`, name in the file, own name, number of what it measures, tracking code or nothing, signals separated by commas: letter of the system, name, bits of the ratio as hexadecimal number;
/// - `scale`, letter of a system, name, and seconds and attoseconds ahead of TAI, or `utc` or `glonass`;
/// - `system`, name in the file, own name, and the same.
struct Own<'a>(std::borrow::Cow<'a, str>);

impl Own<'_> {
    unsafe fn read(bytes: *const u8, len: usize) -> Option<Self> { if bytes.is_null() { None } else { Some(Self(unsafe { text(bytes, len) })) } }

    /// The other fields of a line.
    fn find(&self, table: &str, name: &str) -> Option<Vec<&str>> {
        self.0.lines().map(|l| l.split('\t')).find_map(|mut l| (l.next()? == table && l.next()? == name).then(|| l.collect()))
    }

    fn type_of(&self, name: &str) -> Option<TypeOf> {
        let [name, measured, code, signals] = self.find("type", name)?[..] else { return None };
        let signal = |s: &str| {
            let mut parts = s.split(' ');
            let system = *parts.next()?.as_bytes().first()?;
            Some(Signal { system, name: parts.next()?.as_bytes().try_into().ok()?, ratio: f64::from_bits(u64::from_str_radix(parts.next()?, 16).ok()?) })
        };
        Some(TypeOf { name: ObsType::parse(name)?, measured: Measured::from_id(measured.parse().ok()?)?, code: code.bytes().next().unwrap_or(0),
            signals: signals.split_terminator(',').map(signal).collect::<Option<_>>()? })
    }

    fn scale(&self, table: &str, name: &str) -> Option<(String, ScaleOf)> {
        let fields = self.find(table, name)?;
        let scale = match fields[1..] {
            ["utc"] => ScaleOf::Utc,
            ["glonass"] => ScaleOf::Glonass,
            [seconds, attos] => ScaleOf::Offset(TimeOffset { seconds: seconds.parse().ok()?, attos: attos.parse().ok()? }),
            _ => return None,
        };
        Some((fields[0].to_string(), scale))
    }
}

unsafe fn text<'a>(text: *const u8, len: usize) -> std::borrow::Cow<'a, str> { String::from_utf8_lossy(unsafe { slice::from_raw_parts(text, len) }) }

/// Copies as much of a text as fits, and returns its whole length.
pub(super) unsafe fn give(from: &str, out: *mut u8, room: usize) -> i64 {
    unsafe { std::ptr::copy_nonoverlapping(from.as_ptr(), out, from.len().min(room)); }
    from.len() as i64
}

/// Writes the text of an error cut to `room` bytes, with a zero after it, and keeps the error.
pub(super) unsafe fn explain(why: impl Into<Error>, reason: *mut u8, room: usize) {
    let why = said(why.into());
    if room > 0 { unsafe { give(&why, reason, room - 1); *reason.add(why.len().min(room - 1)) = 0; } }
}

/// Reads a file; `kind` is 0 for RINEX observations, plain or Hatanaka compressed, 1 for RINEX clocks,
/// 2 for ANTEX, 3 for SINEX, 4 for SINEX biases (several of these two, or one, with a zero between them) and 5 for RINEX navigation files. On failure returns null and writes the reason, cut to
/// `room` bytes and followed by a zero, to `reason`. `own` are types and scales of the program for observations and clocks, see [`Own`], or null. `how` says how to read and takes the problems, null to read strictly.
/// # Safety
/// `bytes` must point to `len` bytes, `own` to `own_len` and `reason` to `room` bytes.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_gnss_file_read(ctx: &Context, kind: i32, bytes: *const u8, len: usize, own: *const u8, own_len: usize, reason: *mut u8, room: usize,
    how: Option<&mut Reading>) -> *mut GnssFile {
    let mut strict = Reading::strict();
    let how = how.unwrap_or(&mut strict);
    let (text, utc) = (unsafe { text(bytes, len) }, &ctx.earth.utc);
    let own = unsafe { Own::read(own, own_len) };
    let [types, scales, systems] = [&own; 3];
    let (types, scales, systems) = (|name: &str| types.as_ref()?.type_of(name), |system: u8| scales.as_ref()?.scale("scale", (system as char).encode_utf8(&mut [0; 4])), |name: &str| systems.as_ref()?.scale("system", name));
    let definitions = Definitions { types: &types, scales: &scales, systems: &systems };
    let definitions = own.is_some().then_some(&definitions);
    let file = match kind {
        0 => Observations::read(&text, utc, definitions, how).map(|f| GnssFile::Observations(Box::new(f))),
        1 => ClockFile::read(&text, utc, definitions, how).map(|f| GnssFile::Clocks(Box::new(f))),
        2 => AntennaFile::read(&text, how).map(GnssFile::Antennas),
        3 => Sinex::read(text.split('\0'), utc, how).map(|f| GnssFile::Stations(Box::new(f))),
        4 => BiasFile::read(text.split('\0'), utc, how).map(|f| GnssFile::Biases(Box::new(f))),
        5 => NavigationFile::read(&text, utc, super::gnss::last_day(ctx), how).map(|f| GnssFile::Navigation(Box::new(f))),
        _ => Err(Error::refused("unknown kind of file")),
    };
    match file {
        Ok(file) => Box::into_raw(Box::new(file)),
        Err(why) => { unsafe { explain(why, reason, room); } std::ptr::null_mut() }
    }
}

/// # Safety
/// `file` must come from `orekit_rs_gnss_file_read` and not be used afterwards.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_gnss_file_free(file: *mut GnssFile) { if !file.is_null() { drop(unsafe { Box::from_raw(file) }); } }

/// Writes the contents of the file apart from its tables as text, see `gnss::Records`, cut to `room` bytes. Returns the length of the whole text.
/// # Safety
/// `out` must point to `room` bytes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_gnss_file_describe(file: &GnssFile, out: *mut u8, room: usize) -> i64 {
    let Records(text) = match file {
        GnssFile::Observations(f) => f.describe(),
        GnssFile::Clocks(f) => f.describe(),
        GnssFile::Antennas(f) => f.describe(),
        GnssFile::Stations(f) => f.describe(),
        GnssFile::Biases(f) => f.describe(),
        GnssFile::Navigation(f) => f.describe(),
    };
    unsafe { give(&text, out, room) }
}

/// A table of the file, which stays valid as long as the file; writes its size in bytes. Observations have 0 epochs, 1 events, 2 satellites
/// of the rows, 3 starts of the rows, 4 values, 5 flags; clocks have 0 lines and 1 values;
/// navigation files have 0 messages with Keplerian elements, 1 those of GLONASS, 2 those of SBAS, and 3 to 5 the `gnss::Details` and the like that go with them.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_gnss_file_table(file: &GnssFile, table: i32, size: &mut i64) -> *const u8 {
    fn whole<T>(items: &[T]) -> (*const u8, usize) { (items.as_ptr().cast(), size_of_val(items)) }
    let (start, bytes) = match (file, table) {
        (GnssFile::Observations(f), 0) => whole(&f.epochs),
        (GnssFile::Observations(f), 1) => whole(&f.events),
        (GnssFile::Observations(f), 2) => whole(&f.satellites),
        (GnssFile::Observations(f), 3) => whole(&f.starts),
        (GnssFile::Observations(f), 4) => whole(&f.values),
        (GnssFile::Observations(f), 5) => whole(&f.flags),
        (GnssFile::Clocks(f), 0) => whole(&f.lines),
        (GnssFile::Clocks(f), 1) => whole(&f.values),
        (GnssFile::Navigation(f), 0) => whole(&f.messages.broadcasts),
        (GnssFile::Navigation(f), 1) => whole(&f.messages.glonass),
        (GnssFile::Navigation(f), 2) => whole(&f.messages.sbas),
        (GnssFile::Navigation(f), 3) => whole(&f.details),
        (GnssFile::Navigation(f), 4) => whole(&f.glonass),
        (GnssFile::Navigation(f), 5) => whole(&f.sbas),
        _ => (std::ptr::null(), 0),
    };
    *size = bytes as i64;
    start
}

/// Sets the format version in which a RINEX file is written.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_gnss_file_set_version(file: &mut GnssFile, version: f64) {
    match file {
        GnssFile::Observations(f) => f.header.version = version,
        GnssFile::Clocks(f) => f.header.version = version,
        GnssFile::Navigation(f) => f.header.version = version,
        _ => {}
    }
}

/// Writes a RINEX file. The clock of the receiver, for observations, is a polynomial of the time (s) since a date
/// with `terms` coefficients, or none. Returns the text, to be freed with `orekit_rs_text_free`, and its length; on failure null, and the
/// reason, cut to `room` bytes and followed by a zero. `own` are time scales of the program for observations, see [`Own`], or null.
/// # Safety
/// `clock` must point to `terms` numbers, `own` to `own_len` and `reason` to `room` bytes.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_gnss_file_write(ctx: &Context, file: &GnssFile, reference: &Epoch, clock: *const f64, terms: usize, own: *const u8, own_len: usize, length: &mut i64, reason: *mut u8,
    room: usize) -> *mut u8 {
    let clock = if terms == 0 { &[] } else { unsafe { slice::from_raw_parts(clock, terms) } };
    let bias = |date: Epoch| { let t = date.since(*reference); clock.iter().rev().copied().reduce(|sum, c| t * sum + c).unwrap_or(0.0) };
    let utc = &ctx.earth.utc;
    let text = match file {
        GnssFile::Observations(f) => {
            let clock: Option<ReceiverClock> = if terms > 0 { Some(&bias) } else { None };
            match unsafe { Own::read(own, own_len) } {
                Some(own) => f.write_with(utc, clock, &|system| own.scale("scale", (system as char).encode_utf8(&mut [0; 4]))),
                None => f.write(utc, clock),
            }
        }
        GnssFile::Clocks(f) => f.write(utc),
        GnssFile::Navigation(f) => f.write(utc, super::gnss::last_day(ctx)),
        _ => Err(Error::refused("files of this kind cannot be written")),
    };
    unsafe { hand_over(text, length, reason, room) }
}

/// Gives a text to the caller, or the reason why there is none.
/// # Safety
/// `reason` must point to `room` bytes.
pub(super) unsafe fn hand_over(text: Result<String, impl Into<Error>>, length: &mut i64, reason: *mut u8, room: usize) -> *mut u8 {
    match text {
        Ok(text) => { *length = text.len() as i64; Box::into_raw(text.into_boxed_str().into_boxed_bytes()).cast() }
        Err(why) => { unsafe { explain(why, reason, room); } std::ptr::null_mut() }
    }
}

/// # Safety
/// `text` must be a text of `length` bytes from this library and not be used afterwards.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_text_free(text: *mut u8, length: usize) { if !text.is_null() { drop(unsafe { Box::from_raw(std::ptr::slice_from_raw_parts_mut(text, length)) }); } }

/// Writes numbers with the quick formatters, a line for each: in `width` characters with `precision` digits after the point, or with an
/// exponent if `precision` is negative (`-` if that is not possible). Returns the length of the text, of which `room` bytes are written.
/// # Safety
/// `values` must point to `n` numbers and `out` to `room` bytes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_format(width: i32, precision: i32, n: usize, values: *const f64, out: *mut u8, room: usize) -> i64 {
    let mut text = String::new();
    for &x in unsafe { slice::from_raw_parts(values, n) } {
        if precision >= 0 { push_decimal(&mut text, x, width as usize, precision as usize); }
        else if push_scientific(&mut text, x, width as usize).is_none() { text.push('-'); }
        text.push('\n');
    }
    unsafe { give(&text, out, room) }
}

/// Uncompresses a Hatanaka compressed file into `out`, cut to `room` bytes. Returns the length of the whole text, or -1 after writing the
/// reason, followed by a zero, to `out`. `how` is as for `orekit_rs_gnss_file_read`; its problems from before are forgotten.
/// # Safety
/// `bytes` must point to `len` bytes and `out` to `room` bytes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_hatanaka(bytes: *const u8, len: usize, out: *mut u8, room: usize, how: Option<&mut Reading>) -> i64 {
    let mut strict = Reading::strict();
    let how = how.unwrap_or(&mut strict);
    how.clear();
    match uncompress_as(&unsafe { text(bytes, len) }, how) {
        Ok(text) => unsafe { give(&text, out, room) },
        Err(why) => { unsafe { explain(why, out, room); } -1 }
    }
}

/// Bias, rate and acceleration of clock number `clock` at `n` dates (seconds and attoseconds), interpolated through `samples` lines; NaN
/// where there is no value. Returns 0, or -1 if this is not a file with clocks.
/// # Safety
/// `dates` must point to 2 * `n` numbers and `out` to 3 * `n`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_clock_offsets(file: &GnssFile, clock: usize, samples: usize, dates: *const i64, n: usize, out: *mut f64) -> i32 {
    let GnssFile::Clocks(file) = file else { return -1 };
    let (dates, out) = unsafe { (slice::from_raw_parts(dates.cast::<[i64; 2]>(), n), slice::from_raw_parts_mut(out.cast::<[f64; 3]>(), n)) };
    for (o, &[seconds, attos]) in out.iter_mut().zip(dates) {
        *o = file.offset(clock, samples, Epoch(TimeOffset { seconds, attos })).unwrap_or([f64::NAN; 3]);
    }
    0
}

/// The clock of the receiver of a file with observations at `n` dates, like `orekit_rs_clock_offsets`, with `points` offsets for one interpolation. Returns 1 if there is none.
/// # Safety
/// `dates` must point to `n` dates and `out` to `n` times 3 numbers.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_receiver_clock(file: &GnssFile, points: usize, n: usize, dates: *const Epoch, out: *mut [f64; 3]) -> i32 {
    let GnssFile::Observations(file) = file else { return -1 };
    let Some(clock) = file.clock(points) else { return 1 };
    let (dates, out) = unsafe { (slice::from_raw_parts(dates, n), slice::from_raw_parts_mut(out, n)) };
    for (o, &date) in out.iter_mut().zip(dates) { *o = clock.offset(&date.into()).map_or([f64::NAN; 3], |c| [c.bias, c.rate, c.acceleration]); }
    0
}

/// The last rows, plus one, of the satellites that a file with observations has together, up to `room` of them. Returns how many there are.
/// # Safety
/// `out` must point to `room` numbers.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_observed_together(file: &GnssFile, out: *mut i64, room: usize) -> i64 {
    let GnssFile::Observations(file) = file else { return -1 };
    let all = file.together();
    for (i, rows) in all.iter().enumerate().take(room) { unsafe { out.add(i).write(rows.end as i64); } }
    all.len() as i64
}

/// Joins `n` files with clocks into one, see `ClockFile::splice`. On failure returns null and writes the reason like `orekit_rs_gnss_file_read`.
/// # Safety
/// `files` must point to `n` files and `reason` to `room` bytes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_clock_splice(files: *const &GnssFile, n: usize, max_gap: f64, reason: *mut u8, room: usize) -> *mut GnssFile {
    let clocks = unsafe { slice::from_raw_parts(files, n) }.iter().map(|f| if let GnssFile::Clocks(f) = f { Some(ClockFile::clone(f)) } else { None });
    match clocks.collect::<Option<Vec<_>>>().ok_or_else(|| Error::refused("not a file with clocks")).and_then(|files| ClockFile::splice(&files, max_gap)) {
        Ok(file) => Box::into_raw(Box::new(GnssFile::Clocks(Box::new(file)))),
        Err(why) => { unsafe { explain(why, reason, room); } std::ptr::null_mut() }
    }
}

/// Phase center variations of pattern number `pattern` in `n` directions (x, y, z); NaN where there is none. Returns 0, or -1 if there is no
/// such pattern.
/// # Safety
/// `directions` must point to 3 * `n` numbers and `out` to `n`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_antenna_variations(file: &GnssFile, pattern: usize, directions: *const f64, n: usize, out: *mut f64) -> i32 {
    let GnssFile::Antennas(file) = file else { return -1 };
    let Some(pattern) = file.pattern(pattern) else { return -1 };
    let (directions, out) = unsafe { (slice::from_raw_parts(directions.cast::<[f64; 3]>(), n), slice::from_raw_parts_mut(out, n)) };
    for (o, &[x, y, z]) in out.iter_mut().zip(directions) { *o = pattern.variation(Vector3::new(x, y, z)).unwrap_or(f64::NAN); }
    0
}

/// Which entry holds at a date, -1 if none, with an error for those of a station: the eccentricity (`table` 0) or antenna (1) of station number `item` in a SINEX file, or the bias of
/// series number `item`.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_sinex_find(file: &GnssFile, table: i32, item: usize, seconds: i64, attos: i64) -> i32 {
    let date = Epoch(TimeOffset { seconds, attos });
    let found = match file {
        GnssFile::Stations(f) => f.find(table, item, date).map_err(keep).ok(),
        GnssFile::Biases(f) => f.series.get(item).and_then(|s| s.find(date)),
        _ => None,
    };
    found.map_or(-1, |i| i as i32)
}

/// Which entry Orekit gives from which date on, for the same tables: seconds, attoseconds and index, -1 for none. Writes at most `room` of them, and returns how many there are.
/// # Safety
/// `out` must have space for 3 * `room` numbers.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_sinex_like_orekit(file: &GnssFile, table: i32, item: usize, out: *mut i64, room: usize) -> i64 {
    let found = match file {
        GnssFile::Stations(f) => f.stations.get(item).map(|s| if table == 0 { s.eccentricities_like_orekit() } else { s.antennas_like_orekit() }),
        GnssFile::Biases(f) => f.series.get(item).map(|s| s.like_orekit()),
        _ => None,
    };
    let spans = found.map_or(Vec::new(), |t| t.into_spans());
    let out = unsafe { slice::from_raw_parts_mut(out.cast::<[i64; 3]>(), room) };
    for (o, (date, i)) in out.iter_mut().zip(&spans) { *o = [date.0.seconds, date.0.attos, i.map_or(-1, |i| i as i64)]; }
    spans.len() as i64
}

/// Index of the antenna of a satellite at a date, -1 if there is none, with an error.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_antenna_find(file: &GnssFile, system: u8, prn: i32, seconds: i64, attos: i64) -> i32 {
    let (GnssFile::Antennas(file), Ok(prn)) = (file, prn.try_into()) else { return -1 };
    let found = file.satellite(crate::gnss::SatId { system, prn }, Epoch(TimeOffset { seconds, attos }));
    found.map_err(keep).ok().and_then(|a| file.antennas.iter().position(|b| std::ptr::eq(a, b))).map_or(-1, |i| i as i32)
}

/// Index of the pattern of an antenna for a signal, whose name has `len` bytes, -1 if there is none, with an error.
/// # Safety
/// `signal` must point to `len` bytes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_antenna_pattern(file: &GnssFile, antenna: usize, signal: *const u8, len: usize) -> i32 {
    let GnssFile::Antennas(file) = file else { return -1 };
    let Some(antenna) = file.antennas.get(antenna) else { return -1 };
    let found = antenna.pattern(&String::from_utf8_lossy(unsafe { slice::from_raw_parts(signal, len) }));
    found.map_err(keep).ok().and_then(|p| antenna.patterns.iter().position(|q| std::ptr::eq(p, q))).map_or(-1, |i| i as i32)
}

/// Combinations of the observations of some rows, see `gnss::combination`: 0 geometry-free, 1 ionosphere-free, 2 narrow lane, 3 wide lane,
/// 4 Melbourne-Wubbena. Writes at most `room` of them, 24 bytes each, and returns how many there are; -1 if this is not a file with
/// observations or the kind is unknown.
/// # Safety
/// `out` must have space for `room` results.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_combinations(file: &GnssFile, kind: i32, first_row: usize, rows: usize, out: *mut Combined, room: usize) -> i64 {
    let (GnssFile::Observations(file), Some(kind)) = (file, Combination::from_id(kind)) else { return -1 };
    let mut found = Vec::new();
    file.combine(kind, first_row..first_row.saturating_add(rows), &mut found);
    unsafe { std::ptr::copy_nonoverlapping(found.as_ptr(), out, found.len().min(room)); }
    found.len() as i64
}
