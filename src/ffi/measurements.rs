//! Measurements from stations and between satellites.
use super::attitudes::lof;
use super::earth_models::Given;
use super::environment::{motions, refraction, Motion};
use super::errors::{forget, note};
use super::troposphere::GivenTroposphere;
use super::Context;
use crate::bodies::Ephemeris;
use crate::displacement::{Displacement, Loading, SolidTide};
use crate::frames::EarthShift;
use crate::ellipsoid::{Ellipsoid, Geodetic};
use crate::gnss::rtcm::Ionosphere;
use crate::gnss::antenna::Variations;
use crate::gnss::sinex::PostSeismic;
use crate::lof::Lof;
use crate::math::{Rotation, Vector3};
use crate::ground::Station;
use crate::measurements::{after_steps, is_above, is_close, measure_corrected, measure_corrected_with_parameters, measure_from_corrected, measure_from_corrected_with_derivatives, measure_link_corrected, measure_link_corrected_with_parameters};
use crate::measurements::{measure_link_with_derivatives, measure_with_derivatives, wind_up, Antenna, ByNumber, Clock, Correction, Corrections, Dipoles, Kind, Link, Now, Observer, OneWay, Satellite, Terms, WindUp, ZenithSpan, PARAMETERS};
use crate::time::{Epoch, TimeOffset};
use crate::troposphere::ZenithDelay;
use std::collections::hash_map::{Entry, HashMap};
use super::slice;

/// A correction of measurements, by number:
/// 0 the `troposphere`;
/// 1 refraction with `model` and `given` as for `orekit_rs_refraction`;
/// 2 the ionosphere by its `source` and the frequency (Hz), with `model` as the number of the content of a layer among those to be found, or -1;
/// 3 parallactic refraction by the height of the troposphere and the index;
/// 4 aberration by the velocity of the barycenter of the solar system, or by the ephemeris `planets` if that is not null;
/// 5 the clock on board by `mu`; 6 what flattening adds, by `mu`, the coefficient and the radius of the Earth;
/// 7 gravitational delay by `mu`;
/// 8 the phase centers of antennas, for each the center and the rotation from the local axes `lof` (an [`super::attitudes`] number and 1 for inertial ones), or from GCRF if that is -1, and `variations` of both or null;
/// 9 the troposphere by delays at zenith, `spans`;
/// 10 how the phase turns with the antennas, for each the two dipoles and the rotation from the local axes as for 8. Those with the same `model` remember the last angle together, and are like the first one of them.
#[repr(C)]
pub struct Effect { kind: i32, model: i32, lof: [[i32; 2]; 2], given: [f64; 20], troposphere: *const GivenTroposphere, source: Given, spans: *const Span, span_count: usize, variations: *const Varying, planets: *const Ephemeris }

/// A delay at zenith (m) that counts from a date, with a model that tells its hydrostatic part and the factors that bring it to the line of sight.
/// `found` is its number among those to be found, or -1.
#[repr(C)]
pub struct Span { since: Epoch, delay: f64, found: i64, model: GivenTroposphere }

/// Variations of a phase center: `rows` of `columns` numbers, one for each azimuth, or a single one that counts for all; `rows` is zero if there are none.
#[repr(C)]
pub struct Varying { start: f64, step: f64, azimuth_step: f64, columns: usize, rows: usize, values: *const f64 }

impl Varying {
    unsafe fn read(&self) -> Option<Variations> {
        if self.rows == 0 { return None; }
        let values = unsafe { slice::from_raw_parts(self.values, self.rows * self.columns) }.to_vec();
        Some(if self.rows == 1 { Variations::by_angle(self.start, self.step, values) } else { Variations::by_direction(self.start, self.step, self.azimuth_step, self.columns, values) })
    }
}

/// What moves a station, by number:
/// 0 solid tides by an `ephemeris` that has the Sun and the Moon, `given` the constants as for `orekit_rs_solid_displacement`, and the permanent deformation removed if `flag` is not zero;
/// 1 ocean loading as at the site with the number `flag` of `sites`;
/// 2 the motion of a plate `since` a date with the velocity `given`;
/// 3 earthquakes, by `count` `motions` of the station at `given`, or the last of these if `flag` is not zero.
#[repr(C)]
pub struct Move { kind: i32, flag: i32, since: Epoch, given: [f64; 3], ephemeris: *const Ephemeris, sites: *const Vec<Loading>, motions: *const Motion, count: usize }

impl Move {
    /// `None` for an unknown axis.
    unsafe fn motions(&self) -> Option<Vec<PostSeismic>> { if self.count == 0 { Some(Vec::new()) } else { motions(unsafe { slice::from_raw_parts(self.motions, self.count) }) } }

    unsafe fn displacement<'a>(&self, motions: &'a [PostSeismic]) -> Option<Displacement<'a>> {
        let ([a, b, c], flag) = (self.given, self.flag != 0);
        Some(match self.kind {
            0 => Displacement::Tide(SolidTide::new(a, b, c, flag), unsafe { self.ephemeris.as_ref() }?),
            1 => Displacement::Ocean(unsafe { self.sites.as_ref() }?.get(usize::try_from(self.flag).ok()?)?),
            2 => Displacement::Plate { since: self.since, velocity: vector(self.given) },
            3 => Displacement::Earthquakes { motions, only_last: flag, station: Geodetic { latitude: a, longitude: b, altitude: c } },
            _ => return None,
        })
    }
}

/// What an [`Effect`] is made of that takes room. It must not be used longer than what the effect points to.
#[derive(Default)]
struct Part { message: Option<Ionosphere>, spans: Vec<ZenithSpan<'static>>, variations: [Option<Variations>; 2] }

impl Effect {
    /// `None` if something is unknown.
    unsafe fn part(&self) -> Option<Part> {
        Some(match self.kind {
            2 => Part { message: unsafe { self.source.message() }.ok()?, ..Part::default() },
            8 if !self.variations.is_null() => {
                let of = |i: usize| unsafe { (*self.variations.add(i)).read() };
                Part { variations: [of(0), of(1)], ..Part::default() }
            }
            9 => Part { spans: unsafe { slice::from_raw_parts(self.spans, self.span_count) }.iter()
                .map(|s| unsafe { Some(ZenithSpan { since: s.since, model: ZenithDelay { delay: s.delay, hydrostatic: s.model.zenith(None)?, factors: s.model.factors(None)? }, found: usize::try_from(s.found).ok() }) }).collect::<Option<_>>()?, ..Part::default() },
            _ => Part::default(),
        })
    }

    /// The axes of the antenna `i`, given from number `at` on.
    fn axes(&self, i: usize, at: usize) -> Option<(Option<Lof>, Rotation)> {
        let (q, [axes, inertial]) = (&self.given[at..], self.lof[i]);
        Some((if axes < 0 { None } else { Some(lof(axes, inertial)?) }, Rotation::new(q[0], q[1], q[2], q[3])))
    }

    fn wind_up(&self) -> Option<WindUp> {
        let antenna = |i: usize| {
            let (d, (local, turn)) = (&self.given[10 * i..], self.axes(i, 10 * i + 6)?);
            Some(Dipoles { pair: [Vector3::new(d[0], d[1], d[2]), Vector3::new(d[3], d[4], d[5])], local, turn })
        };
        Some(WindUp::new(antenna(0)?, antenna(1)?))
    }

    unsafe fn correction<'a>(&self, part: &'a Part, turning: &'a HashMap<i32, WindUp>) -> Option<Correction<'a>> {
        let g = &self.given;
        let antenna = |i: usize| {
            let (c, (local, turn)) = (&g[7 * i..], self.axes(i, 7 * i + 3)?);
            Some(Antenna { center: Vector3::new(c[0], c[1], c[2]), turn, local, variations: part.variations[i].as_ref() })
        };
        Some(match self.kind {
            0 => Correction::Troposphere(unsafe { self.troposphere.as_ref()?.source(None) }?),
            1 => Correction::Refraction(refraction(self.model, g[0], g[1])?),
            2 => Correction::Ionosphere(unsafe { self.source.source(part.message.as_ref()) }?, g[0], usize::try_from(self.model).ok()),
            3 => Correction::ParallacticRefraction { height: g[0], index: g[1] },
            4 => unsafe { self.planets.as_ref() }.map_or(Correction::Aberration { barycenter: Vector3::new(g[0], g[1], g[2]) }, Correction::AberrationBy),
            5 => Correction::ClockRelativity { mu: g[0] },
            6 => Correction::ClockFlattening { mu: g[0], c20: g[1], radius: g[2] },
            7 => Correction::Shapiro { mu: g[0] },
            8 => Correction::Antennas(antenna(0)?, antenna(1)?),
            9 => Correction::Zenith(&part.spans),
            10 => Correction::WindUp(turning.get(&self.model)?),
            _ => return None,
        })
    }
}

/// All corrections and moves of stations that items share; each of them has `effects`, the number of its first correction and how many it has, and `moves` for its stations likewise.
#[repr(C)]
pub struct Effects { count: usize, items: *const Effect, move_count: usize, moves: *const Move }

/// What these are made of that takes room.
pub(super) struct Parts { effects: Vec<Part>, motions: Vec<Vec<PostSeismic>>, turning: HashMap<i32, WindUp> }

/// The same as Rust has it.
pub(super) struct Around<'a> { pub corrections: Vec<Correction<'a>>, pub moves: Vec<Displacement<'a>> }

impl Effects {
    fn items(&self) -> &[Effect] { if self.count == 0 { &[] } else { unsafe { slice::from_raw_parts(self.items, self.count) } } }
    fn moves(&self) -> &[Move] { if self.move_count == 0 { &[] } else { unsafe { slice::from_raw_parts(self.moves, self.move_count) } } }

    /// What [`Self::all`] needs. `None` if something is unknown.
    /// # Safety
    /// The pointers must point to as many items as are counted, and these to what they need.
    pub(super) unsafe fn parts(&self) -> Option<Parts> {
        let mut turning = HashMap::new();
        for e in self.items().iter().filter(|e| e.kind == 10) { if let Entry::Vacant(place) = turning.entry(e.model) { place.insert(e.wind_up()?); } }
        Some(Parts { turning, effects: self.items().iter().map(|e| unsafe { e.part() }).collect::<Option<_>>()?, motions: self.moves().iter().map(|m| unsafe { m.motions() }).collect::<Option<_>>()? })
    }

    /// `None` if one of them is unknown.
    /// # Safety
    /// As for [`Self::parts`], as long as the result is used.
    pub(super) unsafe fn all<'a>(&self, parts: &'a Parts) -> Option<Around<'a>> {
        Some(Around {
            corrections: self.items().iter().zip(&parts.effects).map(|(e, p)| unsafe { e.correction(p, &parts.turning) }).collect::<Option<_>>()?,
            moves: self.moves().iter().zip(&parts.motions).map(|(m, p)| unsafe { m.displacement(p) }).collect::<Option<_>>()?,
        })
    }
}

/// Those of one item, none if there are not that many.
pub(super) fn some<T>(all: &[T], [first, count]: [u32; 2]) -> &[T] { all.get(first as usize..(first + count) as usize).unwrap_or(&[]) }

/// A measurement of a satellite in GCRF: `kind` 0 range, 1 range rate, 2 azimuth and elevation, 3 right ascension and declination,
/// 4 turn-around range, 5 bistatic range, 6 its rate, 7 difference of arrival times, 8 of frequencies, 9 phase, 10 to 12 what
/// [`one_way`] has as 0 to 2, measured by the satellite. Kinds 4 to 8 have a `second` station; `signal` is the frequency for 8, else wavelength and ambiguity.
/// `clocks` are those of the satellite and both stations, `offsets` how far the stations are from their places to the east, to the north and up (m). Derivatives are wanted for
/// those of the parameters whose bits are set in `chosen`. `moves` has for each station the number of the first [`Move`] and how many there are, or -1 for one that is rounded as Orekit's `GroundStation`.
/// `shifts` are how the Earth is turned for each of them, which does not matter for those. `named` are stations and satellites whose clocks, offsets and shifts count instead of these where they are not null.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct Measurement { kind: i32, two_way: i32, pub(super) date: Epoch, state_date: Epoch, state: [f64; 9], station: [f64; 3], near: f64, axes: [f64; 4], second: [f64; 3], signal: [f64; 2],
    clocks: [Terms; 3], offsets: [[f64; 3]; 2], chosen: u64, pub(super) effects: [u32; 2], moves: [[i32; 2]; 2], shifts: [EarthShift; 2], named: [*const Now; 3] }

/// 0 range, 1 range rate, 2 phase.
fn one_way(kind: i32, [wavelength, ambiguity]: [f64; 2]) -> Option<OneWay> {
    Some(match kind { 0 => OneWay::Range, 1 => OneWay::RangeRate, 2 => OneWay::Phase { wavelength, ambiguity }, _ => return None })
}

fn vector([x, y, z]: [f64; 3]) -> Vector3 { Vector3::new(x, y, z) }

/// `moves` are the number of the first one of `all` and how many, see [`Measurement`].
fn observer<'a>(earth: Ellipsoid, [latitude, longitude, altitude]: [f64; 3], all: &'a [Displacement<'a>], moves: [i32; 2], shift: EarthShift) -> Observer<'a> {
    let station = Observer::new(earth, latitude, longitude, altitude);
    if moves[1] < 0 { station } else { station.moved_by(some(all, moves.map(|m| m as u32))).on_shifted_earth(shift) }
}

fn satellite<'a>(date: Epoch, s: &[f64; 9], mu: f64, clock: Clock<'a>) -> Satellite<'a> {
    let part = |j: usize| Vector3::new(s[j], s[j + 1], s[j + 2]);
    Satellite { date, position: part(0), velocity: part(3), acceleration: part(6), mu, clock, elements: None }
}

impl Measurement {
    fn named<'a>(&self, i: usize) -> Option<&'a Now> { unsafe { self.named[i].as_ref() } }
    /// The station `i` with what it has besides its place, 1 or 2.
    fn equipped<'a>(&self, i: usize, station: Observer<'a>) -> Observer<'a> {
        self.named(i).map_or_else(|| station.with_offset(vector(self.offsets[i - 1])).with_clock(self.clocks[i].into()), |now| now.at(station))
    }
    /// That of the satellite (0) or of one of the stations. Those with names must still be there.
    pub(super) fn clock<'a>(&self, i: usize) -> Clock<'a> { self.named(i).map_or(self.clocks[i].into(), Now::clock) }
    /// The same with the first angle within half a turn of another one.
    pub(super) fn near(self, near: f64) -> Self { Self { near, ..self } }
    pub(super) fn two_way(&self) -> bool { self.two_way != 0 }
    pub(super) fn kind<'a>(&self, earth: Ellipsoid, all: &'a [Displacement<'a>]) -> Option<Kind<'a>> {
        let (two_way, near, q) = (self.two_way != 0, self.near, self.axes);
        let second = || self.equipped(2, observer(earth, self.second, all, self.moves[1], self.shifts[1]));
        Some(match self.kind {
            0 => Kind::Range { two_way }, 1 => Kind::RangeRate { two_way }, 2 => Kind::AzimuthElevation { near },
            3 => Kind::RaDec { near, axes: Rotation::new(q[0], q[1], q[2], q[3]) },
            4 => Kind::TurnAroundRange { second: second() },
            5 => Kind::BistaticRange { emitter: second() },
            6 => Kind::BistaticRangeRate { emitter: second() },
            7 => Kind::ArrivalTime { second: second() },
            8 => Kind::ArrivalFrequency { second: second(), frequency: self.signal[0] },
            9 => Kind::Phase { wavelength: self.signal[0], ambiguity: self.signal[1] },
            kind => Kind::OneWay(one_way(kind - 10, self.signal)?),
        })
    }
    /// The satellite with its state, but with the clock of the station.
    pub(super) fn sender<'a>(&self, mu: f64) -> Satellite<'a> { satellite(self.state_date, &self.state, mu, self.clock(1)) }
    pub(super) fn observer<'a>(&self, earth: Ellipsoid, all: &'a [Displacement<'a>]) -> Observer<'a> { self.equipped(1, observer(earth, self.station, all, self.moves[0], self.shifts[0])) }
}

/// The values of `n` measurements, two numbers each, which are not numbers where Orekit ends with an exception, and the error is noted. Or in `partials`, each
/// value followed by its derivatives with respect to the position and velocity and to the parameters of [`crate::measurements::PARAMETERS`]. With `partials`,
/// `numbers` gets for each measurement the derivatives of the first value with respect to the first `count` numbers to be found of its effects. Returns 1 for an unknown kind or effect.
/// # Safety
/// `items` must point to `n` items, `effects` to as many as it says, and so must `partials`, or `out` if that is null, and `numbers` to `count` for each.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_measure(ctx: &Context, radius: f64, flattening: f64, mu: f64, n: usize, items: *const Measurement, effects: &Effects,
    out: *mut [f64; 2], partials: *mut [[f64; 7 + PARAMETERS]; 2], count: usize, numbers: *mut f64) -> i32 {
    let Some(parts) = (unsafe { effects.parts() }) else { return 1 };
    let Some(all) = (unsafe { effects.all(&parts) }) else { return 1 };
    forget();
    for i in 0..n {
        let m = unsafe { &*items.add(i) };
        let earth = Ellipsoid { radius, flattening };
        let Some(kind) = m.kind(earth, &all.moves) else { return 1 };
        let (observer, satellite, corrections) = (m.observer(earth, &all.moves), satellite(m.state_date, &m.state, mu, m.clock(0)), Corrections { all: some(&all.corrections, m.effects), others: &[] });
        if partials.is_null() {
            unsafe { *out.add(i) = measure_corrected(kind, &ctx.earth, &observer, &satellite, m.date, corrections).map_err(|e| note(i, e)).unwrap_or([f64::NAN; 2]) };
        } else {
            let rows = if m.chosen == 0 && corrections.all.is_empty() { measure_with_derivatives(kind, &ctx.earth, &observer, &satellite, m.date).map(|rows| (rows.map(extended), ByNumber::new())) }
                else { measure_corrected_with_parameters(kind, &ctx.earth, &observer, &satellite, m.date, corrections, m.chosen as u32) }.map_err(|e| note(i, e)).ok();
            unsafe { by_number(rows.as_ref().map(|r| &r.1), numbers.add(i * count), count) };
            unsafe { *partials.add(i) = rows.map_or([[f64::NAN; 7 + PARAMETERS]; 2], |r| r.0) };
        }
    }
    0
}

/// Writes the derivatives with respect to the first `count` numbers, which are not numbers without a measurement.
unsafe fn by_number(all: Option<&ByNumber>, out: *mut f64, count: usize) {
    if count == 0 { return; }
    let out = unsafe { slice::from_raw_parts_mut(out, count) };
    out.fill(if all.is_some() { 0.0 } else { f64::NAN });
    for &(i, d) in all.into_iter().flatten() { if let Some(x) = out.get_mut(i) { *x = d[0]; } }
}

/// Which of `n` measurements to keep: those whose satellite is not below the elevation `threshold` (rad) if `limits` is null, or else those whose `observed`
/// values differ from the expected ones by no more than their two `limits`. `keep` gets 1 or 0, or -1 where Orekit ends with an exception, and the error is noted. Returns 1 for an unknown kind.
/// # Safety
/// `items` and `keep` must point to `n` items, `effects` to as many as it says, and `observed` and `limits` to `n` unless they are null.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_filter_measurements(ctx: &Context, radius: f64, flattening: f64, mu: f64, n: usize, items: *const Measurement, effects: &Effects, threshold: f64, observed: *const [f64; 2],
    limits: *const [f64; 2], keep: *mut i32) -> i32 {
    let Some(parts) = (unsafe { effects.parts() }) else { return 1 };
    let Some(all) = (unsafe { effects.all(&parts) }) else { return 1 };
    forget();
    for i in 0..n {
        let m = unsafe { &*items.add(i) };
        let earth = Ellipsoid { radius, flattening };
        let Some(kind) = m.kind(earth, &all.moves) else { return 1 };
        let satellite = satellite(m.state_date, &m.state, mu, m.clock(0));
        let kept = if limits.is_null() { Ok(is_above(threshold, &ctx.earth, &Station::new(&earth, m.station[0], m.station[1], m.station[2]), &[satellite])) }
            else { is_close(unsafe { *observed.add(i) }, unsafe { *limits.add(i) }, kind, &ctx.earth, &m.observer(earth, &all.moves), &satellite, m.date) };
        unsafe { *keep.add(i) = kept.map_or_else(|e| { note(i, e); -1 }, i32::from) };
    }
    0
}

/// With zeros behind.
fn extended<const N: usize, const M: usize>(row: [f64; N]) -> [f64; M] { std::array::from_fn(|i| row.get(i).copied().unwrap_or(0.0)) }

/// What the first of two satellites in GCRF measures: `kind` as for [`one_way`].
/// `chosen` tells for which of the three terms of each clock and the ambiguity derivatives are wanted.
/// `way` is 0 for a signal of the other one, 1 for one that the other one returns (ranges only), 2 for one of a satellite on a known orbit.
#[repr(C)]
pub struct Between { kind: i32, way: i32, date: Epoch, state_dates: [Epoch; 2], states: [[f64; 9]; 2], signal: [f64; 2], clocks: [Terms; 2], chosen: u64, effects: [u32; 2] }

/// The values of `n` measurements between satellites, which are not numbers where Orekit ends with an exception, and the error is noted. Or in `partials`, each value followed by its derivatives with
/// respect to the position and velocity of both satellites, zero for one on a known orbit, and the seven parameters. With `partials`,
/// `numbers` gets for each measurement the derivatives of the first value with respect to the first `count` numbers to be found of its effects. Returns 1 for an unknown kind or effect.
/// # Safety
/// `items` must point to `n` items, `effects` to as many as it says, and so must `partials`, or `out` if that is null, and `numbers` to `count` for each.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_measure_links(ctx: &Context, radius: f64, flattening: f64, mu: f64, n: usize, items: *const Between, effects: &Effects, out: *mut f64, partials: *mut [f64; 20],
    count: usize, numbers: *mut f64) -> i32 {
    let Some(parts) = (unsafe { effects.parts() }) else { return 1 };
    let Some(all) = (unsafe { effects.all(&parts) }) else { return 1 };
    let (ellipsoid, none) = (Ellipsoid { radius, flattening }, ByNumber::new());
    forget();
    for i in 0..n {
        let m = unsafe { &*items.add(i) };
        let Some(kind) = one_way(m.kind, m.signal) else { return 1 };
        let corrections = some(&all.corrections, m.effects);
        let [local, remote] = [0, 1].map(|k| satellite(m.state_dates[k], &m.states[k], mu, m.clocks[k].into()));
        if m.way == 2 {
            let sender = |d: Epoch| remote.after(d.since(remote.date));
            if partials.is_null() {
                unsafe { *out.add(i) = measure_from_corrected(&ctx.earth, &ellipsoid, kind, &remote.clock, sender, &local, m.date, Corrections { all: corrections, others: &[] }).map_err(|e| note(i, e)).unwrap_or(f64::NAN) };
            } else {
                let mut row = [0.0; 20];
                let all = measure_from_corrected_with_derivatives(&ctx.earth, &ellipsoid, kind, &remote.clock, sender, &local, m.date, Corrections { all: corrections, others: &[] }, m.chosen as u32).map_err(|e| note(i, e)).ok();
                unsafe { by_number(all.as_ref().map(|a| &a.1), numbers.add(i * count), count) };
                let all = all.map_or([f64::NAN; 14], |a| a.0);
                row[..7].copy_from_slice(&all[..7]);
                row[13..].copy_from_slice(&all[7..]);
                unsafe { *partials.add(i) = row };
            }
            continue;
        }
        let kind = if kind == OneWay::Range { Link::Range { two_way: m.way == 1 } } else { Link::OneWay(kind) };
        if partials.is_null() {
            unsafe { *out.add(i) = measure_link_corrected(kind, [&local, &remote], m.date, corrections).map_err(|e| note(i, e)).unwrap_or(f64::NAN) };
        } else {
            let row = if m.chosen == 0 && corrections.is_empty() { measure_link_with_derivatives(kind, [&local, &remote], m.date).map(extended) } else { measure_link_corrected_with_parameters(kind, [&local, &remote], m.date, corrections, m.chosen as u32) }.map_err(|e| note(i, e)).ok();
            unsafe { by_number(row.map(|_| &none), numbers.add(i * count), count) };
            unsafe { *partials.add(i) = row.unwrap_or([f64::NAN; 20]) };
        }
    }
    0
}

/// Two ends of a signal and the dipoles of the antennas there, all in GCRF. With `on_ground`, those of the receiver are east and north of the `station` at `date`, which `moves` and has a `shift` as in [`Measurement`].
#[repr(C)]
pub struct Turn { ends: [[f64; 3]; 2], dipoles: [[[f64; 3]; 2]; 2], on_ground: i64, date: Epoch, station: [f64; 3], moves: [i32; 2], shift: EarthShift }

/// The wind-up (rad) for each of `n` signals between the same antennas, one after the other. Returns 1 for an unknown move of a station.
/// # Safety
/// `items` and `out` must point to `n` items, and `effects` to as many as it says.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_wind_up(ctx: &Context, radius: f64, flattening: f64, n: usize, items: *const Turn, effects: &Effects, out: *mut f64) -> i32 {
    let Some(parts) = (unsafe { effects.parts() }) else { return 1 };
    let Some(all) = (unsafe { effects.all(&parts) }) else { return 1 };
    let mut angle = 0.0;
    for i in 0..n {
        let t = unsafe { &*items.add(i) };
        let mut dipoles = t.dipoles.map(|d| d.map(vector));
        if t.on_ground != 0 { dipoles[1] = observer(Ellipsoid { radius, flattening }, t.station, &all.moves, t.moves, t.shift).dipoles(&ctx.earth, t.date); }
        angle = wind_up(t.ends.map(vector), dipoles, angle);
        unsafe { *out.add(i) = angle };
    }
    0
}

/// How the Earth is turned by each of `n` shifts at a date of its own: the quaternion from the known frame of the Earth to the real one, its rate (rad/s) and the quaternion from GCRF to the real one in `turns`, and UT1-TAI with it.
/// # Safety
/// All pointers must point to `n` items.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_shift_earth(ctx: &Context, n: usize, dates: *const Epoch, shifts: *const EarthShift, turns: *mut [f64; 11], ut1: *mut TimeOffset) {
    for i in 0..n {
        let (date, shift) = unsafe { (*dates.add(i), &*shifts.add(i)) };
        let s = shift.spin(date);
        let (q, w, p) = (s.rotation, s.rate, EarthShift::from_gcrf(Some(shift), &ctx.earth, date).rotation);
        unsafe { (*turns.add(i), *ut1.add(i)) = ([q.q0, q.q1, q.q2, q.q3, w.x, w.y, w.z, p.q0, p.q1, p.q2, p.q3], shift.ut1_tai(&ctx.earth, date)) };
    }
}

/// Moves `n` satellites on elements that other forces change twice, see `after_steps`. Each has position, velocity, acceleration and two times with their derivatives. Nine numbers come back with
/// their derivatives: position and velocity after both, and the position after the first alone. Not numbers where Orekit throws.
/// # Safety
/// `input` must point to `23n` doubles and `out` to `63n`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_after_steps(mu: f64, n: usize, input: *const [f64; 23], out: *mut [[f64; 7]; 9]) -> i32 {
    let (input, out) = unsafe { (slice::from_raw_parts(input, n), slice::from_raw_parts_mut(out, n)) };
    for (x, o) in input.iter().zip(out) {
        let at = |i: usize| Vector3::new(x[i], x[i + 1], x[i + 2]);
        let step = |i: usize| std::array::from_fn(|j| x[i + j]);
        *o = after_steps(at(0), at(3), at(6), mu, &[step(9), step(16)]);
    }
    0
}
