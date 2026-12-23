//! Measurements from stations and between satellites.
use super::Context;
use crate::ellipsoid::Ellipsoid;
use crate::math::{Rotation, Vector3};
use crate::measurements::{measure, measure_from, measure_from_with_derivatives, measure_link, measure_link_with_derivatives, measure_link_with_parameters, measure_with_derivatives, measure_with_parameters};
use crate::measurements::{wind_up, Clock, Kind, Link, Observer, OneWay, Satellite};
use crate::time::Epoch;

/// A measurement of a satellite in GCRF: `kind` 0 range, 1 range rate, 2 azimuth and elevation, 3 right ascension and declination,
/// 4 turn-around range, 5 bistatic range, 6 its rate, 7 difference of arrival times, 8 of frequencies, 9 phase, 10 to 12 what
/// [`one_way`] has as 0 to 2, measured by the satellite. Kinds 4 to 8 have a `second` station; `signal` is the frequency for 8, else wavelength and ambiguity.
/// `clocks` are those of the satellite and both stations, `offsets` how far the stations are from their places to the east, to the north and up (m). Derivatives are wanted for
/// those of the parameters whose bits are set in `chosen`.
#[repr(C)]
pub struct Measurement { kind: i32, two_way: i32, pub(super) date: Epoch, state_date: Epoch, state: [f64; 9], station: [f64; 3], near: f64, axes: [f64; 4], second: [f64; 3], signal: [f64; 2],
    clocks: [Clock; 3], offsets: [[f64; 3]; 2], chosen: u64 }

/// 0 range, 1 range rate, 2 phase.
fn one_way(kind: i32, [wavelength, ambiguity]: [f64; 2]) -> Option<OneWay> {
    Some(match kind { 0 => OneWay::Range, 1 => OneWay::RangeRate, 2 => OneWay::Phase { wavelength, ambiguity }, _ => return None })
}

fn vector([x, y, z]: [f64; 3]) -> Vector3 { Vector3::new(x, y, z) }

fn observer(earth: Ellipsoid, [latitude, longitude, altitude]: [f64; 3]) -> Observer { Observer::new(earth, latitude, longitude, altitude) }

fn satellite(date: Epoch, s: &[f64; 9], mu: f64, clock: Clock) -> Satellite {
    let part = |j: usize| Vector3::new(s[j], s[j + 1], s[j + 2]);
    Satellite { date, position: part(0), velocity: part(3), acceleration: part(6), mu, clock }
}

impl Measurement {
    pub(super) fn kind(&self, earth: Ellipsoid) -> Option<Kind> {
        let (two_way, near, q) = (self.two_way != 0, self.near, self.axes);
        let second = || observer(earth, self.second).with_offset(vector(self.offsets[1])).with_clock(self.clocks[2]);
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
    pub(super) fn observer(&self, earth: Ellipsoid) -> Observer { observer(earth, self.station).with_offset(vector(self.offsets[0])).with_clock(self.clocks[1]) }
}

/// The values of `n` measurements, two numbers each, which are not numbers where Orekit finds no orbit. Or in `partials`, each
/// value followed by its derivatives with respect to the position and velocity and to the parameters of [`crate::measurements::PARAMETERS`]. Returns 1 for an unknown kind.
/// # Safety
/// `items` must point to `n` items, and so must `partials`, or `out` if that is null.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_measure(ctx: &Context, radius: f64, flattening: f64, mu: f64, n: usize, items: *const Measurement, out: *mut [f64; 2],
    partials: *mut [[f64; 23]; 2]) -> i32 {
    for i in 0..n {
        let m = unsafe { &*items.add(i) };
        let earth = Ellipsoid { radius, flattening };
        let Some(kind) = m.kind(earth) else { return 1 };
        let (observer, satellite) = (m.observer(earth), satellite(m.state_date, &m.state, mu, m.clocks[0]));
        if partials.is_null() {
            unsafe { *out.add(i) = measure(kind, &ctx.earth, &observer, &satellite, m.date).unwrap_or([f64::NAN; 2]) };
        } else {
            let rows = if m.chosen == 0 { measure_with_derivatives(kind, &ctx.earth, &observer, &satellite, m.date).map(|rows| rows.map(extended)) }
                else { measure_with_parameters(kind, &ctx.earth, &observer, &satellite, m.date, m.chosen as u32) };
            unsafe { *partials.add(i) = rows.unwrap_or([[f64::NAN; 23]; 2]) };
        }
    }
    0
}

/// With zeros behind.
fn extended<const N: usize, const M: usize>(row: [f64; N]) -> [f64; M] { std::array::from_fn(|i| row.get(i).copied().unwrap_or(0.0)) }

/// What the first of two satellites in GCRF measures: `kind` as for [`one_way`].
/// `chosen` tells for which of the three terms of each clock and the ambiguity derivatives are wanted.
/// `way` is 0 for a signal of the other one, 1 for one that the other one returns (ranges only), 2 for one of a satellite on a known orbit.
#[repr(C)]
pub struct Between { kind: i32, way: i32, date: Epoch, state_dates: [Epoch; 2], states: [[f64; 9]; 2], signal: [f64; 2], clocks: [Clock; 2], chosen: u64 }

/// The values of `n` measurements between satellites, which are not numbers where Orekit finds no orbit. Or in `partials`, each value followed by its derivatives with
/// respect to the position and velocity of both satellites, zero for one on a known orbit, and the seven parameters. Returns 1 for an unknown kind.
/// # Safety
/// `items` must point to `n` items, and so must `partials`, or `out` if that is null.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_measure_links(mu: f64, n: usize, items: *const Between, out: *mut f64, partials: *mut [f64; 20]) -> i32 {
    for i in 0..n {
        let m = unsafe { &*items.add(i) };
        let Some(kind) = one_way(m.kind, m.signal) else { return 1 };
        let [local, remote] = [0, 1].map(|k| satellite(m.state_dates[k], &m.states[k], mu, m.clocks[k]));
        if m.way == 2 {
            let sender = |d: Epoch| remote.after(d.since(remote.date));
            if partials.is_null() {
                unsafe { *out.add(i) = measure_from(kind, &remote.clock, sender, &local, m.date).unwrap_or(f64::NAN) };
            } else {
                let mut row = [0.0; 20];
                let all = measure_from_with_derivatives(kind, &remote.clock, sender, &local, m.date, m.chosen as u32).unwrap_or([f64::NAN; 14]);
                row[..7].copy_from_slice(&all[..7]);
                row[13..].copy_from_slice(&all[7..]);
                unsafe { *partials.add(i) = row };
            }
            continue;
        }
        let kind = if kind == OneWay::Range { Link::Range { two_way: m.way == 1 } } else { Link::OneWay(kind) };
        if partials.is_null() {
            unsafe { *out.add(i) = measure_link(kind, [&local, &remote], m.date).unwrap_or(f64::NAN) };
        } else {
            let row = if m.chosen == 0 { measure_link_with_derivatives(kind, [&local, &remote], m.date).map(extended) } else { measure_link_with_parameters(kind, [&local, &remote], m.date, m.chosen as u32) };
            unsafe { *partials.add(i) = row.unwrap_or([f64::NAN; 20]) };
        }
    }
    0
}

/// Two ends of a signal and the dipoles of the antennas there, all in GCRF. With `on_ground`, those of the receiver are east and north of the `station` at `date`.
#[repr(C)]
pub struct Turn { ends: [[f64; 3]; 2], dipoles: [[[f64; 3]; 2]; 2], on_ground: i64, date: Epoch, station: [f64; 3] }

/// The wind-up (rad) for each of `n` signals between the same antennas, one after the other.
/// # Safety
/// `items` and `out` must point to `n` items.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_wind_up(ctx: &Context, radius: f64, flattening: f64, n: usize, items: *const Turn, out: *mut f64) {
    let mut angle = 0.0;
    for i in 0..n {
        let t = unsafe { &*items.add(i) };
        let mut dipoles = t.dipoles.map(|d| d.map(vector));
        if t.on_ground != 0 { dipoles[1] = observer(Ellipsoid { radius, flattening }, t.station).dipoles(&ctx.earth, t.date); }
        angle = wind_up(t.ends.map(vector), dipoles, angle);
        unsafe { *out.add(i) = angle };
    }
}
