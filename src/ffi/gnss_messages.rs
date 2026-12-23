//! Messages of receivers and correction services.
use super::Context;
use crate::gnss::rtcm::{Content, Failure, Header};
use crate::gnss::{Broadcast, StateMessage};
use crate::time::{Date, Scale};
use std::slice;

fn header(h: &Header) -> [f64; 7] { [h.time, h.interval, h.more_follow as f64, h.issue as f64, h.provider as f64, h.solution as f64, h.datum as f64] }

/// The number of a message and all of its contents in the order of the structures in `gnss::rtcm`, except broadcast orbits and states. Lists are
/// preceded by their length, letters are numbers, and masks are cut in halves of 32 bits.
fn values(number: i32, content: &Content) -> Vec<f64> {
    let mut v = vec![number as f64];
    match content {
        Content::Ephemeris(e) => v.extend([e.clock_issue, e.l2_codes, e.l2p_flag, e.fit_interval, e.invalid].map(f64::from)),
        Content::Glonass(g) => v.extend([g.health_available as i32 as f64, g.p1 as f64, g.tk, g.bn as f64, g.p2 as f64, g.p3 as f64, g.p as f64, g.ln[0] as f64, g.ln[1] as f64, g.delta_tau,
            g.en as f64, g.p4 as f64, g.ft as f64, g.accuracy, g.nt as f64, g.m as f64, g.additional as i32 as f64, g.na as f64, g.tau_c, g.n4 as f64, g.tau_gps]),
        Content::Observations(o) => {
            v.extend([o.system as f64, o.station as f64, o.day as f64, o.time, o.more_follow as i32 as f64, o.issue as f64, o.clock_steering as f64, o.external_clock as f64,
                o.divergence_free as i32 as f64, o.smoothing as f64]);
            for m in o.masks { v.extend([(m >> 32) as f64, m as u32 as f64]); }
            v.push(o.cells.len() as f64);
            for c in &o.cells {
                v.push(c.satellite.prn as f64);
                v.extend(c.signal.unwrap_or_default().map(f64::from));
                v.extend(c.rough);
                v.push(c.extended as f64);
                v.extend(c.fine);
                v.extend([c.lock as f64, c.half_cycle as i32 as f64, c.strength]);
            }
        }
        Content::Corrections(c) => {
            v.extend(header(&c.header));
            v.extend(c.consistent.map(|x| x as i32 as f64));
            v.push(c.satellites.len() as f64);
            for c in &c.satellites {
                v.extend([c.satellite.system as f64, c.satellite.prn as f64, c.issue as f64]);
                v.extend(c.orbit);
                v.extend(c.clock);
                v.extend([c.fast_clock, c.accuracy_index as f64, c.bias_count as f64, c.yaw[0], c.yaw[1], c.codes.len() as f64]);
                for (&signal, &bias) in &c.codes { v.extend([signal as f64, bias]); }
                v.push(c.phases.len() as f64);
                for (&signal, p) in &c.phases { v.extend([signal as f64, p.integer as i32 as f64, p.wide_lane as f64, p.discontinuities as f64, p.bias]); }
            }
        }
        Content::Ionosphere(i) => {
            v.extend(header(&i.header));
            v.extend([i.quality, i.layers.len() as f64]);
            for l in &i.layers {
                v.extend([l.height, l.degree as f64, l.order as f64]);
                v.extend(l.cos.iter().chain(&l.sin).flatten());
            }
        }
    }
    v
}

/// Reads a message of RTCM 3, or of the IGS if `igs` is not 0. `rollover` as in `orekit_rs_gnss_read`. Writes at most `room` values (see above) and
/// returns how many there are; the orbit or state of an ephemeris goes to `broadcast` or `state`. Returns -1 if the message ends too early, -2 if
/// its type is unknown, -3 for too many signals, and -4 if `rollover` is needed and missing.
/// # Safety
/// `data` must point to `len` bytes, `out` have space for `room` values, and `broadcast` and `state` for one item each.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_gnss_message(ctx: &Context, igs: i32, data: *const u8, len: usize, rollover: i32, broadcast: *mut Broadcast, state: *mut StateMessage, out: *mut f64, room: usize) -> i64 {
    let data = unsafe { slice::from_raw_parts(data, len) };
    let utc = &ctx.earth.utc;
    let last_day = || ctx.earth.eop.entries().last().map(|e| Scale::Utc(utc).to_date_time(e.date).date);
    let rollover = if rollover == i32::MIN { last_day().map(Date::j2000_day) } else { Some(rollover) };
    let (number, content) = match if igs == 0 { Content::rtcm(data, utc, rollover) } else { Content::igs(data) } {
        Ok(read) => read,
        Err(Failure::End) => return -1,
        Err(Failure::Unknown(_)) => return -2,
        Err(Failure::TooMany) => return -3,
        Err(Failure::Week) => return -4,
    };
    match &content {
        Content::Ephemeris(e) => unsafe { broadcast.write(e.broadcast) },
        Content::Glonass(g) => unsafe { state.write(g.state) },
        _ => {}
    }
    let values = values(number, &content);
    unsafe { std::ptr::copy_nonoverlapping(values.as_ptr(), out, values.len().min(room)); }
    values.len() as i64
}
