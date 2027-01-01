//! Impulses that are given or found from the state. They come as 13 numbers: 0 and a fixed change of velocity (m/s); 1, the largest size and the wanted semi-major
//! axis; 2 and the largest size for a circular orbit; and for a mean semi-major axis 3 (Brouwer-Lyddane), 4 (Eckstein-Hechler), 5 (SGP4) or 6 (DSST), the largest size, the wanted
//! axis, the tolerance, the limit and the damping of the search, and the reference radius, central attraction and un-normalized C20 to C60; or 7, the number of a chaser and
//! its change of velocity. The rest is not used.
use super::events::Reader;
use super::errors::{forget, note};
use super::Context;
use crate::analytical::{Search, Zonal};
use crate::control::{Aim, Mean, Site, Theory};
use crate::errors::Error;
use crate::math::Vector3;
use crate::time::Epoch;
use super::slice;

pub(super) type Row = [f64; 13];

pub(super) fn aim(&[kind, most, wanted, tolerance, limit, damping, radius, mu, c @ ..]: &Row) -> Option<Aim> {
    let mean = |theory| Aim::MeanSemiMajorAxis { most, wanted, mean: Mean { theory, search: Search { tolerance, limit: limit as u32 }, damping } };
    Some(match kind as i64 {
        0 => Aim::Fixed(Vector3::new(most, wanted, tolerance)),
        1 => Aim::SemiMajorAxis { most, wanted },
        2 => Aim::Circular { most },
        3 => mean(Theory::BrouwerLyddane(Zonal { radius, mu, c })),
        4 => mean(Theory::EcksteinHechler(Zonal { radius, mu, c })),
        5 => mean(Theory::Sgp4),
        6 => mean(Theory::Dsst(Zonal { radius, mu, c })),
        7 => Aim::Chaser { chaser: most as usize, delta_v: Vector3::new(wanted, tolerance, limit) },
        _ => return None,
    })
}

impl Reader<'_> {
    pub(super) fn aim(&mut self) -> Option<Aim> {
        let mut row = [0.0; 13];
        for x in &mut row { *x = self.double()?; }
        aim(&row)
    }
}

/// A satellite and what an impulse there is to do.
#[repr(C)]
pub struct AimIn { date: Epoch, state: [f64; 6], mu: f64, aim: Row,
    /// For [`orekit_rs_mean_axes`] (m/s).
    speed: f64,
    /// Not 0: the state is given in TEME and not in GCRF.
    in_teme: i32,
    /// Not 0: time runs forward.
    forward: i32,
}

impl AimIn {
    fn site<'a>(&self, ctx: &'a Context) -> Site<'a> {
        let [x, y, z, vx, vy, vz] = self.state;
        let position = Vector3::new(x, y, z);
        Site { date: self.date, position, motion: [position, Vector3::new(vx, vy, vz)], mu: Some(self.mu), earth: &ctx.earth, in_teme: self.in_teme != 0 }
    }
}

#[cold]
fn unknown() -> Error { Error::refused("no such aim") }

/// The change of velocity (m/s) of each of `n` impulses, and 1 where there is one or 0 where it cannot be computed.
/// # Safety
/// `all` must point to `n` items and `out` to `4n` doubles.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_aims(ctx: &Context, n: usize, all: *const AimIn, out: *mut [f64; 4]) {
    let (all, out) = unsafe { (slice::from_raw_parts(all, n), slice::from_raw_parts_mut(out, n)) };
    forget();
    for (i, (a, o)) in all.iter().zip(out).enumerate() {
        let found = aim(&a.aim).ok_or_else(unknown).and_then(|aim| aim.at(&a.site(ctx), a.forward != 0));
        *o = found.map_or_else(|why| { note(i, why); [0.0; 4] }, |v| [v.x, v.y, v.z, 1.0]);
    }
}

/// The mean semi-major axis by the theory of each aim for a speed in the direction of the velocity, how it changes with the speed, and 1 or 0 as above.
/// # Safety
/// `all` must point to `n` items and `out` to `3n` doubles.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_mean_axes(ctx: &Context, n: usize, all: *const AimIn, out: *mut [f64; 3]) {
    let (all, out) = unsafe { (slice::from_raw_parts(all, n), slice::from_raw_parts_mut(out, n)) };
    forget();
    for (i, (a, o)) in all.iter().zip(out).enumerate() {
        let found = if let Some(Aim::MeanSemiMajorAxis { mean, .. }) = aim(&a.aim) { mean.for_speed(a.speed, &a.site(ctx)) } else { Err(unknown()) };
        *o = found.map_or_else(|why| { note(i, why); [0.0; 3] }, |[a, rate]| [a, rate, 1.0]);
    }
}
