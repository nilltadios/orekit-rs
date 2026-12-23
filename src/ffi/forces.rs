//! Less common forces. They arrive as a list of integers, as detectors do; an object stands there as its address.
use super::events::Reader;
use super::maneuvers::{collect, Maneuver};
use super::{propagate_batch, Context, Job, Settings};
use crate::bodies::{Body, Ephemeris};
use crate::ellipsoid::Ellipsoid;
use crate::forces::{gravity, Craft, Force, Hiding, Light, More, Place, Rediffused, Satellite, Shadow, Solar};
use crate::math::Vector3;
use crate::time::Epoch;
use std::slice;

/// Reads forces; `None` if the list makes no sense or an ephemeris is missing.
struct Forces<'a> { code: Reader<'a>, ephemeris: Option<&'a Ephemeris> }

impl<'a> Forces<'a> {
    fn craft(&mut self) -> Option<Craft> {
        let c = &mut self.code;
        Some(match c.int()? {
            0 => Craft::sphere(c.double()?, c.double()?),
            1 => Craft::classical(c.double()?, c.double()?, c.double()?),
            2 => Craft::cnes95(c.double()?, c.double()?, c.double()?),
            _ => return None,
        })
    }

    fn shadow(&mut self) -> Option<Shadow> {
        let c = &mut self.code;
        Some(match c.int()? {
            0 => Shadow::Limbs(c.list(|c| {
                let place = match c.int()? {
                    0 => Place::Earth,
                    1 => Place::At(*Body::ALL.get(usize::try_from(c.int()?).ok()?)?),
                    2 => Place::Moon,
                    _ => return None,
                };
                Some(Hiding { place, shape: Ellipsoid { radius: c.double()?, flattening: c.double()? } })
            }).filter(|all| !all.is_empty())?),
            1 => Shadow::Cone { radius: c.double()?, sun: c.double()? },
            2 => Shadow::Cylinder { radius: c.double()? },
            _ => return None,
        })
    }

    fn waves(&mut self) -> Option<(f64, Vec<[f64; 2]>)> { Some((self.code.double()?, self.code.list(|c| Some([c.double()?, c.double()?]))?)) }

    fn force(&mut self) -> Option<Force<'a>> {
        let ephemeris = self.ephemeris;
        Some(match self.code.int()? {
            0 => Force::LenseThirring { gm: self.code.double()? },
            1 => Force::DeSitter { gm: self.code.double()?, ephemeris: ephemeris? },
            2 => Force::OnlyJ2 { gm: self.code.double()?, radius: self.code.double()?, j2: self.code.double()? },
            3 => Force::Falling(ephemeris?),
            4 => Force::Light(Light { reference: self.code.double()?, max_check: self.code.double()?, threshold: self.code.double()?,
                shadow: self.shadow()?, craft: self.craft()?, ephemeris: ephemeris? }),
            5 => Force::Rediffused(Rediffused { radius: self.code.double()?, resolution: self.code.double()?, reference: self.code.date()?,
                craft: self.craft()?, ephemeris: ephemeris? }),
            6 => Force::Solar(Solar { radius: self.code.double()?, d: self.waves()?, y: self.code.double()?, b: self.waves()?, ephemeris: ephemeris? }),
            _ => return None,
        })
    }

    fn more(&mut self, ctx: &'a Context) -> Option<More<'a>> {
        let n = self.code.int()?;
        Some(More { forces: (0..n).map(|_| self.force()).collect::<Option<_>>()?, earth: &ctx.earth })
    }

    /// The forces on each of `n` satellites.
    fn read(ctx: &'a Context, set: &Settings<'a>, code: &'a [i64], n: usize) -> Option<Vec<More<'a>>> {
        let ellipsoid = Ellipsoid { radius: set.radius, flattening: set.flattening };
        let mut reader = Self { code: Reader::new(code, ellipsoid), ephemeris: set.ephemeris };
        let all = (0..n).map(|_| reader.more(ctx)).collect::<Option<_>>()?;
        reader.code.at_end().then_some(all)
    }
}

/// The same as `orekit_rs_propagate_maneuvers`, with less common forces for each satellite. Returns -4 if they are not
/// understood.
/// # Safety
/// As for `orekit_rs_propagate_maneuvers`; `code` must point to `length` integers.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_propagate_forces(ctx: &Context, set: &Settings, n: usize, jobs: *mut Job, dates: usize, epochs: *const Epoch,
    out: *mut [f64; 7], calls: *mut i64, count: usize, maneuvers: *const Maneuver, length: usize, code: *const i64) -> i64 {
    let maneuvers = if count == 0 { &[] } else { unsafe { slice::from_raw_parts(maneuvers, count) } };
    let Some(all) = collect(ctx, set, n, maneuvers) else { return -2 };
    let Some(more) = Forces::read(ctx, set, unsafe { slice::from_raw_parts(code, length) }, n) else { return -4 };
    unsafe { propagate_batch(ctx, set, n, jobs, dates, epochs, out, calls, &all, &more, None, None) }
}

/// Accelerations (m/s^2) by each of the forces on one satellite, for `n` states (x, y, z, vx, vy, vz, mass) in GCRF. Returns
/// -4 if the forces are not understood.
/// # Safety
/// `code` must point to `length` integers, `epochs` to `n` dates, `states` to `n` states and `out` to a vector for each state and
/// force.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_force_accelerations(ctx: &Context, set: &Settings, length: usize, code: *const i64, n: usize, epochs: *const Epoch,
    states: *const [f64; 7], out: *mut Vector3) -> i64 {
    let Some(all) = Forces::read(ctx, set, unsafe { slice::from_raw_parts(code, length) }, 1) else { return -4 };
    let forces = &all[0].forces;
    if forces.is_empty() { return 0; }
    let (epochs, states, out) = unsafe { (slice::from_raw_parts(epochs, n), slice::from_raw_parts(states, n), slice::from_raw_parts_mut(out, n * forces.len())) };
    for ((&date, y), out) in epochs.iter().zip(states).zip(out.chunks_exact_mut(forces.len())) {
        let s = Satellite { date, p: Vector3::new(y[0], y[1], y[2]), v: Vector3::new(y[3], y[4], y[5]), mass: y[6] };
        let earth = ctx.earth.gcrf_to_itrf(date, None).rotation;
        for (force, out) in forces.iter().zip(out) { *out = force.acceleration(&s, earth); }
    }
    0
}

/// Coriolis and centrifugal accelerations of `n` states (x, y, z, vx, vy, vz) in the Earth-fixed frame.
/// # Safety
/// `epochs` must point to `n` dates, `states` to `6n` doubles and `out` to `3n`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_inertial_forces(ctx: &Context, n: usize, epochs: *const Epoch, states: *const [f64; 6], out: *mut Vector3) {
    let (epochs, states, out) = unsafe { (slice::from_raw_parts(epochs, n), slice::from_raw_parts(states, n), slice::from_raw_parts_mut(out, n)) };
    for ((&date, y), out) in epochs.iter().zip(states).zip(out) {
        *out = gravity::turning(ctx.earth.gcrf_to_itrf(date, None).rate, Vector3::new(y[0], y[1], y[2]), Vector3::new(y[3], y[4], y[5]));
    }
}
