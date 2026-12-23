//! Less common forces. They arrive as a list of integers, as detectors do; an object stands there as its address.
use super::events::Reader;
use super::maneuvers::{attitude, collect, Maneuver};
use super::{propagate_batch, Context, Job, Settings};
use crate::atmosphere::{dtm2000, jacchia_bowman, msis::Seasons, Atmosphere, Known, SolarIndices, SpaceWeather};
use crate::bodies::{Body, Ephemeris};
use crate::ellipsoid::Ellipsoid;
use crate::forces::{gravity, Craft, Facing, Force, Ground, Hiding, Hull, Light, More, Panel, Panels, Place, Rediffused, Satellite, Shadow, Solar};
use crate::math::Vector3;
use crate::time::Epoch;
use std::slice;

/// Reads forces; `None` if the list makes no sense, or an ephemeris or space weather is missing.
struct Forces<'a> { code: Reader<'a>, ephemeris: Option<&'a Ephemeris>, weather: Option<&'a SpaceWeather>, ellipsoid: Ellipsoid }

impl<'a> Forces<'a> {
    fn body(&mut self) -> Option<Body> { Body::ALL.get(usize::try_from(self.code.int()?).ok()?).copied() }

    /// The direction of a panel, then what it is like.
    fn panel(&mut self) -> Option<Panel<'a>> {
        let facing = match self.code.int()? {
            0 => Facing::fixed(self.code.vector()?),
            1 => Facing::at(self.code.vector()?, self.body()?, self.ephemeris?),
            2 => Facing::turning(self.code.vector()?, self.code.double()?, self.code.date()?, self.code.vector()?),
            _ => return None,
        };
        let c = &mut self.code;
        Some(Panel { facing, two_sided: c.flag()?, area: c.double()?, drag: c.double()?, lift: c.double()?, absorption: c.double()?, reflection: c.double()? })
    }

    fn panels(&mut self) -> Option<Panels<'a>> {
        let (kind, factor) = (self.code.int()?, self.code.double()?);
        match kind {
            0 => { let n = self.code.int()?; Some(Panels::new((0..n).map(|_| self.panel()).collect::<Option<_>>()?, factor)) }
            1 => Some(Panels::around(self.code.vector()?, self.code.double()?, self.code.vector()?, self.ephemeris?, self.panel()?, factor)),
            2 => Panels::ball(i32::try_from(self.code.int()?).ok()?, self.code.double()?, self.panel()?, factor),
            _ => None,
        }
    }

    fn hull(&mut self) -> Option<Hull<'a>> {
        Some(match self.code.int()? {
            0 => Hull::Sphere { area: self.code.double()?, coefficient: self.code.double()? },
            3 => Hull::Panels(self.panels()?),
            _ => return None,
        })
    }

    fn atmosphere(&mut self) -> Option<Atmosphere<'a>> {
        use jacchia_bowman::Version::{Jb2006, Jb2008};
        let (c, ephemeris) = (&mut self.code, self.ephemeris);
        let nine = |c: &mut Reader| Some(jacchia_bowman::Indices { f10: c.double()?, f10b: c.double()?, s10: c.double()?, s10b: c.double()?,
            m10: c.double()?, m10b: c.double()?, y10: c.double()?, y10b: c.double()?, storm: c.double()? });
        Some(match c.int()? {
            0 => Atmosphere::HarrisPriester { ephemeris: ephemeris?, exponent: c.double()? },
            1 => Atmosphere::Nrlmsise00(self.weather?),
            2 => Atmosphere::JacchiaBowman { version: Jb2006, ephemeris: ephemeris?, activity: Known::Always(nine(c)?) },
            3 => Atmosphere::JacchiaBowman { version: Jb2008, ephemeris: ephemeris?, activity: Known::Always(nine(c)?) },
            // an address that the caller vouches for
            4 => Atmosphere::JacchiaBowman { version: Jb2008, ephemeris: ephemeris?, activity: Known::Table(unsafe { (c.int()? as usize as *const SolarIndices).as_ref()? }) },
            5 => Atmosphere::Dtm2000 { ephemeris: ephemeris?, activity: Known::Always(dtm2000::Indices { flux: c.double()?, mean_flux: c.double()?, kp3: c.double()?, kp24: c.double()? }) },
            6 => Atmosphere::Dtm2000 { ephemeris: ephemeris?, activity: Known::Table(self.weather?) },
            7 => Atmosphere::Exponential { density: c.double()?, altitude: c.double()?, scale: c.double()? },
            _ => return None,
        })
    }

    fn craft(&mut self) -> Option<Craft<'a>> {
        if let Some(3) = self.code.peek() { self.code.int(); return Some(Craft::Panels(self.panels()?)); }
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
            7 => Force::Air { atmosphere: self.atmosphere()?, ellipsoid: self.ellipsoid, hull: self.hull()? },
            _ => return None,
        })
    }

    /// The attitude of a satellite, as for manoeuvres, and its forces.
    fn more(&mut self, ctx: &'a Context) -> Option<More<'a>> {
        let id = i32::try_from(self.code.int()?).ok()?;
        let c = &mut self.code;
        let attitude = attitude(id, &[c.double()?, c.double()?, c.double()?, c.double()?], self.ellipsoid)?;
        let n = self.code.int()?;
        Some(More { attitude, forces: (0..n).map(|_| self.force()).collect::<Option<_>>()?, earth: &ctx.earth })
    }

    /// The forces on each of `n` satellites.
    fn read(ctx: &'a Context, set: &Settings<'a>, code: &'a [i64], n: usize) -> Option<Vec<More<'a>>> {
        let ellipsoid = Ellipsoid { radius: set.radius, flattening: set.flattening };
        let mut reader = Self { code: Reader::new(code, ellipsoid), ephemeris: set.ephemeris, weather: set.weather, ellipsoid };
        let all = (0..n).map(|_| reader.more(ctx)).collect::<Option<_>>()?;
        reader.code.at_end().then_some(all)
    }
}

/// The same as `orekit_rs_propagate_maneuvers`, with less common forces for each satellite. Returns -4 if they are not
/// understood.
/// # Safety
/// As for `orekit_rs_propagate_maneuvers`; `code` must point to `length` integers, and an address among them to solar indices.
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
/// `code` must be as for `orekit_rs_propagate_forces`, `epochs` to `n` dates, `states` to `n` states and `out` to a vector for each state and
/// force.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_force_accelerations(ctx: &Context, set: &Settings, length: usize, code: *const i64, n: usize, epochs: *const Epoch,
    states: *const [f64; 7], out: *mut Vector3) -> i64 {
    let Some(all) = Forces::read(ctx, set, unsafe { slice::from_raw_parts(code, length) }, 1) else { return -4 };
    let More { forces, attitude, .. } = &all[0];
    let mut seasons = Seasons::default();
    if forces.is_empty() { return 0; }
    let (epochs, states, out) = unsafe { (slice::from_raw_parts(epochs, n), slice::from_raw_parts(states, n), slice::from_raw_parts_mut(out, n * forces.len())) };
    for ((&date, y), out) in epochs.iter().zip(states).zip(out.chunks_exact_mut(forces.len())) {
        let ground = Ground { earth: &ctx.earth, spin: ctx.earth.gcrf_to_itrf(date, None) };
        let (p, v) = (Vector3::new(y[0], y[1], y[2]), Vector3::new(y[3], y[4], y[5]));
        let s = Satellite { date, p, v, mass: y[6], attitude: attitude.rotation(p, v, || ground.spin.rotation) };
        for (force, out) in forces.iter().zip(out) { *out = force.acceleration(&s, &ground, &mut seasons); }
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
