//! Less common forces. They arrive as a list of integers, as detectors do; an object stands there as its address.
use super::events::Reader;
use super::maneuvers::attitude;
use crate::attitude::Attitude;
use super::{guidance, Context, Settings};
use crate::atmosphere::{dtm2000, jacchia_bowman, msis::Seasons, Activities, Atmosphere, Forecast, Known, SolarIndices, SpaceWeather};
use crate::bodies::{Body, Ephemeris};
use crate::ellipsoid::Ellipsoid;
use crate::events::{Fleet, Scene};
use crate::forces::{gravity, Changed, Craft, Direction, Empirical, Engine, Facing, Force, Ground, Hiding, Hull, Light, More, Panel, Panels, Place, Rediffused, Satellite,
    Segment, Shadow, Size, SmallImpulse, Solar, Spans, Surface, Thrust, Trigger};
use crate::math::{Rotation, Vector3};
use crate::propagation::{of_force, Cost};
use crate::time::Epoch;
use std::slice;
use std::sync::Arc;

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
            0 => Hull::Sphere { factor: 1.0, area: self.code.double()?, coefficient: self.code.double()? },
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
            1 => Atmosphere::Nrlmsise00(Activities::Measured(self.weather?)),
            2 => Atmosphere::JacchiaBowman { version: Jb2006, ephemeris: ephemeris?, activity: Known::Always(nine(c)?) },
            3 => Atmosphere::JacchiaBowman { version: Jb2008, ephemeris: ephemeris?, activity: Known::Always(nine(c)?) },
            // an address that the caller vouches for
            4 => Atmosphere::JacchiaBowman { version: Jb2008, ephemeris: ephemeris?, activity: Known::Table(unsafe { (c.int()? as usize as *const SolarIndices).as_ref()? }) },
            5 => Atmosphere::Dtm2000 { ephemeris: ephemeris?, activity: Known::Always(dtm2000::Indices { flux: c.double()?, mean_flux: c.double()?, kp3: c.double()?, kp24: c.double()? }) },
            6 => Atmosphere::Dtm2000 { ephemeris: ephemeris?, activity: Known::Table(Activities::Measured(self.weather?)) },
            7 => Atmosphere::Exponential { density: c.double()?, altitude: c.double()?, scale: c.double()? },
            // addresses again
            8 => Atmosphere::Nrlmsise00(Activities::Predicted(unsafe { (c.int()? as usize as *const Forecast).as_ref()? })),
            9 => Atmosphere::Dtm2000 { ephemeris: ephemeris?, activity: Known::Table(Activities::Predicted(unsafe { (c.int()? as usize as *const Forecast).as_ref()? })) },
            _ => return None,
        })
    }

    fn craft(&mut self) -> Option<Craft<'a>> {
        if let Some(3) = self.code.peek() { self.code.int(); return Some(Craft::Panels(self.panels()?)); }
        let c = &mut self.code;
        let sphere = |area, surface| Craft::Sphere { factor: 1.0, area, surface };
        Some(match c.int()? {
            0 => sphere(c.double()?, Surface::Single { reflection: c.double()? }),
            1 => sphere(c.double()?, Surface::Classical { absorption: c.double()?, specular: c.double()? }),
            2 => sphere(c.double()?, Surface::Cnes95 { absorption: c.double()?, specular: c.double()? }),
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
            7 => {
                let (atmosphere, hull) = (self.atmosphere()?, self.spans(Self::hull)?);
                // Orekit always looks for changes in a drag that may change
                let changes = if self.code.flag()? { Some(hull.detector()?) } else { None };
                Force::Air { atmosphere, ellipsoid: self.ellipsoid, hull, changes }
            }
            8 => Force::Engine(self.engine()?),
            9 => {
                let (kind, u) = (self.code.int()?, self.code.vector()?);
                let direction = match kind { 0 => Direction::Inertial(u), 1 => Direction::Satellite(u), 2 => Direction::Following(u, self.law()?), _ => return None };
                Force::Empirical(Empirical { direction, sizes: self.spans(Self::size)? })
            }
            _ => return None,
        })
    }

    /// A value, then others that each follow at a date.
    fn spans<T>(&mut self, mut value: impl FnMut(&mut Self) -> Option<T>) -> Option<Spans<T>> {
        let first = value(self)?;
        let n = self.code.int()?;
        Spans::new(first, (0..n).map(|_| Some((self.code.date()?, value(self)?))).collect::<Option<_>>()?)
    }

    fn size(&mut self) -> Option<Size> {
        let c = &mut self.code;
        Some(match c.int()? {
            0 => Size::Polynomial { reference: c.date()?, parameters: c.list(Reader::double)? },
            1 => Size::harmonic(c.date()?, c.double()?, i32::try_from(c.int()?).ok()?, c.double()?, c.double()?),
            _ => return None,
        })
    }

    fn cost(&mut self) -> Option<Cost> { Cost::ALL.get(usize::try_from(self.code.int()?).ok()?).copied() }

    fn engine(&mut self) -> Option<Engine> {
        let trigger = match self.code.int()? {
            0 => Trigger::While(self.code.detector()?),
            1 => Trigger::Between(self.code.detector()?, self.code.detector()?),
            2 => Trigger::Dates(crate::events::Driven::new(self.code.date()?, self.code.date()?)),
            _ => return None,
        };
        let kind = self.code.int()?;
        let c = &mut self.code;
        let thrust = match kind {
            0 => Thrust::basic(c.double()?, c.double()?, c.vector()?, self.cost()?),
            1 => Thrust::scaled(c.double()?, c.double()?, c.vector()?, c.vector()?),
            2 => Thrust::spherical(c.double()?, c.double()?, c.double()?, c.double()?),
            3 => {
                let segment = |r: &mut Self| {
                    let c = &mut r.code;
                    if !c.flag()? { return Some(None); }
                    let mut list = || c.list(Reader::double);
                    let components = [list()?, list()?, list()?];
                    Some(Some(Segment { reference: c.date()?, components }))
                };
                Thrust::Profile { isp: c.double()?, cost: self.cost()?, segments: self.spans(segment)? }
            }
            _ => return None,
        };
        let attitude = if self.code.flag()? { Some(self.law()?) } else { None };
        Engine::new(trigger, thrust, attitude)
    }

    fn law(&mut self) -> Option<Attitude> {
        let id = i32::try_from(self.code.int()?).ok()?;
        let c = &mut self.code;
        attitude(id, &[c.double()?, c.double()?, c.double()?, c.double()?], self.ellipsoid)
    }

    /// The attitude of a satellite, as for manoeuvres, or -1 and what guides it, and its forces.
    fn more(&mut self, ctx: &'a Context) -> Option<More<'a>> {
        let guidance = if self.code.peek() == Some(-1) { self.code.int(); Some(Arc::new(guidance::read(&mut self.code, self.ellipsoid)?)) } else { None };
        let attitude = if guidance.is_some() { Attitude::Fixed(Rotation::IDENTITY) } else { self.law()? };
        let n = self.code.int()?;
        let forces = (0..n).map(|_| self.force()).collect::<Option<_>>()?;
        Some(More { forces, scene: Scene { earth: &ctx.earth, grids: None, ellipsoid: self.ellipsoid, ephemeris: self.ephemeris, others: Fleet::NONE, attitude, magnetic: [None; 2] }, guidance })
    }

    /// The forces on each of `n` satellites.
    fn read(ctx: &'a Context, set: &Settings<'a>, code: &'a [i64], n: usize) -> Option<Vec<More<'a>>> {
        let ellipsoid = Ellipsoid { radius: set.radius, flattening: set.flattening };
        let mut reader = Self { code: Reader::new(code, ellipsoid).with(set.ephemeris), ephemeris: set.ephemeris, weather: set.weather, ellipsoid };
        let all: Vec<More> = (0..n).map(|_| reader.more(ctx)).collect::<Option<_>>()?;
        reader.code.at_end().then_some(all)
    }
}

/// An atmosphere by itself. An address in it must be that of solar indices or predictions.
pub(super) fn atmosphere<'a>(code: &'a [i64], ephemeris: Option<&'a Ephemeris>, weather: Option<&'a SpaceWeather>, ellipsoid: Ellipsoid) -> Option<Atmosphere<'a>> {
    let mut reader = Forces { code: Reader::new(code, ellipsoid).with(ephemeris), ephemeris, weather, ellipsoid };
    reader.atmosphere().filter(|_| reader.code.at_end())
}

/// The less common forces on each of `n` satellites, or nothing if there are none at all; `None` if they are not understood.
/// # Safety
/// `set.forces` must point to as many integers as it says, and an address among them to solar indices.
pub(super) unsafe fn read<'a>(ctx: &'a Context, set: &'a Settings<'a>, n: usize) -> Option<Vec<More<'a>>> {
    if set.forces_length == 0 { return Some(Vec::new()); }
    Forces::read(ctx, set, unsafe { slice::from_raw_parts(set.forces, set.forces_length) }, n)
}

/// Accelerations (m/s^2) by each of the less common forces on one satellite, for `n` states (x, y, z, vx, vy, vz, mass) in GCRF. Returns
/// -4 if the forces are not understood.
/// # Safety
/// `epochs` must point to `n` dates, `states` to `n` states and `out` to a vector for each state and
/// force.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_force_accelerations(ctx: &Context, set: &Settings, n: usize, epochs: *const Epoch,
    states: *const [f64; 7], out: *mut Vector3) -> i64 {
    let Some(all) = (unsafe { read(ctx, set, 1) }) else { return -4 };
    if all.is_empty() { return 0; }
    let More { forces, scene, guidance: None } = &all[0] else { return -4 };
    let mut seasons = Seasons::default();
    if forces.is_empty() { return 0; }
    let (epochs, states, out) = unsafe { (slice::from_raw_parts(epochs, n), slice::from_raw_parts(states, n), slice::from_raw_parts_mut(out, n * forces.len())) };
    for ((&date, y), out) in epochs.iter().zip(states).zip(out.chunks_exact_mut(forces.len())) {
        let ground = Ground { earth: &ctx.earth, spin: ctx.earth.gcrf_to_itrf(date, None) };
        let (p, v) = (Vector3::new(y[0], y[1], y[2]), Vector3::new(y[3], y[4], y[5]));
        let s = Satellite { date, p, v, mass: y[6], attitude: scene.attitude.rotation(p, v, || ground.spin.rotation), seen: None };
        for (force, out) in forces.iter().zip(out) { *out = force.acceleration(&s, &ground, &mut seasons); }
    }
    0
}

/// Derivatives of the same accelerations, for each state and force: 18 with respect to position and velocity, by rows for the components, and then 3 for each of
/// `count` parameters, numbered as in `ffi::partials`. NaN where they are not known; -3 for unknown parameters.
/// # Safety
/// As above; -5 if Orekit's derivatives of one of the forces are not known here. With `parameters` pointing to `count` numbers and `out` to `(18 + 3 * count) * n` doubles for each force.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_force_derivatives(ctx: &Context, set: &Settings, n: usize, epochs: *const Epoch, states: *const [f64; 7],
    count: usize, parameters: *const i32, out: *mut f64) -> i64 {
    let Some(all) = (unsafe { read(ctx, set, 1) }) else { return -4 };
    let Some(parameters) = (unsafe { super::partials::read(count, parameters) }) else { return -3 };
    let Some(More { forces, scene, guidance }) = all.first().filter(|m| !m.forces.is_empty()) else { return 0 };
    if guidance.is_some() { return -5; }
    if !forces.iter().all(Force::differentiable) { return -5; }
    let size = 18 + 3 * count;
    let (epochs, states, out) = unsafe { (slice::from_raw_parts(epochs, n), slice::from_raw_parts(states, n), slice::from_raw_parts_mut(out, n * forces.len() * size)) };
    let mut seasons = Seasons::default();
    for ((&date, y), out) in epochs.iter().zip(states).zip(out.chunks_exact_mut(size * forces.len())) {
        let ground = Ground { earth: &ctx.earth, spin: ctx.earth.gcrf_to_itrf(date, None) };
        let (p, v) = (Vector3::new(y[0], y[1], y[2]), Vector3::new(y[3], y[4], y[5]));
        let s = Satellite { date, p, v, mass: y[6], attitude: scene.attitude.rotation(p, v, || ground.spin.rotation), seen: None };
        for (i, (force, out)) in forces.iter().zip(out.chunks_exact_mut(size)).enumerate() {
            let (state, columns) = of_force(&parameters, i, force, &s, &scene.attitude, &ground, &mut seasons);
            for (o, d) in out.iter_mut().zip(state.as_flattened().iter().chain(columns.as_flattened())) { *o = *d; }
        }
    }
    0
}

/// What a small impulse `delta_v` (m/s, in the axes that `rotation` leads to) at a state changes in `n` later states without it: `out` gets the states
/// with it, and `derivatives` a row for each coordinate with its derivatives by the impulse and by its date. `elements` are those
/// changed: 0 Keplerian, 1 circular, 2 equinoctial. Values that cannot be found are NaN. Returns 1 if the elements do not describe the first state.
/// # Safety
/// `date`, `state`, `rotation` and `delta_v` must point to one value each, `epochs`, `states`, `out` and `derivatives` to `n`.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_small_impulse(elements: i32, date: &Epoch, state: &[f64; 6], mu: f64, rotation: &[f64; 4], delta_v: &Vector3, isp: f64,
    n: usize, epochs: *const Epoch, states: *const [f64; 7], out: *mut [f64; 7], derivatives: *mut [[f64; 4]; 6]) -> i32 {
    let ([x, y, z, vx, vy, vz], [q0, q1, q2, q3]) = (*state, *rotation);
    let delta_v = Rotation::new(q0, q1, q2, q3).apply_inverse(*delta_v);
    let Some(impulse) = Changed::from_id(elements).and_then(|e| SmallImpulse::new(*date, Vector3::new(x, y, z), Vector3::new(vx, vy, vz), mu, e, delta_v, isp)) else { return 1 };
    let (epochs, states) = unsafe { (slice::from_raw_parts(epochs, n), slice::from_raw_parts(states, n)) };
    let (out, derivatives) = unsafe { (slice::from_raw_parts_mut(out, n), slice::from_raw_parts_mut(derivatives, n)) };
    for i in 0..n {
        out[i] = impulse.apply(epochs[i], &states[i]).unwrap_or([f64::NAN; 7]);
        derivatives[i] = impulse.derivatives(epochs[i], &states[i]).unwrap_or([[f64::NAN; 4]; 6]);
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
