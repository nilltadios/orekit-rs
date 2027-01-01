//! Less common forces. They arrive as a list of integers, as detectors do; an object stands there as its address.
use super::errors::{forget, keep, kept, note};
use super::events::Reader;
use super::field_tree::given;
use super::maneuvers::{attitude, collect, Maneuver};
use super::parameters::Out;
use crate::attitude::Attitude;
use super::{guidance, Context, Job, Settings, Shared};
use crate::atmosphere::{dtm2000, jacchia_bowman, msis::Seasons, Activities, Atmosphere, Forecast, Known, SolarIndices, SpaceWeather};
use crate::bodies::{Body, Ephemeris};
use crate::ellipsoid::Ellipsoid;
use crate::events::{Fleet, Scene};
use crate::forces::{drag::DRAG_COEFFICIENT, gravity, Changed, Craft, Direction, Empirical, Engine, Exposed, Facing, Force, Ground, Hiding, Hulls, J2, Light, More, Panel, Panels, Place, Rediffused, Satellite,
    Segment, Shadow, Size, SmallImpulse, Solar, Spans, Surface, Thrust, Trigger};
use crate::math::{Rotation, Vector3};
use crate::parameters::{Driver, Models, SequenceBuilder};
use crate::propagation::{self, of_force, Central, Cost, Named};
use crate::time::{Epoch, Scale, Utc};
use super::slice;
use std::sync::Arc;

/// Reads forces; `None` if the list makes no sense, or an ephemeris or space weather is missing.
struct Forces<'a> { code: Reader<'a>, utc: Option<&'a Utc>, ephemeris: Option<&'a Ephemeris>, weather: Option<&'a SpaceWeather>, ellipsoid: Ellipsoid }

/// What the parameters of the usual forces are, where that is not as usual.
#[derive(Default)]
struct Values {
    central: Central,
    /// The attraction of the bodies, if one of them has another one than the ephemeris.
    bodies: Vec<(Body, f64)>,
    /// Those of drag and of light, if they are not 1.
    factors: [Option<f64>; 2],
    /// Whether all parameters of one name have the same value.
    joined: bool,
    /// Names, whether matrices have a column for them, and their values, or not a number for those that they have. With any of these, the parameters are joined.
    changes: Vec<(String, bool, f64)>,
}

/// The less common forces on a satellite, and the parameters of all.
pub(super) struct Own<'a> { pub more: More<'a>, values: Values,
    /// Whether there are values other than the usual ones.
    given: bool }

impl<'a> Own<'a> {
    /// The less common forces, for what does not know own values of the parameters; `None` if there are any.
    pub fn plain(&self) -> Option<&More<'a>> { (!self.given).then_some(&self.more) }

    /// The usual forces with their own values, and with these less common ones.
    pub fn with<'b>(&'b self, mut forces: propagation::Forces<'b>) -> propagation::Forces<'b> where 'a: 'b {
        let [drag, light] = self.values.factors;
        if let (Some(d), Some(factor)) = (&mut forces.drag, drag) { d.factor = factor; }
        if let (Some((s, ..)), Some(factor)) = (&mut forces.sunlight, light) { s.factor = factor; }
        if let (Some((_, bodies)), false) = (&mut forces.bodies, self.values.bodies.is_empty()) { *bodies = &self.values.bodies; }
        propagation::Forces { more: Some(&self.more), central: self.values.central, ..forces }
    }

    /// The same for a propagation, where a Newtonian attraction that was given is that of the forces, and only the orbit at the start has that of the settings.
    pub fn alone<'b>(&'b self, forces: propagation::Forces<'b>) -> propagation::Forces<'b> where 'a: 'b {
        let mut forces = self.with(forces);
        if let Some(mu) = forces.central.newtonian.take() {
            forces.central.relativity.get_or_insert(forces.mu);
            forces.mu = mu;
        }
        forces
    }

    /// Those with other values by their names, if there are any.
    pub fn named<'b>(&self, forces: &'b propagation::Forces<'b>) -> Option<Named<'b>> {
        if !self.values.joined && self.values.changes.is_empty() { return None; }
        let mut named = Named::new(forces);
        named.join();
        for (name, selected, value) in &self.values.changes {
            named.select(name, *selected);
            if !value.is_nan() { named.set(name, *value); }
        }
        Some(named)
    }
}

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

    /// With the factor for their whole effect.
    fn panels(&mut self) -> Option<(f64, Panels<'a>)> {
        let (kind, factor) = (self.code.int()?, self.code.double()?);
        Some((factor, match kind {
            0 => { let n = self.code.int()?; Panels::new((0..n).map(|_| self.panel()).collect::<Option<_>>()?) }
            1 => Panels::around(self.code.vector()?, self.code.double()?, self.code.vector()?, self.ephemeris?, self.panel()?),
            2 => Panels::ball(i32::try_from(self.code.int()?).ok()?, self.code.double()?, self.panel()?).map_err(keep).ok()?,
            _ => return None,
        }))
    }

    /// A shape and its parameters.
    fn hull(&mut self) -> Option<(Exposed<'a>, Vec<Driver>)> {
        Some(match self.code.int()? {
            0 => Exposed::constant(self.code.double()?, self.code.double()?),
            3 => { let (factor, panels) = self.panels()?; Exposed::panels(panels, factor) }
            4 => {
                let c = &mut self.code;
                let (area, limits) = (c.double()?, [c.double()?, c.double()?]);
                let values = c.list(|c| Some((c.double()?, c.date()?, c.date()?)))?;
                let builder = SequenceBuilder::new(DRAG_COEFFICIENT, 0.125, limits, None);
                Exposed::sphere(area, values.into_iter().fold(builder, |b, (value, from, to)| b.add(value, from, to)).build().ok()?)
            }
            5 => self.edited(Self::hull)?,
            _ => return None,
        })
    }

    /// Something with parameters, of which some are not as usual.
    fn edited<M>(&mut self, read: impl Fn(&mut Self) -> Option<(M, Vec<Driver>)>) -> Option<(M, Vec<Driver>)> {
        let (model, mut drivers) = read(self)?;
        super::parameters::edit(&mut self.code, &mut drivers)?;
        Some((model, drivers))
    }

    /// The models that take the place of others before or after a date.
    fn changes<M: Clone>(&mut self, models: &mut Models<M>, read: impl Fn(&mut Self) -> Option<(M, Vec<Driver>)>) -> Option<()> {
        for _ in 0..self.code.int()? {
            let (before, date, model) = (self.code.flag()?, self.code.date()?, read(self)?);
            let utc = Scale::Utc(self.utc?);
            if before { models.before(model, date, utc); } else { models.after(model, date, utc); }
        }
        Some(())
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
        if let Some(3) = self.code.peek() { self.code.int(); let (factor, panels) = self.panels()?; return Some(Craft::Panels { factor, panels }); }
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
            2 => {
                let [gm, radius, j2, rate] = [self.code.double()?, self.code.double()?, self.code.double()?, self.code.double()?];
                Force::OnlyJ2 { gm, radius, j2: if rate == 0.0 { j2.into() } else { let start = self.code.date()?; J2::ByDate(Arc::new(move |date| j2 + rate * date.since(start))) } }
            }
            3 => Force::Falling(ephemeris?),
            4 => Force::Light(Light { reference: self.code.double()?, max_check: self.code.double()?, threshold: self.code.double()?,
                shadow: self.shadow()?, craft: self.craft()?, ephemeris: ephemeris? }),
            5 => Force::Rediffused(Rediffused { radius: self.code.double()?, resolution: self.code.double()?, reference: self.code.date()?,
                craft: self.craft()?, ephemeris: ephemeris? }),
            6 => Force::Solar(Solar::new(ephemeris?, self.code.double()?, self.code.double()?, self.waves()?, self.code.double()?, self.waves()?)),
            7 => {
                let (atmosphere, along, hull) = (self.atmosphere()?, self.code.flag()?, self.hull()?);
                let hull = if along {
                    let mut hulls = Exposed::followed(hull);
                    self.changes(&mut hulls, Self::hull)?;
                    Hulls::following(hulls)
                } else { Hulls::always(hull) };
                Force::Air { atmosphere, ellipsoid: self.ellipsoid, hull }
            }
            8 => Force::Engine(self.engine()?),
            9 => {
                let (kind, u) = (self.code.int()?, self.code.vector()?);
                let direction = match kind { 0 => Direction::Inertial(u), 1 => Direction::Satellite(u), 2 => Direction::Following(u, self.law()?), _ => return None };
                let mut sizes = Size::followed(self.size()?);
                self.changes(&mut sizes, Self::size)?;
                Force::Empirical(Empirical::following(direction, sizes))
            }
            _ => return None,
        })
    }

    /// A value, then others that each follow at a date.
    fn spans<T>(&mut self, mut value: impl FnMut(&mut Self) -> Option<T>) -> Option<Spans<T>> {
        let first = value(self)?;
        let n = self.code.int()?;
        Spans::new(first, (0..n).map(|_| Some((self.code.date()?, value(self)?))).collect::<Option<_>>()?).map_err(keep).ok()
    }

    /// The size of an acceleration and its parameters.
    fn size(&mut self) -> Option<(Size, Vec<Driver>)> {
        let c = &mut self.code;
        Some(match c.int()? {
            0 => Size::polynomial(&c.text()?, c.date()?, &c.list(Reader::double)?),
            1 => Size::harmonic(&c.text()?, c.date()?, c.double()?, i32::try_from(c.int()?).ok()?, c.double()?, c.double()?),
            5 => self.edited(Self::size)?,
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
        let mut name = || Some(if self.code.flag()? { Some(self.code.text()?) } else { None });
        Some(Engine::new(trigger, thrust, attitude).map_err(keep).ok()?.named(name()?, name()?))
    }

    fn law(&mut self) -> Option<Attitude> {
        let id = i32::try_from(self.code.int()?).ok()?;
        let c = &mut self.code;
        attitude(id, &[c.double()?, c.double()?, c.double()?, c.double()?], self.ellipsoid)
    }

    /// The attitude of a satellite, as for manoeuvres, or -1 and what guides it, and its forces; after -2, parameters of the same name are joined.
    fn more(&mut self, ctx: &'a Context) -> Option<More<'a>> {
        if self.code.peek() == Some(-2) {
            self.code.int();
            let mut more = self.more(ctx)?;
            more.join();
            return Some(more);
        }
        let (guidance, tree) = if self.code.peek() == Some(-1) { self.code.int(); guidance::read(&mut self.code, self.ellipsoid, self.ephemeris).map(|(g, tree)| (Some(Arc::new(g)), tree))? } else { (None, None) };
        let attitude = if guidance.is_some() { Attitude::Fixed(Rotation::IDENTITY) } else { self.law()? };
        let n = self.code.int()?;
        let forces = (0..n).map(|_| self.force()).collect::<Option<_>>()?;
        let more = More::new(forces, Scene { earth: &ctx.earth, grids: None, ellipsoid: self.ellipsoid, ephemeris: self.ephemeris, others: Fleet::NONE, attitude, magnetic: [None; 2] }, guidance);
        Some(match tree { None => more, Some((growing, own)) => given(growing).fold(more.seen_in(&growing.tree, own), |more, (frame, provider)| more.giving(frame, provider)) })
    }

    /// After -3 what differs from the usual by names, then the forces.
    fn own(&mut self, ctx: &'a Context, set: &Settings) -> Option<Own<'a>> {
        if self.code.peek() != Some(-3) { return Some(Own { more: self.more(ctx)?, values: Values::default(), given: false }); }
        let c = &mut self.code;
        c.int();
        let own = |x: f64| Some(x).filter(|x| !x.is_nan());
        let central = Central { gravity: own(c.double()?), relativity: own(c.double()?), solid_tides: own(c.double()?), ocean_tides: own(c.double()?), newtonian: own(c.double()?) };
        let given = c.list(|c| Some((*Body::ALL.get(usize::try_from(c.int()?).ok()?)?, c.double()?)))?;
        let mut bodies = Vec::new();
        if let (Some(ephemeris), false) = (set.ephemeris, given.is_empty()) {
            bodies = set.attracting().map(|b| (b, given.iter().find(|g| g.0 == b).map_or(ephemeris.gm(b), |g| g.1))).collect();
        }
        let values = Values { central, bodies, factors: [own(c.double()?), own(c.double()?)], joined: c.flag()?, changes: c.list(|c| Some((c.text()?, c.flag()?, c.double()?)))? };
        Some(Own { more: self.more(ctx)?.by_name(), values, given: true })
    }

    /// The forces on each of `n` satellites.
    fn read(ctx: &'a Context, set: &Settings<'a>, code: &'a [i64], n: usize) -> Option<Vec<Own<'a>>> {
        let ellipsoid = Ellipsoid { radius: set.radius, flattening: set.flattening };
        let mut reader = Self { code: Reader::new(code, ellipsoid).with(set.ephemeris).within(set.place), utc: Some(&ctx.earth.utc), ephemeris: set.ephemeris, weather: set.weather, ellipsoid };
        let all: Vec<Own> = (0..n).map(|_| reader.own(ctx, set)).collect::<Option<_>>()?;
        reader.code.at_end().then_some(all)
    }
}

/// An atmosphere by itself. An address in it must be that of solar indices or predictions.
pub(super) fn atmosphere<'a>(code: &'a [i64], ephemeris: Option<&'a Ephemeris>, weather: Option<&'a SpaceWeather>, ellipsoid: Ellipsoid) -> Option<Atmosphere<'a>> {
    let mut reader = Forces { code: Reader::new(code, ellipsoid).with(ephemeris), utc: None, ephemeris, weather, ellipsoid };
    reader.atmosphere().filter(|_| reader.code.at_end())
}

/// The less common forces on each of `n` satellites, or nothing if there are none at all; `None` if they are not understood.
/// # Safety
/// `set.forces` must point to as many integers as it says, and an address among them to solar indices.
pub(super) unsafe fn read<'a>(ctx: &'a Context, set: &'a Settings<'a>, n: usize) -> Option<Vec<Own<'a>>> {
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
    let More { forces, scene, guidance: None, .. } = &all[0].more else { return -4 };
    let mut seasons = Seasons::default();
    if forces.is_empty() { return 0; }
    let (epochs, states, out) = unsafe { (slice::from_raw_parts(epochs, n), slice::from_raw_parts(states, n), slice::from_raw_parts_mut(out, n * forces.len())) };
    for ((&date, y), out) in epochs.iter().zip(states).zip(out.chunks_exact_mut(forces.len())) {
        let ground = Ground::plain(&ctx.earth, ctx.earth.gcrf_to_itrf(date, None));
        let (p, v) = (Vector3::new(y[0], y[1], y[2]), Vector3::new(y[3], y[4], y[5]));
        let s = Satellite { date, p, v, mass: y[6], attitude: scene.attitude.rotation(p, v, || ground.spin.rotation), seen: None };
        for (force, out) in forces.iter().zip(out) { *out = force.acceleration(&s, &ground, &mut seasons); }
    }
    0
}

/// The parameters of the less common forces of one satellite: how many are selected, their numbers as in `ffi::partials` and then their names, in the order of the columns of matrices; then for each force how many it has, and
/// what they are. Returns how many numbers these are, of which `out` gets as many as there is `room`, or -4 if the forces are not understood.
/// # Safety
/// `set.forces` as for a propagation; `out` must point to `room` numbers.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_force_parameters(ctx: &Context, set: &Settings, out: *mut i64, room: usize) -> i64 {
    let Some(all) = (unsafe { read(ctx, set, 1) }) else { return -4 };
    let Some(Own { more, .. }) = all.first() else { return 0 };
    let (mut results, columns) = (Out::default(), more.columns());
    results.int(columns.len() as i64);
    for a in &columns { results.int(super::partials::number(a.parameter).into()); }
    for a in &columns { results.name(&a.driver.name); }
    for (i, force) in more.forces().iter().enumerate() {
        let own = force.adjustable(i);
        results.int(own.len() as i64);
        for a in &own { results.driver(&a.driver); }
    }
    unsafe { results.give(out, room) }
}

/// The parameters of all forces of one satellite: how many there are, and for each its number as in `ffi::partials` and what it is; then the same for those that matrices have a column for, joined and in the order of the columns.
/// Returns how many numbers these are, of which `out` gets as many as there is `room`, -4 if the forces are not understood, -1 if the tides lack an ephemeris or -2 for unknown manoeuvres.
/// # Safety
/// `set.forces` as for a propagation; `maneuvers` must point to `count` manoeuvres of satellite 0 and `out` to `room` numbers.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_named_parameters(ctx: &Context, set: &Settings, job: &Job, count: usize, maneuvers: *const Maneuver, out: *mut i64, room: usize) -> i64 {
    let Some(all) = (unsafe { read(ctx, set, 1) }) else { return -4 };
    let Some(shared) = Shared::new(ctx, set, slice::from_ref(job), &all) else { return -1 };
    let Some(burns) = collect(ctx, set, 1, if count == 0 { &[] } else { unsafe { slice::from_raw_parts(maneuvers, count) } }) else { return -2 };
    let usual = shared.alone(job, burns.first(), all.first());
    let named = all.first().and_then(|o| o.named(&usual)).unwrap_or_else(|| Named::new(&usual));
    let mut results = Out::default();
    for list in [named.parameters(), named.columns()] {
        results.int(list.len() as i64);
        for a in &list { results.int(super::partials::number(a.parameter).into()); results.driver(&a.driver); }
    }
    unsafe { results.give(out, room) }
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
    let Some(More { forces, scene, guidance, .. }) = all.first().map(|o| &o.more).filter(|m| !m.forces.is_empty()) else { return 0 };
    if guidance.is_some() { return -5; }
    let size = 18 + 3 * count;
    let (epochs, states, out) = unsafe { (slice::from_raw_parts(epochs, n), slice::from_raw_parts(states, n), slice::from_raw_parts_mut(out, n * forces.len() * size)) };
    let mut seasons = Seasons::default();
    for ((&date, y), out) in epochs.iter().zip(states).zip(out.chunks_exact_mut(size * forces.len())) {
        let ground = Ground::plain(&ctx.earth, ctx.earth.gcrf_to_itrf(date, None));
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
/// changed: 0 Keplerian, 1 circular, 2 equinoctial. Values that cannot be found are NaN, with a note of why: at place i for a state and n + i for its derivatives. Returns 1 if the elements do not describe the first state, 2 if they are unknown.
/// # Safety
/// `date`, `state`, `rotation` and `delta_v` must point to one value each, `epochs`, `states`, `out` and `derivatives` to `n`.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_small_impulse(elements: i32, date: &Epoch, state: &[f64; 6], mu: f64, rotation: &[f64; 4], delta_v: &Vector3, isp: f64,
    n: usize, epochs: *const Epoch, states: *const [f64; 7], out: *mut [f64; 7], derivatives: *mut [[f64; 4]; 6]) -> i32 {
    let ([x, y, z, vx, vy, vz], [q0, q1, q2, q3]) = (*state, *rotation);
    let delta_v = Rotation::new(q0, q1, q2, q3).apply_inverse(*delta_v);
    let Some(elements) = Changed::from_id(elements) else { return 2 };
    let Some(impulse) = kept(SmallImpulse::new(*date, Vector3::new(x, y, z), Vector3::new(vx, vy, vz), mu, elements, delta_v, isp)) else { return 1 };
    forget();
    let (epochs, states) = unsafe { (slice::from_raw_parts(epochs, n), slice::from_raw_parts(states, n)) };
    let (out, derivatives) = unsafe { (slice::from_raw_parts_mut(out, n), slice::from_raw_parts_mut(derivatives, n)) };
    for i in 0..n {
        out[i] = impulse.apply(epochs[i], &states[i]).unwrap_or_else(|e| { note(i, e); [f64::NAN; 7] });
        derivatives[i] = impulse.derivatives(epochs[i], &states[i]).unwrap_or_else(|e| { note(n + i, e); [[f64::NAN; 4]; 6] });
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
