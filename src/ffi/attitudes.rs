//! Attitudes with their rate and acceleration.
use super::events::{grids, Moving, Reader, Watcher};
use super::Context;
use crate::errors::Error;
use crate::attitude::{self, compensated, seen, sight_shifts, steered, Around, Direction, Failed, Motion, Sequence, State, Switch, Table, Target, TorqueFree, Yaw};
use crate::bodies::Body;
use crate::ellipsoid::Ellipsoid;
use crate::frames::Spin;
use crate::lof::{Axes, Lof};
use crate::math::{Convention, Rotation, Vector3};
use crate::orbits::Elements;
use crate::time::Epoch;
use super::slice;

const AXES: [Axes; 10] = [Axes::Tnw, Axes::Qsw, Axes::Lvlh, Axes::LvlhCcsds, Axes::Vvlh, Axes::Vnc, Axes::Eqw, Axes::Ntw, Axes::Enu, Axes::Ned];

/// Local axes by their number in [`AXES`], inertial if the other one is 1.
pub(super) fn lof(axes: i32, inertial: i32) -> Option<Lof> { Some(Lof { axes: *AXES.get(usize::try_from(axes).ok()?)?, inertial: inertial == 1 }) }

/// An attitude law, by number:
/// 0 `motion` at `start`, turning on at its rate and acceleration;
/// 1 the rotation of `motion` after local axes, `choice[0]` in `AXES`, inertial if `choice[1]` is 1;
/// 2 towards a target; 3 the same with yaw compensation; 4 with yaw steering, `vectors[1]` being the phasing axis;
/// 5 towards the body given with each state, with `vectors` the direction of the sky, and the two of the satellite;
/// 6 law 1 spinning about `vectors[0]` at `rate` since `start`;
/// 7 the axes `vectors[0]` and `vectors[1]` along the `choice` in `Direction::ALL`;
/// 8 the constant rotation of `motion`.
/// The target is `vectors[0]` (Earth-fixed) if `choice[0]` is 0, or below the satellite towards the centre (1) or straight down (2).
#[repr(C)]
pub struct Law { kind: i32, choice: [i32; 3], start: Epoch, motion: [f64; 10], vectors: [Vector3; 3], rate: f64, ellipsoid: Ellipsoid }

fn state(s: &[f64; 9]) -> State {
    State { position: Vector3::new(s[0], s[1], s[2]), velocity: Vector3::new(s[3], s[4], s[5]), acceleration: Vector3::new(s[6], s[7], s[8]) }
}

const NOTHING: [f64; 10] = [f64::NAN; 10];

impl Law {
    /// Law 1.
    fn local(&self, s: State) -> Option<Motion> {
        Some(Motion::still(self.rotation()).after(self.lof()?.motion(s.position, s.velocity, s.acceleration)))
    }

    fn lof(&self) -> Option<Lof> { lof(self.choice[0], self.choice[1]) }

    fn rotation(&self) -> Rotation { Rotation::new(self.motion[0], self.motion[1], self.motion[2], self.motion[3]) }

    /// The law, with the body that law 5 points at; `None` if it is not understood.
    pub(super) fn law(&self, body: Body) -> Option<attitude::Law> {
        use attitude::Law as L;
        let v = &self.vectors;
        let direction = |i: usize| Direction::ALL.get(usize::try_from(self.choice[i]).ok()?).copied();
        Some(match self.kind {
            0 => L::Turning(self.start, Motion::from_slice(&self.motion)),
            1 => L::Local(self.lof()?, self.rotation()),
            2..=4 => L::Towards(match self.choice[0] { 0 => Target::Point(v[0]), 1 => Target::Centre(self.ellipsoid), 2 => Target::Nadir(self.ellipsoid), _ => return None },
                match self.kind { 2 => Yaw::Free, 3 => Yaw::Compensated, _ => Yaw::Steered(v[1]) }),
            5 => L::Celestial { body, sky: v[0], pointing: v[1], phasing: v[2] },
            6 => L::Spinning { base: Box::new(L::Local(self.lof()?, self.rotation())), start: self.start, axis: v[0], rate: self.rate },
            7 => L::Aligned { ellipsoid: self.ellipsoid, axes: [v[0], v[1]], directions: [direction(0)?, direction(1)?] },
            8 => L::Fixed(self.rotation()),
            _ => return None,
        })
    }

    /// `None` if the law is not understood; what Orekit refuses is not a number.
    fn at(&self, ctx: &Context, date: Epoch, satellite: State, body: State) -> Option<Motion> {
        Some(self.law(Body::Sun)?.motion(date, &mut Given { ctx, date, satellite, body }).ok().unwrap_or_else(|| Motion::from_slice(&NOTHING)))
    }

    /// The numbers in their order, but `choice[2]` and the ellipsoid.
    pub(super) fn read(c: &mut Reader, ellipsoid: Ellipsoid) -> Option<Self> {
        let mut int = || i32::try_from(c.int()?).ok();
        let (kind, choice, start) = (int()?, [int()?, int()?, 0], c.date()?);
        let mut motion = [0.0; 10];
        for x in &mut motion { *x = c.double()?; }
        Some(Self { kind, choice, start, motion, vectors: [c.vector()?, c.vector()?, c.vector()?], rate: c.double()?, ellipsoid })
    }
}

/// A satellite and a body whose states are known.
struct Given<'a> { ctx: &'a Context, date: Epoch, satellite: State, body: State }

impl Around for Given<'_> {
    fn satellite(&mut self) -> Result<State, Error> { Ok(self.satellite) }
    fn earth(&mut self) -> Spin { self.ctx.earth.gcrf_to_itrf(self.date, None) }
    fn body(&mut self, _: Body) -> Result<State, Error> { Ok(self.body) }
}

/// Rotations from GCRF with their rates and accelerations (q0 to q3, then two vectors) for `n` states, not numbers where there
/// is no attitude. Returns 1 for an unknown law.
/// # Safety
/// `epochs`, `states` (each with that of a body, such as the Sun) and `out` must point to `n` items each.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_attitude_motions(ctx: &Context, law: &Law, n: usize, epochs: *const Epoch, states: *const [[f64; 9]; 2], out: *mut [f64; 10]) -> i32 {
    let (epochs, states, out) = unsafe { (slice::from_raw_parts(epochs, n), slice::from_raw_parts(states, n), slice::from_raw_parts_mut(out, n)) };
    for ((&date, [s, body]), o) in epochs.iter().zip(states).zip(out) {
        let Some(motion) = law.at(ctx, date, state(s), state(body)) else { return 1 };
        *o = motion.to_array();
    }
    0
}

/// The attitudes without torque at `n` dates, from the attitude `motion` at `start`; `inertia` has the moment and the three
/// coordinates of each principal axis. Returns 1 where Orekit fails.
/// # Safety
/// `epochs` and `out` must point to `n` items each.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_attitude_torque_free(start: &Epoch, motion: &[f64; 10], inertia: &[[f64; 4]; 3], n: usize, epochs: *const Epoch, out: *mut [f64; 10]) -> i32 {
    let (epochs, out) = unsafe { (slice::from_raw_parts(epochs, n), slice::from_raw_parts_mut(out, n)) };
    let Ok(law) = TorqueFree::new(*start, Motion::from_slice(motion), inertia.map(|[i, x, y, z]| (i, Vector3::new(x, y, z)))) else { return 1 };
    for (&date, o) in epochs.iter().zip(out) { *o = law.at(date).to_array(); }
    0
}

/// Attitudes from `tables` tables, one after the other in `rows` with their numbers of rows in `lengths`, each used from one of the
/// dates `starts`; see [`Table::new`]. They are relative to the axes of `law` if that is not null, for `n` states with acceleration.
/// Not numbers outside of a table. Returns 1 if a table or the law is not understood.
/// # Safety
/// The pointers must point to as many items as the numbers say.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_attitude_tables(tables: usize, starts: *const Epoch, lengths: *const usize, epochs: *const Epoch, motions: *const [f64; 10],
    samples: usize, conditions: usize, law: Option<&Law>, n: usize, dates: *const Epoch, states: *const [f64; 9], out: *mut [f64; 10]) -> i32 {
    let (starts, lengths) = unsafe { (slice::from_raw_parts(starts, tables), slice::from_raw_parts(lengths, tables)) };
    let rows: usize = lengths.iter().sum();
    let (epochs, motions) = unsafe { (slice::from_raw_parts(epochs, rows), slice::from_raw_parts(motions, rows)) };
    let mut rows = epochs.iter().zip(motions).map(|(&d, m)| (d, Motion::from_slice(m)));
    let tables = starts.iter().zip(lengths).map(|(&start, &length)| Some((start, Table::new(rows.by_ref().take(length).collect(), samples, conditions).ok()?)));
    let Some(tables) = tables.collect::<Option<Vec<_>>>() else { return 1 };
    let (dates, states, out) = unsafe { (slice::from_raw_parts(dates, n), slice::from_raw_parts(states, n), slice::from_raw_parts_mut(out, n)) };
    for ((&date, s), o) in dates.iter().zip(states).zip(out) {
        let Ok(offset) = Table::of_many(&tables, date) else { *o = NOTHING; continue };
        *o = match law {
            None => offset,
            Some(law) => {
                let (Some(axes), s) = (law.lof(), state(s)) else { return 1 };
                offset.after(axes.motion(s.position, s.velocity, s.acceleration))
            }
        }.to_array();
    }
    0
}

/// The point of the ellipsoid that an axis of a satellite, `vectors[0]` of a law of local axes, looks at, and the attitude with yaw compensation
/// towards it or, if `steer`, that of the law with yaw steering, `vectors[1]` being the phasing axis. Each date comes with the states
/// 0.1 s earlier, then, and 0.1 s later, and that of the body to steer to. Not numbers if the axis looks past the Earth.
/// # Safety
/// `epochs`, `states`, `targets` and `out` must point to `n` items each.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_attitude_sights(ctx: &Context, law: &Law, steer: i32, n: usize, epochs: *const Epoch, states: *const [[f64; 9]; 4],
    targets: *mut [f64; 9], out: *mut [f64; 10]) -> i32 {
    let (epochs, states) = unsafe { (slice::from_raw_parts(epochs, n), slice::from_raw_parts(states, n)) };
    let (targets, out) = unsafe { (slice::from_raw_parts_mut(targets, n), slice::from_raw_parts_mut(out, n)) };
    for (((&date, s), target), o) in epochs.iter().zip(states).zip(targets).zip(out) {
        let [before, now, after, body] = s.each_ref().map(state);
        let Some(base) = law.local(now) else { return 1 };
        let earth = sight_shifts().map(|dt| ctx.earth.gcrf_to_itrf(date.shifted_exact(dt), None));
        let rotation = |s: State| { let [q0, q1, q2, q3] = std::array::from_fn(|i| law.motion[i]);
            law.lof().map(|l| Rotation::new(q0, q1, q2, q3).compose(l.rotation(s.position, s.velocity), Convention::VectorOperator)) };
        let around = [before, now, after];
        let [Some(a), Some(b), Some(c)] = around.map(rotation) else { return 1 };
        let point = seen(&law.ellipsoid, law.vectors[0], around.map(|s| s.position), [a, b, c], earth);
        *target = point.as_ref().map_or([f64::NAN; 9], |t| { let (p, v, a) = (t.position, t.velocity, t.acceleration); [p.x, p.y, p.z, v.x, v.y, v.z, a.x, a.y, a.z] });
        let motion = if steer != 0 { steered(base, now, body, law.vectors[1]) } else { point.and_then(|t| compensated(now, t, earth[1])) };
        *o = motion.map_or(NOTHING, Motion::to_array);
    }
    0
}

/// See [`Switch`]; the laws are numbered.
#[repr(C)]
pub struct Change { past: i32, future: i32, increasing: i32, decreasing: i32, conditions: i32, duration: f64 }

/// The attitudes at `n` dates of a satellite on a Keplerian orbit, the first one of `fleet`, whose law changes with the events of the detectors
/// in `watcher`, one for each of the `changes`, during a propagation from `span[0]`, with the law `first`, to `span[1]`. Returns 1 if something is
/// not understood, and 2 if the propagation fails.
/// # Safety
/// The pointers must point to what the numbers say, `laws` to all laws that are used and `changes` to as many as there are detectors.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_attitude_sequence(ctx: &Context, watcher: &Watcher, fleet: &Moving, span: &[Epoch; 2], first: i32, laws: *const Law, count: usize,
    changes: *const Change, n: usize, epochs: *const Epoch, out: *mut [f64; 10]) -> i32 {
    super::errors::forget();
    let orbits = unsafe { [fleet.orbits(), watcher.others.orbits()] };
    let grids = grids(false, span[0], span[1]);
    let Some((detectors, scene)) = (unsafe { watcher.read(&ctx.earth, &grids, &orbits[1]) }) else { return 1 };
    let laws = unsafe { slice::from_raw_parts(laws, count) };
    let changes = unsafe { slice::from_raw_parts(changes, detectors.len()) };
    let number = |k: i32| usize::try_from(k).ok().filter(|k| *k < count);
    let switches = detectors.into_iter().zip(changes).map(|(detector, c)| Some(Switch { detector, increasing: c.increasing != 0, decreasing: c.decreasing != 0,
        past: number(c.past)?, future: number(c.future)?, duration: c.duration, conditions: usize::try_from(c.conditions).ok()? }));
    let (Some(switches), Some(first), Some(&(start, orbit))) = (switches.collect::<Option<Vec<_>>>(), number(first), orbits[0].first()) else { return 1 };
    // a constant rate gives the date to which it shifts its first attitude
    let dates = |k: usize, date: Epoch| if laws[k].kind == 0 { laws[k].start.shifted(date.since(laws[k].start)) } else { date };
    let line = match (Sequence { first, switches: &switches, dates: &dates }).run(unsafe { fleet.fleet(&orbits[0]) }, scene, span[0], span[1]) {
        Ok(line) => line,
        Err(Failed::Switch(_)) => return 1,
        Err(why) => { super::errors::note(0, why); return 2; }
    };
    let mu = fleet.mu;
    let (epochs, out) = unsafe { (slice::from_raw_parts(epochs, n), slice::from_raw_parts_mut(out, n)) };
    let nowhere = state(&[f64::NAN; 9]);
    for (&date, o) in epochs.iter().zip(out) {
        let motion = line.at(date, |k, date| {
            let (position, velocity) = orbit.shifted(mu, date.since(start)).position_velocity(mu);
            let r2 = position.norm_sq();
            laws[k].at(ctx, date, State { position, velocity, acceleration: position.scale(-mu / (r2 * r2.sqrt())) }, nowhere).ok_or_else(|| Error::refused("this law needs more than the state"))
        });
        *o = motion.map_or(NOTHING, Motion::to_array);
    }
    0
}
