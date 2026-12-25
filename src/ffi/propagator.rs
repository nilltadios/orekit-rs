//! Any propagator behind the interface of `propagator`, driven by a list of orders like those that Java gives to Orekit's. What comes out is one list of numbers, in the order in which
//! it happened: states, calls of handlers, and errors as -1 where Orekit throws.
use super::events::Reader;
use super::guidance::law;
use super::tree::Growing;
use super::Context;
use crate::analytical::flight::Theory;
use crate::analytical::{glonass, intelsat, Zonal};
use crate::attitude::{Law, Motion};
use crate::bodies::Ephemeris;
use crate::ellipsoid::Ellipsoid;
use crate::frames::Frame;
use crate::gnss::{Broadcast, StateMessage};
use crate::math::Vector3;
use crate::orbits::Orbit;
use crate::propagation::Variables;
use crate::propagator::*;
use crate::time::{Date, Epoch};
use crate::tle::Sgp4;
use std::slice;

/// What happened.
#[derive(Default)]
struct Log(Vec<i64>);

impl Log {
    fn mark(&mut self, what: i64) { self.0.push(what); }
    fn numbers(&mut self, all: &[f64]) { self.0.extend(all.iter().map(|x| x.to_bits() as i64)); }
    fn vectors(&mut self, all: &[Vector3]) { for v in all { self.numbers(&[v.x, v.y, v.z]); } }
    fn date(&mut self, date: Epoch) { self.0.extend([date.0.seconds, date.0.attos]); }
    fn named(&mut self, all: &Numbers) {
        // Orekit keeps some of them in a table without an order of its own
        let mut all: Vec<_> = all.iter().collect();
        all.sort_by_key(|n| n.0);
        self.mark(all.len() as i64);
        for (name, values) in all {
            self.0.extend(name.bytes().map(i64::from));
            self.numbers(values);
        }
    }
    fn state(&mut self, s: &State) {
        self.date(s.date);
        match &s.path {
            Path::Orbit(o) => {
                self.mark(match o.variables { Variables::Cartesian => 0, Variables::Keplerian(_) => 1, Variables::Circular(_) => 2, Variables::Equinoctial(_) => 3 });
                self.mark(o.variables.angle().map_or(-1, |k| k as i64));
                self.numbers(&[&o.values[..], &o.rates, &[o.mu]].concat());
            }
            Path::Free(_) => self.mark(-1),
        }
        match s.motion() { Some(m) => self.vectors(&[m.position, m.velocity, m.acceleration]), None => self.numbers(&[f64::NAN; 9]) }
        self.numbers(&s.attitude.to_array());
        self.numbers(&[s.mass, s.mass_rate]);
        self.named(&s.data);
        self.named(&s.rates);
    }
    fn result(&mut self, result: &Result<State, Error>) { match result { Ok(s) => { self.mark(1); self.state(s); } Err(_) => self.mark(-1) } }
}

struct Orders<'a> { c: Reader<'a>, world: World<'a>, frames: &'a [Frame], ellipsoid: Ellipsoid }

impl<'a> Orders<'a> {
    fn size(&mut self) -> Option<usize> { usize::try_from(self.c.int()?).ok() }
    fn frame(&mut self) -> Option<Frame> { let k = self.size()?; self.frames.get(k).copied() }
    fn law(&mut self) -> Option<Law> { law(&mut self.c, self.ellipsoid, 10) }
    fn six(&mut self) -> Option<[f64; 6]> { let mut x = [0.0; 6]; for x in &mut x { *x = self.c.double()?; } Some(x) }
    /// The address of something that the caller keeps.
    unsafe fn at<T>(&mut self) -> Option<&'a T> { let address = self.size()?; unsafe { (address as *const T).as_ref() } }

    fn orbit(&mut self) -> Option<Orbit> {
        let (set, angle) = (self.c.int()? as i32, self.c.int()? as i32);
        let variables = Variables::from_ids(set, angle)?;
        let mu = self.c.double()?;
        match self.c.int()? {
            0 => Orbit::new(variables, self.six()?, mu),
            1 => Orbit::with_rates(variables, self.six()?, self.six()?, mu),
            _ => Orbit::from_motion(variables, self.c.vector()?, self.c.vector()?, self.c.vector()?, mu),
        }
    }

    fn motion(&mut self) -> Option<Motion> {
        let mut x = [0.0; 10];
        for x in &mut x { *x = self.c.double()?; }
        Some(Motion::from_slice(&x))
    }

    /// A state of its own, or the latest one, with changes. The inner one is missing if there is no latest one, and not a state if a change gives none.
    fn state(&mut self, latest: &Option<State>) -> Option<Option<Result<State, Error>>> {
        let mut fails = false;
        let mut state = if self.c.flag()? {
            let (date, frame) = (self.c.date()?, self.frame()?);
            let path = Path::Orbit(self.orbit()?);
            Some(State::new(date, frame, path, self.motion()?, self.c.double()?))
        } else { latest.clone() };
        for _ in 0..self.c.int()? {
            let what = self.c.int()?;
            match what {
                0 | 1 => { let x = self.c.double()?; if let Some(s) = &mut state { if what == 0 { s.mass = x; } else { s.mass_rate = x; } } }
                2 | 3 => {
                    let name = self.c.list(|c| u8::try_from(c.int()?).ok())?;
                    let (name, values) = (String::from_utf8(name).ok()?, self.c.list(Reader::double)?);
                    if let Some(s) = &mut state { if what == 2 { s.data.put(name, values) } else { s.rates.put(name, values) } }
                }
                // another velocity
                _ => {
                    let kick = self.c.vector()?;
                    if let Some(s) = &mut state && let Path::Orbit(o) = &s.path {
                        match o.acceleration().and_then(|a| Orbit::from_motion(o.variables, o.position, o.velocity + kick, a, o.mu)) { Some(new) => s.path = Path::Orbit(new), None => fails = true }
                    }
                }
            }
        }
        Some(state.map(|s| if fails { Err(Error::Path) } else { Ok(s) }))
    }

    /// A propagator; the inner one is an error where Orekit refuses it.
    fn propagator(&mut self) -> Option<Result<Box<dyn Propagator<'a> + 'a>, Error>> {
        fn boxed<'a, F: Formula + Clone + 'a>(made: Result<Analytical<'a, F>, Error>) -> Result<Box<dyn Propagator<'a> + 'a>, Error> { made.map(|p| Box::new(p) as _) }
        let (kind, frame, law, mass, world) = (self.c.int()?, self.frame()?, self.law()?, self.c.double()?, self.world);
        Some(match kind {
            0..=2 => {
                let (date, orbit) = (self.c.date()?, self.orbit()?);
                let (radius, mu, c, m2) = (self.c.double()?, self.c.double()?, [self.c.double()?, self.c.double()?, self.c.double()?, self.c.double()?, self.c.double()?], self.c.double()?);
                let field = Zonal { radius, mu, c };
                let theory = match kind { 0 => Theory::Kepler(mu), 1 => Theory::BrouwerLyddane(field, m2), _ => Theory::EcksteinHechler(field) };
                boxed(Analytical::new(world, frame, theory, date, &orbit, law, mass))
            }
            3 => boxed(Analytical::tle(world, frame, unsafe { self.at::<Vec<Sgp4>>() }?.first()?.clone(), law, mass)),
            4 => boxed(Analytical::navigation(world, frame, (*unsafe { self.at::<Broadcast>() }?).into(), law, mass)),
            5 => {
                let (date, mu) = (self.c.date()?, self.c.double()?);
                let mut state = [[0.0; 3]; 3];
                for x in state.as_flattened_mut() { *x = self.c.double()?; }
                let message = StateMessage { prn: 0, channel: 0, date, time: 0.0, state, clock: [0.0; 2], health: 0.0 };
                boxed(Analytical::of(world, frame, Fixed { motion: Sbas { message, mu }, mass }, law))
            }
            6 => {
                let day = Date::new(self.c.int()? as i32, self.c.int()? as i32, self.c.int()? as i32)?;
                let almanac = glonass::Almanac::new(day, self.c.double()?, self.six()?, &world.earth.utc)?;
                boxed(Analytical::of(world, frame, Fixed { motion: Glonass(almanac), mass }, law))
            }
            7 => {
                let epoch = self.c.date()?;
                let mut x = [0.0; 11];
                for x in &mut x { *x = self.c.double()?; }
                let elements = intelsat::Elements { epoch, mean: [x[0], x[1], x[2]], longitude: [[x[3], x[4]], [x[5], x[6]]], latitude: [[x[7], x[8]], [x[9], x[10]]] };
                boxed(Analytical::of(world, frame, Fixed { motion: elements, mass }, law))
            }
            _ => return None,
        })
    }

    fn run(&mut self, log: &mut Log) -> Option<()> {
        let mut p = match self.propagator()? { Ok(p) => p, Err(_) => { log.mark(-1); return Some(()) } };
        let mut latest = None;
        while !self.c.at_end() {
            let order = self.c.int()?;
            log.mark(1000 + order);
            match order {
                0 => { let target = self.c.date()?; let r = p.propagate(target); log.result(&r); latest = r.ok().or(latest); }
                1 => { let (start, target) = (self.c.date()?, self.c.date()?); let r = p.run(start, target, Along::default()); log.result(&r); latest = r.ok().or(latest); }
                2 => match p.initial() { Some(s) if s.position().x.is_nan() => log.mark(-1), Some(s) => { log.mark(1); log.state(&s); latest = Some(s); } None => log.mark(0) },
                3 => if let Some(s) = self.state(&latest)? { let done = s.and_then(|s| p.reset(&s)); log.mark(if done.is_ok() { 1 } else { -1 }); },
                4 => { let (date, frame) = (self.c.date()?, self.frame()?); match p.position(date, frame) { Ok(p) => log.vectors(&[p]), Err(_) => log.mark(-1) } }
                5 => { let (date, frame) = (self.c.date()?, self.frame()?); match p.position_velocity(date, frame) { Ok((p, v)) => log.vectors(&[p, v]), Err(_) => log.mark(-1) } }
                6 => p.set_law(self.law()?),
                // what the last propagation leaves takes the place of the propagator
                7 => {
                    let bounded = p.ephemeris()?;
                    for date in bounded.span() { log.date(date); }
                    p = bounded;
                }
                _ => return None,
            }
        }
        Some(())
    }
}

/// Makes a propagator and does with it what `orders` say; the first of the numbers are the radius and flattening of the Earth. Writes what happened to `out`, as far as there is `room`, and returns how
/// much that is; -1 if the orders make no sense.
/// # Safety
/// `orders` must point to `len` numbers and `out` to `room`; addresses among the orders must be those of what they stand for.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_propagator(ctx: &Context, tree: &Growing, ephemeris: Option<&Ephemeris>, ground: i32, orders: *const i64, len: usize, out: *mut i64, room: usize) -> i64 {
    let [radius, flattening, code @ ..] = (unsafe { slice::from_raw_parts(orders, len) }) else { return -1 };
    let ellipsoid = Ellipsoid { radius: f64::from_bits(*radius as u64), flattening: f64::from_bits(*flattening as u64) };
    let Some(&ground) = usize::try_from(ground).ok().and_then(|k| tree.frames.get(k)) else { return -1 };
    let world = World { tree: &tree.tree, ground, earth: &ctx.earth, ephemeris };
    let mut log = Log::default();
    let mut orders = Orders { c: Reader::new(code, ellipsoid).with(ephemeris), world, frames: &tree.frames, ellipsoid };
    if orders.run(&mut log).is_none() { return -1; }
    let n = log.0.len().min(room);
    unsafe { std::ptr::copy_nonoverlapping(log.0.as_ptr(), out, n); }
    log.0.len() as i64
}
