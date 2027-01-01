//! Factories and builders, driven by the same kind of orders as the propagators that they make.
use super::analytical::almanac;
use super::events::Reader;
use super::propagator::{Log, Method, Numerics, Orders};
use crate::analytical::Zonal;
use crate::errors::Error;
use crate::builders::{Errors, GlonassBuilder, IntegratedGlonassBuilder, IntegratorBuilder, Names, OrbitFactory, PropagatorBuilder, SbasBuilder, TleFactory};
use crate::dsst::Kind;
use crate::events::Watch;
use crate::gnss::{factory as gnss, glonass::Settings, StateMessage};
use crate::tle::Sgp4;
use crate::orbits::{Anomaly, Orbit};
use crate::parameters::Driver;
use crate::propagation::{Forces, Free, Variables};
use crate::bodies::BodyFrame;
use crate::propagator::{Integrated, Path, Propagator, State};

impl Log {
    /// Writes a parameter down; `Orekit` counts dates from elsewhere, so that both sides write how it holds.
    fn driver(&self, d: &Driver) {
        self.put(d.name.bytes().map(i64::from));
        let [least, most] = d.limits();
        self.numbers(&[d.reference, d.scale, least, most, d.value(), d.normalized()]);
        self.put([d.selected, d.validity == Driver::ALWAYS, d.reference_date.is_none()].map(i64::from));
    }
    fn six(&self, orbit: &Orbit) {
        self.mark(match orbit.variables { Variables::Cartesian => 0, Variables::Keplerian(_) => 1, Variables::Circular(_) => 2, Variables::Equinoctial(_) => 3 });
        self.numbers(&orbit.values);
        self.numbers(&[orbit.mu]);
        self.vectors(&[orbit.position, orbit.velocity]);
    }
    /// 1 and what `tell` writes, or -1.
    fn outcome<T, E: Into<Error>>(&self, result: Result<T, E>, tell: impl FnOnce(&Self, T)) { match result { Ok(x) => { self.mark(1); tell(self, x); } Err(why) => self.failed(why) } }
}

impl Log {
    /// All parameters of a builder, and what else it knows.
    fn builder(&self, b: &PropagatorBuilder) {
        for d in b.orbital() { self.driver(d); }
        self.mark(-7);
        for d in b.others() { self.driver(d); }
        match b.date() { Some(date) => { self.mark(1); self.date(date); } None => self.mark(0) }
        self.numbers(&[b.mu(), b.mass]);
        self.numbers(&b.numbers());
    }
}

/// Changes one parameter of a builder.
fn change_named(b: &mut PropagatorBuilder, name: &str, what: i64, x: f64) -> Result<(), Error> {
    match what {
        0 => b.set(name, x),
        1 => b.set_normalized(name, x),
        2 => b.set_reference(name, x),
        3 => b.set_scale(name, x),
        4 => b.select(name, x != 0.0),
        5 => b.set_least(name, x),
        _ => b.set_most(name, x),
    }
}

/// Changes one parameter as the numbers say.
fn change(d: &mut Driver, what: i64, x: f64) -> Result<(), Error> {
    match what {
        0 => d.set(x),
        1 => d.set_normalized(x),
        2 => d.reference = x,
        3 => d.scale = x,
        4 => d.selected = x != 0.0,
        5 => d.set_least(x)?,
        _ => d.set_most(x)?,
    }
    Ok(())
}

impl Orders<'_> {
    pub(super) fn build(&mut self, log: &Log) -> Option<()> {
        match self.c.int()? {
            0 => self.factory(log),
            1 => self.integrator(log),
            _ => None,
        }
    }

    fn factory(&mut self, log: &Log) -> Option<()> {
        let (orbit, angle) = (self.orbit()?, Anomaly::from_id(self.c.int()? as i32)?);
        let made = OrbitFactory::new(&orbit, angle, self.frame()?, self.c.date()?, self.c.double()?);
        let mut f = match made { Ok(made) => made, Err(why) => { log.failed(why); return Some(()); } };
        while !self.c.at_end() {
            let order = self.c.int()?;
            log.mark(1000 + order);
            match order {
                0 => for d in &f.drivers { log.driver(d); },
                1 => { let k = self.size()?; let done = change(f.drivers.get_mut(k)?, self.c.int()?, self.c.double()?); log.outcome(done, |_, _| ()); }
                // Orekit finds only here that it cannot place an orbit
                2 => log.outcome(f.orbit().and_then(|o| o.acceleration().map(|_| o)), |log, o| { log.date(f.date); log.six(&o); }),
                3 => { let orbit = self.orbit()?; let done = f.reset(&orbit, self.frame()?, self.c.date()?, self.world.tree); log.outcome(done, |_, _| ()); }
                4 => log.outcome(f.by_elements(), |log, m| log.numbers(m.as_flattened())),
                5 => log.outcome(f.by_coordinates(), |log, m| log.numbers(m.as_flattened())),
                6 => { let new = f.renewed(); log.outcome(new, |_, new| f = new); }
                7 => f.set_angle(Anomaly::from_id(self.c.int()? as i32)?),
                8 => f.mu = self.c.double()?,
                9 => f.date = self.c.date()?,
                10 => f.frame = self.frame()?,
                _ => return None,
            }
        }
        Some(())
    }

    pub(super) fn builder(&mut self) -> Option<IntegratorBuilder> {
        let method = self.method()?;
        let [min, max, dp, dv, dm] = [self.c.double()?, self.c.double()?, self.c.double()?, self.c.double()?, self.c.double()?];
        let errors = match self.c.int()? { 0 => Errors::Position(dp), 1 => Errors::Proportional(dp), _ => Errors::Each { position: dp, velocity: dv, mass: dm } };
        Some(match method { Method::Even(method, length) => IntegratorBuilder::Even(method, length), Method::Adaptive(method) => IntegratorBuilder::Adaptive { method, min, max, errors } })
    }

    /// Tolerances and integrators for an orbit, or for its motion in a frame.
    fn integrator(&mut self, log: &Log) -> Option<()> {
        let (orbit, date, builder) = (self.orbit()?, self.c.date()?, self.builder()?);
        let world = self.world;
        log.mark(1);
        while !self.c.at_end() {
            let order = self.c.int()?;
            log.mark(1000 + order);
            match order {
                0 => {
                    let (set, angle) = (self.c.int()? as i32, self.c.int()? as i32);
                    let IntegratorBuilder::Adaptive { errors, .. } = builder else { return None };
                    log.outcome(errors.of_orbit(&orbit, Variables::from_ids(set, angle)?), |log, t| { log.numbers(&t.absolute); log.numbers(&t.relative); });
                }
                1 => {
                    let IntegratorBuilder::Adaptive { errors, .. } = builder else { return None };
                    let t = errors.of_motion(orbit.position, orbit.velocity);
                    log.numbers(&t.absolute);
                    log.numbers(&t.relative);
                }
                2 => {
                    let (set, angle) = (self.c.int()? as i32, self.c.int()? as i32);
                    let (variables, law, end) = (Variables::from_ids(set, angle)?, self.law()?, self.c.date()?);
                    let gone = builder.for_orbit(&orbit, variables).and_then(|scheme| {
                        let mut p = Integrated::numerical(world, Forces { mu: orbit.mu, ..Forces::default() }, variables, scheme, law);
                        p.reset(&start(&orbit, date, false))?;
                        p.propagate(end)
                    });
                    log.outcome(gone, |log, s| log.state(&s));
                }
                3 => {
                    let (frame, law, end) = (self.frame()?, self.law()?, self.c.date()?);
                    let built = builder.for_motion(frame, world.tree, orbit.position, orbit.velocity);
                    let gone = built.and_then(|scheme| {
                        // only the choice of the steps depends on the frame here
                        let free = Free::new(world.ephemeris.ok_or_else(|| Error::refused("a motion without a central body needs an ephemeris"))?, BodyFrame::GCRF, Vec::new(), Forces { mu: orbit.mu, ..Forces::default() }, Some(orbit.mu))?;
                        let mut p = Integrated::free(world, crate::frames::Tree::GCRF, free, scheme, law);
                        p.reset(&start(&orbit, date, true))?;
                        p.propagate(end)
                    });
                    log.outcome(gone, |log, s| log.state(&s));
                }
                _ => return None,
            }
        }
        Some(())
    }
}

fn start(orbit: &Orbit, date: crate::time::Epoch, free: bool) -> State {
    let path = if free { Path::Free(crate::attitude::State { position: orbit.position, velocity: orbit.velocity, acceleration: crate::math::Vector3::ZERO }) } else { Path::Orbit(*orbit) };
    State::new(date, crate::frames::Tree::GCRF, path, crate::attitude::Motion::still(crate::math::Rotation::IDENTITY), 1000.0)
}

type Made<'a> = Result<Box<dyn Propagator<'a> + 'a>, Error>;

impl<'a> Orders<'a> {
    fn elements(&mut self) -> Option<Result<OrbitFactory, Error>> {
        let (orbit, angle) = (self.orbit()?, Anomaly::from_id(self.c.int()? as i32)?);
        Some(OrbitFactory::new(&orbit, angle, self.frame()?, self.c.date()?, self.c.double()?))
    }

    fn names(&mut self) -> Option<Vec<String>> { (0..self.c.int()?).map(|_| self.name()).collect() }

    /// A builder with nothing but what it needs.
    fn begun(&mut self, kind: i64) -> Option<Result<PropagatorBuilder<'a>, Error>> {
        let world = self.world;
        Some(match kind {
            0..=2 => {
                let factory = self.elements()?;
                let (radius, mu, c, m2) = (self.c.double()?, self.c.double()?, [self.c.double()?, self.c.double()?, self.c.double()?, self.c.double()?, self.c.double()?], self.c.double()?);
                let field = Zonal { radius, mu, c };
                factory.and_then(|f| match kind { 0 => PropagatorBuilder::kepler(world, f), 1 => PropagatorBuilder::brouwer_lyddane(world, f, field, m2), _ => PropagatorBuilder::eckstein_hechler(world, f, field) })
            }
            3 => PropagatorBuilder::tle(world, TleFactory::new(unsafe { self.at::<Vec<Sgp4>>() }?.first()?.tle(), self.frame()?)),
            4 => PropagatorBuilder::navigation(world, self.frame()?, unsafe { self.at::<gnss::Factory>() }?.clone()),
            8 => {
                let (factory, steps) = (self.elements()?, self.builder()?);
                let names = Names { more: self.names()?, burns: self.names()? };
                let Numerics::Orbits(n) = self.numerics else { return None };
                factory.and_then(|f| PropagatorBuilder::numerical(world, f, steps, n.forces(), names))
            }
            9 => {
                let (factory, steps) = (self.elements()?, self.builder()?);
                let Numerics::Mean(shared, set, job) = self.numerics else { return None };
                let [given, wanted] = set.kinds();
                factory.and_then(|f| PropagatorBuilder::mean(world, f, steps, shared.forces(job), given, wanted))
            }
            10 => {
                let table = unsafe { self.at::<super::stored::Handle>() }?.0.clone();
                let (orbit, date, frame) = (self.orbit()?, self.c.date()?, self.frame()?);
                PropagatorBuilder::stored(world, frame, table, (date, &orbit), if self.c.flag()? { Some(self.law()?) } else { None })
            }
            _ => return None,
        })
    }

    /// Several builders for an estimator, each with a list of changes of its parameters. An error if one cannot be made.
    pub(super) fn builders(&mut self) -> Option<Result<Vec<PropagatorBuilder<'a>>, Error>> {
        let mut all = Vec::new();
        for _ in 0..self.c.int()? {
            let kind = self.c.int()?;
            let mut b = match self.begun(kind)? { Ok(b) => b, Err(why) => return Some(Err(why)) };
            for _ in 0..self.c.int()? {
                let (name, what, x) = (self.name()?, self.c.int()?, self.c.double()?);
                if let Err(why) = change_named(&mut b, &name, what, x) { return Some(Err(why)); }
            }
            all.push(b);
        }
        Some(Ok(all))
    }

    /// The propagator of a builder that first does what its orders say.
    pub(super) fn built(&mut self, log: &Log) -> Option<Made<'a>> {
        let kind = self.c.int()?;
        if let 5 | 6 | 13 = kind { return self.sent(kind); }
        let mut b = match self.begun(kind)? { Ok(b) => b, Err(why) => return Some(Err(why)) };
        log.mark(1);
        let mut earlier = Vec::new();
        loop {
            let order = self.c.int()?;
            if order == -1 {
                let numbers = if self.c.flag()? { Some(self.c.list(Reader::double)?) } else { None };
                return Some(b.build(numbers.as_deref()));
            }
            log.mark(1000 + order);
            match order {
                0 => log.builder(&b),
                1 => { let (name, what, x) = (self.name()?, self.c.int()?, self.c.double()?); log.outcome(change_named(&mut b, &name, what, x), |_, _| ()); }
                2 => { let orbit = self.orbit()?; let done = b.reset(&orbit, self.frame()?, self.c.date()?); log.outcome(done, |_, _| ()); }
                3 => { let orbit = self.orbit()?; let done = b.reset_mean(&orbit, self.frame()?, self.c.date()?, if self.c.flag()? { Kind::Mean } else { Kind::Osculating }); log.outcome(done, |_, _| ()); }
                4 => { let new = b.renewed(); log.outcome(new, |_, new| earlier.push(std::mem::replace(&mut b, new))); }
                // there is none if the copy was refused
                5 => if let Some(former) = earlier.pop() { b = former },
                6 => {
                    let numbers = if self.c.flag()? { Some(self.c.list(Reader::double)?) } else { None };
                    let date = self.c.date()?;
                    let gone = b.build(numbers.as_deref()).and_then(|mut p| Ok(p.propagate(date)?));
                    // a way of no length gives back what was given; Java refuses a place that is no number too
                    log.result(gone.and_then(|s| if s.position().x.is_nan() { Err(Error::refused("the position is not a number")) } else { Ok(s) }));
                }
                7 => b.law = self.law()?,
                8 => b.mass = self.c.double()?,
                9 => b.deselect(),
                10 => b.set_date(self.c.date()?),
                11 => { let ellipsoid = self.ellipsoid; b.scene.ellipsoid = ellipsoid; b.impulses.push(Watch { detector: self.c.detector()?, effect: self.c.effect(ellipsoid)? }); }
                12 => b.impulses.clear(),
                // the copy of Rust keeps all as it is
                #[allow(clippy::redundant_clone)]
                13 => b = b.clone(),
                14 => {
                    let t = b.elements()?;
                    log.numbers(&[t.mean_motion, t.e, t.i, t.pa, t.raan, t.mean_anomaly, t.bstar]);
                    log.mark(t.element_number as i64);
                    log.mark(t.revolution as i64);
                    log.date(t.epoch);
                }
                _ => return None,
            }
        }
    }

    /// Satellites whose messages give all: settings that are not there stay as they are at first.
    fn sent(&mut self, kind: i64) -> Option<Made<'a>> {
        let world = self.world;
        let mut eme2000 = self.frame()?;
        let (frame, law, mass) = (if self.c.flag()? { Some(self.frame()?) } else { None }, if self.c.flag()? { Some(self.law()?) } else { None }, if self.c.flag()? { Some(self.c.double()?) } else { None });
        if let Some(frame) = frame { eme2000 = frame; }
        if kind == 6 {
            let ground = self.frame()?;
            let almanac = match almanac(self.ctx, &mut self.c)? { Ok(made) => made, Err(why) => return Some(Err(why)) };
            let mut b = GlonassBuilder { ground, ..GlonassBuilder::new(world, eme2000, almanac) };
            if let Some(law) = law { b.law = law; }
            if let Some(mass) = mass { b.mass = mass; }
            return Some(b.build().map(|p| Box::new(p) as _));
        }
        let (ground, date, time) = (self.frame()?, self.c.date()?, self.c.double()?);
        let mut state = [[0.0; 3]; 3];
        for x in state.as_flattened_mut() { *x = self.c.double()?; }
        let message = StateMessage { prn: 0, channel: 0, date, time, state, clock: [0.0; 2], health: 0.0 };
        if kind == 5 {
            let mut b = SbasBuilder { ground, ..SbasBuilder::new(world, eme2000, message) };
            if let Some(law) = law { b.law = law; }
            if let Some(mass) = mass { b.mass = mass; }
            if self.c.flag()? { b.mu = self.c.double()?; }
            return Some(b.build().map(|p| Box::new(p) as _));
        }
        let settings = Settings { step: self.c.double()?, moon: self.c.double()?, sun: self.c.double()? };
        let mut b = IntegratedGlonassBuilder::new(world, eme2000, ground, message, settings, self.c.flag()?);
        if let Some(law) = law { b.law = law; }
        if let Some(mass) = mass { b.mass = mass; }
        Some(b.build().map(|p| Box::new(p) as _))
    }
}
