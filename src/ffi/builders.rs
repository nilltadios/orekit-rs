//! Factories and builders, driven by the same kind of orders as the propagators that they make.
use super::propagator::{Log, Method, Orders};
use crate::builders::{Error, Errors, IntegratorBuilder, OrbitFactory};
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
    fn outcome<T, E>(&self, result: Result<T, E>, tell: impl FnOnce(&Self, T)) { match result { Ok(x) => { self.mark(1); tell(self, x); } Err(_) => self.mark(-1) } }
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
        let Ok(mut f) = made else { log.mark(-1); return Some(()) };
        while !self.c.at_end() {
            let order = self.c.int()?;
            log.mark(1000 + order);
            match order {
                0 => for d in &f.drivers { log.driver(d); },
                1 => { let k = self.size()?; let done = change(f.drivers.get_mut(k)?, self.c.int()?, self.c.double()?); log.outcome(done, |_, _| ()); }
                // Orekit finds only here that it cannot place an orbit
                2 => log.outcome(f.orbit().and_then(|o| o.acceleration().map(|_| o).ok_or(Error::NoOrbit)), |log, o| { log.date(f.date); log.six(&o); }),
                3 => { let orbit = self.orbit()?; let done = f.reset(&orbit, self.frame()?, self.c.date()?, self.world.tree); log.outcome(done, |_, _| ()); }
                4 => log.outcome(f.by_elements(), |log, m| log.numbers(m.as_flattened())),
                5 => log.outcome(f.by_coordinates(), |log, m| log.numbers(m.as_flattened())),
                6 => f = f.renewed(),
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
                    let gone = builder.for_orbit(&orbit, variables).ok().and_then(|scheme| {
                        let mut p = Integrated::numerical(world, Forces { mu: orbit.mu, ..Forces::default() }, variables, scheme, law);
                        p.reset(&start(&orbit, date, false)).ok()?;
                        p.propagate(end).ok()
                    });
                    log.outcome(gone.ok_or(()), |log, s| log.state(&s));
                }
                3 => {
                    let (frame, law, end) = (self.frame()?, self.law()?, self.c.date()?);
                    let built = builder.for_motion(frame, world.tree, orbit.position, orbit.velocity);
                    let gone = built.ok().and_then(|scheme| {
                        // only the choice of the steps depends on the frame here
                        let free = Free::new(world.ephemeris?, BodyFrame::GCRF, Vec::new(), Forces { mu: orbit.mu, ..Forces::default() }, Some(orbit.mu)).ok()?;
                        let mut p = Integrated::free(world, crate::frames::Tree::GCRF, free, scheme, law);
                        p.reset(&start(&orbit, date, true)).ok()?;
                        p.propagate(end).ok()
                    });
                    log.outcome(gone.ok_or(()), |log, s| log.state(&s));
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
