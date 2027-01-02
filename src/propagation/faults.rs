//! Why forces have no value somewhere. They give numbers that are none then, and only who needs the reason asks for it here.
use super::{Forces, State, Work};
use crate::atmosphere::Atmosphere;
use crate::bodies::{Body, Ephemeris, Moment};
use crate::errors::{Error, Hipparchus, Orekit};
use crate::forces::{Force, Ground, Satellite};
use crate::frames::Spin;
use crate::math::{Rotation, Vector3};
use crate::time::Epoch;

impl Forces<'_> {
    /// The error of the first force for which Orekit has no answer at a state, in the order of the forces; `None` if it goes on there.
    #[cold]
    pub(crate) fn fault(&self, date: Epoch, y: &State, work: &mut Work) -> Option<Error> { self.fault_before(usize::MAX, date, y, work) }

    /// The same of the forces before one of the less common ones.
    #[cold]
    pub(super) fn fault_before(&self, force: usize, date: Epoch, y: &State, work: &mut Work) -> Option<Error> {
        let (p, v) = (Vector3::new(y[0], y[1], y[2]), Vector3::new(y[3], y[4], y[5]));
        let moment = Moment::new(date);
        let missing = |ephemeris: &Ephemeris, body: Body| ephemeris.fault(body, moment);
        // without a velocity Orekit still looks for the shadow and the density
        let lost = p.x.is_nan();
        if let Some((ephemeris, bodies)) = self.bodies && let Some(why) = bodies.iter().find_map(|(body, _)| missing(ephemeris, *body)) { return Some(why); }
        if let Some((light, ephemeris, earth)) = &self.sunlight {
            if let Some(why) = missing(ephemeris, Body::Sun) { return Some(why); }
            if !lost {
                let sun = self.place_of(ephemeris, Body::Sun, date);
                let [p, sun] = self.shaded(earth, date, [p, sun], work);
                if light.angles(p, sun).earth.is_nan() && let Some(why) = light.dark(p) { return Some(why); }
            }
        }
        if lost {
            // only one model of the air does not go on with such a place
            let ends = |air: &Atmosphere| p.x.is_nan() && matches!(air, Atmosphere::Nrlmsise00(_) | Atmosphere::Nrlmsise00By(..));
            let more = || self.more.iter().flat_map(|more| more.forces.iter()).any(|force| matches!(force, Force::Air { atmosphere, .. } if ends(atmosphere)));
            return (self.drag.as_ref().is_some_and(|drag| ends(&drag.atmosphere)) || more()).then(|| Orekit::InfiniteNrlmsise00Density.into());
        }
        if let Some(drag) = &self.drag {
            let ground = self.ground(drag.earth, [true, false, true], date, work);
            let why = drag.atmosphere.density(ground.earth, &drag.ellipsoid, date, ground.down().position(p), &ground.spin, &mut work.seasons).err();
            if why.is_some() { return why; }
        }
        let scene = self.more.map(|more| (more, more.scene.earth));
        for force in scene.iter().flat_map(|(more, _)| more.forces.iter()).take(force) {
            let earth = scene.as_ref()?.1;
            let satellite = Satellite { date, p, v, mass: y[6], attitude: work.turned.unwrap_or(Rotation::IDENTITY), seen: self.seen.as_ref() };
            let ground = if scene.as_ref()?.0.turns_with(force) { self.ground(earth, force.asks(), date, work) } else { Ground::plain(earth, Spin::IDENTITY) };
            let why = match force {
                Force::Air { atmosphere, ellipsoid, .. } => atmosphere.density(ground.earth, ellipsoid, date, ground.down().position(p), &ground.spin, &mut work.seasons).err(),
                Force::Light(light) => missing(light.ephemeris, Body::Sun).or_else(|| {
                    let lost = force.acceleration(&satellite, &ground, &mut work.seasons).x.is_nan();
                    if !lost { return None; }
                    force.dark(&satellite, ground.spin.rotation).or_else(|| force.fails(&satellite, &ground, &mut work.seasons).then(|| Hipparchus::CannotNormalizeAZeroNormVector.into()))
                }),
                Force::Solar(solar) => missing(solar.ephemeris, Body::Sun)
                    .or_else(|| force.fails(&satellite, &ground, &mut work.seasons).then(|| Hipparchus::CannotNormalizeAZeroNormVector.into())),
                Force::Engine(_) | Force::Empirical(_) => force.fails(&satellite, &ground, &mut work.seasons).then(crate::attitude::no_axes),
                _ => None,
            };
            if why.is_some() { return why; }
        }
        // what is left are engines with laws of their own
        work.failed.then(crate::attitude::no_axes)
    }
    /// The error of the first force that Orekit cannot differentiate without a central body, although it has a value.
    #[cold]
    pub(crate) fn varied_fault(&self, date: Epoch, y: &State, work: &mut Work) -> Option<Error> {
        let more = self.more?;
        let (p, v) = (Vector3::new(y[0], y[1], y[2]), Vector3::new(y[3], y[4], y[5]));
        more.forces.iter().find_map(|force| match force {
            Force::Light(_) => {
                let earth = self.ground(more.scene.earth, force.asks(), date, work).spin.rotation;
                force.dark_varied(&Satellite { date, p, v, mass: y[6], attitude: Rotation::IDENTITY, seen: self.seen.as_ref() }, earth)
            }
            // its own law asks for an orbit
            Force::Empirical(_) if force.law().is_some() => Some(Orekit::UndefinedOrbit.into()),
            _ => None,
        })
    }
}
