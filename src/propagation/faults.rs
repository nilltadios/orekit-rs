//! Why forces have no value somewhere. They give numbers that are none then, and only who needs the reason asks for it here.
use super::{Forces, State, Work};
use crate::bodies::{Body, Ephemeris, Moment};
use crate::errors::{Error, Hipparchus, Orekit};
use crate::forces::{Force, Ground, Satellite};
use crate::frames::Spin;
use crate::math::{Rotation, Vector3};
use crate::time::Epoch;

/// Where the vertex of a shadow would be inside the body.
fn inside() -> Error { Orekit::PointInsideEllipsoid.into() }

impl Forces<'_> {
    /// The error of the first force for which Orekit has no answer at a state, in the order of the forces; `None` if it goes on there.
    #[cold]
    pub(super) fn fault(&self, date: Epoch, y: &State, work: &mut Work) -> Option<Error> {
        let (p, v) = (Vector3::new(y[0], y[1], y[2]), Vector3::new(y[3], y[4], y[5]));
        if p.x.is_nan() || v.x.is_nan() { return None; }
        let moment = Moment::new(date);
        let missing = |ephemeris: &Ephemeris, body: Body| ephemeris.fault(body, moment);
        if let Some((ephemeris, bodies)) = self.bodies && let Some(why) = bodies.iter().find_map(|(body, _)| missing(ephemeris, *body)) { return Some(why); }
        if let Some((light, ephemeris, earth)) = &self.sunlight {
            if let Some(why) = missing(ephemeris, Body::Sun) { return Some(why); }
            let sun = self.place_of(ephemeris, Body::Sun, date);
            let [p, sun] = self.shaded(earth, date, [p, sun], work);
            if light.angles(p, sun).earth.is_nan() { return Some(inside()); }
        }
        if let Some(drag) = &self.drag {
            let ground = self.ground(drag.earth, [true, false, true], date, work);
            let why = drag.atmosphere.density(ground.earth, &drag.ellipsoid, date, ground.down().position(p), &ground.spin, &mut work.seasons).err();
            if why.is_some() { return why; }
        }
        let scene = self.more.map(|more| (more, more.scene.earth));
        for force in scene.iter().flat_map(|(more, _)| more.forces.iter()) {
            let earth = scene.as_ref()?.1;
            let satellite = Satellite { date, p, v, mass: y[6], attitude: work.turned.unwrap_or(Rotation::IDENTITY), seen: self.seen.as_ref() };
            let ground = if scene.as_ref()?.0.turns_with(force) { self.ground(earth, force.asks(), date, work) } else { Ground::plain(earth, Spin::IDENTITY) };
            let why = match force {
                Force::Air { atmosphere, ellipsoid, .. } => atmosphere.density(ground.earth, ellipsoid, date, ground.down().position(p), &ground.spin, &mut work.seasons).err(),
                Force::Light(light) => missing(light.ephemeris, Body::Sun).or_else(|| {
                    let lost = force.acceleration(&satellite, &ground, &mut work.seasons).x.is_nan();
                    if lost && force.ends_inside() { Some(inside()) } else if lost && force.fails(&satellite, &ground, &mut work.seasons) { Some(Hipparchus::ZeroNorm.into()) } else { None }
                }),
                Force::Engine(_) => force.fails(&satellite, &ground, &mut work.seasons).then(crate::attitude::no_axes),
                _ => None,
            };
            if why.is_some() { return why; }
        }
        // what is left are engines with laws of their own
        work.failed.then(crate::attitude::no_axes)
    }
}
