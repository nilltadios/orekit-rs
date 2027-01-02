//! What detectors measure with derivatives by the state and by time, as the event functions of Orekit for `FieldSpacecraftState`. Those that Orekit only has for
//! plain numbers are constant here, like there.
use super::live::{History, Live, Shape};
use super::scene::{Frame, Object, Provider, Scene, View};
use super::{Measure, Refraction, Site};
use crate::bodies::{BodyAxes, BodyFrame, Center};
use crate::coordinates::{first, FieldPlace, StampedPlace, Triple};
use crate::ellipsoid::{Ellipsoid, Triaxial};
use crate::errors::Error;
use crate::frames::{Chain, EarthFrame, FieldProvider, FieldStaticTransform, FieldTransform, FieldTree, Frame as Node, Tree};
use crate::lof::Number;
use crate::math::gradient::{Gradient, Real};
use crate::math::scalar::{Derivative1, Scalar};
use crate::math::Vector3;
use crate::orbits::field::{normalize_angle, FieldOrbit};
use crate::orbits::Orbit;
use crate::propagation::{Sunlight, Variables};
use crate::time::{Epoch, FieldEpoch};
use std::f64::consts::PI;

/// A number with its derivatives by position, velocity and time.
pub(crate) type Varying = Gradient<7>;
/// The same with a rate, for functions that are rates themselves.
type Rated = Derivative1<Varying>;

/// Where a satellite is: on an orbit, or without a central body.
pub(crate) enum Path { Orbit(Box<FieldOrbit<Varying>>), Free(StampedPlace<Varying>) }

impl Path {
    /// The state itself, without derivatives. `place` counts without an orbit.
    pub fn known(orbit: Option<&Orbit>, date: Epoch, place: [Vector3; 3]) -> Option<Self> {
        Some(match orbit { Some(orbit) => Self::Orbit(Box::new(FieldOrbit::fixed(orbit, date).ok()?)), None => Self::Free(StampedPlace::fixed(date, place)) })
    }

    /// The place at a date with its coordinates for variables, and the time from there on, or back for a propagation backward. `mu` is that of an orbit.
    pub fn varying(mu: Option<f64>, date: Epoch, [p, v, a]: [Vector3; 3], forward: bool) -> Option<Self> {
        let place = FieldPlace { position: Triple::variables(0, p), velocity: Triple::variables(3, v), acceleration: Triple::fixed(a) };
        let time = Varying::variable(6, 0.0);
        let time = if forward { time } else { -time };
        Some(match mu {
            Some(mu) => Self::Orbit(Box::new(FieldOrbit::from_place(Variables::Cartesian, place, date.into(), mu.into()).ok()?.shifted_by(time).ok()?)),
            None => Self::Free(place.at(date.into()).shifted_by(time)),
        })
    }

    fn date(&self) -> FieldEpoch<Varying> { match self { Self::Orbit(o) => o.at, Self::Free(s) => s.at } }
    fn position(&self) -> Option<Triple<Varying>> { match self { Self::Orbit(o) => o.position().ok(), Self::Free(s) => Some(s.place.position) } }
    fn motion(&self) -> Option<[Triple<Varying>; 2]> { let place = match self { Self::Orbit(o) => o.place().ok()?, Self::Free(s) => s.place }; Some([place.position, place.velocity]) }

    /// The position in another frame of the tree. Without an orbit, Orekit leaves it in its own (F233).
    fn seen_in(&self, tree: &FieldTree<Varying>, [own, to]: [Node; 2]) -> Option<Triple<Varying>> {
        match self {
            Self::Orbit(o) => tree.orbit_position_at(o, own, &o.at, to).ok(),
            Self::Free(s) if own == to => Some(s.place.position),
            Self::Free(s) => tree.position(own, own, &s.at, s.place.position).ok(),
        }
    }
}

/// The frames that a measure needs, hung up in a tree of their own. ITRF is one step below GCRF, as for detectors without derivatives.
struct World<'a> { scene: &'a Scene<'a>, own: Frame, tree: Tree<'a>, ground: Option<(Node, OneStep)> }

/// The steps from GCRF to ITRF put together before anything else is, which rounds other digits than one after the other.
#[derive(Clone, Copy)]
struct OneStep([Node; 3]);

impl<T: Scalar> FieldProvider<T> for OneStep {
    fn full(&self, tree: &FieldTree<'_, T>, date: &FieldEpoch<T>) -> Result<FieldTransform<T>, Error> {
        let [cirf, tirf, itrf] = self.0.map(|frame| tree.step::<FieldTransform<T>>(frame, date));
        Ok(cirf?.then(&tirf?.then(&itrf?)))
    }
}

/// Something that Orekit finds at dates with derivatives: a body in the frame that the ephemeris gives it in, or the origin of a frame.
#[derive(Clone, Copy)]
enum Thing { Body(Center, Node), Origin(Node) }

impl<'a> World<'a> {
    fn new(scene: &'a Scene<'a>, own: Frame) -> Self { Self { scene, own, tree: Tree::new(&scene.earth.utc), ground: None } }
    fn fields<T: Scalar>(&self) -> FieldTree<'_, T> {
        let mut tree = FieldTree::new(&self.tree);
        if let Some((itrf, steps)) = self.ground { tree.give(itrf, steps); }
        tree
    }

    fn body(&mut self, frame: BodyFrame) -> Option<Node> { Some(self.tree.body(self.scene.ephemeris?, frame)) }
    fn node(&mut self, frame: Frame) -> Option<Node> {
        let earth = self.scene.earth;
        Some(match frame {
            Frame::Own => { let own = self.own; if own == Frame::Own { return None; } self.node(own)? }
            Frame::Gcrf => Tree::GCRF,
            Frame::Teme => self.tree.teme(),
            Frame::Itrf => self.ground(),
            Frame::Earth(frame) => self.tree.earth(earth, frame),
            Frame::Moon => self.body(BodyFrame::new(Center::Moon, BodyAxes::Fixed))?,
            Frame::Of(BodyFrame::GCRF) => Tree::GCRF,
            Frame::Of(frame) => self.body(frame)?,
            Frame::Tree(_) => return None,
        })
    }
    fn ground(&mut self) -> Node {
        let earth = self.scene.earth;
        if let Some((itrf, _)) = self.ground { return itrf; }
        let steps = [EarthFrame::Cirf, EarthFrame::Tirf, EarthFrame::Itrf].map(|frame| self.tree.earth(earth, frame));
        let itrf = self.tree.moving(Tree::GCRF, move |date: Epoch| earth.gcrf_to_itrf_full(date), "ITRF", false);
        self.ground = Some((itrf, OneStep(steps)));
        itrf
    }
    fn station(&mut self, site: &Site) -> Option<Node> {
        let ground = self.ground();
        Some(self.tree.standing(ground, self.scene.ellipsoid, site.point, "station"))
    }
    /// A satellite with a plain motion only is none.
    fn thing(&mut self, object: &Object) -> Option<Thing> {
        Some(match object {
            Object::Body(body) => { let center = Center::from(*body); Thing::Body(center, self.body(BodyFrame::new(center.parent(), BodyAxes::Icrf))?) }
            Object::Station(site) => Thing::Origin(self.station(site)?),
            Object::Other(_) => return None,
        })
    }
    fn provided(&mut self, provider: &Provider) -> Option<Thing> {
        self.thing(&match provider { Provider::Body(body) => Object::Body(*body), Provider::Station(site) => Object::Station(*site) })
    }
}

impl Thing {
    fn position<T: Scalar>(self, scene: &Scene, tree: &FieldTree<T>, to: Node, date: &FieldEpoch<T>) -> Option<Triple<T>> {
        match self {
            Self::Body(center, above) => tree.position(above, to, date, scene.ephemeris?.field_place(center, date).ok()?.0.position).ok(),
            Self::Origin(frame) => Some(tree.transform::<FieldStaticTransform<T>>(frame, to, date).ok()?.position_fixed(Vector3::ZERO)),
        }
    }
}

/// Without derivatives, as what Orekit has no other function for.
fn constant(v: f64) -> Varying { Varying::from(v) }
/// Elevation as seen through the air, whose refraction is a constant.
fn through(elevation: Varying, air: &Option<Refraction>) -> Varying { air.as_ref().map_or(elevation, |a| elevation + a.at(elevation.v)) }
fn least(a: Varying, b: Varying) -> Varying { if a.v < b.v || a.v.is_nan() && !(b.v < a.v) { a } else { b } }
fn most(a: Varying, b: Varying) -> Varying { if b.v < a.v || a.v.is_nan() { a } else { b } }

/// Of a body behind an ellipsoid, see [`Measure::Eclipse`].
fn eclipse(body: &Ellipsoid, radius: f64, p: Triple<Varying>, light: Triple<Varying>, umbra: bool) -> Option<Varying> {
    let limb = Triaxial::from(*body).field_limb(p, light).ok()?;
    let (from_light, from_limb) = (p - light, p - limb);
    let separation = from_light.angle_to(p).ok()?;
    let size = (from_light.norm().inverse() * radius.abs()).asin();
    let hidden = from_limb.angle_to(p).ok()?;
    // inside of the light
    let (separation, hidden, size) = if size.v.is_nan() { (constant(PI), constant(0.0), constant(0.0)) } else { (separation, hidden, size) };
    Some(if umbra { separation - hidden + size } else { separation - hidden - size })
}

impl Measure {
    /// Whether Orekit has a function with derivatives, for those that do not consist of others.
    fn varies(&self) -> bool {
        matches!(self, Self::Apside | Self::Node(_) | Self::Plane(..) | Self::Altitude(_) | Self::Latitude(_) | Self::Longitude(_) | Self::LatitudeRate | Self::LongitudeRate | Self::Date(_)
            | Self::Between(..) | Self::Elevation { .. } | Self::Masked { .. } | Self::Culmination(_) | Self::Night { .. } | Self::Eclipse { .. } | Self::SeparationRate { .. })
    }

    /// The value of such a function; `None` where Orekit fails.
    fn varied(&self, scene: &Scene, own: Frame, path: &Path) -> Option<Varying> {
        let (mut world, date) = (World::new(scene, own), path.date());
        let from = world.node(own)?;
        match self {
            Self::Apside => Some(path.position()?.dot(path.motion()?[1])),
            Self::Date(at) => Some(date.since_epoch(*at)),
            Self::Between(start, end) => Some(least(date.since_epoch(*start), -date.since_epoch(*end))),
            Self::Node(frame) => { let to = world.node(*frame)?; Some(path.seen_in(&world.fields(), [from, to])?.0[2]) }
            Self::Plane(frame, normal) => { let to = world.node(*frame)?; Some(path.seen_in(&world.fields(), [from, to])?.dot_fixed(normal.normalize())) }
            Self::Altitude(_) | Self::Latitude(_) => {
                let to = world.node(Frame::Itrf)?;
                let mut p = path.position()?;
                if to != from { p = world.fields().position(from, to, &date, p).ok()?; }
                let point = scene.ellipsoid.field_geodetic(p);
                Some(match self { Self::Latitude(limit) => point.latitude - *limit, Self::Altitude(limit) => point.altitude - *limit, _ => return None })
            }
            Self::Longitude(limit) => {
                let to = world.node(Frame::Itrf)?;
                let longitude = world.fields().position(from, to, &date, path.position()?).ok()?.alpha();
                Some(normalize_angle(longitude, constant(*limit)) - *limit)
            }
            Self::LatitudeRate | Self::LongitudeRate => {
                let to = world.node(Frame::Itrf)?;
                let [p, v] = path.motion()?;
                let (mut p, latitude) = (first(p, v), matches!(self, Self::LatitudeRate));
                if to != from || !latitude { p = world.fields::<Rated>().position(from, to, &date.moving(), p).ok()?; }
                Some(if latitude { scene.ellipsoid.field_geodetic(p).latitude.d } else { p.alpha().d })
            }
            Self::Elevation { station, minimum, air } => {
                let station = world.station(station)?;
                let tree = world.fields();
                // Orekit changes to the frame of the station twice
                let elevation = tree.position(station, station, &date, path.seen_in(&tree, [from, station])?).ok()?.delta();
                Some(through(elevation, air) - *minimum)
            }
            Self::Masked { station, mask, air } => {
                let station = world.station(station)?;
                let sight = world.fields().tracking(station, from, &date, path.position()?).ok()?;
                Some(through(sight.elevation, air) - mask.elevation(sight.azimuth.v))
            }
            Self::Culmination(station) => {
                let (station, [p, v]) = (world.station(station)?, path.motion()?);
                Some(world.fields::<Rated>().position(from, station, &date.moving(), first(p, v)).ok()?.delta().d)
            }
            Self::Night { station, sun, dusk, air } => {
                let (station, sun) = (world.station(station)?, world.thing(sun)?);
                let tree = world.fields();
                let elevation = tree.position(from, station, &date, sun.position(scene, &tree, from, &date)?).ok()?.delta();
                Some(-through(elevation, air) + *dusk)
            }
            Self::Eclipse { light, radius, by, body, umbra, margin } => {
                let (to, light) = (world.node(*by)?, world.thing(light)?);
                let tree = world.fields();
                Some(eclipse(body, *radius, path.seen_in(&tree, [from, to])?, light.position(scene, &tree, to, &date)?, *umbra)? + *margin)
            }
            Self::SeparationRate { beacon, observer } => {
                let (beacon, observer, [p, v]) = (world.provided(beacon)?, world.provided(observer)?, path.motion()?);
                let (tree, date) = (world.fields::<Rated>(), date.moving());
                let (beacon, observer) = (beacon.position(scene, &tree, from, &date)?, observer.position(scene, &tree, from, &date)?);
                Some((first(p, v) - observer).angle_to(beacon - observer).ok()?.d)
            }
            _ => None,
        }
    }

    /// Why a body whose shadow is looked for shows no limb, if that is so.
    #[cold]
    fn hidden(&self, scene: &Scene, own: Frame, path: &Path) -> Option<Error> {
        let Self::Eclipse { by, body, .. } = self else { return None };
        let mut world = World::new(scene, own);
        let way = [world.node(own)?, world.node(*by)?];
        let Triple([x, y, z]) = path.seen_in(&world.fields(), way)?;
        Sunlight::no_limb(body, Vector3::new(x.v, y.v, z.v))
    }
}

/// What a filter around a detector remembers of its values with derivatives. Orekit has other filters for these, which are asked at the events alone.
pub(super) enum Sieve {
    Slope(History),
    /// The last shape, and whether it was asked at the present event already.
    Enabled(Shape, bool),
}

impl Sieve {
    /// Those around a detector, the outermost first.
    pub fn around(measure: &Measure, forward: bool) -> Vec<Self> {
        let (sieve, of) = match measure {
            Measure::Slope { of, .. } => (Self::Slope(History::new(forward)), of),
            Measure::Enabled { of, .. } => (Self::Enabled(Shape::Unset, false), of),
            _ => return Vec::new(),
        };
        std::iter::once(sieve).chain(Self::around(of, forward)).collect()
    }
}

impl Shape {
    /// The same as [`Shape::of`].
    fn of_varying(self, g: Varying) -> Varying {
        match self {
            Self::Unset => constant(0.0),
            Self::Same => g,
            Self::Opposite => -g,
            Self::Negative => least(constant(-f64::MIN_POSITIVE), least(-g, g)),
            Self::Positive => most(constant(f64::MIN_POSITIVE), most(-g, g)),
        }
    }
}

impl Live<'_> {
    /// Gets ready for an event: Orekit has all detectors with derivatives start there once more, and these the detectors that they were made from, but not the filters around those.
    pub fn stand(&mut self, sieves: &mut [Sieve]) {
        let Some((sieve, inner)) = sieves.split_first_mut() else { return self.stand_still() };
        if let Sieve::Enabled(_, asked) = sieve { *asked = false; }
        if let Some(part) = self.parts.first_mut() { part.stand(inner); }
    }

    /// The value at an event, for which [`Self::stand`] was called. `s` is the same without derivatives.
    pub fn varying(&mut self, sieves: &mut [Sieve], s: &View, path: &Path) -> Varying {
        let Some((sieve, inner)) = sieves.split_first_mut() else { return self.unfiltered(s, path) };
        let g = self.parts[0].varying(inner, s, path);
        let shape = match (sieve, self.measure) {
            (Sieve::Slope(history), Measure::Slope { increasing, .. }) => { let forward = history.forward; history.shape(s.date, |shape| shape.for_slope(g.v, *increasing, forward)) }
            (Sieve::Enabled(shape, asked), _) => {
                let enabled = self.parts[1].value(s) > 0.0;
                if !std::mem::replace(asked, true) { *shape = shape.for_state(g.v, enabled); }
                *shape
            }
            _ => Shape::Same,
        };
        shape.of_varying(g)
    }

    fn unfiltered(&mut self, s: &View, path: &Path) -> Varying {
        match self.measure {
            Measure::Not(_) => -self.parts[0].unfiltered(s, path),
            Measure::All(_) | Measure::Any(_) => {
                let (join, mut parts) = (if let Measure::All(_) = self.measure { least } else { most }, self.parts.iter_mut());
                let first = parts.next().map_or(constant(f64::NAN), |p| p.unfiltered(s, path));
                parts.fold(first, |g, p| join(g, p.unfiltered(s, path)))
            }
            m if m.varies() => m.varied(s.scene, s.own, path).unwrap_or_else(|| constant(m.hidden(s.scene, s.own, path).map_or_else(|| s.fail(), |why| s.fails(why)))),
            // Orekit asks the plain detector, also a filter with what that remembers
            _ => constant(self.value(s)),
        }
    }
}
