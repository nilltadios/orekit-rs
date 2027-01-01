//! What detectors look at: a satellite at one date, and the frames and bodies around it. Everything is computed when a
//! detector first asks for it, and what depends on the date alone is shared by satellites at common dates.
use super::moon;
use crate::analytical::{BrouwerLyddane, EcksteinHechler, Model};
use crate::attitude::Attitude;
use crate::bodies::{Body, BodyAxes, BodyFrame, Center, Ephemeris, Moment};
use crate::ellipsoid::Ellipsoid;
use crate::errors::{Error, Hipparchus};
use crate::frames::dual::{Dual, DualRotation};
use crate::frames::{gcrf_to_teme, teme_to_gcrf_static, Earth, EarthFrame, FullTransform, NutationGrid, Spin, StaticTransform, TemeGrid, Transform};
use crate::geodetic;
use crate::ground::Station;
use crate::magnetic::MagneticModels;
use crate::math::lanes::Lanes;
use crate::math::{Convention, Rotation, Vector3};
use crate::orbits::{is_fall, mean_motion, Anomaly, Circular, Elements, Equinoctial, Keplerian, Orbit};
use crate::propagation::{Seen, Variables};
use crate::propagator::nowhere;
use crate::time::Epoch;
use crate::tle::{self, ResonanceCursor, Sgp4};
use std::sync::OnceLock;

const NAN: Vector3 = Vector3::new(f64::NAN, f64::NAN, f64::NAN);
/// A change of frame that needs an ephemeris without one.
const NOWHERE: Transform = Transform { translation: NAN, ..Transform::IDENTITY };

/// Satellites that move by formula. Those on two-line elements move in TEME, the others in GCRF.
#[derive(Clone, Copy)]
pub enum Fleet<'a> {
    Tle(&'a [Sgp4]),
    /// Two-body motion, each orbit with the date of its elements.
    Kepler { orbits: &'a [(Epoch, Keplerian)], mu: f64 },
    BrouwerLyddane { models: &'a [Result<BrouwerLyddane, Error>], mu: f64 },
    EcksteinHechler { models: &'a [Result<EcksteinHechler, Error>], mu: f64 },
}

/// Position and velocity, with the semi-major axis or all elements if they describe the motion.
#[derive(Clone, Copy)]
pub(crate) struct Place {
    pub p: Vector3,
    pub v: Vector3,
    pub a: Option<f64>,
    pub orbit: Option<Keplerian>,
    /// The position that Orekit gives together with the velocity, if it rounds it differently: `getPosition()` of an orbit made from
    /// position and velocity comes from its elements.
    pub paired: Option<Vector3>,
}

impl Place {
    /// Where Orekit gives an orbit's position and velocity together.
    pub fn motion(&self) -> (Vector3, Vector3) { (self.paired.unwrap_or(self.p), self.v) }
}

impl<'a> Fleet<'a> {
    pub const NONE: Fleet<'a> = Fleet::Kepler { orbits: &[], mu: 0.0 };

    pub(super) fn len(&self) -> usize {
        match self {
            Self::Tle(t) => t.len(),
            Self::Kepler { orbits, .. } => orbits.len(),
            Self::BrouwerLyddane { models, .. } => models.len(),
            Self::EcksteinHechler { models, .. } => models.len(),
        }
    }

    pub(crate) fn moves_in(&self) -> Frame { if matches!(self, Self::Tle(_)) { Frame::Teme } else { Frame::Gcrf } }
    /// Gravitational coefficient of the motion.
    pub(super) fn mu(&self) -> f64 {
        match self { Self::Tle(_) => tle::MU, Self::Kepler { mu, .. } | Self::BrouwerLyddane { mu, .. } | Self::EcksteinHechler { mu, .. } => *mu }
    }

    /// An error where the model stops working. Decaying two-line elements can also give NaN, which Orekit accepts.
    pub(super) fn at(&self, satellite: usize, date: Epoch, cursor: &mut ResonanceCursor) -> Result<Place, Error> {
        let formula = |s: [f64; 6]| Place { p: Vector3::new(s[0], s[1], s[2]), v: Vector3::new(s[3], s[4], s[5]), a: None, orbit: None, paired: None };
        match self {
            Self::Tle(models) => {
                let model = &models[satellite];
                let (p, v) = model.at_minutes(date.since(model.tle().epoch) / 60.0, cursor)?;
                Ok(Place { p, v, a: None, orbit: None, paired: None })
            }
            Self::Kepler { orbits, mu } => {
                let (start, orbit) = &orbits[satellite];
                // Orekit's propagator keeps the mean anomaly, also for the date of the orbit itself
                let orbit = orbit.with_mean().shifted(*mu, date.since(*start));
                let (p, v) = orbit.position_velocity(*mu);
                Ok(Place { p, v, a: Some(orbit.a), orbit: Some(orbit), paired: None })
            }
            Self::BrouwerLyddane { models, .. } => {
                let model = models[satellite].as_ref().map_err(Error::clone)?;
                let dt = date.since(model.start());
                let [s] = model.states(Lanes([dt]));
                if s[0].is_nan() { return Err(nowhere(date)); }
                let orbit = model.osculating(dt);
                Ok(Place { a: Some(orbit.a), orbit: Some(orbit), ..formula(s) })
            }
            Self::EcksteinHechler { models, .. } => {
                let model = models[satellite].as_ref().map_err(Error::clone)?;
                let [s] = model.states(Lanes([date.since(model.start())]));
                if s[0].is_nan() { Err(nowhere(date)) } else { Ok(formula(s)) }
            }
        }
    }
}

/// Frames in which a detector can look at the satellite.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Frame {
    /// The one the satellite moves in.
    Own,
    Gcrf, Teme, Itrf,
    /// Any other frame of the Earth.
    Earth(EarthFrame),
    /// Turning with the Moon, whose centre is the origin.
    Moon,
    /// Of any body or two bodies.
    Of(BodyFrame),
    /// Any frame of the tree in which a satellite is propagated.
    Tree(crate::frames::Frame),
}

impl Frame {
    /// The same among the frames of bodies.
    fn of_bodies(self) -> Option<BodyFrame> { match self { Self::Gcrf => Some(BodyFrame::GCRF), Self::Of(frame) => Some(frame), _ => None } }
}

/// Something else than the satellite itself.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Object {
    Body(Body),
    /// A place on the ground.
    Station(super::Site),
    /// A satellite, by its number in [`Scene::others`].
    Other(usize),
}

/// A position that can be differentiated by date (ExtendedPositionProvider).
#[derive(Clone, Copy, Debug)]
pub enum Provider { Body(Body), Station(super::Site) }

impl Provider {
    /// The field version of OneAxisEllipsoid.transform multiplies by a reciprocal.
    pub fn station(earth: &Ellipsoid, latitude: f64, longitude: f64, altitude: f64) -> Self {
        use crate::math::fast::sin_cos;
        let g = crate::ellipsoid::Geodetic::normalized(latitude, longitude, altitude);
        let ((sl, cl), (sp, cp)) = (sin_cos(g.longitude), sin_cos(g.latitude));
        let e2 = earth.flattening * (2.0 - earth.flattening);
        let n = (1.0 / (1.0 - sp * sp * e2).sqrt()) * earth.radius;
        let r = (n + altitude) * cp;
        let ratio = 1.0 - earth.flattening;
        let offset = -Vector3::new(r * cl, r * sl, sp * (altitude + n * (ratio * ratio)));
        Self::Station(super::Site { station: Station { offset, rotation: Station::at(earth, &g).rotation }, point: g })
    }
}

/// The world in which satellites move.
#[derive(Clone, Copy)]
pub struct Scene<'a> {
    pub earth: &'a Earth,
    /// Speed up the frames; `None` for results bit-identical to Orekit's exact frames.
    pub grids: Option<&'a (NutationGrid, TemeGrid)>,
    /// Shape of the Earth.
    pub ellipsoid: Ellipsoid,
    /// Needed for celestial bodies.
    pub ephemeris: Option<&'a Ephemeris>,
    /// Satellites that detectors compare the watched ones with.
    pub others: Fleet<'a>,
    /// How the watched satellites are oriented, for fields of view.
    pub attitude: Attitude,
    /// Models of the magnetic field.
    pub magnetic: [Option<&'a MagneticModels>; 2],
}

/// What depends on the date only.
pub(crate) struct Sky {
    pub date: Epoch,
    /// TEME to GCRF for positions, and GCRF to TEME with its rate: Orekit rounds the two differently.
    teme: OnceLock<Rotation>,
    teme_spin: OnceLock<Spin>,
    itrf: OnceLock<Spin>,
    /// From the frame of the satellites, which is the same for all.
    varying: OnceLock<DualRotation>,
    sun: OnceLock<Vector3>,
    /// Another frame from GCRF or, for frames of the mean equator, from TEME.
    other: OnceLock<(Frame, Frame, Transform)>,
    /// The same from or to the frame of a satellite without a central body.
    around: OnceLock<(Frame, Frame, Transform)>,
}

fn still(rotation: Rotation) -> Transform { Spin { rotation, rate: Vector3::ZERO }.into() }
/// From the frame of a station's offset to its axes.
fn topocentric(s: &Station) -> Transform { Transform { translation: s.offset, ..still(s.rotation) } }

impl Sky {
    pub fn new(date: Epoch) -> Self {
        Self { date, teme: OnceLock::new(), teme_spin: OnceLock::new(), itrf: OnceLock::new(), varying: OnceLock::new(), sun: OnceLock::new(), other: OnceLock::new(), around: OnceLock::new() }
    }
    fn teme(&self, scene: &Scene) -> Rotation {
        *self.teme.get_or_init(|| scene.grids.map_or_else(|| teme_to_gcrf_static(self.date), |g| g.1.at(self.date)))
    }
    fn teme_spin(&self) -> &Spin { self.teme_spin.get_or_init(|| gcrf_to_teme(self.date)) }
    pub fn itrf(&self, scene: &Scene) -> &Spin { self.itrf.get_or_init(|| scene.earth.gcrf_to_itrf(self.date, scene.grids.map(|g| &g.0))) }

    /// Position of a body in GCRF.
    fn body(&self, scene: &Scene, body: Body) -> Vector3 {
        let Some(e) = scene.ephemeris else { return NAN };
        if body != Body::Sun { return e.position(body, Moment::new(self.date)); }
        *self.sun.get_or_init(|| e.position(body, Moment::new(self.date)))
    }

    /// Change of frame for positions; the rates in the result mean nothing.
    fn place(&self, scene: &Scene, from: Frame, to: Frame) -> Transform {
        let turn = still;
        if from == to { return Transform::IDENTITY; }
        match (from, to) {
            (Frame::Gcrf, Frame::Itrf) => turn(self.itrf(scene).rotation),
            (Frame::Teme, Frame::Gcrf) => turn(self.teme(scene)),
            (Frame::Gcrf, Frame::Teme) => turn(self.teme(scene).revert()),
            (Frame::Teme, Frame::Itrf) => turn(self.teme(scene).compose(self.itrf(scene).rotation, Convention::FrameTransform)),
            _ => {
                let compute = || match to {
                    Frame::Earth(f) => scene.earth.seen_from(from == Frame::Teme, f, self.date, false),
                    Frame::Moon => self.place(scene, from, Frame::Gcrf).then(&moon::fixed(self.body(scene, Body::Moon), self.date)),
                    _ => Transform::IDENTITY,
                };
                if let (Frame::Of(_), _) | (_, Frame::Of(_)) = (from, to) { return self.around(scene, from, to); }
                let (a, b, t) = self.other.get_or_init(|| (from, to, compute()));
                if (*a, *b) == (from, to) { *t } else { compute() }
            }
        }
    }

    /// Change of frame for positions, if one is the frame of a body. Orekit goes by the frame above both, which is GCRF unless both are such frames.
    fn around(&self, scene: &Scene, from: Frame, to: Frame) -> Transform {
        let compute = || match (from.of_bodies(), to.of_bodies()) {
            (Some(a), Some(b)) => scene.ephemeris.map_or(NOWHERE, |e| {
                let StaticTransform { translation, rotation } = e.static_transform(a, b, Moment::new(self.date));
                Transform { translation, ..still(rotation) }
            }),
            _ => self.place(scene, from, Frame::Gcrf).then(&self.place(scene, Frame::Gcrf, to)),
        };
        // the way to GCRF is what others are made of
        if to != Frame::Gcrf { return compute(); }
        let (a, b, t) = self.around.get_or_init(|| (from, to, compute()));
        if (*a, *b) == (from, to) { *t } else { compute() }
    }

    /// Change of frame for positions and velocities.
    fn motion(&self, scene: &Scene, from: Frame, to: Frame) -> Transform {
        if from == to { return Transform::IDENTITY; }
        if let (Frame::Of(_), _) | (_, Frame::Of(_)) = (from, to) {
            return match (from.of_bodies(), to.of_bodies()) {
                (Some(a), Some(b)) => scene.ephemeris.map_or(NOWHERE, |e| e.transform(a, b, Moment::new(self.date))),
                _ => self.motion(scene, from, Frame::Gcrf).then(&self.motion(scene, Frame::Gcrf, to)),
            };
        }
        match (from, to) {
            (Frame::Gcrf, Frame::Teme) => (*self.teme_spin()).into(),
            (_, Frame::Earth(f)) => scene.earth.seen_from(from == Frame::Teme, f, self.date, true),
            (Frame::Teme, _) => {
                let back = Transform::from(self.teme_spin().inverse());
                if to == Frame::Gcrf { back } else { back.then(&self.motion(scene, Frame::Gcrf, to)) }
            }
            (_, Frame::Itrf) => (*self.itrf(scene)).into(),
            _ => self.place(scene, from, to),
        }
    }
}

/// A satellite at one date, as a detector sees it.
#[derive(Clone, Copy)]
pub(crate) struct View<'a> {
    pub scene: &'a Scene<'a>,
    pub sky: &'a Sky,
    pub date: Epoch,
    /// Frame of the state: GCRF or TEME, or that of a body without a central attraction.
    pub own: Frame,
    /// How the attitude is given there, if that is not in the frame of the state.
    pub seen: Option<&'a Seen<'a>>,
    pub mu: f64,
    pub at: Place,
    /// The position and velocity that the attitude follows, if they are not those of the satellite.
    pub facing: Option<(Vector3, Vector3)>,
    /// The orbit if its place does not say everything about it.
    pub whole: Option<&'a Orbit>,
    /// Take the attitude without its rate, which Orekit rounds differently.
    pub frozen: bool,
    /// The attitude, if it is known better than from the scene.
    pub turned: Option<Rotation>,
    /// The position alone, if Orekit rounds it in another way than with the velocity.
    pub alone: Option<Vector3>,
    /// Only signs are wanted, from frames that are interpolated: see [`Measure::sign`](super::Measure).
    pub rough: bool,
    /// Set when something could not be computed where Orekit throws an exception.
    pub broken: &'a Broken,
}

/// Where and why something could not go on. The first time counts.
pub type Broken = std::cell::OnceCell<(Epoch, Error)>;

impl<'a> View<'a> {
    fn frame(&self, f: Frame) -> Frame { match f { Frame::Own => self.own,
        // Orekit goes by the frame above both
        Frame::Moon if matches!(self.own, Frame::Of(_)) => Frame::Of(BodyFrame::new(Center::Moon, BodyAxes::Fixed)),
        Frame::Earth(EarthFrame::Gcrf) => Frame::Gcrf, Frame::Earth(EarthFrame::Itrf) => Frame::Itrf, Frame::Of(BodyFrame::GCRF) => Frame::Gcrf, f => f } }
    /// What is known in a tree of frames, and the orientation of the Earth if the way to the ground needs it.
    fn tree(&self) -> Option<(&'a Seen<'a>, Spin)> {
        let seen = self.seen.filter(|seen| seen.in_tree())?;
        Some((seen, if seen.needs_earth() { *self.sky.itrf(self.scene) } else { Spin::IDENTITY }))
    }
    fn nowhere(&self) -> Vector3 { self.fails(Error::refused("a frame or a body that was not given")); NAN }
    pub fn fail(&self) -> f64 { self.fails(Error::refused("a detector has no value here")) }
    #[cold]
    pub fn fails(&self, why: impl Into<Error>) -> f64 {
        self.broken.get_or_init(|| (self.date, why.into()));
        f64::NAN
    }

    /// Ends the search if a value is not a number: Orekit finds no direction to a body in the origin. It goes on with a satellite whose position is not a number.
    pub fn known(&self, g: f64) -> f64 { if g.is_nan() && !self.at.p.x.is_nan() { self.fails(Hipparchus::ZeroNorm) } else { g } }
    /// The same for a function that makes directions one long.
    pub fn directed(&self, g: f64) -> f64 { if g.is_nan() && !self.at.p.x.is_nan() { self.fails(Hipparchus::CannotNormalizeAZeroNormVector) } else { g } }

    /// Position of the satellite in its own frame, as Orekit gives it without the velocity.
    pub fn here(&self) -> Vector3 { self.alone.unwrap_or(self.at.p) }
    /// The same in any frame.
    pub fn position(&self, frame: Frame) -> Vector3 {
        let to = self.frame(frame);
        if to == self.own { self.here() } else if let Some((seen, earth)) = self.tree() {
            seen.between::<StaticTransform>([self.own, to], self.date, earth).map_or_else(|| self.nowhere(), |t| t.position(self.here()))
        } else { self.sky.place(self.scene, self.own, to).position(self.here()) }
    }
    pub fn position_velocity(&self, frame: Frame) -> (Vector3, Vector3) {
        let to = self.frame(frame);
        let (p, v) = self.at.motion();
        if to == self.own { (p, v) } else if let Some((seen, earth)) = self.tree() {
            seen.between::<FullTransform>([self.own, to], self.date, earth).map_or_else(|| (self.nowhere(), NAN), |t| Transform::from(t).position_velocity(p, v))
        } else { self.sky.motion(self.scene, self.own, to).position_velocity(p, v) }
    }

    /// The station for positions in the satellite's own frame.
    pub fn station(&self, s: &Station) -> Station {
        if let Some((seen, earth)) = self.tree() {
            let t: StaticTransform = seen.station(s, self.own, false, self.date, earth).unwrap_or_else(|| StaticTransform { translation: self.nowhere(), rotation: Rotation::IDENTITY });
            return Station { offset: t.translation, rotation: t.rotation };
        }
        let s = s.after(self.sky.itrf(self.scene).rotation);
        match self.own {
            Frame::Teme => s.after(self.sky.teme(self.scene)),
            Frame::Of(_) => {
                let t = self.sky.place(self.scene, self.own, Frame::Gcrf);
                let s = s.after(t.spin.rotation);
                Station { offset: t.translation + s.offset, ..s }
            }
            _ => s,
        }
    }
    /// The change from the satellite's own frame to a station, for velocities.
    pub fn station_motion(&self, s: &Station) -> Transform {
        if let Some((seen, earth)) = self.tree() { return seen.station(s, self.own, false, self.date, earth).unwrap_or(NOWHERE); }
        let s = Transform::from(*self.sky.itrf(self.scene)).then(&topocentric(s));
        match (self.own, self.scene.ephemeris) {
            (Frame::Teme, _) => Transform::from(self.sky.teme_spin().inverse()).then(&s),
            (Frame::Of(frame), Some(e)) => e.transform(frame, BodyFrame::GCRF, Moment::new(self.date)).then(&s),
            _ => s,
        }
    }

    fn other(&self, k: usize) -> Place {
        let others = &self.scene.others;
        let place = if k < others.len() { others.at(k, self.date, &mut ResonanceCursor::default()) } else { Err(Error::refused("another satellite that was not given")) };
        place.unwrap_or_else(|why| { self.fails(why); Place { p: NAN, v: NAN, a: None, orbit: None, paired: None } })
    }

    pub fn object(&self, object: &Object, frame: Frame) -> Vector3 {
        let to = self.frame(frame);
        if let Some((seen, earth)) = self.tree() {
            return match object {
                Object::Body(b) => seen.center((*b).into(), to, self.date, earth),
                Object::Station(s) => seen.station::<StaticTransform>(s, to, true, self.date, earth).map(|t| t.position(Vector3::ZERO)),
                Object::Other(k) => seen.between::<StaticTransform>([self.scene.others.moves_in(), to], self.date, earth).map(|t| t.position(self.other(*k).p)),
            }.unwrap_or_else(|| self.nowhere());
        }
        match object {
            Object::Body(b) => {
                if let (Frame::Moon, Some(e)) = (to, self.scene.ephemeris) {
                    // Orekit adds up the origins first
                    let [origin, p] = e.about_origin(*b, Moment::new(self.date));
                    let t = self.sky.place(self.scene, Frame::Gcrf, to);
                    return Transform { translation: origin + t.translation, ..t }.position(p);
                }
                if let (Frame::Of(frame), Some(e)) = (to, self.scene.ephemeris) { return e.position_in((*b).into(), frame, Moment::new(self.date)); }
                let p = self.sky.body(self.scene, *b);
                if to == Frame::Gcrf { p } else { self.sky.place(self.scene, Frame::Gcrf, to).position(p) }
            }
            Object::Station(s) => {
                if to == Frame::Itrf { return topocentric(s).inverse().position(Vector3::ZERO); }
                let back = still(self.sky.itrf(self.scene).rotation).then(&topocentric(s)).inverse();
                back.then(&self.sky.place(self.scene, Frame::Gcrf, to)).position(Vector3::ZERO)
            }
            Object::Other(k) => {
                let from = self.scene.others.moves_in();
                let p = self.other(*k).p;
                if to == from { p } else { self.sky.place(self.scene, from, to).position(p) }
            }
        }
    }

    /// Position differentiated by date. The usual velocities do not have the rounding of field positions.
    pub fn moving(&self, object: &Provider) -> [Dual; 3] {
        let turn = match self.own {
            Frame::Gcrf => None,
            Frame::Teme => Some(crate::frames::turning_to_teme(self.date)),
            _ => return [Dual::constant(self.fails(Error::refused("angular separations change in GCRF and TEME only"))); 3],
        };
        match object {
            Provider::Body(b) => {
                let Some(e) = self.scene.ephemeris else { return [Dual::constant(self.fails(Error::refused("the detector looks at a body, and there is no ephemeris"))); 3] };
                let p = e.differentiated(*b, Moment::new(self.date));
                turn.map_or(p, |q| q.apply(p))
            }
            Provider::Station(station) => {
                let earth = self.scene.earth.turning_to_itrf(false, self.date);
                let q = earth.then(DualRotation::constant(station.rotation));
                let t = earth.revert().apply(geodetic::dual(station.offset, Vector3::ZERO));
                let back = q.revert();
                turn.map_or(back, |r| back.then(r)).apply(q.apply(t).map(|x| -x))
            }
        }
    }

    pub fn object_motion(&self, object: &Object, frame: Frame) -> (Vector3, Vector3) {
        let to = self.frame(frame);
        if let Some((seen, earth)) = self.tree() {
            let moved = |t: FullTransform, p, v| Transform::from(t).position_velocity(p, v);
            return match object {
                Object::Body(b) => seen.center_motion((*b).into(), to, self.date, earth),
                Object::Station(s) => seen.station(s, to, true, self.date, earth).map(|t| moved(t, Vector3::ZERO, Vector3::ZERO)),
                Object::Other(k) => seen.between([self.scene.others.moves_in(), to], self.date, earth).map(|t| { let at = self.other(*k); moved(t, at.p, at.v) }),
            }.unwrap_or_else(|| (self.nowhere(), NAN));
        }
        let from_gcrf = || self.sky.motion(self.scene, Frame::Gcrf, to);
        match object {
            Object::Body(b) => {
                let Some(e) = self.scene.ephemeris else { return (NAN, NAN) };
                if let Frame::Of(frame) = to { let [p, v, _] = e.state_in((*b).into(), frame, Moment::new(self.date)); return (p, v); }
                let (p, v) = e.position_velocity(*b, Moment::new(self.date));
                from_gcrf().position_velocity(p, v)
            }
            Object::Station(s) => {
                if to == Frame::Itrf { return topocentric(s).inverse().position_velocity(Vector3::ZERO, Vector3::ZERO); }
                let back = Transform::from(*self.sky.itrf(self.scene)).then(&topocentric(s)).inverse();
                back.then(&from_gcrf()).position_velocity(Vector3::ZERO, Vector3::ZERO)
            }
            Object::Other(k) => {
                let from = self.scene.others.moves_in();
                let Place { p, v, .. } = self.other(*k);
                if to == from { (p, v) } else { self.sky.motion(self.scene, from, to).position_velocity(p, v) }
            }
        }
    }

    /// From the Earth-fixed frame to the axes of the satellite.
    pub fn turn_from_ground(&self) -> Rotation {
        if let Some((seen, earth)) = self.tree() { return seen.from_ground::<StaticTransform>(self.date, earth).rotation.compose(self.attitude(), Convention::FrameTransform); }
        let back = self.sky.itrf(self.scene).rotation.revert();
        let own = match self.own {
            Frame::Teme => back.compose(self.sky.teme(self.scene).revert(), Convention::FrameTransform),
            Frame::Of(_) => back.compose(self.sky.place(self.scene, Frame::Gcrf, self.own).spin.rotation, Convention::FrameTransform),
            _ => back,
        };
        own.compose(self.attitude(), Convention::FrameTransform)
    }

    /// From the satellite's own frame to its axes, as in Orekit's states, which come with the rate of this rotation unless they
    /// are `frozen`.
    pub fn attitude(&self) -> Rotation {
        if let Some(q) = self.turned { return q; }
        let (p, v) = self.facing.unwrap_or_else(|| self.at.motion());
        if let Some(seen) = self.seen {
            let to_earth = || self.sky.itrf(self.scene).rotation;
            return if self.frozen { seen.rotation(&self.scene.attitude, self.date, p, v, to_earth) }
                else { seen.rotation_with_rate(&self.scene.attitude, self.date, p, v, [&|| self.itrf().now(), &to_earth]) };
        }
        if self.frozen { return self.scene.attitude.rotation(p, v, || self.sky.place(self.scene, self.own, Frame::Itrf).spin.rotation); }
        self.scene.attitude.rotation_with_rate(p, v, [&|| self.itrf().now(), &|| self.sky.motion(self.scene, self.own, Frame::Itrf).spin.rotation])
    }

    /// From the satellite's own frame to the Earth-fixed one, with its rate.
    fn itrf(&self) -> DualRotation {
        *self.sky.varying.get_or_init(|| self.scene.earth.turning_to_itrf(self.own == Frame::Teme, self.date))
    }

    /// Earth-fixed position with its rate.
    pub fn earth_fixed(&self) -> [Dual; 3] {
        let (p, v) = self.at.motion();
        self.itrf().apply(geodetic::dual(p, v))
    }

    /// Rate of the axes of the station, expressed in the inertial frame.
    pub fn station_rate(&self, station: &Station) -> f64 {
        if let Some((seen, earth)) = self.tree() { return seen.station::<FullTransform>(station, self.own, true, self.date, earth).map_or(f64::NAN, |t| Transform::from(t).spin.rate.norm()); }
        let back = Transform::from(*self.sky.itrf(self.scene)).then(&topocentric(station)).inverse();
        back.then(&self.sky.motion(self.scene, Frame::Gcrf, self.own)).spin.rate.norm()
    }

    /// Semi-major axis and eccentricity as given by the orbit itself.
    pub fn shape(&self) -> (f64, f64) {
        if let Some(whole) = self.whole {
            return whole.shape().map_or_else(|why| { let none = self.fails(why); (none, none) }, |[a, e, _]| (a, e));
        }
        if let Some(k) = self.at.orbit { return (k.a, k.e); }
        let (p, v, a) = (self.at.p, self.at.v, self.a());
        let mu_a = self.mu * a;
        let e = if a > 0.0 {
            let es = p.dot(v) / mu_a.sqrt();
            let ec = p.norm() * v.norm_sq() / self.mu - 1.0;
            (ec * ec + es * es).sqrt()
        } else { (1.0 - p.cross(v).norm_sq() / mu_a).sqrt() };
        (a, e)
    }

    /// Semi-major axis (m).
    pub fn a(&self) -> f64 {
        self.at.a.unwrap_or_else(|| { let r = self.at.p.norm(); r / (2.0 - r * self.at.v.norm_sq() / self.mu) })
    }
    pub fn period(&self) -> f64 {
        let a = self.a();
        if a > 0.0 { 2.0 * std::f64::consts::PI * a * (a / self.mu).sqrt() } else { f64::INFINITY }
    }
    pub fn mean_motion(&self) -> f64 { mean_motion(self.a(), self.mu) }

    /// The angle along the orbit; NaN if the elements cannot describe it.
    pub fn angle(&self, angle: Angle, kind: Anomaly) -> f64 {
        let Place { p, v, orbit, .. } = self.at;
        if let Some(whole) = self.whole {
            let elements = match angle { Angle::Anomaly => Variables::Keplerian(kind), Angle::Latitude => Variables::Circular(kind), Angle::Longitude => Variables::Equinoctial(kind) };
            return whole.convert(elements).and_then(|o| o.angle_alone(kind)).unwrap_or_else(|why| self.fails(why));
        }
        match (angle, orbit) {
            // on a hyperbola Orekit first sees that, except for the anomaly
            (Angle::Longitude, None) if is_fall(p, v) && self.a() > 0.0 => Err(Hipparchus::CannotNormalizeAZeroNormVector.into()),
            (_, None) if is_fall(p, v) && (angle == Angle::Anomaly || self.a() > 0.0) => Err(Hipparchus::ZeroNorm.into()),
            (Angle::Anomaly, Some(k)) => Ok(k.angle(kind)),
            (Angle::Anomaly, None) => Keplerian::from_cartesian_orbit(p, v, self.mu, kind).map(|k| k.angle(kind)),
            (Angle::Latitude, Some(k)) => Ok(Circular::from_keplerian(&k, kind).angle(kind)),
            (Angle::Latitude, None) => Circular::from_cartesian_orbit(p, v, self.mu, kind).map(|k| k.angle(kind)),
            (Angle::Longitude, Some(k)) => Ok(Equinoctial::from_keplerian(&k, kind).angle(kind)),
            (Angle::Longitude, None) => Equinoctial::from_cartesian_orbit(p, v, self.mu, kind).map(|k| k.angle(kind)),
        }.unwrap_or_else(|why| self.fails(why))
    }
}

/// The angles that tell where a satellite is along its orbit: from perigee, from the node or from the x axis.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Angle { Anomaly, Latitude, Longitude }
