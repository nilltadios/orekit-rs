//! Forces that few propagations need. They act after the usual ones of [`Forces`](crate::propagation::Forces) and before the
//! engines of its manoeuvres, one at a time in the order given.
pub mod craft;
pub mod drag;
pub mod empirical;
pub mod engine;
pub mod gravity;
pub mod light;
mod partials;
pub mod small;
mod spans;

pub use craft::{Craft, Facing, Hull, Panel, Panels, Surface};
pub use drag::{Exposed, Hulls};
pub use empirical::{Direction, Empirical, Size};
pub use engine::{Engine, Segment, Thrust, Trigger};
pub use gravity::J2;
pub use light::{Hiding, Light, Place, Rediffused, Shadow, Solar};
pub use partials::Adjustable;
use partials::tabled;
pub(crate) use partials::{Varied, ATTRACTION, CENTRAL_ATTRACTION, COEFFICIENT, FLOW, FLOWS_OUT, LIGHT_FACTOR, REFLECTION, THRUST};
pub use small::{Changed, SmallImpulse};
pub use spans::Spans;
pub(crate) use spans::corners;

use crate::atmosphere::{msis::Seasons, wind, wind_through, Atmosphere};
use crate::attitude::{Attitude, Guidance, Sky};
use crate::bodies::{Body, BodyAxes, BodyFrame, Ephemeris, Moment};
use crate::ellipsoid::Ellipsoid;
use crate::errors::Error;
use crate::events::{Detector, Scene, Watching};
use crate::frames::{self, Earth, FieldProvider, FieldStaticTransform, FieldKinematicTransform, FieldTransform, FieldTree, Spin, StaticTransform, Transform, Tree};
use crate::math::gradient::{Gradient, Triple};
use crate::math::scalar::Derivative2;
use crate::math::{Rotation, Vector3};
use crate::parameters::{by_name, Drivers, List};
use crate::propagation::{inertial, Action, Event, Parameter, Seen};
use crate::time::{Epoch, FieldEpoch};
use std::sync::Arc;

/// A satellite at one date, in GCRF or, with `seen`, in the frame of its motion. `attitude` leads from there to its own axes, if a force needs it.
#[derive(Clone, Copy)]
pub struct Satellite<'a> { pub date: Epoch, pub p: Vector3, pub v: Vector3, pub mass: f64, pub attitude: Rotation, pub seen: Option<&'a Seen<'a>> }

impl Satellite<'_> {
    /// Position of a body in the frame of the satellite.
    fn body(&self, ephemeris: &Ephemeris, body: Body) -> Vector3 {
        match self.seen { None => ephemeris.position(body, Moment::new(self.date)), Some(seen) => seen.body(body, self.date) }
    }

    /// The same with its rate, as Orekit gets it from a date with derivatives.
    fn body_varied(&self, ephemeris: &Ephemeris, body: Body) -> (Vector3, Vector3) {
        match self.seen { None => ephemeris.varied(body, Moment::new(self.date)), Some(seen) => seen.body_varied(body, self.date) }
    }

    /// The rotation by another law than its own, given the one from GCRF to Earth-fixed.
    fn turned(&self, law: &Attitude, earth: Rotation) -> Rotation {
        match self.seen { None => law.rotation(self.p, self.v, || earth), Some(seen) => seen.rotation(law, self.date, self.p, self.v, || earth) }
    }
}

#[derive(Clone)]
#[allow(clippy::large_enum_variant)] // a satellite has few of them
pub enum Force<'a> {
    /// Dragging of space by the turning Earth, given the central attraction (`LenseThirringRelativity`).
    LenseThirring { gm: f64 },
    /// Curvature of space by the Sun, given its attraction (`DeSitterRelativity`).
    DeSitter { gm: f64, ephemeris: &'a Ephemeris },
    /// The flattening of the Earth alone (`J2OnlyPerturbation`).
    OnlyJ2 { gm: f64, radius: f64, j2: J2 },
    /// What GCRF adds because it falls with the Earth, as seen from the barycentre of the solar system (`InertialForces`).
    Falling(&'a Ephemeris),
    /// Pressure of sunlight with a choice of shadows (`SolarRadiationPressure`, `RadiationPressureModel`).
    Light(Light<'a>),
    /// Light and heat from the Earth (`KnockeRediffusedForceModel`).
    Rediffused(Rediffused<'a>),
    /// Empirical pressure of sunlight for navigation satellites (`ECOM2`).
    Solar(Solar<'a>),
    /// Drag by any model of the air, on a sphere or on panels (`DragForce`), which may change (`TimeSpanDragForce`).
    Air { atmosphere: Atmosphere<'a>, ellipsoid: Ellipsoid, hull: Hulls<'a> },
    /// `ParametricAcceleration`, `TimeSpanParametricAcceleration`.
    Empirical(Empirical),
    /// An engine, which only burns in a propagation (`Maneuver`).
    Engine(Engine),
}

/// The additional forces on one satellite, and what their detectors see, with the attitude of the satellite.
#[derive(Clone)]
pub struct More<'a> { pub(crate) forces: Vec<Force<'a>>, pub scene: Scene<'a>,
    /// Gives the attitude instead of the scene, also to all that watch the propagation.
    pub guidance: Option<Arc<Guidance>>,
    /// See [`Self::by_name`].
    pub(crate) named: bool,
    /// The frames that its laws may need, and the one of the motion among them.
    pub(crate) tree: Option<(&'a Tree<'a>, frames::Frame)>,
    pub(crate) given: Vec<(frames::Frame, Given)> }

/// How a frame of the user changes at dates with derivatives.
pub(crate) type Given = Arc<dyn FieldProvider<Smooth> + Send + Sync>;
type Smooth = Derivative2<f64>;

/// One of these for several propagations.
struct Shared(Given);

impl FieldProvider<Smooth> for Shared {
    fn full(&self, tree: &FieldTree<'_, Smooth>, date: &FieldEpoch<Smooth>) -> Result<FieldTransform<Smooth>, Error> { self.0.full(tree, date) }
    fn kinematic(&self, tree: &FieldTree<'_, Smooth>, date: &FieldEpoch<Smooth>) -> Result<FieldKinematicTransform<Smooth>, Error> { self.0.kinematic(tree, date) }
    fn fixed(&self, tree: &FieldTree<'_, Smooth>, date: &FieldEpoch<Smooth>) -> Result<FieldStaticTransform<Smooth>, Error> { self.0.fixed(tree, date) }
}

/// Whether an attitude depends on the orientation of the Earth.
fn looks_down(law: &Attitude) -> bool { matches!(law, Attitude::Nadir(_) | Attitude::Centre(_)) }

impl<'a> More<'a> {
    /// Forces with the attitude of the satellite, or what guides it. Parameters of one name that change over time get the same [`Parameter`], also if they are of several forces.
    pub fn new(mut forces: Vec<Force<'a>>, scene: Scene<'a>, guidance: Option<Arc<Guidance>>) -> Self {
        let mut known: Vec<(String, Parameter)> = Vec::new();
        for (force, f) in forces.iter_mut().enumerate() {
            for (k, a) in f.table().into_iter().flatten().enumerate() {
                if !matches!(a.parameter, Parameter::Own { .. }) { continue; }
                a.parameter = known.iter().find(|n| n.0 == a.driver.name).map_or(Parameter::Own { force, k }, |n| n.1);
                known.push((a.driver.name.clone(), a.parameter));
            }
        }
        Self { forces, scene, guidance, named: false, tree: None, given: Vec::new() }
    }

    /// Lets the laws work in the frames of a tree ([`Law::Framed`](crate::attitude::Law)). The motion is in the frame `own` of the tree: GCRF, or without a central body that of
    /// [`Free`](crate::propagation::Free).
    pub fn seen_in(self, tree: &'a Tree<'a>, own: frames::Frame) -> Self { Self { tree: Some((tree, own)), ..self } }

    /// Says how a frame that hangs by something of the user changes at dates with derivatives, see [`Sky::give`](crate::attitude::Sky::give).
    pub fn giving(mut self, frame: frames::Frame, provider: impl FieldProvider<Smooth> + Send + Sync + 'static) -> Self { self.given.push((frame, Arc::new(provider))); self }

    /// What framed laws look at in one propagation, and the frame of the motion.
    pub(crate) fn sky(&self) -> Option<(Sky<'a>, frames::Frame)> {
        let (tree, own) = self.tree?;
        let mut sky = Sky::new(tree);
        if let Some(ephemeris) = self.scene.ephemeris { sky = sky.with(ephemeris); }
        for (frame, provider) in &self.given { sky.give(*frame, Shared(Arc::clone(provider))); }
        Some((sky, own))
    }

    /// The same for forces whose parameters are used by their names. Where a shadow ends, the matrices then take attitudes that look down as Orekit's own frames give them, whose
    /// orientation of the Earth for dates with derivatives differs from the plain one in the last bits. Otherwise they do so only with the mass, with dates of burns, or in orbit determination.
    pub fn by_name(self) -> Self { Self { named: true, ..self } }

    /// The forces in their order.
    pub fn forces(&self) -> &[Force<'a>] { &self.forces }

    /// All parameters of the forces, in the order of the forces.
    pub fn parameters(&self) -> Vec<Adjustable> { self.forces.iter().enumerate().flat_map(|(i, f)| f.adjustable(i)).collect() }

    /// The selected parameters, each name once, in the order that Orekit gives the columns of its matrices. Some of those of engines have no name here, since Orekit puts that of the engine before it.
    pub fn columns(&self) -> Vec<Adjustable> {
        let mut all = self.parameters();
        for i in 0..all.len() { all[i].driver.selected = all.iter().any(|a| a.driver.selected && a.parameter == all[i].parameter); }
        all.retain(|a| a.driver.selected);
        all.sort_by(|a, b| by_name(&a.driver.name, &b.driver.name));
        all.dedup_by_key(|a| a.parameter);
        all
    }

    /// Gives all parameters of one name the same value and selection, as Orekit does when it is asked for matrices or finds orbits, and not before: that of the last force that has the name, as far as the limits of all allow.
    pub fn join(&mut self) {
        let (mut all, mut list) = (Drivers::default(), List::default());
        let parameters = self.parameters();
        let named: Vec<_> = parameters.iter().filter(|a| !a.driver.name.is_empty()).map(|a| (a.parameter, all.insert(a.driver.clone()))).collect();
        // the scales of all forces are good
        for &(_, id) in &named { let _ = all.add(&mut list, id); }
        let mut joined = named.iter().map(|&(p, id)| (p, &all[id]));
        for (i, f) in self.forces.iter_mut().enumerate() {
            let own = f.adjustable(i).iter().filter(|a| !a.driver.name.is_empty()).count();
            for (p, driver) in joined.by_ref().take(own).collect::<Vec<_>>() {
                f.adjust(i, p, driver.value());
                for a in f.table().into_iter().flatten().filter(|a| a.parameter == p) { a.driver = driver.clone(); }
            }
        }
    }

    /// Whether Orekit's derivatives of all forces are known here.
    pub(crate) fn differentiable(&self) -> bool { self.guidance.is_none() }

    /// Whether any force depends on the orientation of the Earth.
    pub(crate) fn turns(&self) -> bool {
        self.forces.iter().any(|f| self.turns_with(f))
    }

    /// The same for one of them, with the attitude of the satellite.
    pub(crate) fn turns_with(&self, force: &Force) -> bool { force.turns() || force.oriented() && looks_down(&self.scene.attitude) }

    /// Whether any force depends on the attitude.
    pub(crate) fn oriented(&self) -> bool { self.forces.iter().any(Force::oriented) }

    /// Whether any force uses propellant.
    pub(crate) fn burns(&self) -> bool { self.forces.iter().any(|f| matches!(f, Force::Engine(_))) }

    /// Those that watch the propagation for each force; it fails if one of them cannot.
    pub fn watching(&'a self) -> Result<Vec<Option<Watching<'a>>>, Error> {
        self.forces.iter().map(|f| f.detectors().map(|d| Watching::new(&self.scene, None, d)).transpose()).collect()
    }

    /// The number of the force and its own number for each event.
    pub(crate) fn events(&self) -> Vec<(usize, usize)> {
        self.forces.iter().enumerate().flat_map(|(i, f)| (0..f.events().len()).map(move |k| (i, k))).collect()
    }
}

/// The Earth at the date of a satellite, only as a force needs it.
pub(crate) struct Ground<'a> { pub earth: &'a Earth, /// From GCRF to Earth-fixed.
    pub spin: Spin,
    /// The same if the satellite is in another frame.
    pub near: Near }

/// Changes between the frame of a satellite and the one that is fixed to the central body, if a force asked for them at this date. In GCRF there are none.
#[derive(Clone, Copy, Default)]
pub(crate) struct Near {
    /// To the central body.
    pub down: Option<StaticTransform>,
    /// Back from there, for vectors, and its inverse, for positions.
    pub up: Option<[StaticTransform; 2]>,
    /// The way back with its rate.
    pub moving: Option<Transform>,
}

impl Ground<'_> {
    /// Without another frame than GCRF.
    pub fn plain(earth: &Earth, spin: Spin) -> Ground<'_> { Ground { earth, spin, near: Near::default() } }
    pub fn down(&self) -> StaticTransform { self.near.down.unwrap_or(StaticTransform { translation: Vector3::ZERO, rotation: self.spin.rotation }) }
    /// Density of the air at a satellite, and its velocity past it.
    pub fn air(&self, atmosphere: &Atmosphere, ellipsoid: &Ellipsoid, s: &Satellite, seasons: &mut Seasons) -> (f64, Vector3) {
        let p = self.down().position(s.p);
        let wind = self.near.moving.map_or_else(|| wind(p, s.v, &self.spin), |back| wind_through(&back, s.p, s.v));
        (self.density(atmosphere, ellipsoid, s, p, seasons), wind)
    }
    /// Density at a position in the frame that is fixed to the central body, at the date of a satellite.
    pub fn density(&self, atmosphere: &Atmosphere, ellipsoid: &Ellipsoid, s: &Satellite, p: Vector3, seasons: &mut Seasons) -> f64 {
        let sun = |ephemeris: &Ephemeris| s.seen.map_or_else(|| self.spin.rotation.apply(ephemeris.position(Body::Sun, Moment::new(s.date))), |seen| seen.on_ground(Body::Sun, s.date, self.spin));
        atmosphere.density_with(self.earth, ellipsoid, s.date, p, sun, seasons)
    }
    /// Whether Orekit goes on with a density that is not a number: in the centre of a sphere the Sun has no latitude for the models of Jacchia and Bowman, but
    /// nothing else is missing.
    fn goes_on(&self, atmosphere: &Atmosphere, ellipsoid: &Ellipsoid, s: &Satellite, seasons: &mut Seasons) -> bool {
        matches!(atmosphere, Atmosphere::JacchiaBowman { .. }) && s.seen.is_some_and(|seen| seen.on_ground(Body::Sun, s.date, self.spin) == Vector3::ZERO)
            && !atmosphere.density_with(self.earth, ellipsoid, s.date, self.down().position(s.p), |_| Vector3::new(1.0, 0.0, 0.0), seasons).is_nan()
    }
    /// The pole of the central body.
    fn pole(&self) -> Vector3 { self.near.up.map_or_else(|| self.spin.rotation.apply_inverse(Vector3::PLUS_K), |[up, _]| up.rotation.apply(Vector3::PLUS_K)) }
}

impl Force<'_> {
    /// Whether it depends on the orientation of the Earth.
    pub(crate) fn turns(&self) -> bool {
        match self {
            Self::LenseThirring { .. } | Self::OnlyJ2 { .. } | Self::Air { .. } => true,
            Self::Light(l) => l.turns(),
            Self::Empirical(Empirical { direction: Direction::Following(_, law), .. }) => looks_down(law),
            Self::Engine(e) => e.attitude.as_ref().is_some_and(looks_down),
            _ => false,
        }
    }

    /// Which of the changes in [`Near`] it needs, in their order.
    pub(crate) fn asks(&self) -> [bool; 3] {
        match self { Self::LenseThirring { .. } => [false, true, false], Self::OnlyJ2 { .. } => [true, false, false], Self::Air { .. } => [true, false, true], _ => [false; 3] }
    }

    /// Whether it works in any frame, and not only around the Earth.
    pub(crate) fn anywhere(&self) -> bool { matches!(self, Self::Light(_) | Self::Empirical(_) | Self::Engine(_)) }

    /// Whether Orekit may correct derivatives in this frame where a shadow of this force ends, or where an engine starts or stops. For shadows only where it finds the edge again, which needs positions in the right frame (F233).
    pub(crate) fn has_edge(&self, frame: BodyFrame) -> bool {
        match self {
            Self::Light(Light { shadow: Shadow::Limbs(all), .. }) => all.iter().any(|h| matches!(h.place, Place::At(body) if frame == BodyFrame::new(body.into(), BodyAxes::Icrf))),
            Self::Light(_) | Self::Solar(_) => true,
            Self::Engine(e) => e.follows_states(),
            _ => false,
        }
    }

    /// Whether Orekit has no answer where this force is no number. Otherwise it goes on with that.
    pub(crate) fn fails(&self, s: &Satellite, ground: &Ground, seasons: &mut Seasons) -> bool {
        match self {
            Self::Light(light) => light.fails(s),
            Self::Solar(_) => !s.p.x.is_nan() && !s.v.x.is_nan() && self.acceleration(s, ground, seasons).x.is_nan(),
            Self::Engine(e) => !s.p.x.is_nan() && e.attitude.as_ref().is_some_and(|law| law.has_no_axes(s.turned(law, ground.spin.rotation))),
            Self::Empirical(Empirical { direction: Direction::Following(_, law), .. }) => !s.p.x.is_nan() && law.has_no_axes(s.turned(law, ground.spin.rotation)),
            Self::Air { atmosphere, ellipsoid, .. } => atmosphere.refuses(ground.earth, ellipsoid, s.date, ground.down().position(s.p), &ground.spin, seasons),
            _ => false,
        }
    }
    /// Why Orekit cannot tell whether a body hides the Sun, where a shadow of this force is no number.
    #[cold]
    pub(crate) fn dark(&self, s: &Satellite, earth: Rotation) -> Option<Error> { match self { Self::Light(l) => l.dark::<f64>(s, s.p.into(), earth), Self::Solar(e) => e.dark(s), _ => None } }
    /// The same with derivatives, for which Orekit takes the satellite to be elsewhere (F233).
    #[cold]
    pub(crate) fn dark_varied(&self, s: &Satellite, earth: Rotation) -> Option<Error> { if let Self::Light(l) = self { l.dark(s, Triple::<Gradient<3>>::variables(0, s.p), earth) } else { None } }
    /// Whether Orekit refuses positions inside the bodies whose shadows it has.
    pub(crate) fn ends_inside(&self) -> bool { matches!(self, Self::Light(light) if !light.shadow.is_round()) }

    /// Whether it depends on nothing but the position for Orekit (`ForceModel.dependsOnPositionOnly`).
    pub(crate) fn by_position(&self) -> bool { matches!(self, Self::OnlyJ2 { .. } | Self::Empirical(Empirical { direction: Direction::Inertial(_), .. })) }

    /// The attitude laws that it has besides that of the satellite.
    pub(crate) fn law(&self) -> Option<&Attitude> {
        match self {
            Self::Empirical(Empirical { direction: Direction::Following(_, law), .. }) => Some(law),
            Self::Engine(e) => e.attitude.as_ref(),
            _ => None,
        }
    }

    /// Whether it depends on the attitude.
    pub(crate) fn oriented(&self) -> bool {
        match self {
            Self::Light(l) => l.craft.turns(),
            Self::Rediffused(r) => r.craft.turns(),
            Self::Air { hull, .. } => hull.turns(),
            Self::Empirical(e) => matches!(e.direction, Direction::Satellite(_)),
            Self::Engine(e) => e.attitude.is_none(),
            _ => false,
        }
    }

    /// Acceleration in the frame of the satellite. `seasons` is kept between calls.
    pub(crate) fn acceleration(&self, s: &Satellite, ground: &Ground, seasons: &mut Seasons) -> Vector3 {
        let earth = ground.spin.rotation;
        match self {
            Self::LenseThirring { gm } => gravity::lense_thirring(*gm, s, ground.pole()),
            Self::DeSitter { gm, ephemeris } => gravity::de_sitter(*gm, ephemeris, s),
            Self::OnlyJ2 { gm, radius, j2 } => { let down = ground.down(); down.rotation.apply_inverse(gravity::only_j2(down.position(s.p), *gm, *radius, j2.at(s.date))) }
            Self::Falling(ephemeris) => s.seen.and_then(|seen| seen.from_icrf(s.date)).map_or_else(|| gravity::falling(ephemeris, s.date), |change| inertial(&change, s.p, s.v)),
            Self::Light(l) => l.acceleration(s, earth),
            Self::Rediffused(r) => r.acceleration(s),
            Self::Solar(e) => e.acceleration(s),
            Self::Empirical(e) => e.acceleration(s, earth),
            Self::Engine(e) => {
                let q = e.attitude.as_ref().map_or(s.attitude, |law| s.turned(law, earth));
                if e.attitude.as_ref().is_some_and(|law| law.has_no_axes(q)) { return Vector3::new(f64::NAN, f64::NAN, f64::NAN); }
                e.acceleration(s.date, s.mass, q)
            }
            Self::Air { atmosphere, ellipsoid, hull, .. } => {
                // Orekit stops with an error where there is no drag coefficient
                let Some(shape) = hull.at(s.date) else { return Vector3::new(f64::NAN, f64::NAN, f64::NAN) };
                let values = [shape.factor, shape.coefficient].map(|k| hull.value(k));
                let (density, wind) = ground.air(atmosphere, ellipsoid, s, seasons);
                shape.hull.pushed(s, values, density, wind, density.is_nan() && !ground.goes_on(atmosphere, ellipsoid, s, seasons))
            }
        }
    }

    /// The detectors that give the events, unless the force finds them by itself.
    fn detectors(&self) -> Option<&[Detector]> {
        match self {
            Self::Air { hull, .. } => hull.changes.as_ref().map(std::slice::from_ref),
            Self::Engine(e) => Some(&e.detectors),
            _ => None,
        }
    }

    /// Where the integration restarts, because the force has a corner.
    pub(crate) fn events(&self) -> Vec<Event> {
        match self {
            Self::Light(l) => l.events(),
            Self::Solar(e) => e.events(),
            Self::Air { hull: Hulls { changes: Some(d), .. }, .. } => vec![Event { max_check: 0.0, threshold: d.threshold, max_calls: d.max_calls, action: Action::ResetDerivatives }],
            Self::Engine(e) => e.events(),
            _ => Vec::new(),
        }
    }

    /// Zero when event `k` occurs, if the force finds it by itself.
    pub(crate) fn switch(&self, k: usize, s: &Satellite, earth: Rotation) -> f64 {
        match self {
            Self::Light(l) => l.switch(k, s, earth),
            Self::Solar(e) => e.switch(k, s),
            _ => f64::NAN,
        }
    }
}
