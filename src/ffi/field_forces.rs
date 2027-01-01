//! Accelerations with derivatives, for the Java side. The forces arrive as those without derivatives.
use super::fields::{for_kind, Numbers, Results, Row};
use super::field_tree::{field_tree, given};
use super::tree::Growing;
use super::{forces, Context, Settings};
use crate::attitude::{Attitude, FieldSky, Framed, Ground as Down, Seen as Law, Target};
use crate::bodies::{Body, BodyAxes, BodyFrame, Center};
use crate::coordinates::{FieldAbsolute, FieldPlace, FieldRotation, FieldTurn, Triple};
use crate::ellipsoid::Ellipsoid;
use crate::forces::{Direction, Force as Plain, Hiding, Light, More, Place, Shadow};
use crate::frames::{FieldTree, Frame, Mover, Tree};
use crate::math::Rotation;
use crate::orbits::field::FieldOrbit;
use crate::errors::Error;
use crate::propagation::field::{Air, AlongPath, Assumed, Attraction, Carried, Cast, Celestial, Control, Detector, Dragging, FieldAttitude, FieldPath, FieldState, Flattening, Force, Glow, Ground, Harmonics, Inertia, Looks, MeanForce, Method, Numerical, Push, Radiation, Raised, Schwarzschild, Seen, Sunshine};
use crate::propagation::Variables;
use crate::time::{Epoch, FieldEpoch};
use std::cell::RefCell;
use super::slice;
use std::sync::Arc;

/// Numbers of a state: what the date is shifted by, position, velocity, mass and a quaternion.
const STATE: usize = 12;

/// The frames that the forces need, which have to be in the tree before anything is computed.
struct Places { ground: Frame, bodies: Looks, sun: Frame, moon: Frame, icrf: Frame, law: Option<Framed> }

impl Places {
    fn new(growing: &mut Growing, ephemeris: &'static crate::bodies::Ephemeris, ground: Frame, force: Option<&Plain<'_>>) -> Self {
        let tree = &mut growing.tree;
        let bodies = Body::ALL.into_iter().chain([Body::EarthMoon]).map(|b| (b, tree.body(ephemeris, Celestial::above(b.into())))).collect();
        let [sun, moon] = [(Center::Sun, BodyAxes::Equator), (Center::Moon, BodyAxes::Fixed)].map(|(center, axes)| tree.body(ephemeris, BodyFrame::new(center, axes)));
        let icrf = tree.body(ephemeris, BodyFrame::new(Center::SolarSystem, BodyAxes::Icrf));
        let looking = |target| Framed::from(Down::Looking { inertial: Tree::GCRF, body: ground, target });
        let law = if let Some(Plain::Empirical(e)) = force && let Direction::Following(_, law) = e.direction {
            Some(match law {
                Attitude::Fixed(q) => Framed::fixed(tree, Tree::GCRF, q),
                Attitude::Local(axes, offset) => Framed::Local { inertial: Tree::GCRF, axes, offset },
                Attitude::Nadir(e) => looking(Target::Nadir(e)),
                Attitude::Centre(e) => looking(Target::Centre(e)),
            })
        } else { None };
        Self { ground, bodies, sun, moon, icrf, law }
    }
    fn celestial(&self, ephemeris: &'static crate::bodies::Ephemeris, body: Body) -> Celestial<'static> {
        Celestial { ephemeris, center: body.into(), frame: self.bodies.iter().find(|b| b.0 == body).expect("all bodies are there").1 }
    }
}

fn sunshine<'a>(at: &Places, light: &Light<'a>, looks: Looks, sun: Celestial<'a>, hidden: &[(Body, Frame)]) -> Sunshine<'a> {
    let cast = match &light.shadow {
        Shadow::Limbs(all) => Cast::Limbs(all.iter().map(|&Hiding { place, shape }| Ground { shape, frame: match place {
            Place::Earth => at.ground, Place::Moon => at.moon, Place::At(body) => hidden[1..].iter().find(|h| h.0 == body).expect("given").1,
        } }).collect()),
        Shadow::Cone { radius, sun } => Cast::Cone { radius: *radius, sun: *sun },
        Shadow::Cylinder { radius } => Cast::Cylinder { radius: *radius },
    };
    Sunshine::new(light.reference, cast, light.craft.clone(), looks, sun, [light.max_check, light.threshold])
}

fn air<'a>(ctx: &'a Context, at: &Places, force: &Plain<'a>, looks: Looks, differences: bool) -> Option<Air<'a>> {
    let Plain::Air { atmosphere, ellipsoid, hull } = force else { return None };
    Some(Air { atmosphere: *atmosphere, earth: &ctx.earth, ellipsoid: *ellipsoid, ground: at.ground, hulls: hull.clone(), looks, differences, seasons: RefCell::default() })
}

/// Drag or sunlight for averaged motion, which must be the only one of the less common forces of the settings, with the frame that turns with the Earth.
#[expect(clippy::arc_with_non_send_sync)] // as all forces of a propagation with derivatives
pub(super) fn averaged<'a>(ctx: &'a Context, set: &'a Settings<'static>, growing: &mut Growing, ephemeris: &'static crate::bodies::Ephemeris, ground: i32) -> Option<impl Fn() -> MeanForce<'a> + use<'a>> {
    let own = unsafe { forces::read(ctx, set, 1) }?.into_iter().next()?;
    let force = own.more.forces.first()?.clone();
    let places = Places::new(growing, ephemeris, growing.frames[ground as usize], Some(&force));
    Some(move || {
        let looks = places.bodies.clone();
        match &force {
            Plain::Light(light) => MeanForce::Light(Arc::new(sunshine(&places, light, looks, places.celestial(ephemeris, Body::Sun), &[])), set.radius),
            _ => MeanForce::Drag(Arc::new(air(ctx, &places, &force, looks, true).expect("drag or sunlight"))),
        }
    })
}

/// The same force with derivatives. Bodies beside the Sun that hide the light are in their own frames.
#[allow(clippy::too_many_arguments)]
fn with_derivatives<'a, T: Row>(ctx: &'a Context, set: &Settings<'a>, growing: &'a Growing, ephemeris: &'static crate::bodies::Ephemeris, at: &Places, which: i32, body: Body, force: Option<&Plain<'a>>,
        hidden: &[(Body, Frame)]) -> Option<Box<dyn Force<T> + 'a>> {
    let star = |body| at.celestial(ephemeris, body);
    let sun = star(Body::Sun);
    let looks = at.bodies.clone();
    let gm = ephemeris.gm(body);
    Some(match which {
        1 => Box::new(Harmonics::new(set.gravity?.clone(), at.ground)),
        2 => Box::new(Raised::new(set.tides?.with(&ctx.earth, Some(ephemeris)), at.ground)),
        3 => Box::new(Attraction { body: star(body), gm, seen: Seen::Falling }),
        4 => Box::new(Attraction { body: star(body), gm, seen: Seen::Alone }),
        5 => Box::new(Attraction { body: star(body), gm, seen: Seen::With }),
        6 => Box::new(Schwarzschild(set.mu)),
        _ => match force? {
            Plain::LenseThirring { gm } => Box::new(Dragging { gm: *gm, frame: at.ground }),
            Plain::DeSitter { gm, .. } => Box::new(Carried { gm: *gm, earth: Celestial { ephemeris, center: Center::Earth, frame: hidden.first()?.1 }, sun: at.sun }),
            Plain::OnlyJ2 { gm, radius, j2 } => Box::new(Flattening { gm: *gm, radius: *radius, j2: j2.clone(), frame: at.ground }),
            Plain::Falling(_) => Box::new(Inertia(at.icrf)),
            Plain::Light(light) => Box::new(sunshine(at, light, looks, sun, hidden)),
            Plain::Rediffused(model) => Box::new(Glow { model: model.clone(), looks, sun }),
            Plain::Solar(coefficients) => Box::new(Radiation { hiding: Ground { shape: Ellipsoid { radius: coefficients.radius, flattening: 0.0 }, frame: Tree::GCRF }, coefficients: coefficients.clone(), sun, max_check: 60.0, threshold: 1e-7 }),
            Plain::Air { .. } => Box::new(air(ctx, at, force?, looks, which == 0)?),
            Plain::Empirical(sizes) => {
                let assumed = Assumed::new(sizes.clone());
                match &at.law {
                    None => Box::new(assumed),
                    Some(law) => {
                        let mut sky = FieldSky::new(&growing.tree);
                        for (frame, provider) in given(growing) { sky.give(frame, provider); }
                        Box::new(assumed.turned(Law { law: law.clone(), sky }))
                    }
                }
            }
            Plain::Engine(_) => return None,
        },
    })
}

/// A propagation in Cartesian coordinates instead of one acceleration: the limits of the steps (s), the accuracy, for how long (s) and the local axes by their number that the satellite follows.
#[repr(C)]
pub struct Flight { min: f64, max: f64, absolute: [f64; 7], relative: [f64; 7], span: f64, axes: i32 }

/// One force for many propagations.
struct Same<F: ?Sized>(std::sync::Arc<F>);

impl<T: Row, F: Force<T> + ?Sized> Force<T> for Same<F> {
    fn begin(&self, tree: &FieldTree<'_, T>, initial: &FieldState<T>, target: &FieldEpoch<T>) -> Result<(), Error> { self.0.begin(tree, initial, target) }
    fn needs_spin(&self) -> bool { self.0.needs_spin() }
    fn push(&self, tree: &FieldTree<'_, T>, state: &FieldState<T>) -> Result<Option<Push<T>>, Error> { self.0.push(tree, state) }
    fn switches(&self) -> Vec<Detector<'_, T>> { self.0.switches() }
    fn switched(&self, detector: usize, at: &FieldEpoch<T>, increasing: bool, forward: bool) -> bool { self.0.switched(detector, at, increasing, forward) }
}

/// Accelerations (m/s²) by one force for `n` states of one satellite in the frame `source`, on orbits (1) or moving freely (0), whose numbers have derivatives. `which` is 0 for the only one of the less common forces of
/// the settings, 1 for their gravity field, 2 for their tides, 3 to 5 for a body that attracts the satellite (as `ThirdBodyAttraction`, `SingleBodyAbsoluteAttraction` and `SingleBodyRelativeAttraction`), 6 for relativity, and 7 for the only one of the less common forces if that is drag whose density has derivatives of its own.
/// `ground` is the frame that turns with the Earth. Returns -4 if the force is not understood.
/// # Safety
/// `dates` must point to `n` items, `moves` to `n` numbers, `x` to 12 numbers of the kind for each and `out` to 3, or to 6 for the position and the velocity after a `flight`.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_field_forces(ctx: &Context, set: &Settings<'static>, growing: &mut Growing, ephemeris: &'static crate::bodies::Ephemeris, kind: i32, which: i32, body: i32, ground: i32, source: i32,
        n: usize, dates: *const Epoch, moves: *const i32, x: *const f64, flight: Option<&Flight>, out: *mut f64) -> i64 {
    let mut own = None;
    if which % 7 == 0 {
        let Some(read) = (unsafe { forces::read(ctx, set, 1) }) else { return -4 };
        own = read.into_iter().next();
    }
    let force = own.as_ref().and_then(|own| { let More { forces, .. } = &own.more; forces.first() });
    let (ground, source) = (growing.frames[ground as usize], growing.frames[source as usize]);
    let places = Places::new(growing, ephemeris, ground, force);
    // the Earth, then the bodies that hide the Sun
    let mut hidden = vec![(Body::EarthMoon, growing.tree.body(ephemeris, Celestial::above(Center::Earth)))];
    if let Some(Plain::Light(light)) = force && let Shadow::Limbs(all) = &light.shadow {
        // Orekit puts each into a frame of its own, below the first inertial one above that of the ground
        let mut above = ground;
        while !growing.tree.is_inertial(above) { above = growing.tree.parent(above).expect("the root is inertial"); }
        for h in all { if let Place::At(body) = h.place {
            let frame = growing.tree.body(ephemeris, BodyFrame::new(body.into(), BodyAxes::Icrf));
            hidden.push((body, growing.tree.centered(above, Mover::origin(frame), "occulting", false)));
        } }
    }
    let growing = &*growing;
    #[allow(clippy::too_many_arguments)]
    unsafe fn all<'a, T: Row>(growing: &'a Growing, force: Option<Box<dyn Force<T> + 'a>>, mu: f64, source: Frame, n: usize, dates: *const Epoch, moves: *const i32, x: *const f64, flight: Option<&Flight>, out: *mut f64) -> i64 {
        let Some(force) = force else { return -4 };
        let force: std::sync::Arc<dyn Force<T> + 'a> = force.into();
        let count = if flight.is_some() { 6 } else { 3 };
        let (dates, moves, x, out) = unsafe { (slice::from_raw_parts(dates, n), slice::from_raw_parts(moves, n), slice::from_raw_parts(x, n * STATE * T::SIZE), slice::from_raw_parts_mut(out, count * n * T::SIZE)) };
        let tree = field_tree::<T>(growing);
        for (((date, moves), x), out) in dates.iter().zip(moves).zip(x.chunks_exact(STATE * T::SIZE)).zip(out.chunks_exact_mut(count * T::SIZE)) {
            let mut x = Numbers(x);
            let at = FieldEpoch::from(*date).shifted_by(x.next::<T>());
            let place = FieldPlace::new(x.vector(), x.vector());
            let (mass, rotation) = (x.next(), FieldRotation(x.some()));
            let path = if *moves == 1 { FieldOrbit::from_place(Variables::Cartesian, place, at, T::from(mu)).ok().map(|orbit| FieldPath::Orbit(orbit, source)) }
                else { Some(FieldPath::Free(FieldAbsolute { frame: source, stamped: place.at(at) })) };
            let state = path.and_then(|path| FieldState::new(tree.plain(), path, FieldAttitude { frame: source, stamped: FieldTurn { rotation, rate: Triple::ZERO, acceleration: Triple::ZERO }.at(at) }, mass).ok());
            let mut r = Results(out);
            if let Some(&Flight { min, max, absolute, relative, span, axes }) = flight {
                let end = state.and_then(|state| {
                    let law = AlongPath { axes: super::attitudes::lof(axes, 0)?, offset: Rotation::IDENTITY, inertial: source };
                    let method = Method::DormandPrince853(Control { min, max, absolute: absolute.into(), relative: relative.into(), first: None });
                    let mut model = Numerical::new(&tree, method, law, state);
                    model.set_variables(Some(Variables::Cartesian));
                    model.add_force(Same(force.clone()));
                    model.propagate(&at.shifted(span)).ok()?.path.stamped().ok()
                });
                match end { Some(s) => { r.vector(s.place.position); r.vector(s.place.velocity); } None => r.nothing::<T>(6) }
                r.end();
                continue;
            }
            match state.and_then(|state| force.push(&tree, &state).ok()) { Some(Some(push)) => r.vector(push.acceleration), Some(None) => r.vector(Triple::<T>::ZERO), None => r.nothing::<T>(3) }
            r.end();
        }
        0
    }
    let Some(&body) = Body::ALL.get(body as usize) else { return -4 };
    macro_rules! force { () => { with_derivatives(ctx, set, growing, ephemeris, &places, which, body, force, &hidden) } }
    unsafe { for_kind!(kind, all(growing, force!(), set.mu, source, n, dates, moves, x, flight, out)) }
}
