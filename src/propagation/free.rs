//! Motion without a central body, or in the frame of any body or any other one of a tree: what Orekit does with `AbsolutePVCoordinates` and no orbit type.
mod seen;
mod shooting;
mod varied;
pub(super) use varied::has_rates;
pub use seen::{Places, Seen};
pub use shooting::{Arc, Patch, Shooting};

use super::partials::{Along, EpochVariation};
use super::{integrate, laws, third_body, Failure, Forces, Motion, Outcome, Parameter, State, Steps, Tangent, Variables, Work};
use crate::attitude::Attitude;
use crate::bodies::{BodyAxes, BodyFrame, Center, Ephemeris, Moment};
use crate::ccsds::Motion as Turn;
use crate::errors::{Error, Hipparchus, Orekit};
use crate::events::Watching;
use crate::forces::Force;
use crate::frames::{Chain, Frame, FullTransform, StaticTransform, Tree};
use crate::lof::Number;
use crate::math::field_rotation::FieldRotation;
use crate::math::gradient::{Gradient, Triple};
use crate::math::{Rotation, Vector3};
use crate::three_body::restricted;
use crate::tides::Tides;
use crate::time::Epoch;
use std::array::from_fn;

/// An acceleration in the frame of the motion.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Pull {
    /// Two bodies that circle each other, in the units and the turning frame of the restricted problem; `mu` is the mass of the smaller one in
    /// units of both (`CR3BPForceModel`).
    Restricted { mu: f64 },
    /// Attraction of a body (`SingleBodyAbsoluteAttraction`).
    Absolute { body: Center, gm: f64 },
    /// The same with the acceleration of the body in the frame (`SingleBodyRelativeAttraction`).
    Relative { body: Center, gm: f64 },
    /// Attraction of a body less its attraction on the origin of the frame (`ThirdBodyAttraction`, `ThirdBodyAttractionEpoch`).
    Third { body: Center, gm: f64 },
    /// What the frame adds because it moves and turns as seen from an inertial one (`InertialForces`).
    Inertial(BodyFrame),
    /// The same with an inertial frame of a tree.
    InertialIn(Frame),
}

/// Where the motion ends: at a plane through the origin of the frame, given by its normal (`PlaneCrossingDetector`).
#[derive(Clone, Copy, Debug, PartialEq)]
#[repr(C)]
pub struct Plane { pub normal: Vector3, pub max_check: f64, pub threshold: f64, pub max_calls: f64 }

/// How a spacecraft moves in a frame. Accelerations are added in the order of the fields.
pub struct Free<'a> {
    seen: Seen<'a>,
    pulls: Vec<Pull>,
    others: Forces<'a>,
    /// Gravitational coefficient of an attraction by the origin, if there is one.
    pub(super) central: Option<f64>,
    pub stop: Option<Plane>,
    /// Tides of any body, in a frame that is fixed to it. They come after the pulls.
    pub tides: Option<(Tides<'a>, BodyFrame)>,
}

/// Inertial forces do not refer to a frame that is not inertial itself.
#[cold]
fn unsuitable(frame: String) -> Error { Error::new(Orekit::NonPseudoInertialFrameNotSuitableAsReferenceForInertialForces, [frame.into()]) }

impl<'a> Free<'a> {
    /// `others` are forces near the Earth, of which `mu` is only used for relativity. They need the frame to be GCRF, except for maneuvers,
    /// engines, empirical accelerations and sunlight among the less common forces.
    pub fn new(ephemeris: &'a Ephemeris, frame: BodyFrame, pulls: Vec<Pull>, others: Forces<'a>, central: Option<f64>) -> Result<Self, Error> {
        let near_earth = others.gravity.is_some() || others.bodies.is_some_and(|(_, b)| !b.is_empty()) || others.relativity || others.sunlight.is_some() || others.drag.is_some() || others.tides.is_some();
        if others.more.is_some_and(|m| m.guidance.as_ref().is_some_and(|g| !g.anywhere() || m.tree.is_none())) { return Err(Error::refused("laws that guide a satellite without an orbit need a tree of frames")); }
        if others.more.is_some_and(|m| !m.forces.iter().all(Force::anywhere)) && frame != BodyFrame::GCRF { return Err(Error::refused("most less common forces need GCRF")); }
        if near_earth && frame != BodyFrame::GCRF { return Err(Error::refused("forces near the Earth need GCRF")); }
        if let Some(from) = pulls.iter().find_map(|p| match p { Pull::Inertial(from) if !from.is_inertial() => Some(from), _ => None }) { return Err(unsuitable(from.name())); }
        if !frame.is_inertial() && !pulls.iter().any(|p| matches!(p, Pull::Inertial(_))) { return Err(Error::new(Orekit::InertialForceModelMissing, [frame.name().into()])); }
        if pulls.iter().any(|p| matches!(p, Pull::InertialIn(_))) { return Err(Error::refused("the frame of these inertial forces is in a tree")); }
        let mut free = Self { seen: Seen::of_bodies(ephemeris, frame, BodyFrame::GCRF), pulls, others, central, stop: None, tides: None };
        free.set_laws(BodyFrame::GCRF)?;
        Ok(free)
    }

    /// The same in any frame of a tree, with all forces. Pulls of bodies need the ephemeris of `places`.
    pub fn among(tree: &'a Tree<'a>, places: Places<'a>, pulls: Vec<Pull>, others: Forces<'a>, central: Option<f64>) -> Result<Self, Error> {
        let seen = Seen::among(tree, places);
        for pull in &pulls {
            match *pull {
                Pull::Inertial(from) if !from.is_inertial() => return Err(unsuitable(from.name())),
                Pull::InertialIn(from) if !seen.holds_inertial(from) => return Err(unsuitable(tree.name(from).into())),
                _ => {}
            }
        }
        let inertial = pulls.iter().any(|p| matches!(p, Pull::Inertial(_) | Pull::InertialIn(_))) || others.more.is_some_and(|m| m.forces.iter().any(|f| matches!(f, Force::Falling(_))));
        if !seen.has_orbits() && !inertial { return Err(Error::new(Orekit::InertialForceModelMissing, [tree.name(places.frame()).into()])); }
        if let Some(why) = seen.refuses_laws(&others) { return Err(Error::refused(why)); }
        Ok(Self { seen, pulls, others: Forces { seen: Some(seen), ..others }, central, stop: None, tides: None })
    }

    /// Sets the frame in which attitude laws are given, which is GCRF at first. Local axes need an inertial one, and laws that look at the Earth need GCRF.
    pub fn set_laws(&mut self, laws: BodyFrame) -> Result<(), Error> {
        let seen = self.seen.with_laws(laws)?;
        let all = self.others.maneuvers.iter().flat_map(|m| m.burns.iter().map(|b| &b.attitude).chain(m.impulses.iter().map(|i| &i.attitude))).flatten();
        let more = self.others.more.iter().flat_map(|m| m.forces.iter().filter_map(Force::law).chain([&m.scene.attitude]));
        if !all.chain(more).all(|law| seen.fits(law)) { return Err(Error::refused("the attitudes do not fit their frame")); }
        (self.seen, self.others.seen) = (seen, Some(seen));
        Ok(())
    }

    /// Whether Orekit's derivatives are known here; `whole` if it finds attitudes with their rates.
    pub(super) fn differentiable(&self, whole: bool) -> bool {
        let Some(frame) = self.seen.of_body() else { return false };
        let forces = || self.others.more.iter().flat_map(|m| &m.forces);
        let known = |law: &Attitude| self.others.seen.is_none_or(|seen| seen.differentiable(law));
        // at the edge of a shadow too it takes the rates of the satellite's own attitude, and those of the point below from five positions, since the state has no acceleration
        let rates = whole || forces().any(|f| f.has_edge(frame));
        let own = |law: &Attitude| known(law) && !(rates && matches!(law, Attitude::Nadir(_)));
        self.others.maneuvers.is_none_or(|m| m.burns.iter().all(|b| b.attitude.as_ref().is_some_and(|law| if b.own { own(law) } else { known(law) })))
            && self.others.more.is_none_or(|m| m.differentiable() && (!m.oriented() || own(&m.scene.attitude)))
            && forces().all(|f| match f {
                Force::Empirical(_) => f.law().is_none(),
                _ => f.law().is_none_or(known),
            })
    }

    /// What to say if derivatives are not known: with some forces Orekit has none either, since it asks for an orbit.
    fn orbitless(&self) -> Failure {
        let asks = |f: &Force| matches!(f, Force::Empirical(_)) && f.law().is_some();
        if self.others.more.is_some_and(|m| m.forces.iter().any(asks)) { Failure::Because(Orekit::UndefinedOrbit.into()) } else { Failure::NoDerivatives }
    }

    /// The reason `late` why there are no derivatives, unless the forces have no value at the start, which Orekit finds before.
    #[cold]
    fn sooner(&self, start: Epoch, state: &State, forward: bool, late: Failure) -> Failure {
        let mut motion = match Motion::free(self, start, forward, state, None) { Ok(motion) => motion, Err(why) => return why };
        motion.slope_along(0.0, state, &mut ());
        if motion.gave_up(&Err::<(), _>(late.clone())) { motion.why() } else { late }
    }

    /// The attitude law of the satellite itself, if a force or an engine goes by it.
    fn law(&self) -> Option<&Attitude> {
        self.others.more.map(|m| &m.scene.attitude).or_else(|| self.others.maneuvers.iter().flat_map(|m| &m.burns).find(|b| b.own).and_then(|b| b.attitude.as_ref()))
    }

    /// The absolute state that Orekit maps for the epoch equations includes the acceleration.
    /// A ground-pointing attitude can have a rotation but no rate (F75).
    pub(super) fn centre(&self) -> Option<(crate::ellipsoid::Ellipsoid, &crate::frames::Earth)> {
        let law @ Attitude::Centre(shape) = self.law()? else { return None };
        if !self.seen.same(law) { return None; }
        let earth = self.others.more.map(|m| m.scene.earth).or_else(|| self.others.maneuvers.map(|m| m.earth))?;
        Some((*shape, earth))
    }

    /// Why one of the pulls has no value at a date, if the ephemeris is the reason.
    #[cold]
    pub(super) fn missing(&self, date: Epoch) -> Option<Error> {
        self.pulls.iter().find_map(|pull| match *pull {
            Pull::Restricted { .. } | Pull::InertialIn(_) => None,
            Pull::Absolute { body, .. } | Pull::Relative { body, .. } | Pull::Third { body, .. } => self.seen.missing(BodyFrame::new(body, BodyAxes::Icrf), date),
            Pull::Inertial(from) => self.seen.missing(from, date),
        })
    }

    /// Why there is no attitude at a state, if there is none: axes that follow the orbit have no direction, for example in a motion straight away from the centre, and
    /// there is no way to the frame of a law at a date for which the ephemeris has no data.
    fn unturned(&self, date: Epoch, p: Vector3, v: Vector3) -> Option<Error> {
        let (seen, law) = (self.others.seen?, self.law()?);
        match law {
            Attitude::Local(..) => seen.rotation(law, date, p, v, || Rotation::IDENTITY).q0.is_nan().then(|| Hipparchus::CannotNormalizeAZeroNormVector.into()),
            _ => seen.lost(law, date).then(|| seen.fault(date)),
        }
    }

    /// Whether Orekit cannot differentiate the attitude of the satellite at a position, which it does for all forces but those that go by the position
    /// alone, and always for derivatives by the date of the start (`whole`).
    pub(super) fn undifferentiable(&self, p: Vector3, whole: bool) -> bool {
        let (Some(seen), Some(law)) = (self.others.seen, self.law()) else { return false };
        seen.over_pole(law, p) && (whole || self.others.maneuvers.is_some_and(|m| !m.burns.is_empty()) || self.others.drag.is_some() || self.others.sunlight.is_some() || self.others.relativity
            || self.pulls.iter().any(|p| matches!(p, Pull::Inertial(_) | Pull::InertialIn(_))) || self.others.more.is_some_and(|m| !m.forces.iter().all(Force::by_position)))
    }

    pub(crate) fn others(&self) -> &Forces<'a> { &self.others }

    /// Whether detectors can watch this motion.
    pub fn allows(&self, watching: &mut Watching<'a>) -> Result<(), Error> { self.others.seen.map_or(Ok(()), |seen| watching.within(seen, false)) }

    pub(super) fn derivative_along(&self, date: Epoch, y: &State, work: &mut Work, along: &mut impl Along) -> State {
        let (p, v) = (Vector3::new(y[0], y[1], y[2]), Vector3::new(y[3], y[4], y[5]));
        let moment = Moment::new(date);
        let mut a = Vector3::ZERO;
        for (i, pull) in self.pulls.iter().enumerate() {
            let parameter = Parameter::Pull(i);
            a = a + match *pull {
                Pull::Restricted { mu } => {
                    along.add_partials(parameter, || restricted(mu, Triple::variables(0, p), v.into()));
                    let Triple([x, y, z]) = restricted(mu, Triple([p.x, p.y, p.z]), Triple([v.x, v.y, v.z]));
                    Vector3::new(x, y, z)
                }
                Pull::Absolute { body, gm } => {
                    let body = self.seen.body_at(body, date, moment);
                    along.add_partials(parameter, || {
                        let to_body = Triple::from(body) - Triple::variables(0, p);
                        let r2 = to_body.norm_sq();
                        to_body.scale(Gradient::variable(6, gm) / (r2 * r2.sqrt()))
                    });
                    let to_body = body - p;
                    let r2 = to_body.norm_sq();
                    to_body.scale(gm / (r2 * r2.sqrt()))
                }
                Pull::Relative { body, gm } => {
                    let [body, _, acceleration] = self.seen.state(body, date, moment);
                    along.add_partials(parameter, || {
                        let to_body = Triple::from(body) - Triple::variables(0, p);
                        to_body.normalize().scale(Gradient::variable(6, gm) / to_body.norm_sq())
                    });
                    let to_body = body - p;
                    to_body.normalize().scale(gm / to_body.norm_sq()) + acceleration
                }
                Pull::Third { body, gm } => {
                    let center = body;
                    let body = self.seen.body_at(center, date, moment);
                    along.third_body(p, None, body, gm, || Vector3::ZERO); // the derivatives by the date follow
                    along.add_epoch(|| {
                        let [_, velocity, _] = self.seen.state(center, date, moment);
                        third_body_epoch(p, body, velocity, gm)
                    });
                    third_body(p, body, gm)
                }
                Pull::Inertial(_) | Pull::InertialIn(_) => {
                    let change = match *pull { Pull::InertialIn(from) => self.seen.from_frame(from, date), Pull::Inertial(from) => self.seen.from_body(from, date, moment), _ => FullTransform::IDENTITY };
                    along.add_partials(parameter, || inertial_partials(&change, p, v));
                    inertial(&change, p, v)
                }
            };
        }
        if let Some((tides, frame)) = &self.tides {
            tides.update_in(*frame, date, &mut work.tides_there);
            let there = self.seen.from_body::<StaticTransform>(*frame, date, moment).inverse();
            for (field, cs) in tides.fields(&work.tides_there) { a = a + along.field(field, field.mu, cs, there.rotation, there.translation + p, &mut work.gravity); }
        }
        let mut a = self.others.add_accelerations(date, y, work, along, a);
        if let Some(mu) = self.central {
            along.central(p, mu);
            if mu > 0.0 {
                let r2 = p.norm_sq();
                a = a + p.scale(-mu / (r2 * r2.sqrt()));
            }
        }
        [y[3], y[4], y[5], a.x, a.y, a.z, self.others.mass_rate(date, work)]
    }
}

/// What a frame adds to the acceleration of a state there, given the change to it from an inertial one.
pub(crate) fn inertial(change: &FullTransform, p: Vector3, v: Vector3) -> Vector3 {
    let Turn { rotation, rate, acceleration } = change.turn;
    rotation.apply(change.acceleration) - Vector3::combine([2.0, 1.0, 1.0], [rate.cross(v), rate.cross(rate.cross(p)), acceleration.cross(p)])
}

pub(crate) fn inertial_partials(change: &FullTransform, p: Vector3, v: Vector3) -> Triple<Gradient<7>> {
    let (rate, acceleration) = (Triple::from(change.turn.rate), Triple::from(change.turn.acceleration));
    let (p, v) = (Triple::variables(0, p), Triple::variables(3, v));
    let parts = [rate.cross(v), rate.cross(rate.cross(p)), acceleration.cross(p)];
    // turned with the derivatives, which are zeros but not always positive ones
    let Rotation { q0, q1, q2, q3 } = change.turn.rotation;
    FieldRotation([q0, q1, q2, q3].map(Gradient::constant)).apply(Triple::from(change.acceleration)) - Triple::weighted([2.0, 1.0, 1.0], parts)
}

/// Change with time of the acceleration by a third body at `body`, because it moves.
fn third_body_epoch(p: Vector3, body: Vector3, velocity: Vector3, gm: f64) -> [f64; 3] {
    let body = Triple::<Gradient<3>>::variables(0, body);
    let to_body = body - p.into();
    let over_cube = |u: Triple<Gradient<3>>| { let r2 = u.norm_sq(); u.scale((r2 * r2.sqrt()).inverse()) };
    let a = Triple::weighted([gm, -gm], [over_cube(to_body), over_cube(body)]);
    a.0.map(|a| a.d[0] * velocity.x + a.d[1] * velocity.y + a.d[2] * velocity.z)
}

/// The options that all ways to follow such a motion have.
type Watched<'w, 'a> = Option<&'w mut Watching<'a>>;

/// Follows a state (m, m/s, kg) in the frame of the motion from `start` to `end`. `output` gets the index and state for each date in `wanted`, which must go from `start` towards `end`.
pub fn propagate_free(free: &Free, start: Epoch, state: &State, end: Epoch, steps: &Steps<7>, wanted: &[Epoch], output: impl FnMut(usize, &State)) -> Result<Outcome<7>, Failure> {
    propagate_free_watching(free, start, state, end, steps, wanted, output, None)
}

/// The same while detectors look for events, which may stop the motion; what they find is left in `watching`. Their attitude is given in the frame of the laws. The result counts events of impulses first,
/// then those of the detectors and then the plane.
#[allow(clippy::too_many_arguments)]
pub fn propagate_free_watching<'a>(free: &'a Free<'a>, start: Epoch, state: &State, end: Epoch, steps: &Steps<7>, wanted: &[Epoch], mut output: impl FnMut(usize, &State), watching: Watched<'_, 'a>)
    -> Result<Outcome<7>, Failure> {
    let wanted: Vec<f64> = wanted.iter().map(|d| d.since(start)).collect();
    let mut motion = Motion::free(free, start, end >= start, state, watching)?;
    let outcome = integrate(&mut motion, state, end.since(start), steps, &wanted, |i, y, _| output(i, y));
    if motion.gave_up(&outcome) { return Err(motion.why()); }
    if let Ok(o) = &outcome && motion.tell_end(end, o).is_none() { return Err(motion.why()); }
    if let (Ok(o), Some(w)) = (&outcome, motion.watching) { w.end(o.t); }
    outcome
}

/// The same with derivatives with respect to the state at the start and to at most [`super::partials::MOST_PARAMETERS`] parameters.
#[allow(clippy::too_many_arguments)]
pub fn propagate_free_with_partials(free: &Free, start: Epoch, state: &State, parameters: &[Parameter], end: Epoch, steps: &Steps<7>, wanted: &[Epoch],
    output: impl FnMut(usize, &State, Tangent), last: impl FnOnce(&State, Tangent)) -> Result<Outcome<7>, Failure> {
    propagate_free_watching_with_partials(free, start, state, parameters, end, steps, wanted, output, last, None)
}

/// The same while detectors look for events.
#[allow(clippy::too_many_arguments)]
pub fn propagate_free_watching_with_partials<'a>(free: &'a Free<'a>, start: Epoch, state: &State, parameters: &'a [Parameter], end: Epoch, steps: &Steps<7>, wanted: &[Epoch],
    output: impl FnMut(usize, &State, Tangent), last: impl FnOnce(&State, Tangent), watching: Watched<'_, 'a>) -> Result<Outcome<7>, Failure> {
    if !free.differentiable(false) { return Err(free.sooner(start, state, end >= start, free.orbitless())); }
    super::partials::run_free(Motion::free(free, start, end >= start, state, watching)?, state, parameters, end.since(start), steps, wanted, output, last)
        .map_err(|why| if why == Failure::NoDerivatives { free.sooner(start, state, end >= start, why) } else { why })
}

/// The same with derivatives with respect to the state at the start, by rows after the state, and then to the date of the start, as `EpochDerivativesEquations` has them: only the
/// motion of the bodies in [`Pull::Third`] counts for the date.
pub fn propagate_free_with_epoch(free: &Free, start: Epoch, state: &State, end: Epoch, steps: &Steps<7>, wanted: &[Epoch], output: impl FnMut(usize, &[f64; 49]))
    -> Result<Outcome<49>, Failure> {
    propagate_free_watching_with_epoch(free, start, state, end, steps, wanted, output, None)
}

/// The same while detectors look for events.
#[allow(clippy::too_many_arguments)]
pub fn propagate_free_watching_with_epoch<'a>(free: &'a Free<'a>, start: Epoch, state: &State, end: Epoch, steps: &Steps<7>, wanted: &[Epoch], mut output: impl FnMut(usize, &[f64; 49]),
    watching: Watched<'_, 'a>) -> Result<Outcome<49>, Failure> {
    if !free.differentiable(true) { return Err(free.sooner(start, state, end >= start, free.orbitless())); }
    let wanted: Vec<f64> = wanted.iter().map(|d| d.since(start)).collect();
    // Orekit solves equations for this matrix, and they give zeros with a minus sign
    let y: [f64; 49] = from_fn(|i| if i < 7 { state[i] } else if i >= 43 { 0.0 } else if (i - 7).is_multiple_of(7) { 1.0 } else { -0.0 });
    let mut limits = Steps { min: steps.min, max: steps.max, absolute: [0.0; 49], relative: [0.0; 49] };
    limits.absolute[..7].copy_from_slice(&steps.absolute);
    limits.relative[..7].copy_from_slice(&steps.relative);
    let mut variation = EpochVariation::new(Motion::free(free, start, end >= start, state, watching)?);
    let outcome = integrate(&mut variation, &y, end.since(start), &limits, &wanted, |i, y, _| output(i, y));
    let motion = variation.motion;
    if motion.gave_up(&outcome) { return Err(motion.why()); }
    if let (Ok(o), Some(w)) = (&outcome, motion.watching) { w.end(o.t); }
    outcome
}

impl<'a, 'w> Motion<'a, 'w> {
    pub(super) fn free(free: &'a Free<'a>, start: Epoch, forward: bool, state: &State, mut watching: Watched<'w, 'a>) -> Result<Self, Failure> {
        if let Some(w) = &mut watching { w.begin(f64::NAN, start, forward); }
        let mut motion = Self::in_frame(laws(&free.others), &free.others, Variables::Cartesian, start, forward, watching, false)?;
        motion.free = Some(free);
        // a plane where the motion ends has an event too
        if motion.guide.is_some() && free.stop.is_some() { motion.guided_from += 1; }
        motion.begin(state);
        Ok(motion)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bodies::tests::file;

    #[test]
    fn a_free_body_goes_straight_on_and_ends_at_a_plane() {
        let ephemeris = Ephemeris::parse(&file(3, 1, 1), &[], None).unwrap();
        let mut free = Free::new(&ephemeris, BodyFrame::GCRF, vec![], Forces::default(), None).unwrap();
        free.stop = Some(Plane { normal: Vector3::new(0.0, 2.0, 0.0), max_check: 10.0, threshold: 1e-9, max_calls: 100.0 });
        let steps = Steps { min: 1e-3, max: 100.0, absolute: [1e-3; 7], relative: [0.0; 7] };
        let end = propagate_free(&free, Epoch::J2000, &[1.0, -500.0, 0.0, 2.0, 10.0, 0.0, 5.0], Epoch::J2000.shifted(1000.0), &steps, &[], |_, _| ()).unwrap();
        assert!((end.t - 50.0).abs() < 1e-8 && (end.y[0] - 101.0).abs() < 1e-7);
    }

    #[test]
    fn attitudes_must_fit_their_frame() {
        use crate::attitude::Attitude;
        use crate::bodies::{BodyAxes, Center};
        use crate::ellipsoid::Ellipsoid;
        use crate::frames::{Conventions, Earth, Eop};
        use crate::lof::Lof;
        use crate::math::Rotation;
        use crate::propagation::{Burn, Cost, Maneuvers};
        use crate::time::Utc;
        let ephemeris = Ephemeris::parse(&file(3, 1, 1), &[], None).unwrap();
        let utc = Utc::parse_tai_utc_dat(" 1999 JAN  1 =JD 2451179.5  TAI-UTC=  32.0       S + (MJD - 41317.) X 0.0      S").unwrap();
        let earth = Earth { utc, eop: Eop::uncorrected(Conventions::Iers2010) };
        let turning = BodyFrame::new(Center::Moon, BodyAxes::Fixed);
        let fits = |attitude: Attitude, laws: BodyFrame| {
            let burn = Burn::new(Epoch::J2000, 1.0, 1.0, 300.0, Vector3::new(1.0, 0.0, 0.0), Cost::Norm, attitude);
            let maneuvers = Maneuvers { burns: vec![burn], names: vec![], impulses: vec![], earth: &earth };
            let mut free = Free::new(&ephemeris, turning, vec![Pull::Inertial(BodyFrame::GCRF)], Forces { maneuvers: Some(&maneuvers), ..Forces::default() }, None).unwrap();
            free.set_laws(laws).is_ok()
        };
        let local = Attitude::Local(Lof::from_name("QSW").unwrap(), Rotation::IDENTITY);
        assert!(fits(Attitude::Fixed(Rotation::IDENTITY), turning) && fits(local, BodyFrame::GCRF) && !fits(local, turning));
        let nadir = Attitude::Nadir(Ellipsoid { radius: 6378137.0, flattening: 1.0 / 298.257 });
        assert!(fits(nadir, BodyFrame::GCRF) && !fits(nadir, BodyFrame::new(Center::Moon, BodyAxes::Icrf)));
    }
}
