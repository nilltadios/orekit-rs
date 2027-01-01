//! Averaged motion with derivatives, as `FieldDSSTPropagator`: mean elements are integrated, to which short-period terms can be added.
use super::measures::Celestial;
use super::numerical::{Averaging, Numerical};
use super::ode::Method;
use super::zonal::settle;
use super::{Air, Error, FieldAttitude, FieldLaw, FieldPath, FieldState, Force, Sunshine, Whereabouts};
use crate::dsst::field::Field;
use crate::dsst::osculating::{by_body, nearest, Angle, POINTS, SEARCH, TESSERAL, ZONAL};
use crate::dsst::surface::{Reach, Rule};
use crate::dsst::term::Term;
use crate::dsst::tesseral::{turn, Tesseral};
use crate::dsst::third_body::ThirdBody;
use crate::dsst::zonal::Zonal;
use crate::dsst::{j2_squared, Auxiliary, Harmonics, Kind};
use crate::coordinates::{FieldTurn, Triple};
use crate::frames::{FieldStaticTransform, FieldTree, Frame};
use crate::math::hermite::FieldHermite;
use crate::math::scalar::Scalar;
use crate::math::Vector3;
use crate::orbits::field::{Element, FieldElements, FieldOrbit};
use crate::orbits::Anomaly;
use crate::propagation::Variables;
use crate::time::{Dated, FieldEpoch, FieldSpans};
use std::cell::RefCell;
use std::rc::Rc;
use std::sync::Arc;

const ELEMENTS: Variables = Variables::Equinoctial(Anomaly::Mean);
/// What changes mean elements beside the attraction of the central body as a point. The numbers that describe it have no derivatives, as in Orekit.
pub enum MeanForce<'a> {
    /// The zonal harmonics of a field whose axis is that of a frame, or without one that of the frame of the orbit.
    Zonal(&'a Harmonics, Option<Frame>),
    /// The other harmonics, the frame that turns with the body and how fast (rad/s) it does.
    Tesseral(&'a Harmonics, Frame, f64),
    /// The effect of the square of J2.
    J2Squared(&'a Harmonics),
    /// Another body and its attraction (m³/s²).
    Body(Celestial<'a>, f64),
    /// Drag, up to 1000 km above the Earth.
    Drag(Arc<Air<'a>>),
    /// Sunlight, and the radius (m) of the body whose shadow the orbit crosses.
    Light(Arc<Sunshine<'a>>, f64),
}

impl<'a> MeanForce<'a> {
    /// The same force of numerical propagation, for drag and sunlight.
    fn whole<T: Term + Scalar>(&self) -> Option<Arc<dyn Force<T> + 'a>> { match self { Self::Drag(air) => Some(air.clone()), Self::Light(light, _) => Some(light.clone()), _ => None } }

    /// On which part of an orbit drag or sunlight acts.
    fn reach<T: Term + Scalar>(&self, tree: &FieldTree<'_, T>, at: &FieldEpoch<T>, frame: Frame) -> Result<Reach<T>, Error> {
        let Self::Light(light, radius) = self else { return Ok(Reach::Air) };
        Ok(Reach::Light { radius: *radius, sun: light.sun.position_at(tree, at, frame)?.unit().ok_or(Error::Path)? })
    }

    /// Asks one of them for accelerations at other places of the orbit of a state, at its date.
    fn pushed<T: Term + Scalar, R>(&self, tree: &FieldTree<'_, T>, law: &dyn FieldLaw<T>, state: &FieldState<T>, then: impl FnOnce(&mut dyn FnMut([T; 6], T) -> Triple<T>) -> R) -> Result<R, Error> {
        let (at, frame) = (state.at(), state.frame());
        let force = self.whole().ok_or(Error::Orbit)?;
        let acceleration = |values: [T; 6], mu: T| {
            let path = FieldPath::Orbit(FieldOrbit::new(FieldElements { variables: ELEMENTS, values }, at, mu).ok().ok_or(Error::Orbit)?, frame);
            let turn = FieldTurn { rotation: law.rotation(tree, &path, &at, frame)?, rate: Triple::ZERO, acceleration: Triple::ZERO };
            let there = FieldState::new(tree.plain(), path, FieldAttitude { frame, stamped: turn.at(at) }, state.mass)?;
            Ok(force.push(tree, &there)?.map_or(Triple::ZERO, |push| push.acceleration))
        };
        let mut failed = None;
        let result = then(&mut |elements, mu| acceleration(elements, mu).unwrap_or_else(|e| { failed.get_or_insert(e); Triple([T::from(f64::NAN); 3]) }));
        match failed { Some(e) => Err(e), None => Ok(result) }
    }
}

/// How one of them works on an orbit.
enum Work<'a> { Zonal(Zonal<'a>), Tesseral(Tesseral<'a>), J2Squared(Field<'a>), Body(ThirdBody),
    /// Its quadrature, once that is chosen.
    Push(Option<Rule>) }

/// Short-period terms at a few dates in the order of time.
struct Slot<T> { angle: Angle, dates: Vec<FieldEpoch<T>>, terms: Vec<Vec<[T; 6]>> }

impl<T> Default for Slot<T> { fn default() -> Self { Self { angle: Angle::Eccentric, dates: Vec::new(), terms: Vec::new() } } }

impl<T: Scalar> Slot<T> {
    /// The factor with the number `i` after so many seconds from the dates.
    fn value(&self, since: &[T], i: usize) -> [T; 6] {
        let mut h = FieldHermite::<T, 6>::with_capacity(POINTS);
        let near = nearest(&since.iter().map(|t| t.value()).collect::<Vec<_>>());
        for (t, terms) in since[near.clone()].iter().zip(&self.terms[near]) { if !h.add(*t, &[terms[i]]) { return [T::from(f64::NAN); 6]; } }
        h.value(T::ZERO)
    }
    fn put(&mut self, at: FieldEpoch<T>, terms: Vec<[T; 6]>) {
        if let Some(k) = self.dates.iter().position(|d| *d == at) { self.terms[k] = terms; return; }
        let k = self.dates.partition_point(|d| d.is_before_or_equal_to(&at));
        self.dates.insert(k, at);
        self.terms.insert(k, terms);
    }
}

/// The terms of one force for all dates.
type Spans<T> = Rc<RefCell<FieldSpans<Rc<Slot<T>>, T>>>;

struct Acting<'a, T> { force: MeanForce<'a>, work: Option<Work<'a>>,
    /// The terms that are made now. Those that a propagation uses are others once a mean orbit has been looked for on the way.
    terms: Option<Spans<T>> }

/// All forces on mean elements with the terms in use.
struct Averages<'a, T> { forces: Rc<Vec<RefCell<Acting<'a, T>>>>, used: RefCell<Vec<Option<Spans<T>>>>,
    /// Attraction of the central body (m³/s²).
    mu: f64 }

fn auxiliary<T: Term + Scalar>(orbit: &FieldOrbit<T>) -> Result<Auxiliary<T>, Error> {
    use Element::*;
    let mut all = [T::ZERO; 7];
    for (x, element) in all.iter_mut().zip([SemiMajorAxis, Ex, Ey, Hx, Hy, Longitude(Anomaly::Mean), Eccentricity]) { *x = orbit.get(element).ok().ok_or(Error::Orbit)?; }
    // Orekit always has the other longitudes too, and refuses an orbit for which the equation of Kepler has no solution, whether a force needs them or not
    orbit.get(Longitude(Anomaly::Eccentric)).ok().ok_or(Error::Orbit)?;
    let [a, k, h, q, p, longitude, e] = all;
    Ok(Auxiliary { e, ..Auxiliary::new([a, k, h, q, p, longitude]) })
}

/// The elements after a conversion, which rounds them in another way than [`auxiliary`] does.
fn mean_elements<T: Term + Scalar>(orbit: &FieldOrbit<T>) -> Result<[T; 6], Error> { Ok(orbit.convert(ELEMENTS).and_then(|m| m.elements().with_angle(Anomaly::Mean)).ok().ok_or(Error::Orbit)?.values) }

/// The axes of a body in the frame of an orbit. For the angle of the body in the rates Orekit turns x and y as vectors with derivatives, otherwise as plain ones, which rounds differently.
fn axes<T: Scalar>(tree: &FieldTree<'_, T>, body: Frame, frame: Frame, at: &FieldEpoch<T>, for_rates: bool) -> Result<[Triple<T>; 3], Error> {
    let to_orbit: FieldStaticTransform<T> = tree.transform(body, frame, at)?;
    let xy = |v: Vector3| if for_rates { to_orbit.vector(v.into()) } else { to_orbit.vector_fixed(v) };
    Ok([xy(Vector3::PLUS_I), xy(Vector3::PLUS_J), to_orbit.vector_fixed(Vector3::PLUS_K)])
}

fn orbit_of<T>(path: &FieldPath<T>) -> Result<(&FieldOrbit<T>, Frame), Error> { if let FieldPath::Orbit(orbit, frame) = path { Ok((orbit, *frame)) } else { Err(Error::Path) } }

impl<'a, T: Term + Scalar> Acting<'a, T> {
    /// Gets ready for orbits like this one, and forgets the terms that it had.
    fn start(&mut self, tree: &FieldTree<'_, T>, x: &Auxiliary<T>, frame: Frame, at: &FieldEpoch<T>, short: bool) -> Result<(), Error> {
        let first = x.values();
        let new = match &self.force {
            MeanForce::Zonal(field, body) => {
                let [.., pole] = axes(tree, body.unwrap_or(frame), frame, at, false)?;
                Some(Work::Zonal(Zonal::new(field, at.date, &first, field.mu, Triple(pole.0.map(T::value)), short)))
            }
            MeanForce::Tesseral(field, _, rate) => Some(Work::Tesseral(Tesseral::new(field, *rate, &first, field.mu, short))),
            MeanForce::J2Squared(field) => Some(Work::J2Squared(Field::new(field))),
            // what was decided about it for the first orbit of all stays, as in Orekit
            MeanForce::Body(..) | MeanForce::Drag(_) | MeanForce::Light(..) if self.work.is_some() => None,
            MeanForce::Drag(_) | MeanForce::Light(..) => Some(Work::Push(None)),
            MeanForce::Body(body, gm) => {
                let place = body.stamped_at(tree, at, frame)?.place.position;
                Some(Work::Body(ThirdBody::new(*gm, &first, Vector3::from(Triple(place.0.map(T::value))))))
            }
        };
        if new.is_some() { self.work = new; }
        self.terms = (!matches!(self.force, MeanForce::J2Squared(_))).then(|| Rc::new(RefCell::new(FieldSpans::always(Rc::default()))));
        Ok(())
    }

    /// `mu` is the attraction that the other bodies count with, `own` that of the orbit.
    fn rates(&mut self, tree: &FieldTree<'_, T>, law: &dyn FieldLaw<T>, x: &Auxiliary<T>, state: &FieldState<T>, [mu, own]: [f64; 2]) -> Result<[T; 6], Error> {
        let (orbit, frame) = orbit_of(&state.path)?;
        let at = &orbit.at;
        let central = |field: &Harmonics| T::from(field.mu);
        Ok(match (&self.force, self.work.as_mut().ok_or(Error::Orbit)?) {
            (MeanForce::Zonal(field, body), Work::Zonal(z)) => z.rates(at.date, x, central(field), axes(tree, body.unwrap_or(frame), frame, at, false)?[2]),
            (MeanForce::Tesseral(field, body, _), Work::Tesseral(t)) => t.rates(at.date, x, central(field), axes(tree, *body, frame, at, true)?),
            (_, Work::J2Squared(field)) => j2_squared(x, own, field.at(at.date, |m| m == 0)),
            (MeanForce::Body(body, gm), Work::Body(t)) => t.rates(x, T::from(*gm), T::from(mu), body.stamped_at(tree, at, frame)?.place.position),
            (force, Work::Push(rule)) => {
                let (reach, mu) = (force.reach(tree, at, frame)?, T::from(mu));
                let limits = reach.limits(x, orbit.get(Element::Longitude(Anomaly::True)).ok().ok_or(Error::Orbit)?);
                let given = mean_elements(orbit)?;
                force.pushed(tree, law, state, |push| reach.rates(x, given, mu, limits, rule, &mut |elements, mu| push(elements, mu)))?
            }
            _ => return Err(Error::Orbit),
        })
    }

    /// Makes the terms from the first of some mean orbits on, or before it if the others are earlier.
    fn renew(&mut self, tree: &FieldTree<'_, T>, law: &dyn FieldLaw<T>, states: &[FieldState<T>], mu: f64) -> Result<(), Error> {
        let (Some(spans), Some(first), Some(last)) = (&self.terms, states.first(), states.last()) else { return Ok(()) };
        let (first, last) = (first.at(), last.at());
        let mut slot = Slot::default();
        for state in states {
            let (orbit, frame) = orbit_of(&state.path)?;
            let frame = &frame;
            let (x, at) = (auxiliary(orbit)?, orbit.at);
            let terms = match (&self.force, self.work.as_mut().ok_or(Error::Orbit)?) {
                (MeanForce::Zonal(field, body), Work::Zonal(z)) => { slot.angle = Angle::True(2); z.short_period(at.date, &x, T::from(field.mu), axes(tree, body.unwrap_or(*frame), *frame, &at, false)?[2]) }
                (MeanForce::Tesseral(field, body, _), Work::Tesseral(t)) => { slot.angle = Angle::Earth(t.angles()); t.short_period(at.date, &x, T::from(field.mu), axes(tree, *body, *frame, &at, false)?[2]) }
                (MeanForce::Body(body, gm), Work::Body(t)) => t.short_period(&x, T::from(*gm), T::from(mu), body.stamped_at(tree, &at, *frame)?.place.position),
                (force, Work::Push(rule)) => {
                    let reach = force.reach(tree, &at, *frame)?;
                    slot.angle = Angle::True(3);
                    let given = mean_elements(orbit)?;
                    let truth = orbit.get(Element::Longitude(Anomaly::True)).ok().ok_or(Error::Orbit)?;
                    force.pushed(tree, law, state, |push| reach.short_period(&x, given, T::from(mu), truth, *rule, &mut |elements, mu| push(elements, mu)))?
                }
                _ => return Err(Error::Orbit),
            };
            slot.put(at, terms);
        }
        let (slot, mut spans) = (Rc::new(slot), spans.borrow_mut());
        if first.is_before_or_equal_to(&last) { spans.change_after(first, slot, false); } else { spans.change_before(first, slot, false); }
        Ok(())
    }

    /// The angles of the terms by the Earth's turning, and where they are in a slot. The resonances are always those of the latest orbit that a mean one was looked for, as in Orekit.
    #[allow(clippy::type_complexity)]
    fn resonant_now(&self, slot: &Slot<T>) -> Result<Option<(Vec<(i32, i32)>, Vec<usize>)>, Error> {
        let (Some(Work::Tesseral(t)), Angle::Earth(old)) = (&self.work, &slot.angle) else { return Ok(None) };
        let now = t.angles();
        let places = now.iter().map(|a| old.iter().position(|o| o == a)).collect::<Option<Vec<_>>>().ok_or(Error::Samples)?;
        Ok(Some((now, places)))
    }

    /// The factors of its terms at a date.
    fn coefficients(&self, spans: &Spans<T>, at: &FieldEpoch<T>, names: &[String], all: &mut Vec<(String, [T; 6])>) -> Result<(), Error> {
        let spans = spans.borrow();
        let slot = spans.at(at);
        let since: Vec<T> = slot.dates.iter().map(|d| d.since(at)).collect();
        let (own, places) = match self.resonant_now(slot)? {
            Some((now, places)) => (Angle::Earth(now).names(2 * places.len()), places.iter().flat_map(|&k| [2 * k, 2 * k + 1]).collect()),
            None => { let count = slot.terms.first().ok_or(Error::Samples)?.len(); (slot.angle.names(count), (0..count).collect::<Vec<_>>()) }
        };
        let force = match &self.force {
            MeanForce::Tesseral(..) => TESSERAL.into(),
            MeanForce::Body(body, _) => by_body(body.center.name()),
            MeanForce::Drag(_) => "DSST-drag-".into(),
            MeanForce::Light(..) => "DSST-SRP-".into(),
            _ => ZONAL.into(),
        };
        for (name, i) in own.into_iter().zip(places) {
            let name = format!("{force}{name}");
            if names.is_empty() || names.contains(&name) { all.push((name, slot.value(&since, i))); }
        }
        Ok(())
    }

    /// What the terms of a propagation add to mean elements.
    fn sum(&self, tree: &FieldTree<'_, T>, spans: &Spans<T>, orbit: &FieldOrbit<T>, frame: Frame) -> Result<[T; 6], Error> {
        let (at, spans) = (orbit.at, spans.borrow());
        let slot = spans.at(&at);
        let count = slot.terms.first().ok_or(Error::Samples)?.len();
        let of = |kind| orbit.get(Element::Longitude(kind)).ok().ok_or(Error::Orbit);
        let longitudes = [of(Anomaly::Mean)?, of(Anomaly::Eccentric)?, of(Anomaly::True)?];
        let since: Vec<T> = slot.dates.iter().map(|d| d.since(&at)).collect();
        let term = |i: usize| slot.value(&since, i);
        let (MeanForce::Tesseral(_, body, _), Some((now, places))) = (&self.force, self.resonant_now(slot)?) else { return Ok(slot.angle.total(longitudes, || T::ZERO, count, term)) };
        let theta = turn(&auxiliary(orbit)?, axes(tree, *body, frame, &at, false)?);
        Ok(Angle::Earth(now).total(longitudes, || theta, 2 * places.len(), |i| term(2 * places[i / 2] + i % 2)))
    }
}

impl<'a, T: Term + Scalar> Averages<'a, T> {
    fn new(forces: Vec<MeanForce<'a>>, mu: f64) -> Self { Self { forces: Rc::new(forces.into_iter().map(|force| RefCell::new(Acting { force, work: None, terms: None })).collect()), used: RefCell::default(), mu } }

    fn begin_all(&self, tree: &FieldTree<'_, T>, orbit: &FieldOrbit<T>, frame: Frame, short: bool) -> Result<Vec<Option<Spans<T>>>, Error> {
        let x = auxiliary(orbit)?;
        self.forces.iter().map(|f| { let mut f = f.borrow_mut(); f.start(tree, &x, frame, &orbit.at, short)?; Ok(f.terms.clone()) }).collect()
    }
    fn renew_all(&self, tree: &FieldTree<'_, T>, law: &dyn FieldLaw<T>, states: &[FieldState<T>]) -> Result<(), Error> { self.forces.iter().try_for_each(|f| f.borrow_mut().renew(tree, law, states, self.mu)) }

    fn add(&self, tree: &FieldTree<'_, T>, terms: &[Option<Spans<T>>], orbit: &FieldOrbit<T>, frame: Frame, y: &mut [T]) -> Result<(), Error> {
        for (force, spans) in self.forces.iter().zip(terms) {
            let Some(spans) = spans else { continue };
            for (y, more) in y.iter_mut().zip(force.borrow().sum(tree, spans, orbit, frame)?) { *y = *y + more; }
        }
        Ok(())
    }
}

impl<'a, T: Term + Scalar> Averaging<'a, T> for Averages<'a, T> {
    fn kept(&self) -> Rc<dyn Averaging<'a, T> + 'a> { Rc::new(Averages { forces: self.forces.clone(), used: self.used.clone(), mu: self.mu }) }

    fn mean_of(&self, tree: &FieldTree<'_, T>, law: &dyn FieldLaw<T>, state: &FieldState<T>) -> Result<FieldState<T>, Error> {
        let (orbit, frame) = orbit_of(&state.path)?;
        /// Radius of the Earth (m), below which Orekit does not look.
        const RADIUS: f64 = 6378136.6;
        if orbit.semi_major_axis().value() < RADIUS { return Err(crate::analytical::Rejected::BelowReferenceRadius.into()); }
        let mean = settle(&orbit.convert(ELEMENTS).ok().ok_or(Error::Orbit)?, SEARCH.tolerance, SEARCH.limit, |mean| {
            let terms = self.begin_all(tree, mean, frame, true)?;
            // the mass has no derivatives here, as in Orekit
            self.renew_all(tree, law, &[FieldState { path: FieldPath::Orbit(mean.clone(), frame), mass: T::from(state.mass.value()), extra: Default::default(), rates: Default::default(), ..state.clone() }])?;
            let elements = mean.convert(ELEMENTS).and_then(|m| m.elements().with_angle(Anomaly::Mean)).ok().ok_or(Error::Orbit)?;
            let mut y = elements.values;
            self.add(tree, &terms, mean, frame, &mut y)?;
            FieldOrbit::new(FieldElements { variables: ELEMENTS, values: y }, mean.at, mean.mu).ok().ok_or(Error::Orbit)
        })?;
        // Orekit gives the mean orbit in the variables of the osculating one, which can change last digits
        let mean = mean.convert(orbit.variables).ok().ok_or(Error::Orbit)?;
        Ok(FieldState { path: FieldPath::Orbit(mean, frame), mass_rate: T::ZERO, rates: Default::default(), ..state.clone() })
    }

    fn begin(&self, tree: &FieldTree<'_, T>, law: &dyn FieldLaw<T>, initial: &FieldState<T>, short: bool) -> Result<(), Error> {
        let (orbit, frame) = orbit_of(&initial.path)?;
        *self.used.borrow_mut() = self.begin_all(tree, orbit, frame, short)?;
        if short { self.renew_all(tree, law, std::slice::from_ref(initial))?; }
        Ok(())
    }

    fn renew(&self, tree: &FieldTree<'_, T>, law: &dyn FieldLaw<T>, states: &[FieldState<T>]) -> Result<(), Error> { self.renew_all(tree, law, states) }

    fn rates(&self, tree: &FieldTree<'_, T>, law: &dyn FieldLaw<T>, state: &FieldState<T>) -> Result<[T; 6], Error> {
        let (orbit, _) = orbit_of(&state.path)?;
        let x = auxiliary(orbit)?;
        let mut sum = [T::ZERO; 6];
        for force in self.forces.iter() { for (s, r) in sum.iter_mut().zip(force.borrow_mut().rates(tree, law, &x, state, [self.mu, orbit.mu.value()])?) { *s = *s + r; } }
        Ok(sum)
    }

    fn add_to(&self, tree: &FieldTree<'_, T>, orbit: &FieldOrbit<T>, frame: Frame, y: &mut [T]) -> Result<(), Error> { self.add(tree, &self.used.borrow(), orbit, frame, y) }

    fn coefficients(&self, at: &FieldEpoch<T>, names: &[String]) -> Result<Vec<(String, [T; 6])>, Error> {
        let mut all = Vec::new();
        for (force, spans) in self.forces.iter().zip(self.used.borrow().iter()) { if let Some(spans) = spans { force.borrow().coefficients(spans, at, names, &mut all)?; } }
        Ok(all)
    }
}

/// The osculating state of a mean one (`FieldDSSTPropagator.computeOsculatingState`), in equinoctial elements.
pub fn osculating_state<T: Term + Scalar>(tree: &FieldTree<'_, T>, law: &dyn FieldLaw<T>, mean: &FieldState<T>, forces: Vec<MeanForce<'_>>) -> Result<FieldState<T>, Error> {
    let (orbit, frame) = orbit_of(&mean.path)?;
    let averages = Averages::new(forces, orbit.mu.value());
    averages.begin(tree, law, mean, true)?;
    let elements = orbit.convert(ELEMENTS).and_then(|m| m.with_angle(Anomaly::Mean)).ok().ok_or(Error::Orbit)?;
    let mut y = elements.values;
    averages.add_to(tree, orbit, frame, &mut y)?;
    let osculating = FieldOrbit::with_rates(FieldElements { variables: ELEMENTS, values: y }, elements.rates, orbit.at, orbit.mu).ok().ok_or(Error::Orbit)?;
    Ok(FieldState { path: FieldPath::Orbit(osculating, frame), mass_rate: T::ZERO, rates: Default::default(), ..mean.clone() })
}

/// The mean state of an osculating one (`FieldDSSTPropagator.computeMeanState`).
pub fn mean_state<T: Term + Scalar>(tree: &FieldTree<'_, T>, law: &dyn FieldLaw<T>, osculating: &FieldState<T>, forces: Vec<MeanForce<'_>>) -> Result<FieldState<T>, Error> {
    Averages::new(forces, orbit_of(&osculating.path)?.0.mu.value()).mean_of(tree, law, osculating)
}

impl<'t, 'l, T: Term + Scalar> Numerical<'t, 'l, T> {
    /// Integrates mean elements from a state on whose orbit is of the first kind; its states are of the second one. With `f64` some models round as `DSSTPropagator`, with
    /// [`Plain`](crate::math::plain::Plain) as Orekit's propagator for `Binary64`.
    pub fn averaged(tree: &'t FieldTree<'t, T>, method: Method, law: impl FieldLaw<T> + 'l, initial: FieldState<T>, forces: Vec<MeanForce<'l>>, [given, wanted]: [Kind; 2]) -> Result<Self, Error> {
        let mu = orbit_of(&initial.path)?.0.mu.value();
        let mut new = Self::new(tree, method, law, initial);
        // the integration starts anew where drag changes, but not at the edges of shadows, as in Orekit
        for force in &forces { if let MeanForce::Drag(air) = force { new.add_averaged(air.clone()); } }
        let averages = Averages::new(forces, mu);
        new.set_variables(Some(ELEMENTS));
        new.set_attraction(T::from(mu));
        new.average(Rc::new(averages), given == Kind::Osculating, wanted == Kind::Osculating);
        Ok(new)
    }
}
