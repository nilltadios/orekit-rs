//! The parameters of forces with their names in Orekit, and forces with other values of them.
use super::Error;
use crate::atmosphere::Drag;
use crate::bodies::{Body, Center};
use crate::dsst;
use crate::events::{Driven, Limit};
use crate::forces::{Force, More, Size, Thrust, COEFFICIENT};
use crate::parameters::Driver;
use crate::propagation::{Forces, Gravity, Maneuvers, Scheme, Sunlight, Variables};
use crate::propagator::{Arrived, Dynamics, Error as Failure, Leg, State};
use crate::tides::{OceanTides, SolidTides, Tides};

pub(super) const CENTRE: &str = "central attraction coefficient";
/// Small change of an attraction.
const ATTRACTION: f64 = (1_u64 << 32) as f64;

pub(super) fn central(mu: f64) -> Driver { Driver::of(CENTRE, mu, ATTRACTION, Driver::POSITIVE).with(mu) }
fn attraction(body: Body, gm: f64) -> Driver { Driver::of(&format!("{} attraction coefficient", Center::ALL[body as usize].name()), gm.abs(), ATTRACTION, Driver::POSITIVE).with(gm.abs()) }
fn factor(name: &str) -> Driver { Driver::of(name, 1.0, COEFFICIENT, Driver::POSITIVE) }
fn coefficient(name: &str, value: f64) -> Driver { Driver::of(name, value, COEFFICIENT, Driver::FREE).with(value) }

/// What the names of parameters begin with, for engines and empirical accelerations. Those of one name always have the same value, so different forces need different names.
#[derive(Clone, Debug, Default)]
pub struct Names {
    /// Of each burn of the manoeuvres; none for those that are missing here.
    pub burns: Vec<String>,
    /// Of each of the less common forces, though only some use it.
    pub more: Vec<String>,
}

fn prefix(names: &[String], i: usize) -> &str { names.get(i).map_or("", String::as_str) }

/// The ends of the names of the four parameters of a burn between two dates.
const DATES: [&str; 4] = ["_START", "_STOP", "_MEDIAN", "_DURATION"];
/// Where the four parameters of a burn between two dates begin.
pub(super) fn is_dated(four: &[Driver]) -> bool { four.iter().zip(DATES).all(|(d, end)| d.name.ends_with(end)) }

/// Asks for the four parameters of a burn between two dates.
fn dated(dates: Driven, prefix: &str, ask: &mut impl Ask) -> Driven {
    let all = [Limit::Start, Limit::Stop, Limit::Median, Limit::Duration];
    dates.with_values(std::array::from_fn(|k| {
        let (first, limits) = if k == 3 { (dates.length(), Driver::POSITIVE) } else { (0.0, Driver::FREE) };
        let mut now = Driver::of(&format!("{prefix}{}", DATES[k]), first, 1.0, limits).with(dates.value(all[k]));
        now.selected = dates.is_selected(all[k]);
        ask.ask(now)
    }))
}

/// What asks for a value of a parameter, given the parameter as the force has it.
pub(super) trait Ask { fn ask(&mut self, now: Driver) -> f64; }
impl<F: FnMut(Driver) -> f64> Ask for F { fn ask(&mut self, now: Driver) -> f64 { self(now) } }

/// Forces with copies of all that parameters change.
#[derive(Clone)]
pub(super) struct Settled<'a> { forces: Forces<'a>, gravity: Option<Gravity>, bodies: Vec<(Body, f64)>, solid: Option<SolidTides>, ocean: Option<OceanTides>, more: Option<More<'a>>, maneuvers: Option<Maneuvers<'a>> }

impl<'a> Settled<'a> {
    pub fn new(forces: &Forces<'a>) -> Self {
        Self { forces: *forces, gravity: None, bodies: forces.bodies.map_or(Vec::new(), |b| b.1.to_vec()), solid: None, ocean: None, more: forces.more.cloned(), maneuvers: forces.maneuvers.cloned() }
    }

    /// Asks for all parameters, always in the same order, which is that of the forces.
    pub fn settle(&mut self, names: &Names, ask: &mut impl Ask) -> Result<(), Error> {
        let f = &mut self.forces;
        // a field is large, so that it is only copied for another attraction
        let mut other = |own: f64| Some(ask.ask(central(own))).filter(|mu| mu.to_bits() != own.to_bits());
        if let Some((g, _)) = f.gravity { self.gravity = other(g.mu).map(|mu| { let mut g = g.clone(); g.mu = mu; g }); }
        if f.relativity { f.relative_mu = other(f.mu).or(Some(f.mu)); }
        if let Some(Tides { solid, ocean, .. }) = &f.tides {
            if let Some((s, _)) = solid { self.solid = other(s.mu()).map(|mu| s.attracting(mu)); }
            if let Some(o) = ocean { self.ocean = other(o.mu()).map(|mu| o.attracting(mu)); }
        }
        for (body, gm) in &mut self.bodies { *gm = ask.ask(attraction(*body, *gm)); }
        if let Some((light, ..)) = &mut f.sunlight { lit(light, ask); }
        if let Some(drag) = &mut f.drag { dragged(drag, ask); }
        for (i, force) in self.more.iter_mut().flat_map(|m| &mut m.forces).enumerate() {
            let selected = matches!(force, Force::Solar(_));
            for (a, name) in force.adjustable(i).into_iter().zip(named(force, prefix(&names.more, i))?) {
                let mut now = Driver::of(&name, a.reference, a.scale, a.limits).with(a.value);
                now.selected = selected;
                force.adjust(i, a.parameter, ask.ask(now));
            }
            if let Force::Engine(e) = force && let Some(dates) = e.dates() { e.move_to(dated(dates, prefix(&names.more, i), ask)); }
        }
        for (i, burn) in self.maneuvers.iter_mut().flat_map(|m| &mut m.burns).enumerate() {
            let name = |what| format!("{}{what}", prefix(&names.burns, i));
            let (thrust, flow) = (burn.thrust(), burn.flow());
            let thrust = ask.ask(Driver::of(&name("thrust"), thrust, 0.03125, Driver::POSITIVE).with(thrust));
            let flow = ask.ask(Driver::of(&name("flow rate"), flow, 1.0 / 4096.0, [f64::NEG_INFINITY, 0.0]).with(flow));
            let [start, stop] = burn.dates();
            let dates = dated(Driven::new(start, stop), prefix(&names.burns, i), ask);
            *burn = burn.with_thrust(thrust).with_flow(flow).moved(dates.value(Limit::Start), dates.value(Limit::Stop));
        }
        Ok(())
    }

    /// The attraction of the centre, while the other forces keep theirs, which can have other limits.
    pub fn attracted(mut self, mu: f64) -> Self { self.forces.mu = mu; self }

    fn forces(&self) -> Forces<'_> {
        let tides = |t: Tides<'a>| Tides { earth: t.earth, solid: t.solid.map(|(s, e)| (self.solid.as_ref().unwrap_or(s), e)), ocean: self.ocean.as_ref().or(t.ocean) };
        Forces {
            gravity: self.forces.gravity.map(|(g, earth)| (self.gravity.as_ref().unwrap_or(g), earth)),
            bodies: self.forces.bodies.map(|(e, _)| (e, &self.bodies[..])),
            tides: self.forces.tides.map(tides), more: self.more.as_ref(), maneuvers: self.maneuvers.as_ref(),
            ..self.forces
        }
    }
}

// Orekit multiplies by the factor first in both
fn lit(light: &mut Sunlight, ask: &mut impl Ask) {
    light.area *= ask.ask(factor("global radiation factor"));
    light.reflection = ask.ask(coefficient("reflection coefficient", light.reflection));
}
fn dragged(drag: &mut Drag, ask: &mut impl Ask) {
    let factor = ask.ask(factor("global drag factor"));
    drag.coefficient = factor * ask.ask(coefficient("drag coefficient", drag.coefficient));
}

/// The names of the parameters of a force, in the order of [`Force::adjustable`].
fn named(force: &Force, prefix: &str) -> Result<Vec<String>, Error> {
    let own = |all: &[&str]| all.iter().map(|what| format!("{prefix}{what}")).collect();
    let usual = |all: &[&str]| all.iter().map(|&name| name.into()).collect();
    Ok(match force {
        Force::LenseThirring { .. } => usual(&[CENTRE]),
        Force::DeSitter { .. } => usual(&["Sun attraction coefficient"]),
        Force::OnlyJ2 { .. } | Force::Falling(_) => Vec::new(),
        Force::Light(_) | Force::Rediffused(_) => {
            // one coefficient is that of reflection, and two begin with that of absorption
            let all = ["global radiation factor", "absorption coefficient", "reflection coefficient"];
            match force.adjustable(0).len() { 1 => usual(&all[..1]), 2 => usual(&[all[0], all[2]]), _ => usual(&all) }
        }
        Force::Air { hull, .. } => { if hull.values().count() > 1 { return Err(Error::Changing); } usual(&["global drag factor", "drag coefficient"]) }
        Force::Solar(s) => {
            let part = |letter: char, waves: usize| {
                let of = move |wave: &'static str| (0..waves).map(move |i| format!("ECOM coefficient {letter}{wave}{i}"));
                std::iter::once(format!("ECOM coefficient {letter}0")).chain(of("cos")).chain(of("sin"))
            };
            part('B', s.b.1.len()).chain(part('D', s.d.1.len())).chain(["ECOM coefficient Y0".into()]).collect()
        }
        Force::Empirical(e) => {
            let mut sizes = e.sizes.values();
            match (sizes.next(), sizes.next()) {
                (Some(Size::Polynomial { parameters, .. }), None) => (0..parameters.len()).map(|i| format!("{prefix}[{i}]")).collect(),
                (Some(Size::Harmonic { .. }), None) => own(&[" γ", " φ"]),
                _ => return Err(Error::Changing),
            }
        }
        Force::Engine(e) => match e.thrust {
            Thrust::Basic { .. } => own(&["thrust", "flow rate"]),
            Thrust::Scaled { .. } => own(&["TX scale factor", "TY scale factor", "TZ scale factor"]),
            Thrust::Spherical { .. } => own(&["thrust magnitude", "thrust alpha", "thrust declination"]),
            Thrust::Profile { .. } => Vec::new(),
        },
    })
}

/// The same for averaged forces: gives the forces with their other values, all but the attraction of the centre and those of the bodies, which come after them.
pub(super) fn averaged<'a>(forces: &dsst::Forces<'a>, ask: &mut impl Ask) -> (dsst::Forces<'a>, Vec<f64>) {
    let mut f = *forces;
    // it is the same for all, but the square of J2 has the attraction of the centre and no parameter
    for field in [f.zonal, f.tesseral.map(|t| t.0)].into_iter().flatten() { f.mu = ask.ask(central(field.mu)); }
    let bodies = f.bodies.map_or(Vec::new(), |(_, all)| all.iter().map(|&(body, gm)| { let gm = ask.ask(attraction(body, gm)); f.mu = ask.ask(central(forces.mu)); gm }).collect());
    if let Some((light, _)) = &mut f.sunlight { lit(light, ask); f.mu = ask.ask(central(forces.mu)); }
    if let Some(drag) = &mut f.drag { dragged(drag, ask); f.mu = ask.ask(central(forces.mu)); }
    (f, bodies)
}

/// Numerical propagation that owns what the parameters have changed.
pub(super) struct Own<'a> { pub forces: Settled<'a>, pub variables: Variables, pub steps: Scheme<7> }

impl<'a> Dynamics<'a> for Own<'a> {
    fn accepts(&self, state: &State) -> Result<(), Failure> { state.orbit().map(|_| ()).ok_or(Failure::Path) }
    fn go(&mut self, leg: Leg<'_, 'a, '_>) -> Result<Arrived<'a>, Failure> { leg.by(&self.forces.forces(), self.variables, &self.steps) }
}
