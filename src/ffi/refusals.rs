//! What Orekit refuses, for the C interface: each question is a line with a name and numbers between bars, and the answer says with which error it fails, or `ok`.
use super::ccsds::Text;
use super::errors::line;
use super::{slice, Context};
use crate::coordinates::{FieldPlace, Triple};
use crate::errors::Error;
use crate::math::Vector3;
use crate::orbits::field::{Element, FieldElements, FieldOrbit};
use crate::orbits::{Anomaly, Orbit};
use crate::propagation::Variables;
use crate::time::{Epoch, TimeOffset};

mod covariances;
mod encounters;
mod tables;
mod ways;

/// The words of a question after its name.
pub(super) struct Words<'a>(std::str::Split<'a, char>);

impl Words<'_> {
    /// A number by its bits.
    pub(super) fn number(&mut self) -> f64 { self.0.next().and_then(|w| u64::from_str_radix(w, 16).ok()).map_or(f64::NAN, f64::from_bits) }
    pub(super) fn whole(&mut self) -> i32 { self.0.next().and_then(|w| w.parse().ok()).expect("a whole number") }
    pub(super) fn numbers<const N: usize>(&mut self) -> [f64; N] { std::array::from_fn(|_| self.number()) }
    pub(super) fn vector(&mut self) -> Vector3 { let [x, y, z] = self.numbers(); Vector3::new(x, y, z) }
    /// A date by its seconds and attoseconds.
    pub(super) fn date(&mut self) -> Epoch { let mut part = || self.0.next().and_then(|w| w.parse().ok()).expect("a part of a date"); let (seconds, attos) = (part(), part()); Epoch(if attos < 0 { TimeOffset { seconds, attos } } else { TimeOffset::new(seconds, attos) }) }
    pub(super) fn text(&mut self) -> &str { self.0.next().unwrap_or("") }
    fn variables(&mut self) -> Variables { Variables::from_ids(self.whole(), self.whole()).expect("kind of elements") }
    fn angle(&mut self) -> Anomaly { Anomaly::from_id(self.whole()).expect("kind of angle") }
    fn element(&mut self) -> Element {
        [Element::Eccentricity, Element::Inclination, Element::Ex, Element::Ey, Element::Hx, Element::Hy, Element::Longitude(Anomaly::Mean), Element::Longitude(Anomaly::Eccentric), Element::Longitude(Anomaly::True)][self.whole() as usize]
    }
}

/// Answers questions, each a line; the answer to each is a line too. The text is freed with the functions for texts of `orekit_rs_calendar`.
/// # Safety
/// `text` must point to `len` bytes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_refusals(ctx: &Context, text: *const u8, len: usize) -> *mut Text {
    let text = String::from_utf8_lossy(unsafe { slice::from_raw_parts(text, len) });
    let mut out = String::new();
    for question in text.lines() {
        let mut words = question.split('|');
        let name = words.next().unwrap_or("");
        match answer(ctx, name, Words(words)) { Ok(()) => out.push_str("ok"), Err(error) => out.push_str(&line(error, Some(&ctx.earth.utc))) }
        out.push('\n');
    }
    Box::into_raw(Box::new(Ok(out)))
}

fn answer(ctx: &Context, name: &str, mut q: Words) -> Result<(), Error> {
    match name {
        "orbit" => { let (variables, values, mu) = (q.variables(), q.numbers(), q.number()); orbit(Orbit::new(variables, values, mu)?, q) }
        "place" => { let (variables, p, v, a, mu) = (q.variables(), q.vector(), q.vector(), q.vector(), q.number()); orbit(Orbit::from_motion(variables, p, v, a, mu)?, q) }
        "field orbit" => { let (variables, values, mu) = (q.variables(), q.numbers::<6>(), q.number()); field_orbit(FieldOrbit::new(FieldElements { variables, values }, Epoch::J2000.into(), mu)?, q) }
        "field place" => {
            let (variables, [position, velocity, acceleration], mu) = (q.variables(), [0; 3].map(|_| Triple(q.numbers())), q.number());
            field_orbit(FieldOrbit::from_place(variables, FieldPlace { position, velocity, acceleration }, Epoch::J2000.into(), mu)?, q)
        }
        "clock" | "ellipsoid" | "air" | "body" | "magnetic field" => super::refusals_earth::answer(ctx, name, q),
        "encounter" => encounters::plain(q),
        "field encounter" => encounters::field(q),
        "covariance" => covariances::changed(q, &ctx.earth.utc, false),
        "field covariance" => covariances::changed(q, &ctx.earth.utc, true),
        "between" => covariances::between(q),
        "joined tables" => tables::joined(),
        "attitude table" => tables::attitudes(q),
        "states with covariances" => tables::states(q),
        "mean orbit with derivatives" => tables::theory(q),
        "state with derivatives" => tables::state(q, &ctx.earth.utc),
        "path" => ways::path(q, false),
        "field path" => ways::path(q, true),
        "impulses" => ways::impulses(q, false),
        "field impulses" => ways::impulses(q, true),
        "around" => ways::around(q, false),
        "field around" => ways::around(q, true),
        "form of two lines" | "two lines" | "elements in lines" | "propagated lines" => super::refusals_tle::answer(ctx, name, q),
        "mask" | "dates" | "dates with derivatives" | "ellipse" | "polygon" | "ball" | "change" | "old value" => super::refusals_events::answer(name, q),
        "message frame" | "message change" | "designator" => super::refusals_messages::answer(ctx, name, q),
        _ => panic!("no question of the name {name}"),
    }
}

/// What is done with an orbit.
fn orbit(orbit: Orbit, mut q: Words) -> Result<(), Error> {
    match q.whole() {
        0 => {}
        1 => { orbit.convert(q.variables())?; }
        2 => { orbit.shifted(q.number())?.acceleration()?; }
        3 => { orbit.acceleration()?; }
        4 => { orbit.get(q.element())?; }
        5 => { orbit.rate(q.element())?; }
        // without its rate, which Orekit cannot always find
        6 => { orbit.angle_alone(q.angle())?; }
        _ => { orbit.jacobian(orbit.variables.with_angle(q.angle()))?; }
    }
    Ok(())
}

fn field_orbit(orbit: FieldOrbit<f64>, mut q: Words) -> Result<(), Error> {
    match q.whole() {
        0 => {}
        1 => { orbit.convert(q.variables())?; }
        2 => { orbit.shifted(q.number())?.place()?; }
        3 => { orbit.place()?; }
        4 => { orbit.get(q.element())?; }
        5 => { orbit.rate(q.element())?; }
        6 => { orbit.angle(q.angle())?; }
        7 => { orbit.jacobian(q.angle())?; }
        8 => { orbit.apoapsis_radius()?; }
        _ => { orbit.jacobian_by_elements(q.angle())?; }
    }
    Ok(())
}
