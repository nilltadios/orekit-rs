//! Mean elements by four theories, from osculating orbits and back: Orekit's package `propagation.conversion.averaging`.
use super::{BrouwerLyddane, Circular, EcksteinHechler, Model, Search, Zonal};
use crate::dsst::{self, mean_orbit, osculating_elements};
use crate::math::fast::cbrt;
use crate::math::lanes::Lanes;
use crate::math::Vector3;
use crate::orbits::{Anomaly, Elements, Equinoctial, Keplerian, Orbit};
use crate::propagation::Variables;
use crate::time::{Epoch, Scale, Utc};
use crate::tle::{Sgp4, Tle, MU};

/// A theory without drag. The last of its mean elements is the mean anomaly or longitude argument.
#[derive(Clone, Copy)]
pub enum Theory<'a> {
    /// Keplerian elements.
    BrouwerLyddane(Zonal),
    /// Circular elements.
    EcksteinHechler(Zonal),
    /// Keplerian elements in TEME, as in two-line elements.
    Sgp4(&'a Utc),
    /// Equinoctial elements.
    Dsst(dsst::Forces<'a>),
}

/// DSST needs a mass, which has no effect on gravity.
const MASS: f64 = 1000.0;

impl Theory<'_> {
    pub const SEARCH: Search = Search { tolerance: 1.0e-12, limit: 100 };

    /// Osculating position and velocity for mean elements. `None` where Orekit throws.
    pub fn osculating(&self, date: Epoch, elements: [f64; 6]) -> Option<(Vector3, Vector3)> {
        let split = |[state]: [[f64; 6]; 1]| (!state[0].is_nan()).then(|| (Vector3::new(state[0], state[1], state[2]), Vector3::new(state[3], state[4], state[5])));
        match self {
            Self::BrouwerLyddane(field) => split(BrouwerLyddane::from_mean(date, Keplerian::new(elements, Anomaly::Mean), field, 0.0).ok()?.states(Lanes([0.0]))),
            Self::EcksteinHechler(field) => split(EcksteinHechler::from_mean(date, Circular::new(elements, Anomaly::Mean), field).ok()?.states(Lanes([0.0]))),
            Self::Sgp4(utc) => {
                let a = elements[0];
                Sgp4::new(tle(date, (MU / (a * a * a)).sqrt(), elements, utc)).at(date).ok()
            }
            Self::Dsst(forces) => {
                let [a, ex, ey, hx, hy, l] = elements;
                let [a, ex, ey, hx, hy, l, _] = osculating_elements(*forces, date, &[a, ex, ey, hx, hy, l, MASS])?;
                Orbit::new(Variables::Equinoctial(Anomaly::Mean), [a, ex, ey, hx, hy, l], forces.mu).map(|o| (o.position, o.velocity)).ok()
            }
        }
    }

    /// Mean elements for an osculating orbit, by way of its own variables. `None` where Orekit throws.
    pub fn mean(&self, date: Epoch, orbit: &Orbit, search: Search) -> Option<[f64; 6]> {
        match self {
            Self::BrouwerLyddane(field) => {
                let o = orbit.convert(Variables::Keplerian(Anomaly::Mean)).ok()?;
                let k = Keplerian::new(o.values, o.variables.angle()?);
                let (mut k, found) = BrouwerLyddane::mean_of(date, k, orbit.equinoctial().ok()?, orbit.mu, field, 0.0, search).ok()?;
                if let Some(x) = found {
                    let o = Orbit::new(Variables::Equinoctial(Anomaly::True), x, orbit.mu).ok()?.convert(orbit.variables).ok()?.convert(o.variables).ok()?;
                    k = Keplerian::new(o.values, o.variables.angle()?);
                }
                Some([k.a, k.e, k.i, k.perigee, k.node, k.angle(Anomaly::Mean)])
            }
            Self::EcksteinHechler(field) => {
                let o = orbit.convert(Variables::Circular(Anomaly::Mean)).ok()?;
                let c = Circular::new(o.values, o.variables.angle()?);
                let c = EcksteinHechler::mean_of(date, c, orbit.equinoctial().ok()?, field, search).ok()?;
                Some([c.a, c.ex, c.ey, c.i, c.node, c.mean_latitude()])
            }
            Self::Sgp4(utc) => {
                let t = Tle::from_orbit(&tle(date, 0.0, [0.0; 6], utc), date, Some(orbit.semi_major_axis()), orbit.position, orbit.velocity, utc, search).ok()?;
                Some([cbrt(MU / (t.mean_motion * t.mean_motion)), t.e, t.i, t.pa, t.raan, t.mean_anomaly])
            }
            Self::Dsst(forces) => {
                let o = orbit.convert(Variables::Equinoctial(Anomaly::Mean)).ok()?;
                let mean = mean_orbit(*forces, date, Equinoctial::new(o.values, o.variables.angle()?), MASS, search)?;
                let o = Orbit::new(Variables::Equinoctial(mean.kind), mean.elements(), orbit.mu).ok()?.convert(orbit.variables).ok()?;
                let [a, ex, ey, hx, hy, _] = o.equinoctial().ok()?;
                Some([a, ex, ey, hx, hy, o.mean_longitude().ok()?])
            }
        }
    }
}

fn tle(epoch: Epoch, mean_motion: f64, [_, e, i, pa, raan, mean_anomaly]: [f64; 6], utc: &Utc) -> Tle {
    use crate::math::fast::normalize_angle;
    let [pa, raan, mean_anomaly] = [pa, raan, mean_anomaly].map(|x| normalize_angle(x, std::f64::consts::PI));
    Tle { satellite: 0, epoch, epoch_utc: Scale::Utc(utc).to_date_time(epoch), mean_motion, mean_motion_dot: 0.0, mean_motion_ddot: 0.0,
        e, i, pa, raan, mean_anomaly, bstar: 0.0, element_number: 0, revolution: 1 }
}
