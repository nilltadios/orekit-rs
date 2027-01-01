//! Mean elements by least squares, as Orekit's `LeastSquaresConverter`. The theories are evaluated with derivatives, at the date of the
//! elements alone, and Orekit rounds that differently from its theories for plain numbers.
use super::{Place, Request};
use crate::analytical::partials::{brouwer_lyddane, eckstein_hechler, inclination_vector, number, Circular, Keplerian, State};
use crate::analytical::Zonal;
use crate::dsst::{self, position_velocity, Averaged};
use crate::errors::Error;
use crate::frames::dual::Timed;
use crate::lof::Number;
use crate::math::gradient::{Gradient, Triple};
use crate::math::levenberg_marquardt::Sample;
use crate::math::Vector3;
use crate::orbits::smooth::Settling;
use crate::orbits::{field::FieldElements, not_closed, Anomaly};
use crate::propagation::Variables;
use crate::time::{Epoch, Scale, Utc};
use crate::tle::{at_epoch, MU};
use std::f64::consts::PI;

/// How mean elements become osculating ones.
#[derive(Clone, Copy)]
pub enum Theory<'a> {
    /// With the drag coefficient M2, which changes nothing at the date of the elements.
    BrouwerLyddane(Zonal),
    EcksteinHechler(Zonal),
    /// SGP4 or SDP4, in TEME and always with their attraction. A drag term would change nothing at the date of the elements.
    Sgp4(&'a Utc),
    /// With the attraction of the forces, for a satellite of this mass (kg). Drag is possible only in the Harris-Priester atmosphere. Orekit begins at the place that belongs to the equinoctial elements of the orbit.
    Dsst(dsst::Forces<'a>, f64),
}

#[derive(Clone, Copy, Debug)]
pub struct Mean {
    pub position: Vector3, pub velocity: Vector3,
    /// Root mean square of the residuals, with their weights.
    pub rms: f64,
    pub iterations: usize,
}

/// Looks for the mean orbit, as position and velocity, whose osculating one is given, until no residual changes by more than `threshold`.
pub fn mean_elements(theory: &Theory, osculating: &Place, threshold: f64, iterations: usize) -> Result<Mean, Error> {
    let (p, v) = (osculating.position, osculating.velocity);
    let osculating = &Place { mu: match theory { Theory::Sgp4(_) => MU, Theory::Dsst(f, _) => f.mu, _ => osculating.mu }, ..*osculating };
    if let Theory::Dsst(f, _) = theory && !f.have_derivatives(&[]) { return Err(Error::refused("a force without the derivatives that the search needs")); }
    let mut averaged = None;
    let request = Request { threshold, iterations, only_positions: false };
    let model = |x: &[f64], _: &[Place]| {
        let mean = [0, 3].map(|i| Triple::variables(i, Vector3::new(x[i], x[i + 1], x[i + 2])));
        let [p, v] = theory.osculating(mean, osculating.mu, osculating.date, &mut averaged)?;
        let all = [p.0, v.0].concat();
        Ok((all.iter().map(|g| g.v).collect(), (0..6).map(|j| all.iter().map(|g| g.d[j]).collect()).collect()))
    };
    let (Sample { point: x, residuals, .. }, _, iterations) = request.search(&[p.x, p.y, p.z, v.x, v.y, v.z], std::slice::from_ref(osculating), model)?;
    Ok(Mean { position: Vector3::new(x[0], x[1], x[2]), velocity: Vector3::new(x[3], x[4], x[5]), rms: super::rms(&residuals), iterations })
}

/// Osculating position and velocity of a mean orbit, each number with its derivatives with respect to the mean position and velocity after it. An error where the theory does not hold.
pub(crate) fn with_derivatives(theory: &Theory, mean: &Place) -> Result<[[f64; 7]; 6], Error> {
    let [p, v] = theory.osculating([Triple::variables(0, mean.position), Triple::variables(3, mean.velocity)], mean.mu, mean.date, &mut None)?;
    let row = |g: G| std::array::from_fn(|i| if i == 0 { g.v } else { g.d[i - 1] });
    Ok([p.0[0], p.0[1], p.0[2], v.0[0], v.0[1], v.0[2]].map(row))
}

type G = Gradient<6>;
/// Position and velocity.
impl<'a> Theory<'a> {
    /// What DSST decides once for all evaluations is kept in `averaged`.
    fn osculating(&self, mean: State<G>, mu: f64, date: Epoch, averaged: &mut Option<Averaged<'a>>) -> Result<State<G>, Error> {
        let mean = Keplerian::from_state(mean, mu);
        match self {
            Self::BrouwerLyddane(field) => {
                let found = brouwer_lyddane::Model::from_mean(mean, field, false)?.osculating(0.0, G::ZERO);
                if found.a.v > 0.0 { return found.state(field.mu); }
                found.check()?;
                let values = [found.a, found.e, found.i, found.perigee, found.node, found.anomaly];
                FieldElements { variables: Variables::Keplerian(found.kind), values }.motion(number(field.mu))
            }
            Self::EcksteinHechler(field) => {
                // Orekit has circular elements of a hyperbola too
                if mean.a.v < 0.0 { eckstein_hechler::allowed(mean.i.v, mean.i.sin_cos().0.square().v)?; return Err(crate::analytical::too_eccentric(mean.e.v)); }
                let found = eckstein_hechler::Model::from_mean(circular(&mean), field, false)?.at_start();
                if found.ex.v * found.ex.v + found.ey.v * found.ey.v >= 1.0 { Err(not_closed("FieldCircularOrbit")) } else { place(&found, field.mu) }
            }
            Self::Sgp4(utc) => {
                let Keplerian { a, e, i, perigee, node, .. } = mean;
                if a.v <= 0.0 { return Err(crate::analytical::too_eccentric(e.v)); }
                at_epoch([a, e, i, perigee, node, mean.angle(Anomaly::Mean)], &Scale::Utc(utc).to_date_time(date))
            }
            Self::Dsst(forces, mass) => {
                if mean.a.v <= 0.0 { return Err(not_closed("FieldEquinoctialOrbit")); }
                let Keplerian { a, e, i, perigee, node, .. } = mean;
                let [hx, hy] = inclination(i, node)?;
                let (s, c) = (perigee + node).sin_cos();
                let longitudes = [Anomaly::Mean, Anomaly::Eccentric, Anomaly::True].map(|kind| perigee + node + mean.angle(kind));
                let elements = [a, e * c, e * s, hx, hy];
                let first = || Averaged::with(*forces, date, &std::array::from_fn(|i| if i < 5 { elements[i].v } else if i == 5 { longitudes[0].v } else { *mass }));
                let osculating = averaged.get_or_insert_with(first).osculating(date, elements, e, longitudes, *mass)?;
                let shape = osculating[1].v * osculating[1].v + osculating[2].v * osculating[2].v;
                if shape < 1.0 { Ok(position_velocity(osculating, number(forces.mu)).into()) } else { Err(not_closed("FieldEquinoctialOrbit")) }
            }
        }
    }
}

/// The components of the inclination vector, which are not numbers for an inclination of half a turn. Orekit finds that out somewhere behind.
fn inclination(i: G, node: G) -> Result<[G; 2], Error> { if (i.v - PI).abs() >= 1.0e-10 { Ok(inclination_vector(i, node)) } else { Err(Error::refused("an inclination of half a turn")) } }

fn circular(k: &Keplerian<G>) -> Circular<G> {
    let [hx, hy] = inclination_vector(k.i, k.node);
    let h = (hx.square() + hy.square()).sqrt();
    let node = hy.atan2(hx);
    let (sn, cn) = if h.v == 0.0 { node.sin_cos() } else { (hy / h, hx / h) };
    let perigee = k.perigee + k.node;
    let (s, c) = perigee.sin_cos();
    let (x, y) = (k.e * c, k.e * s);
    Circular { a: k.a, ex: x * cn + y * sn, ey: y * cn - x * sn, i: k.i, node, latitude: perigee + k.angle(Anomaly::True) - node, kind: Anomaly::True }
}

/// Position and velocity for circular elements.
fn place(orbit: &Circular<G>, mu: f64) -> Result<State<G>, Error> {
    let (sn, cn) = orbit.node.sin_cos();
    let (ex, ey) = (orbit.ex * cn - orbit.ey * sn, orbit.ey * cn + orbit.ex * sn);
    let [hx, hy] = inclination_vector(orbit.i, orbit.node);
    let (sl, cl) = (orbit.angle(Anomaly::Eccentric)? + orbit.node).sin_cos();
    let (hx2, hy2) = (hx * hx, hy * hy);
    let f = (hx2.plus(1.0) + hy2).inverse();
    let u = [(hx2.plus(1.0) - hy2) * f, hx * 2.0 * hy * f, hy * -2.0 * f];
    let v = [u[1], (hy2 - hx2).plus(1.0) * f, hx * f * 2.0];
    let (exey, ex2, ey2) = (ex * ey, ex.square(), ey.square());
    let beta = (-(ex2 + ey2)).plus(1.0).sqrt().plus(1.0).inverse();
    let ecs = ex * cl + ey * sl;
    let x = orbit.a * ((-beta * ey2).plus(1.0) * cl + beta * exey * sl - ex);
    let y = orbit.a * ((-beta * ex2).plus(1.0) * sl + beta * exey * cl - ey);
    let factor = (number(mu) / orbit.a).sqrt() / (-ecs).plus(1.0);
    let (dx, dy) = (factor * (beta * ey * ecs - sl), factor * (cl - beta * ex * ecs));
    let plane = |x: G, y: G| Triple(std::array::from_fn(|i| x * u[i] + y * v[i]));
    Ok([plane(x, y), plane(dx, dy)])
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::orbits::Orbit;
    use crate::propagation::Variables;

    #[test]
    fn mean_orbits_lead_back_to_the_osculating_one() {
        let field = Zonal { radius: 6378136.3, mu: 3.986004415e14, c: [-1.0826e-3, 2.532e-6, 1.6199e-6, 2.277e-7, -5.4e-7] };
        let o = Orbit::new(Variables::Keplerian(Anomaly::Mean), [7.4e6, 0.02, 1.2, 0.5, 2.0, 3.0], field.mu).unwrap();
        let place = Place { date: Epoch::J2000, position: o.position, velocity: o.velocity, mu: field.mu };
        let harmonics = dsst::Harmonics { mu: field.mu, radius: field.radius, degree: 2, order: 0, c: vec![vec![1.0], vec![0.0; 2], vec![field.c[0], 0.0, 0.0]], s: vec![vec![0.0; 3]; 3], varying: None };
        let forces = dsst::Forces { mu: field.mu, zonal: Some(&harmonics), tesseral: None, j2_squared: None, earth: None, bodies: None, sunlight: None, drag: None, central: Default::default(), seen: None, grid: Default::default() };
        let utc = Utc::parse_tai_utc_dat(" 1972 JAN  1 =JD 2441317.5  TAI-UTC=  10.0       S + (MJD - 41317.) X 0.0      S").unwrap();
        for theory in [Theory::BrouwerLyddane(field), Theory::EcksteinHechler(field), Theory::Sgp4(&utc), Theory::Dsst(forces, 1000.0)] {
            let mean = mean_elements(&theory, &place, 1e-6, 100).unwrap();
            assert!(mean.rms < 1e-5 && (100.0..2e4).contains(&(mean.position - o.position).norm()));
            let [p, _] = theory.osculating([mean.position, mean.velocity].map(Triple::from), if let Theory::Sgp4(_) = theory { MU } else { field.mu }, place.date, &mut None).unwrap();
            assert!((Vector3::new(p.0[0].v, p.0[1].v, p.0[2].v) - o.position).norm() < 1e-4);
        }
        let low = Place { position: o.position.scale(0.1), ..place };
        assert!(mean_elements(&Theory::EcksteinHechler(field), &low, 1e-6, 100).is_err());
    }
}
