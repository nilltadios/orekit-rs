//! Messages of navigation satellites that fit states, as Orekit finds them with a `GNSSPropagatorBuilder`.
use super::{nothing_to_find, Fit, Place, Places, Request, Unknown};
use crate::errors::Error;
use crate::frames::{Earth, Spin};
use crate::gnss::factory::{Factory, ALL};
use crate::math::Vector3;
use crate::time::Epoch;
use std::collections::BTreeMap;

impl Factory {
    /// Looks for the parameters that are `free`, starting from their values, so that the satellite comes to these places in the inertial frame. Then they have
    /// the values found, which are given in the order in which Orekit counts them: the elements, and the others by their names. After a failure
    /// they have those that were tried last. Orekit has no fit with derivatives for these satellites: `JacobianPropagatorConverter` needs Cartesian coordinates.
    pub fn fit(&mut self, free: &[bool; ALL], places: &[Place], request: Request, earth: &Earth) -> Result<Fit, Error> {
        let mut free: Vec<usize> = (0..ALL).filter(|&k| free[k]).collect();
        if free.is_empty() { return Err(nothing_to_find()); }
        free.sort_by_key(|&k| if k < 6 { (k, "") } else { (6, self.kinds()[k].name) });
        // states are compared in the Earth-fixed frame, stopped at the reference date from which the search starts
        let stopped = self.stopped(earth).ok_or_else(undated)?.from_inertial;
        let turned = |[p, v]: [Vector3; 2]| { let (p, v) = stopped.position_velocity(p, v); [p, v] };
        let places: Vec<Place> = places.iter().map(|p| { let [position, velocity] = turned([p.position, p.velocity]); Place { position, velocity, ..*p } }).collect();
        let unknowns: Vec<Unknown> = free.iter().map(|&k| {
            let (kind, first) = (self.kinds()[k], self.references()[k]);
            Unknown { first, scale: kind.scale, least: kind.limits[0], most: kind.limits[1] }
        }).collect();
        let start: Vec<f64> = free.iter().zip(&unknowns).map(|(&k, u)| (self.values()[k] - u.first) / u.scale).collect();
        let mut ways = Ways { earth, known: BTreeMap::new() };
        let fit = request.fit_from(&start, &unknowns, &places, request.by_differences(&unknowns, |values, places| {
            for (&k, &x) in free.iter().zip(values) { self.set(k, x); }
            self.places(places, &mut ways).map(|all| all.into_iter().map(turned).collect())
        }))?;
        for (&k, &x) in free.iter().zip(&fit.values) { self.set(k, x); }
        Ok(fit)
    }

    /// In the inertial frame. The satellite must also have an orbit at the reference date. A velocity that is not a number, as for an eccentricity of 1 (finding F303), is no
    /// reason for Orekit to refuse the orbit.
    fn places(&self, places: &[Place], ways: &mut Ways) -> Places {
        let satellite = self.message().ok_or_else(undated)?;
        let mut at = |date| {
            let (p, v) = satellite.motion_at(date, &ways.back(date, |earth| self.frame.from_earth(earth, date)));
            if v.norm().is_nan() { Ok([p, v]) } else { satellite.orbit_of((p, v)).map(|_| [p, v]) }
        };
        at(satellite.message.toe.date)?;
        places.iter().map(|p| at(p.date)).collect()
    }
}

#[cold]
fn undated() -> Error { Error::unchecked("a message without a reference date") }

/// The ways from the Earth-fixed frame, which are wanted again for every orbit that is tried.
struct Ways<'a> { earth: &'a Earth, known: BTreeMap<Epoch, Spin> }

impl Ways<'_> {
    fn back(&mut self, date: Epoch, new: impl FnOnce(&Earth) -> Spin) -> Spin { *self.known.entry(date).or_insert_with(|| new(self.earth)) }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::frames::{Conventions, Eop};
    use crate::gnss::factory::TIME;
    use crate::gnss::partials::Inertial;
    use crate::gnss::{Calendar, GnssDate, Message, System};
    use crate::time::Utc;

    const REQUEST: Request = Request { threshold: 1e-3, iterations: 50, only_positions: false };

    #[test]
    fn finds_a_message_again() {
        let utc = Utc::parse_tai_utc_dat(" 1972 JAN  1 =JD 2441317.5  TAI-UTC=  10.0       S + (MJD - 41317.) X 0.0      S").unwrap();
        let earth = Earth { utc, eop: Eop::uncorrected(Conventions::Iers2010) };
        let mut truth = Factory::new(System::Gps, Message::Lnav, Calendar::Gps, Inertial::Gcrf, None);
        let mut free = [false; ALL];
        assert_eq!(truth.fit(&[true; ALL], &[], REQUEST, &earth).err(), Some(undated()), "no date");
        truth.set_toe(GnssDate::new(2200, 100000.0, Calendar::Gps, None).unwrap());
        for (k, x) in [2.656e7, 0.01, 0.96, 1.0, 2.0, 3.0].into_iter().enumerate() { truth.start(k, x); free[k] = true; }
        // the correction of the mean motion, the rate of the node and one of the radius
        for (k, x) in [(8, 4e-9), (11, -8e-9), (14, 200.0)] { truth.set(k, x); }
        let satellite = truth.message().unwrap();
        let places: Vec<Place> = (0..12).map(|i| {
            let date = satellite.message.toe.date.shifted(1800.0 * i as f64);
            let o = satellite.orbit_at(date, &Inertial::Gcrf.from_earth(&earth, date)).unwrap();
            Place { date, position: o.position, velocity: o.velocity, mu: o.mu }
        }).collect();
        let mut guess = truth.clone();
        for k in 0..6 { guess.set(k, truth.values()[k] + 100.0 * truth.kinds()[k].scale); }
        assert_eq!(guess.fit(&[false; ALL], &places, REQUEST, &earth).err(), Some(nothing_to_find()), "nothing to find");
        let fit = guess.fit(&free, &places, REQUEST, &earth).unwrap();
        assert!(fit.rms < 1e-2, "{}", fit.rms);
        for k in 0..ALL { assert!((guess.values()[k] - truth.values()[k]).abs() <= 1e-7 * truth.values()[k].abs(), "{k} {} {}", guess.values()[k], truth.values()[k]); }
        assert_eq!(guess.values()[TIME], 100000.0);
    }
}
