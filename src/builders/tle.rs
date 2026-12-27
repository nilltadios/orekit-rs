//! Two-line elements from named numbers and back.
use super::orbit::renewed;
use super::Error;
use crate::frames::{Frame, FullTransform, Tree};
use crate::analytical::Search;
use crate::math::fast::normalize_angle;
use crate::orbits::{Anomaly, Elements, Keplerian, Orbit};
use crate::parameters::{check_scale, Driver};
use crate::time::{Epoch, Scale, Utc};
use crate::tle::{Tle, MU};
use std::f64::consts::{PI, TAU};

/// Makes two-line elements from their parameters: the counterpart of `TleGenerationAlgorithm`, with the search of `FixedPointTleGenerationAlgorithm` for the mean elements of other orbits.
///
/// What is no parameter comes from the template; the number of the element set is one more than there.
#[derive(Clone, Debug)]
pub struct TleFactory {
    /// Mean motion (rad/s), eccentricity, inclination, argument of the perigee, node and mean anomaly.
    pub drivers: [Driver; 6],
    /// The drag term B*.
    pub drag: Driver,
    template: Tle,
    /// TEME in the tree.
    pub frame: Frame,
    pub date: Epoch,
    /// Of the last orbit that was given, which has no effect on the elements.
    pub mu: f64,
    /// When the search for mean elements ends.
    pub search: Search,
}

impl TleFactory {
    /// `teme` is [`Tree::teme`] of the world.
    pub fn new(template: &Tle, teme: Frame) -> Self {
        const SMALL: f64 = 1.0 / (1 << 22) as f64;
        let t = template;
        let of = |name, value, limits| Driver::of(name, value, SMALL, limits).with(value);
        let drivers = [
            Driver::of("TleMeanMotion", t.mean_motion, 1.0 / (1_u64 << 32) as f64, Driver::POSITIVE).with(t.mean_motion),
            of("TleEccentricity", t.e, [0.0, 1.0]), of("TleInclination", t.i, [0.0, PI]), of("TlePeriapsisArgument", t.pa, Driver::FREE),
            of("TleRighAscensionAscendingNode", t.raan, Driver::FREE), of("TleMeanAnomaly", t.mean_anomaly, Driver::FREE),
        ];
        let drag = Driver::of("BSTAR", t.bstar, 1.0 / (1 << 20) as f64, Driver::FREE).with(t.bstar);
        Self { drivers, drag, template: t.clone(), frame: teme, date: t.epoch, mu: MU, search: Tle::SEARCH }
    }

    /// The elements of the values as they are now.
    pub fn tle(&self, utc: &Utc) -> Tle {
        let [n, e, i, perigee, node, anomaly] = self.drivers.each_ref().map(Driver::value);
        let t = &self.template;
        let latitude = normalize_angle(perigee + anomaly, PI) + self.date.since(t.epoch) * n;
        let turns = (latitude / TAU).floor() as i32;
        let [pa, raan, mean_anomaly] = [perigee, node, anomaly].map(|x| normalize_angle(x, PI));
        Tle { epoch: self.date, epoch_utc: Scale::Utc(utc).to_date_time(self.date), mean_motion: n, e, i, pa, raan, mean_anomaly, bstar: self.drag.value(),
            element_number: t.element_number + 1, revolution: t.revolution.wrapping_add(turns), ..t.clone() }
    }

    /// Finds the mean elements of another orbit, given in some frame, for the references and the values.
    pub fn reset(&mut self, orbit: &Orbit, frame: Frame, date: Epoch, tree: &Tree, utc: &Utc) -> Result<(), Error> {
        let own = [orbit.position, orbit.velocity, orbit.acceleration().ok_or(Error::NoOrbit)?];
        let [p, v, _] = if frame == self.frame { own } else { tree.transform::<FullTransform>(frame, self.frame, date).apply(own) };
        let (mut k, [p, v]) = Tle::mean_of(&self.template, date, p, v, utc, self.search).map_err(|_| Error::NoOrbit)?;
        // Orekit turns what is in TEME already once more, by nothing
        if frame != self.frame {
            k = Keplerian::from_state(p, v, MU, Anomaly::Eccentric).ok_or(Error::NoOrbit)?;
        }
        let values = [(MU / k.a.abs()).sqrt() / k.a.abs(), k.e, k.i, k.perigee, k.node, k.angle(Anomaly::Mean)];
        for (d, x) in self.drivers.iter_mut().zip(values) {
            d.reference = x;
            d.set(x);
        }
        (self.date, self.mu) = (date, orbit.mu);
        Ok(())
    }

    /// What `clone` gives in Orekit: the references are the values as they are now, and the drag term is not selected. A scale must not be too small then.
    pub fn renewed(&self) -> Result<Self, Error> {
        check_scale(self.drag.scale)?;
        let [least, most] = self.drag.limits();
        let drag = Driver::of(&self.drag.name, self.drag.value(), self.drag.scale, [least, most]).with(self.drag.value());
        Ok(Self { drivers: renewed(&self.drivers)?, drag, ..self.clone() })
    }
}
