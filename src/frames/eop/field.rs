//! Earth orientation at dates with derivatives. As in Orekit, coordinates of the pole come from four days without their rates, where those at plain dates come from two
//! days with them, and UT1 is one second off during a leap second.
use super::Eop;
use crate::math::hermite::{FieldHermite, Hermite};
use crate::math::scalar::Scalar;
use crate::time::{Epoch, FieldEpoch, JULIAN_DAY};
use std::array::from_fn;

impl Eop {
    /// UT1-UTC (s).
    pub fn ut1_utc<T: Scalar>(&self, date: &FieldEpoch<T>) -> T {
        let dut1 = self.covers_field(date.date).then(|| {
            let near = self.neighbors::<4>(date.date);
            let mut before_leap = true;
            let mut h = FieldHermite::<T, 1>::with_capacity(4);
            for e in near {
                let mut dut = e.ut1_utc;
                if dut - near[0].ut1_utc > 0.9 {
                    dut -= 1.0;
                    if e.date <= date.date { before_leap = false; }
                }
                h.add(-date.since_epoch(e.date), &[[T::from(dut)]]);
            }
            let [dut1] = h.value(T::ZERO);
            if before_leap { dut1 } else { dut1 + 1.0 }
        });
        self.with_tide(dut1, || self.tide(2, date))
    }

    /// How much longer than 86400 s the day is (s).
    pub fn length_of_day<T: Scalar>(&self, date: &FieldEpoch<T>) -> T {
        let lod = self.between(date, |e| [e.lod]).map(|[lod]| lod);
        self.with_tide(lod, || self.tide_rate(2, date) * -JULIAN_DAY)
    }

    /// Coordinates of the pole (rad).
    pub fn pole<T: Scalar>(&self, date: &FieldEpoch<T>) -> [T; 2] {
        let pole = self.between(date, |e| [e.x, e.y]);
        from_fn(|k| self.with_tide(pole.map(|p| p[k]), || self.tide(k, date)))
    }

    /// Corrections of the nutation in longitude and obliquity (rad).
    pub fn equinox_corrections<T: Scalar>(&self, date: &FieldEpoch<T>) -> [T; 2] { self.between(date, |e| [e.dd_psi, e.dd_epsilon]).unwrap_or([T::ZERO; 2]) }

    /// Offsets of the celestial pole for the transformation without an equinox (rad).
    pub fn celestial_pole_offsets<T: Scalar>(&self, date: &FieldEpoch<T>) -> [T; 2] { self.between(date, |e| [e.dx, e.dy]).unwrap_or([T::ZERO; 2]) }

    /// Whether there are days around the date, which there are none for what is not a date.
    fn covers_field(&self, date: Epoch) -> bool { !date.0.is_nan() && self.covers(date) }

    /// A value with the effect of the tides, which is all there is outside of the data.
    fn with_tide<T: Scalar>(&self, value: Option<T>, tide: impl FnOnce() -> T) -> T {
        match value {
            Some(v) if self.tides => v + tide(),
            Some(v) => v,
            None if self.tides => tide(),
            None => T::ZERO,
        }
    }

    /// Values from four days, none outside of the data.
    fn between<T: Scalar, const K: usize>(&self, date: &FieldEpoch<T>, values: impl Fn(&super::EopEntry) -> [f64; K]) -> Option<[T; K]> {
        if !self.covers_field(date.date) { return None; }
        // the differences between the days have no derivatives, only the date where they are used
        let mut h = Hermite::<4, K>::new();
        for e in self.neighbors::<4>(date.date) { h.add(-date.date.since(e.date), &[values(e)]); }
        Some(h.value_at(date.shift))
    }

    /// Effect of the ocean tides on number `k` of the coordinates x and y of the pole and UT1.
    fn tide<T: Scalar>(&self, k: usize, date: &FieldEpoch<T>) -> T {
        let [angles, _] = self.tidal_arguments(date);
        self.tidal_sum(k, |m, s, c| {
            let (sin, cos) = weigh(&angles, m).sin_cos();
            sin * s + cos * c
        })
    }

    /// The derivative of the same by time.
    fn tide_rate<T: Scalar>(&self, k: usize, date: &FieldEpoch<T>) -> T {
        let [angles, rates] = self.tidal_arguments(date);
        self.tidal_sum(k, |m, s, c| {
            let ((sin, cos), rate) = (weigh(&angles, m).sin_cos(), weigh(&rates, m));
            (T::ZERO - rate * c) * sin + (rate * s + 0.0) * cos
        })
    }

    /// Orekit takes TT in place of UT1 here.
    fn tidal_arguments<T: Scalar>(&self, date: &FieldEpoch<T>) -> [[T; 6]; 2] { self.conventions.arguments_at(date, 32.184) }

    fn tidal_sum<T: Scalar>(&self, k: usize, term: impl Fn([f64; 6], f64, f64) -> T) -> T {
        let series = self.conventions.ocean_tides();
        series.sums[k].terms.iter().fold(T::ZERO, |sum, &(j, s, c)| {
            let (group, lane) = (&series.multipliers[j as usize / 8], j as usize % 8);
            sum + term(from_fn(|a| f64::from(group[a][lane])), s, c)
        })
    }
}

fn weigh<T: Scalar>(x: &[T; 6], m: [f64; 6]) -> T { (1..6).fold(x[0] * m[0], |sum, i| if m[i] == 0.0 { sum } else { sum + x[i] * m[i] }) }
