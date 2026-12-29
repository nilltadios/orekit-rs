//! Parameters: numbers with a name, a scale and limits that forces, measurements and orbit determination can share.
//!
//! A [`Driver`] is a plain value, and so is a [`Sequence`], which has another one for each span of time. What Orekit does with observers, which give all parameters of the same name the same value, is
//! done here by [`Drivers`], which owns the parameters: whoever changes one of them there changes all that belong together.
mod joined;
mod models;
mod sequence;
mod shared;
pub use joined::{Drivers, List};
pub use models::{Models, Shared};
pub(crate) use shared::{Names, Owner};
pub use sequence::{Sequence, SequenceBuilder};

use crate::math::fast::{max, min};
use crate::lof::Number as _;
use crate::math::scalar::Scalar;
use crate::time::{Epoch, FieldEpoch};

/// Why something cannot be done; then nothing was changed.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Error {
    /// A scale is zero, or as small as numbers that are not normal.
    SmallScale,
    /// The least value would be above the largest one of this parameter or of another one with its name.
    LeastAboveMost,
    /// The largest value would be below the least one of this parameter or of another one with its name.
    MostBelowLeast,
    /// A sequence without values.
    NoValue,
    /// A sequence whose values hold at no date.
    NeverValid,
    /// No value between these dates of a sequence.
    Gap(Epoch, Epoch),
    /// A value of a sequence that ends before it starts.
    Reversed,
    /// The date is before the first or after the last value of a sequence, which has values between these dates.
    Outside(Epoch, Epoch),
    /// No parameter has this name, or several ones do where one was looked for.
    NoSuchName,
}

/// Dates, which say what kind of numbers the values of parameters are: plain ones for [`Epoch`], and those with derivatives for [`FieldEpoch`].
pub trait Dates: Clone + PartialEq + std::fmt::Debug {
    type Number: Scalar;
    /// The nearest number within the limits.
    fn within(value: Self::Number, limits: [f64; 2]) -> Self::Number;
}

impl Dates for Epoch {
    type Number = f64;
    fn within(value: f64, [least, most]: [f64; 2]) -> f64 { max(min(value, most), least) }
}

impl<T: Scalar> Dates for FieldEpoch<T> {
    type Number = T;
    /// A value at a limit is that limit, which has no derivatives, and no sign if it is zero.
    fn within(value: T, [least, most]: [f64; 2]) -> T {
        let below = if value.value() < most || value.value().is_nan() { value } else { T::ZERO + most };
        if below.value() > least || below.value().is_nan() { below } else { T::ZERO + least }
    }
}

/// A parameter, as Orekit's `ParameterDriver`, or `FieldParameterDriver` with [`FieldEpoch`]: here only its own numbers, without others of the same name.
#[derive(Clone, Debug, PartialEq)]
pub struct Driver<D: Dates = Epoch> {
    pub name: String,
    /// The normalized value is counted from here. It may be outside the limits.
    pub reference: D::Number,
    /// The change of the value for a change of the normalized value by 1.
    pub scale: f64,
    limits: [f64; 2],
    value: D::Number,
    /// Whether it is to be found, or differentiated for.
    pub selected: bool,
    /// From when to when it is used.
    pub validity: [Epoch; 2],
    pub reference_date: Option<D>,
}

/// A parameter with derivatives.
pub type FieldDriver<T> = Driver<FieldEpoch<T>>;

impl Driver {
    /// Any number.
    pub const FREE: [f64; 2] = [f64::NEG_INFINITY, f64::INFINITY];
    /// Any number that is not negative.
    pub const POSITIVE: [f64; 2] = [0.0, f64::INFINITY];
    pub const ALWAYS: [Epoch; 2] = [Epoch::PAST_INFINITY, Epoch::FUTURE_INFINITY];

    /// A parameter that is not selected, for all dates, whose value is the reference. As in Orekit, nothing asks whether that is within the limits.
    pub fn new(name: &str, reference: f64, scale: f64, limits: [f64; 2]) -> Result<Self, Error> { Self::made(name, reference, scale, limits) }

    /// The same for a scale that is known to be good.
    pub(crate) fn of(name: &str, reference: f64, scale: f64, limits: [f64; 2]) -> Self { Self::with_all(name, reference, scale, limits) }

    /// The same with another reference.
    pub(crate) fn referring(self, reference: f64) -> Self { Self { reference, ..self } }

    /// The same with another value than the reference.
    pub fn with(mut self, value: f64) -> Self { self.set(value); self }

}

impl<D: Dates> Driver<D> {
    /// The same as [`Driver::new`] for any kind of numbers.
    pub fn made(name: &str, reference: D::Number, scale: f64, limits: [f64; 2]) -> Result<Self, Error> {
        check_scale(scale)?;
        Ok(Self::with_all(name, reference, scale, limits))
    }
    fn with_all(name: &str, reference: D::Number, scale: f64, limits: [f64; 2]) -> Self {
        Self { name: name.into(), reference, scale, limits, value: reference, selected: false, validity: Driver::ALWAYS, reference_date: None }
    }

    pub fn value(&self) -> D::Number { self.value }
    /// The least and the largest value.
    pub fn limits(&self) -> [f64; 2] { self.limits }

    /// Gives it another value, or the nearest one within the limits.
    pub fn set(&mut self, value: D::Number) { self.value = D::within(value, self.limits); }

    pub fn normalized(&self) -> D::Number { (self.value - self.reference) / self.scale }
    /// The value for a normalized one, which may be outside the limits.
    pub fn physical(&self, normalized: D::Number) -> D::Number { self.reference + normalized * self.scale }
    pub fn set_normalized(&mut self, normalized: D::Number) { self.set(self.physical(normalized)); }

    /// Another least value; the value moves there if it was below.
    pub fn set_least(&mut self, least: f64) -> Result<(), Error> { self.limit(Side::Least, least) }
    /// Another largest value; the value moves there if it was above.
    pub fn set_most(&mut self, most: f64) -> Result<(), Error> { self.limit(Side::Most, most) }

    fn limit(&mut self, side: Side, limit: f64) -> Result<(), Error> {
        side.check(self, limit)?;
        self.limits[side as usize] = limit;
        if side.excludes(self) { self.set(limit.into()); }
        Ok(())
    }
}

pub(crate) fn check_scale(scale: f64) -> Result<(), Error> { if scale.abs() <= f64::MIN_POSITIVE { Err(Error::SmallScale) } else { Ok(()) } }

/// One of the two limits.
#[derive(Clone, Copy)]
enum Side { Least, Most }

impl Side {
    /// Whether a parameter can get this limit.
    fn check<D: Dates>(self, driver: &Driver<D>, limit: f64) -> Result<(), Error> {
        match self {
            Side::Least if limit > driver.limits[1] => Err(Error::LeastAboveMost),
            Side::Most if limit < driver.limits[0] => Err(Error::MostBelowLeast),
            _ => Ok(()),
        }
    }
    /// Whether the value is beyond this limit. It never is if either is not a number.
    fn excludes<D: Dates>(self, driver: &Driver<D>) -> bool {
        match self { Side::Least => driver.value.value() < driver.limits[0], Side::Most => driver.value.value() > driver.limits[1] }
    }
}

/// A date as a parameter, as Orekit's `DateDriver`: the value is counted in seconds from a fixed date.
#[derive(Clone, Debug, PartialEq)]
pub struct DateDriver {
    pub driver: Driver,
    pub base: Epoch,
    /// Whether something starts at this date; otherwise it ends there.
    pub start: bool,
}

impl DateDriver {
    pub fn new(base: Epoch, name: &str, start: bool) -> Self { Self { driver: Driver::of(name, 0.0, 1.0, Driver::FREE), base, start } }
    pub fn date(&self) -> Epoch { self.base.shifted(self.driver.value) }
}

/// Which parameter has this name.
pub fn named<D: Dates>(drivers: &[Driver<D>], name: &str) -> Result<usize, Error> { drivers.iter().position(|d| d.name == name).ok_or(Error::NoSuchName) }

/// Which parameter has a name with this part. There must be no other one.
pub fn with_part<D: Dates>(drivers: &[Driver<D>], part: &str) -> Result<usize, Error> {
    let mut found = drivers.iter().enumerate().filter(|(_, d)| d.name.contains(part)).map(|(k, _)| k);
    match (found.next(), found.next()) { (Some(k), None) => Ok(k), _ => Err(Error::NoSuchName) }
}

/// The order of names in Orekit, which compares units of UTF-16.
pub fn by_name(a: &str, b: &str) -> std::cmp::Ordering { a.encode_utf16().cmp(b.encode_utf16()) }

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn stays_within_its_limits() {
        let mut d = Driver::new("drag coefficient", 2.0, 0.5, [1.0, 3.0]).unwrap();
        d.set_normalized(-1.0);
        assert_eq!((d.value(), d.normalized()), (1.5, -1.0));
        d.set_normalized(-3.0);
        assert_eq!((d.value(), d.normalized()), (1.0, -2.0));
        d.set(9.0);
        assert_eq!(d.value(), 3.0);
        assert_eq!(d.set_most(0.5), Err(Error::MostBelowLeast));
        assert_eq!((d.limits(), d.value()), ([1.0, 3.0], 3.0));
        d.set_most(2.5).unwrap();
        assert_eq!((d.value(), d.reference), (2.5, 2.0));
        d.set(f64::NAN);
        assert!(d.value().is_nan());
        assert_eq!(Driver::new("x", 0.0, -f64::MIN_POSITIVE, Driver::FREE), Err(Error::SmallScale));
        assert!(Driver::new("x", 0.0, f64::NAN, Driver::FREE).is_ok());
    }

    #[test]
    fn dates() {
        let mut start = DateDriver::new(Epoch::J2000, "MAN_START", true);
        start.driver.set(12.5);
        assert_eq!(start.date(), Epoch::J2000.shifted(12.5));
    }

    #[test]
    fn names() {
        let of = |name: &str| Driver::new(name, 0.0, 1.0, Driver::FREE).unwrap();
        let all = [of("span-drag coefficient-0"), of("span-drag coefficient-1"), of("global drag factor")];
        assert_eq!((named(&all, "global drag factor"), named(&all, "factor")), (Ok(2), Err(Error::NoSuchName)));
        assert_eq!((with_part(&all, "factor"), with_part(&all, "coefficient")), (Ok(2), Err(Error::NoSuchName)));
        // units of UTF-16 are not in the order of characters
        assert_eq!(by_name("\u{FF5E}", "\u{1D6FC}"), std::cmp::Ordering::Greater);
    }
}
