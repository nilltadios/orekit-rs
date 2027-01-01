//! Realizations of the International Terrestrial Reference Frame and the transformations between them.
use super::tables::HELMERT;
use super::{Chain, FullTransform, Spin, StaticTransform, Transform};
use crate::ccsds::Motion;
use crate::errors::{Error, Orekit, Part};
use crate::gnss::Lines;
use crate::math::{Convention, Rotation, Vector3};
use crate::time::{Date, Epoch, TimeOffset};

/// Realization of the ITRF, by year of publication.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ItrfVersion { I1988, I1989, I1990, I1991, I1992, I1993, I1994, I1996, I1997, I2000, I2005, I2008, I2014, I2020 }

impl ItrfVersion {
    const ALL: [(i32, Self); 14] = [(1988, Self::I1988), (1989, Self::I1989), (1990, Self::I1990), (1991, Self::I1991), (1992, Self::I1992),
        (1993, Self::I1993), (1994, Self::I1994), (1996, Self::I1996), (1997, Self::I1997), (2000, Self::I2000), (2005, Self::I2005),
        (2008, Self::I2008), (2014, Self::I2014), (2020, Self::I2020)];

    /// From a year with two or four digits.
    pub fn from_year(year: i32) -> Result<Self, Error> {
        let full = if year >= 100 { year } else if year > 87 { year + 1900 } else { year + 2000 };
        Self::ALL.iter().find(|v| v.0 == full).map(|v| v.1).ok_or_else(|| Error::new(Orekit::NoSuchItrfFrame, [year.into()]))
    }

    /// From a name such as `ITRF-2014` or `itrf14`.
    pub fn from_name(name: &str) -> Result<Self, Error> { Self::year_in(name).and_then(|year| Self::from_year(year).ok()).ok_or_else(|| Error::new(Orekit::NoSuchItrfFrame, [name.into()])) }

    fn year_in(name: &str) -> Option<i32> {
        let year = name.get(..4).filter(|p| p.eq_ignore_ascii_case("itrf")).and(name.get(4..))?;
        let digits = year.strip_prefix(['-', '_', ' ']).unwrap_or(year);
        Some(digits).filter(|d| (2..5).contains(&d.len()) && d.bytes().all(|c| c.is_ascii_digit()))?.parse().ok()
    }

    pub fn year(self) -> i32 { Self::ALL[self as usize].0 }

    /// Change of coordinates from this realization to another.
    pub fn to(self, other: Self, date: Epoch) -> Transform { self.through(other, |h| h.at(date)) }

    /// The same with as much detail as `at` gives.
    pub(super) fn through<T: Chain>(self, other: Self, at: impl Fn(&Helmert) -> T) -> T {
        if self == other { return T::IDENTITY; }
        let direct = |a, b| HELMERT.iter().find_map(|(from, to, h)| {
            if (*from, *to) == (a, b) { Some(at(h)) } else if (*from, *to) == (b, a) { Some(at(h).inverse()) } else { None }
        });
        // every realization is linked to the latest one
        direct(self, other).unwrap_or_else(|| {
            let (first, second) = (direct(self, Self::I2020), direct(Self::I2020, other));
            first.unwrap_or(T::IDENTITY).then(&second.unwrap_or(T::IDENTITY))
        })
    }
}

/// Seven-parameter transformation without its scale, drifting linearly with time.
pub struct Helmert { pub(super) epoch: Epoch, pub(super) translation: Vector3, pub(super) velocity: Vector3, pub(super) angles: Vector3, pub(super) rate: Vector3 }

impl Helmert {
    /// Values at the reference epoch, in metres and radians per second.
    pub const fn new(seconds: i64, attos: i64, [translation, velocity, angles, rate]: [Vector3; 4]) -> Self {
        Self { epoch: Epoch(TimeOffset { seconds, attos }), translation, velocity, angles, rate }
    }

    pub fn at(&self, date: Epoch) -> Transform {
        let StaticTransform { translation, rotation } = self.still(date);
        // put together as in Orekit, which decides the signs of zeros
        Transform { translation, velocity: self.velocity, spin: Spin::IDENTITY }.then(&Spin { rotation, rate: self.rate }.into())
    }

    /// The same with accelerations, which are zero.
    pub(super) fn full(&self, date: Epoch) -> FullTransform {
        let StaticTransform { translation, rotation } = self.still(date);
        FullTransform { translation, velocity: self.velocity, ..FullTransform::IDENTITY }.then(&FullTransform { turn: Motion::uniform(rotation, self.rate), ..FullTransform::IDENTITY })
    }

    /// The same for positions only.
    pub(super) fn still(&self, date: Epoch) -> StaticTransform {
        let dt = date.since(self.epoch);
        let turn = Vector3::combine([1.0, dt], [self.angles, self.rate]);
        let angle = turn.norm();
        let rotation = if angle < f64::MIN_POSITIVE { Rotation::IDENTITY } else { Rotation::from_axis_angle(turn, angle, Convention::VectorOperator) };
        // the zero acceleration only decides how the sum is rounded
        StaticTransform { translation: Vector3::combine([1.0, dt, 0.5 * dt * dt], [self.translation, self.velocity, Vector3::ZERO]), rotation }
    }
}

/// Which realization the Earth orientation files refer to: Orekit's `itrf-versions.conf`.
#[derive(Clone, Debug, Default)]
pub struct ItrfVersions(Vec<Validity>);

/// File name prefix, and first and last (excluded) modified Julian day.
#[derive(Clone, Debug)]
struct Validity { prefix: String, days: std::ops::Range<i32>, version: ItrfVersion }

impl ItrfVersions {
    pub fn parse(text: &str) -> Result<Self, Error> {
        let mut all = Self::default();
        all.add(text)?;
        Ok(all)
    }

    pub(crate) fn is_empty(&self) -> bool { self.0.is_empty() }

    /// Adds the lines of a file, after an error only those before it.
    pub(crate) fn add(&mut self, text: &str) -> Result<(), Error> {
        let day = |s: &str, open: i32| -> Option<i32> {
            if s.bytes().all(|c| c == b'-') { return Some(open); }
            let parts: Vec<&str> = s.split('-').collect();
            let [year, month, day] = parts[..] else { return None };
            if [year, month, day].map(str::len) != [4, 2, 2] || parts.iter().any(|p| !p.bytes().all(|c| c.is_ascii_digit())) { return None; }
            Some(Date::new(year.parse().ok()?, month.parse().ok()?, day.parse().ok()?).ok()?.mjd())
        };
        // prefix, days and name of the version
        let line = |l: &str| -> Option<(String, std::ops::Range<i32>, String)> {
            // the version may have a blank in it
            let mut rest = l;
            let [prefix, from, to] = std::array::from_fn(|_| { let (word, after) = rest.split_once(char::is_whitespace).unwrap_or((rest, "")); rest = after.trim_start(); word });
            if to.is_empty() { return None; }
            ItrfVersion::year_in(rest)?;
            Some((prefix.into(), day(from, i32::MIN)?..day(to, i32::MAX)?, rest.into()))
        };
        for (n, l) in (1usize..).zip(Lines(text)) {
            let l = l.trim();
            if l.is_empty() || l.starts_with('#') { continue; }
            let (prefix, days, name) = line(l).ok_or_else(|| Error::new(Orekit::UnableToParseLineInFile, [n.into(), Part::File, l.into()]))?;
            let version = ItrfVersion::from_name(&name)?;
            if prefix.contains(['/', '\\']) { return Err(Error::new(Orekit::ItrfVersionsPrefixOnly, [prefix.into()])); }
            self.0.push(Validity { prefix, days, version });
        }
        Ok(())
    }

    /// A lookup for the days of one file. An answer is kept as long as it is valid, as in Orekit; ITRF 2014 is the default.
    pub fn of_file<'a>(&'a self, name: &'a str) -> impl FnMut(i32) -> ItrfVersion + 'a {
        let name = name.rsplit(['/', '\\']).next().unwrap_or(name);
        let mut current: Option<(std::ops::Range<i32>, ItrfVersion)> = None;
        move |mjd| {
            if let Some((_, v)) = current.as_ref().filter(|c| c.0.contains(&mjd)) { return *v; }
            let found = self.0.iter().find(|v| name.starts_with(&v.prefix) && v.days.contains(&mjd));
            current.insert(found.map_or((i32::MIN..i32::MAX, ItrfVersion::I2014), |v| (v.days.clone(), v.version))).1
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn versions_depend_on_file_and_day() {
        let text = "# comment\nfinals. ---------- 2011-02-01 ITRF-2005\nfinals. 2011-02-01 ---------- itrf08\n";
        let versions = ItrfVersions::parse(text).unwrap();
        let mut of_file = versions.of_file("some/folder/finals.all");
        assert_eq!([40000, 55592, 55593, 60000].map(&mut of_file), [ItrfVersion::I2005, ItrfVersion::I2005, ItrfVersion::I2008, ItrfVersion::I2008]);
        assert_eq!(versions.of_file("eopc04.20")(55000), ItrfVersion::I2014);
        assert!(ItrfVersions::parse("finals. 2011-02-01 ITRF-2005").is_err());
    }
}
