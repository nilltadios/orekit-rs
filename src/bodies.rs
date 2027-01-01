//! Positions of the Sun, the Moon and the planets from JPL binary ephemerides (DE4xx files), and frames that turn with them.
pub(crate) mod field;
pub mod formula;
pub(crate) mod files;
mod frames;
mod pairs;
pub mod moon;
pub mod poles;
pub mod sun;
pub use field::{FieldMoment, FieldStep};
pub use formula::{Formula, Turning, Turns};
pub use files::Constants;
pub use frames::{BodyAxes, BodyFrame, Center, Detail, LagrangeFrame};
pub(crate) use frames::hourly;
pub use poles::Pole;

use crate::errors::{Error, Orekit, Part};
use crate::frames::dual::Dual;
use crate::math::gradient::{Gradient, Real, Triple};
use crate::lof::Number;
use crate::math::Vector3;
use crate::time::{beyond, Date, DateTime, Epoch, Scale, TimeOffset, JULIAN_DAY};

/// Bodies in file order, except that `EarthMoon` stands for the Earth-Moon barycenter.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Body { Mercury, Venus, EarthMoon, Mars, Jupiter, Saturn, Uranus, Neptune, Pluto, Moon, Sun }

impl Body {
    pub const ALL: [Self; 11] = [Self::Mercury, Self::Venus, Self::EarthMoon, Self::Mars, Self::Jupiter, Self::Saturn,
        Self::Uranus, Self::Neptune, Self::Pluto, Self::Moon, Self::Sun];
}

/// Chebyshev pieces of one body, one after the other in time.
#[derive(Clone, Debug, Default)]
struct Track {
    /// Length of each piece in seconds of TDB.
    duration: f64,
    /// Number of coefficients per coordinate.
    terms: usize,
    /// Start of each piece as an instant, and its TDB reading.
    starts: Vec<(Epoch, TimeOffset)>,
    /// For each piece, `terms` coefficients of x, then y, then z (m).
    coefficients: Vec<f64>,
    /// Whether the readings are in TCB, as in some INPOP files.
    tcb: bool,
    /// How many pieces each record of the file has.
    per_record: usize,
}

const NOWHERE: Vector3 = Vector3::new(f64::NAN, f64::NAN, f64::NAN);

impl Track {
    /// Where a date is in its piece, from -1 to 1, and the coefficients of x, y and z there; `None` outside the span that was read.
    #[inline(always)]
    fn piece(&self, at: Moment) -> Option<(f64, [&[f64]; 3])> {
        self.offset(at).map(|(x, c)| (x / self.duration, c))
    }

    #[inline(always)]
    fn reading(&self, at: Moment) -> TimeOffset { if self.tcb { files::tcb(at.date) } else { at.tdb } }

    fn offset(&self, at: Moment) -> Option<(f64, [&[f64]; 3])> {
        let i = self.starts.partition_point(|s| s.0 <= at.date);
        if i == 0 { return None; }
        let since = (self.reading(at) - self.starts[i - 1].1).to_f64();
        if since > self.duration + 0.001 { return None; }
        let n = self.terms;
        let (x, rest) = self.coefficients[3 * n * (i - 1)..3 * n * i].split_at(n);
        let (y, z) = rest.split_at(n);
        Some((2.0 * since - self.duration, [x, y, z]))
    }

    /// The first `N` of value, rate and acceleration, NaN outside the span that was read.
    fn at<const N: usize>(&self, at: Moment) -> [Vector3; N] {
        let Some((t, [x, y, z])) = self.piece(at) else { return [NOWHERE; N] };
        let mut sums = [[0.0; 3]; N];
        sums[0] = [x[0], y[0], z[0]];
        // the polynomials of the last two degrees and their derivatives
        let (mut old, mut now) = ([0.0; N], [0.0; N]);
        (old[0], now[0]) = (1.0, t);
        if N > 1 { now[1] = 1.0; }
        for ((x, y), z) in x.iter().zip(y).zip(z).skip(1) {
            for (sum, p) in sums.iter_mut().zip(now) { for (s, c) in sum.iter_mut().zip([x, y, z]) { *s += c * p; } }
            let older = old;
            old = now;
            now[0] = 2.0 * t * old[0] - older[0];
            for k in 1..N { now[k] = 2.0 * t * old[k] + (2 * k) as f64 * old[k - 1] - older[k]; }
        }
        let scale = 2.0 / self.duration;
        let mut unit = 1.0;
        sums.map(|[x, y, z]| { let v = Vector3::new(x * unit, y * unit, z * unit); unit *= scale; v })
    }
}

#[derive(Clone, Debug)]
#[cfg_attr(test, derive(Default))]
pub struct Ephemeris {
    tracks: [Track; 11],
    /// From files whose records have another length or number of terms, for dates that the ones above do not have.
    others: Vec<(Body, Track)>,
    earth_moon_ratio: f64, gm: [f64; 11], poles: Vec<(Center, Pole)>, formulas: Vec<(Center, Turns)>,
}

/// Libration of the Moon from an ephemeris file: the angles phi, theta and psi (rad), as Orekit's `JPLLibration` gives them.
#[derive(Clone, Debug)]
pub struct Libration(Track);

impl Libration {
    /// Reads the records between two dates; `None` reads everything.
    pub fn parse(bytes: &[u8], span: Option<(Epoch, Epoch)>) -> Result<Self, Error> {
        File::new(bytes)?.track(12, "the libration", 1.0, span).map(Self)
    }

    /// The angles at a date, NaN outside the span that was read.
    pub fn at(&self, at: Moment) -> [f64; 3] { let [Vector3 { x, y, z }] = self.0.at(at); [x, y, z] }
}

/// A date with its TDB reading, which is worth sharing between bodies.
#[derive(Clone, Copy, Debug)]
pub struct Moment { date: Epoch, tdb: TimeOffset }

impl Moment {
    pub fn new(date: Epoch) -> Self { Self { date, tdb: date.0 + Scale::Tdb.offset_from_tai(date) } }
}

struct Record<'a> { bytes: &'a [u8], big: bool }

impl Record<'_> {
    fn int(&self, at: usize) -> i64 {
        let b: [u8; 4] = self.bytes[at..at + 4].try_into().unwrap();
        (if self.big { i32::from_be_bytes(b) } else { i32::from_le_bytes(b) }) as i64
    }
    fn double(&self, at: usize) -> f64 {
        let b: [u8; 8] = self.bytes[at..at + 8].try_into().unwrap();
        if self.big { f64::from_be_bytes(b) } else { f64::from_le_bytes(b) }
    }
    /// Reads a Julian date in TDB.
    fn date(&self, at: usize) -> DateTime {
        let t = self.double(at);
        let mut day = t.floor() as i32;
        let mut seconds = (t + 0.5 - day as f64) * JULIAN_DAY;
        if seconds >= JULIAN_DAY { day += 1; seconds -= JULIAN_DAY; }
        reading(day - 2_451_545, TimeOffset::from_f64(seconds))
    }
}

/// Calendar reading `offset` after midnight of a day counted from 2000-01-01.
fn reading(day: i32, offset: TimeOffset) -> DateTime {
    let in_day = TimeOffset { seconds: offset.seconds.rem_euclid(86400), attos: offset.attos };
    let date = Date::from_j2000_day(day + offset.seconds.div_euclid(86400) as i32);
    let minutes = (in_day.seconds / 60) as i32;
    DateTime { date, hour: minutes / 60, minute: minutes % 60, second: TimeOffset { seconds: in_day.seconds % 60, attos: in_day.attos } }
}

/// When a piece of a record begins. Orekit counts from the reading of the record's date once this date is rounded, which may differ by an attosecond from the reading in the file.
fn piece_start(scale: Scale, from: Epoch, duration: TimeOffset, i: usize) -> Epoch {
    if i == 0 { return from; }
    let noon = TimeOffset { seconds: 43200, attos: 0 };
    scale.to_epoch(&reading(0, from.0 + scale.offset_from_tai(from) + noon + duration.mul(i as i64)))
}

/// The first date after another one.
fn just_after(date: Epoch) -> Epoch { Epoch(date.0 + TimeOffset { seconds: 0, attos: 1 }) }

/// An ephemeris file: its bytes, the size of its records and the place of its contents in them.
struct File<'a> { head: Record<'a>, size: usize, index: [[i64; 3]; 13] }

/// The error of a file that has something else in its header than ephemerides.
#[cold]
fn bad() -> Error { Error::new(Orekit::NotAJplEphemeridesBinaryFile, [Part::File]) }

/// The error of a file that ends within its header.
#[cold]
fn unreadable() -> Error { Error::new(Orekit::UnableToReadJplHeader, [Part::File]) }

/// For a body whose data are not where the header says. Orekit breaks off with an index that is too large.
#[cold]
fn outside(name: &str) -> Error { Error::unchecked(format!("the data for {name} lie outside its records")) }

impl<'a> File<'a> {
    fn new(bytes: &'a [u8]) -> Result<Self, Error> {
        if bytes.len() < 2860 { return Err(unreadable()); }
        // the ephemeris number tells the byte order
        let big = i32::from_be_bytes(bytes[2840..2844].try_into().unwrap()) as u32 <= 1 << 15;
        let head = Record { bytes, big };
        let index: [[i64; 3]; 13] = std::array::from_fn(|i| [0, 4, 8].map(|k| head.int(if i == 12 { 2844 } else { 2696 + 12 * i } + k)));
        let size = index.iter().enumerate().map(|(i, [_, n, m])| n * m * if i == 11 { 2 } else { 3 }).sum::<i64>();
        if !(1..1 << 20).contains(&size) || index.iter().flatten().any(|&v| v < 0) { return Err(bad()); }
        let size = (size as usize + 2) * 8;
        if bytes.len() < 3 * size { return Err(Error::damaged("there are no data")); }
        Ok(Self { head, size, index })
    }

    /// Value of a constant in the header.
    fn constant(&self, name: &str) -> Option<f64> {
        (0..400).find(|i| std::str::from_utf8(&self.head.bytes[252 + i * 6..258 + i * 6]).is_ok_and(|s| s.trim() == name)).map(|i| self.head.double(self.size + 8 * i))
    }

    /// The coefficients of three coordinates in `unit` between two dates.
    fn track(&self, id: usize, name: &str, unit: f64, span: Option<(Epoch, Epoch)>) -> Result<Track, Error> {
        let [first, terms, pieces] = self.index[id].map(|v| v as usize);
        let (mut track, mut at_end) = (Track::default(), false);
        let days = self.head.double(2668);
        for (r, record) in self.head.bytes[2 * self.size..].chunks_exact(self.size).enumerate() {
            let record = Record { bytes: record, big: self.head.big };
            let start = record.date(0);
            let (from, to) = (Scale::Tdb.to_epoch(&start), Scale::Tdb.to_epoch(&record.date(8)));
            at_end = !span.is_some_and(|(a, b)| to < a || from > b);
            if !at_end { continue; }
            if pieces == 0 { return Err(Error::refused(format!("a file without data for {name}"))); }
            if first < 3 || (first - 1) as u128 + 3 * terms as u128 * pieces as u128 > self.size as u128 / 8 {
                return Err(outside(name));
            }
            let duration = TimeOffset::from_f64(days).div(pieces as i64).mul(86400);
            (track.duration, track.terms, track.per_record) = (duration.to_f64(), terms, pieces);
            for i in 0..pieces {
                let start = piece_start(Scale::Tdb, from, duration, i);
                // files split in two repeat a record
                if track.starts.last().is_some_and(|s| s.0 >= start) {
                    if r > 0 { continue; }
                    return Err(Error::damaged("the records are not in order"));
                }
                track.starts.push((start, Moment::new(start).tdb));
                let at = first - 1 + 3 * i * terms;
                track.coefficients.extend((at..at + 3 * terms).map(|j| unit * record.double(8 * j)));
            }
        }
        if track.starts.is_empty() { return Err(Error::refused("dates that the file does not cover")); }
        // at exactly its start Orekit still takes the piece before the last one of a file, since it looks for two pieces from there on
        if at_end && let [.., _, last] = &mut track.starts[..] { last.0 = just_after(last.0); }
        Ok(track)
    }
}

impl Track {
    /// The start of the last piece as it is in the file, where the one that is kept may be later by an attosecond.
    fn last_start(&self) -> Epoch {
        let (start, reading) = self.starts[self.starts.len() - 1];
        Epoch(reading - if self.tcb { Scale::Tcb } else { Scale::Tdb }.offset_from_tai(start))
    }

    /// Where Orekit looks for a piece before the first one if it has those of the records that begin up to a date.
    fn before(&self, end: Epoch) -> Epoch {
        let records = self.starts.iter().step_by(self.per_record.max(1)).take_while(|s| s.0 <= end).count();
        let (n, first) = ((records * self.per_record.max(1)).min(self.starts.len()), self.starts[0].0);
        first.shifted(-if n < 2 { 1.0 } else { (if n == self.starts.len() { self.last_start() } else { self.starts[n - 1].0 }).since(first) / (n - 1) as f64 })
    }

    /// UnivariateDerivative1 divides by a constant by multiplying by its reciprocal.
    fn differentiated(&self, at: Moment) -> [Dual; 3] {
        let Some((x, coefficients)) = self.offset(at) else { return [Dual::constant(f64::NAN); 3] };
        let t = Dual { v: x, d: 2.0 } * (1.0 / self.duration);
        let (mut old, mut now) = (Dual::constant(1.0), t);
        let mut sums = coefficients.map(|c| Dual::constant(c[0]));
        for k in 1..self.terms {
            for (sum, c) in sums.iter_mut().zip(coefficients) { *sum = *sum + now * c[k]; }
            (old, now) = (now, (t + t) * now - old);
        }
        sums
    }

    /// Position with derivatives, for a date with the derivatives `shift` (s). See [`Self::at`].
    fn at_moving<const N: usize>(&self, at: Moment, shift: [f64; N]) -> Triple<Gradient<N>> {
        let Some((t, coefficients)) = self.piece(at) else { return NOWHERE.into() };
        let t = Gradient { v: t, d: shift.map(|d| d * 2.0 / self.duration) };
        let (twice, mut old, mut now) = (t + t, Gradient::ONE, t);
        let mut sums = coefficients.map(|c| <Gradient<N> as Real>::constant(c[0]));
        for k in 1..self.terms {
            for (sum, c) in sums.iter_mut().zip(coefficients) { *sum = *sum + now * c[k]; }
            (old, now) = (now, twice * now - old);
        }
        Triple(sums)
    }
}

impl Ephemeris {
    pub(crate) fn differentiated(&self, body: Body, at: Moment) -> [Dual; 3] {
        let raw = |b: Body| self.track(b, at).differentiated(at);
        let moon = raw(Body::Moon);
        if body == Body::Moon { return moon; }
        let center = moon.map(|x| x * (1.0 / (1.0 + self.earth_moon_ratio)));
        if body == Body::EarthMoon { return center; }
        let (origin, own) = (raw(Body::EarthMoon), raw(body));
        std::array::from_fn(|i| (center[i] - origin[i]) + own[i])
    }

    /// Position in GCRF with derivatives, for a date with the derivatives `shift` (s). Needs the same bodies as [`Self::motion`].
    pub(crate) fn position_moving<const N: usize>(&self, body: Body, at: Moment, shift: [f64; N]) -> Triple<Gradient<N>> {
        let raw = |body: Body| self.track(body, at).at_moving(at, shift);
        if body == Body::Moon { return raw(body); }
        let ratio = 1.0 / (1.0 + self.earth_moon_ratio);
        let barycenter = Triple(raw(Body::Moon).0.map(|c| c * ratio));
        if body == Body::EarthMoon { return barycenter; }
        (barycenter - raw(Body::EarthMoon)) + raw(body)
    }

    /// Reads the records between two dates; `None` reads everything. Memory use grows with the span, by about
    /// 16 kB per year at most for a planet and 29 kB for the Moon.
    pub fn parse(bytes: &[u8], bodies: &[Body], span: Option<(Epoch, Epoch)>) -> Result<Self, Error> {
        let file = File::new(bytes)?;
        let au = file.constant("AU").unwrap_or(file.head.double(2680)) * 1000.0;
        let earth_moon_ratio = file.constant("EMRAT").unwrap_or(file.head.double(2688));
        if !(1.4e11..1.6e11).contains(&au) || !(80.0..82.0).contains(&earth_moon_ratio) { return Err(bad()); }
        let gm_of = |name: &str| file.constant(name).map_or(f64::NAN, |g| g * au * au * au / (JULIAN_DAY * JULIAN_DAY));
        let mut gm = ["GM1", "GM2", "GMB", "GM4", "GM5", "GM6", "GM7", "GM8", "GM9", "", "GMS"].map(gm_of);
        gm[Body::Moon as usize] = gm[Body::EarthMoon as usize] / (1.0 + earth_moon_ratio);
        let mut tracks: [Track; 11] = Default::default();
        for &body in bodies { tracks[body as usize] = file.track(body as usize, &format!("{body:?}"), 1000.0, span)?; }
        Ok(Self { tracks, others: Vec::new(), earth_moon_ratio, gm, poles: Vec::new(), formulas: Vec::new() })
    }

    /// Turns a body by a pole of the user instead of that of the IAU, as with an `IAUPole` given to Orekit.
    pub fn set_pole(&mut self, center: Center, pole: Pole) {
        self.formulas.retain(|(c, _)| *c != center);
        self.poles.retain(|(c, _)| *c != center);
        self.poles.push((center, pole));
    }

    /// The pole that the user gave for a body.
    pub(crate) fn pole_of(&self, center: Center) -> Option<&Pole> { self.poles.iter().find(|(c, _)| *c == center).map(|(_, p)| p) }

    /// Gravitational coefficient (m^3/s^2).
    pub fn gm(&self, body: Body) -> f64 { self.gm[body as usize] }

    /// The track of a body for a date.
    #[inline(always)]
    fn track(&self, body: Body, at: Moment) -> &Track {
        let track = &self.tracks[body as usize];
        if self.others.is_empty() { track } else { self.other(track, body, at) }
    }

    #[cold]
    fn other<'a>(&'a self, track: &'a Track, body: Body, at: Moment) -> &'a Track {
        let mut all = std::iter::once(track).chain(self.others.iter().filter(|o| o.0 == body).map(|o| &o.1));
        all.find(|t| t.offset(at).is_some()).unwrap_or(track)
    }

    /// Orekit's error for the place of a body, seen from the Earth, at a date that the ephemeris does not have: where that is a number with a plain date, this is an error.
    pub fn check(&self, body: Body, date: Epoch) -> Result<(), Error> {
        let needed = match body { Body::Moon => &[Body::Moon][..], Body::EarthMoon => &[Body::Moon, Body::EarthMoon], _ => &[body, Body::Moon, Body::EarthMoon] };
        needed.iter().find_map(|&b| self.fault(b, Moment::new(date))).map_or(Ok(()), Err)
    }

    /// Why there is nothing of a body at a date, if there is not. Orekit reads what it finds up to fifty days around a date and then goes on from there: so it finds the end of the files, or nothing at all
    /// farther away. Before the start it looks for a piece more, as long as those that it has are on average, and names the date of that. These are its words where it was asked for another date before, but
    /// not for one close by, from which it goes on otherwise.
    #[cold]
    pub(crate) fn fault(&self, body: Body, at: Moment) -> Option<Error> {
        const NEAR: f64 = 50.0 * 86400.0;
        let tracks = || std::iter::once(&self.tracks[body as usize]).chain(self.others.iter().filter(|o| o.0 == body).map(|o| &o.1)).filter(|t| !t.starts.is_empty());
        if tracks().any(|t| t.offset(at).is_some()) { return None; }
        let Some(first) = tracks().map(|t| t.starts[0].0).reduce(|a, b| if b < a { b } else { a }) else { return Some(Error::refused("a body that was not read from the ephemeris")) };
        let (last, end) = tracks().map(|t| { let start = t.last_start(); (start, start.shifted(t.duration)) }).reduce(|a, b| if b.0 > a.0 { b } else { a })?;
        let date = at.date;
        // also a date that is none
        Some(if !(first.since(date) <= NEAR && date.since(end) <= NEAR) { Error::new(Orekit::NoDataGenerated, [date.into()]) }
            else if date < first { Error::new(Orekit::NoDataGenerated, [tracks().find(|t| t.starts[0].0 == first)?.before(date.shifted(NEAR)).into()]) }
            else if date > last { beyond(date, first, last) }
            else { Error::refused("a date between the files of an ephemeris") })
    }

    /// Coordinates as stored in the file: the Moon from the Earth, the others from the solar system barycenter. The first `N` of
    /// position, velocity and acceleration, NaN outside the span that was read.
    fn raw<const N: usize>(&self, body: Body, at: Moment) -> [Vector3; N] { self.track(body, at).at(at) }

    /// Position and velocity, the latter as the derivative that Orekit gets from a date with derivatives.
    fn raw_varied(&self, body: Body, at: Moment) -> [Vector3; 2] {
        let track = self.track(body, at);
        let Some((t, [x, y, z])) = track.piece(at) else { return [NOWHERE; 2] };
        let t = Gradient { v: t, d: [2.0 / track.duration] };
        let mut sums = [x[0], y[0], z[0]].map(Gradient::<1>::constant);
        let (mut old, mut now) = (Gradient::ONE, t);
        for ((x, y), z) in x.iter().zip(y).zip(z).skip(1) {
            for (s, &c) in sums.iter_mut().zip([x, y, z]) { *s = *s + now * c; }
            (old, now) = (now, (t + t) * now - old);
        }
        let of = |part: fn(Gradient<1>) -> f64| { let [x, y, z] = sums.map(part); Vector3::new(x, y, z) };
        [of(|s| s.v), of(|s| s.d[0])]
    }

    /// Position, velocity and acceleration in GCRF, or the first `N` of them. Needs the Moon and the Earth-Moon barycenter as
    /// well, except for the Moon itself.
    pub fn motion<const N: usize>(&self, body: Body, at: Moment) -> [Vector3; N] { self.seen_from_earth(body, |b| self.raw(b, at)) }

    /// Position and velocity of a body from the Earth, given what the file has.
    #[inline(always)]
    fn seen_from_earth<const N: usize>(&self, body: Body, raw: impl Fn(Body) -> [Vector3; N]) -> [Vector3; N] {
        let own = raw(body);
        if body == Body::Moon { return own; }
        let k = 1.0 / (1.0 + self.earth_moon_ratio);
        let barycenter = raw(Body::Moon).map(|m| m.scale(k));
        if body == Body::EarthMoon { return barycenter; }
        let sun_side = raw(Body::EarthMoon);
        std::array::from_fn(|i| (barycenter[i] - sun_side[i]) + own[i])
    }

    /// Position and velocity in GCRF, the latter as the derivative that Orekit gets from a date with derivatives.
    pub(crate) fn varied(&self, body: Body, at: Moment) -> (Vector3, Vector3) { let [p, v] = self.seen_from_earth(body, |b| self.raw_varied(b, at)); (p, v) }

    /// See [`Self::motion`].
    pub fn position_velocity(&self, body: Body, at: Moment) -> (Vector3, Vector3) { let [p, v] = self.motion(body, at); (p, v) }

    pub fn position(&self, body: Body, at: Moment) -> Vector3 { self.motion::<1>(body, at)[0] }

    /// Position and velocity of the Earth from the Sun, along the axes of GCRF.
    pub(crate) fn earth_from_sun(&self, at: Moment) -> (Vector3, Vector3) {
        let [moon, barycenter, sun] = [Body::Moon, Body::EarthMoon, Body::Sun].map(|body| { let [p, v] = self.raw(body, at); (p, v) });
        let k = 1.0 / (1.0 + self.earth_moon_ratio);
        (-moon.0.scale(k) + (barycenter.0 - sun.0), -moon.1.scale(k) + (barycenter.1 - sun.1))
    }

    /// Acceleration of the Earth from the barycenter of the solar system.
    pub(crate) fn acceleration_of_earth(&self, at: Moment) -> Vector3 {
        let [moon, barycenter] = [Body::Moon, Body::EarthMoon].map(|body| self.raw::<3>(body, at)[2]);
        -moon.scale(1.0 / (1.0 + self.earth_moon_ratio)) + barycenter
    }

    /// The same position before the last sum: where the origin of the ephemeris of the body is, and the position from there.
    pub(crate) fn about_origin(&self, body: Body, at: Moment) -> [Vector3; 2] { self.origin(body, |b| self.raw::<1>(b, at)).map(|[p]| p) }

    /// The same with the velocities as in [`Self::varied`].
    pub(crate) fn about_origin_varied(&self, body: Body, at: Moment) -> [[Vector3; 2]; 2] { self.origin(body, |b| self.raw_varied(b, at)) }

    fn origin<const N: usize>(&self, body: Body, raw: impl Fn(Body) -> [Vector3; N]) -> [[Vector3; N]; 2] {
        if matches!(body, Body::Moon | Body::EarthMoon) { return [[Vector3::ZERO; N], self.seen_from_earth(body, raw)]; }
        let (moon, sun_side) = (raw(Body::Moon), raw(Body::EarthMoon));
        let k = 1.0 / (1.0 + self.earth_moon_ratio);
        [std::array::from_fn(|i| moon[i].scale(k) - sun_side[i]), raw(body)]
    }
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;

    /// The smallest file with Mercury only: one term and one piece per record, whose data start at `first`.
    pub(crate) fn file(first: i32, terms: i32, pieces: i32) -> Vec<u8> {
        let mut bytes = vec![0; 4000];
        for (at, v) in [(2696, first), (2700, terms), (2704, pieces), (2840, 440)] { bytes[at..at + 4].copy_from_slice(&v.to_be_bytes()); }
        for (at, v) in [(2668, 32.0_f64), (2680, 149_597_870.7), (2688, 81.3)] { bytes[at..at + 8].copy_from_slice(&v.to_be_bytes()); }
        bytes
    }

    #[test]
    fn data_outside_the_records_are_an_error() {
        let read = |first, terms, pieces| Ephemeris::parse(&file(first, terms, pieces), &[Body::Mercury], None).map(|_| ());
        assert_eq!(read(3, 1, 1), Ok(()));
        assert_eq!(read(3, 2, 2), Ok(()));
        for first in [0, 1, 2, 4, 1000, i32::MAX] { assert!(read(first, 1, 1).unwrap_err().to_string().contains("outside"), "{first}"); }
    }
}
