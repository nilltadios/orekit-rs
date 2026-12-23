//! Positions of the Sun, the Moon and the planets from JPL binary ephemerides (DE4xx files).
use crate::math::Vector3;
use crate::time::{Date, DateTime, Epoch, Scale, TimeOffset, JULIAN_DAY};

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
}

#[derive(Clone, Debug)]
pub struct Ephemeris { tracks: [Track; 11], earth_moon_ratio: f64, gm: [f64; 11] }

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

impl Ephemeris {
    /// Reads the records between two dates; `None` reads everything. Memory use grows with the span, by about
    /// 16 kB per year at most for a planet and 29 kB for the Moon.
    pub fn parse(bytes: &[u8], bodies: &[Body], span: Option<(Epoch, Epoch)>) -> Result<Self, String> {
        let bad = |what: &str| format!("not a JPL ephemeris file: {what}");
        if bytes.len() < 2860 { return Err(bad("too short")); }
        // the ephemeris number tells the byte order
        let big = i32::from_be_bytes(bytes[2840..2844].try_into().unwrap()) as u32 <= 1 << 15;
        let head = Record { bytes, big };
        let index = |i: usize| [0, 4, 8].map(|k| head.int(if i == 12 { 2844 } else { 2696 + 12 * i } + k));
        let size = (0..13).map(|i| { let [_, n, m] = index(i); n * m * if i == 11 { 2 } else { 3 } }).sum::<i64>();
        if !(1..1 << 20).contains(&size) || (0..13).any(|i| index(i).iter().any(|&v| v < 0)) { return Err(bad("bad index")); }
        let size = (size as usize + 2) * 8;
        if bytes.len() < 3 * size { return Err(bad("no data")); }

        let constant = |name: &str| (0..400).find(|i| std::str::from_utf8(&bytes[252 + i * 6..258 + i * 6]).is_ok_and(|s| s.trim() == name))
            .map(|i| head.double(size + 8 * i));
        let au = constant("AU").unwrap_or(head.double(2680)) * 1000.0;
        let earth_moon_ratio = constant("EMRAT").unwrap_or(head.double(2688));
        if !(1.4e11..1.6e11).contains(&au) || !(80.0..82.0).contains(&earth_moon_ratio) { return Err(bad("bad constants")); }
        let gm_of = |name: &str| constant(name).map_or(f64::NAN, |g| g * au * au * au / (JULIAN_DAY * JULIAN_DAY));
        let mut gm = ["GM1", "GM2", "GMB", "GM4", "GM5", "GM6", "GM7", "GM8", "GM9", "", "GMS"].map(gm_of);
        gm[Body::Moon as usize] = gm[Body::EarthMoon as usize] / (1.0 + earth_moon_ratio);

        let days = head.double(2668);
        let mut tracks: [Track; 11] = Default::default();
        for (r, record) in bytes[2 * size..].chunks_exact(size).enumerate() {
            let record = Record { bytes: record, big };
            let start = record.date(0);
            let (from, to) = (Scale::Tdb.to_epoch(&start), Scale::Tdb.to_epoch(&record.date(8)));
            if span.is_some_and(|(a, b)| to < a || from > b) { continue; }
            for &body in bodies {
                let track = &mut tracks[body as usize];
                let [first, terms, pieces] = index(body as usize).map(|v| v as usize);
                if pieces == 0 { return Err(bad(&format!("no data for {body:?}"))); }
                if first < 3 || (first - 1) as u128 + 3 * terms as u128 * pieces as u128 > size as u128 / 8 {
                    return Err(bad(&format!("the data for {body:?} lie outside its records")));
                }
                let duration = TimeOffset::from_f64(days).div(pieces as i64).mul(86400);
                (track.duration, track.terms) = (duration.to_f64(), terms);
                for i in 0..pieces {
                    let start = if i == 0 { from } else {
                        let since_midnight = TimeOffset { seconds: (start.hour * 60 + start.minute) as i64 * 60, attos: 0 } + start.second;
                        Scale::Tdb.to_epoch(&reading(start.date.j2000_day(), since_midnight + duration.mul(i as i64)))
                    };
                    // files split in two repeat a record
                    if track.starts.last().is_some_and(|s| s.0 >= start) {
                        if r > 0 { continue; }
                        return Err(bad("records out of order"));
                    }
                    track.starts.push((start, Moment::new(start).tdb));
                    let at = first - 1 + 3 * i * terms;
                    track.coefficients.extend((at..at + 3 * terms).map(|j| 1000.0 * record.double(8 * j)));
                }
            }
        }
        if bodies.iter().any(|&b| tracks[b as usize].starts.is_empty()) { return Err("the ephemeris file does not cover these dates".into()); }
        Ok(Self { tracks, earth_moon_ratio, gm })
    }

    /// Gravitational coefficient (m^3/s^2).
    pub fn gm(&self, body: Body) -> f64 { self.gm[body as usize] }

    /// The track of a body, the time between -1 and 1 in its piece for a date, and the coefficients of that piece.
    fn piece(&self, body: Body, at: Moment) -> Option<(&Track, f64, &[f64])> {
        let track = &self.tracks[body as usize];
        let i = track.starts.partition_point(|s| s.0 <= at.date);
        if i == 0 { return None; }
        let since = (at.tdb - track.starts[i - 1].1).to_f64();
        if since > track.duration + 0.001 { return None; }
        let t = (2.0 * since - track.duration) / track.duration;
        Some((track, t, &track.coefficients[3 * track.terms * (i - 1)..3 * track.terms * i]))
    }

    /// Coordinates as stored in the file: the Moon from the Earth, the others from the solar system barycenter.
    /// Returns NaN outside the span that was read.
    fn raw(&self, body: Body, at: Moment) -> (Vector3, Vector3) {
        let nan = Vector3::new(f64::NAN, f64::NAN, f64::NAN);
        let Some((track, t, c)) = self.piece(body, at) else { return (nan, nan) };
        let n = track.terms;
        let (x, rest) = c.split_at(n);
        let (y, z) = rest.split_at(n);
        let (mut p, mut v) = ([x[0], y[0], z[0]], [0.0; 3]);
        let (mut p_old, mut p_now, mut q_old, mut q_now) = (1.0, t, 0.0, 1.0);
        for ((x, y), z) in x.iter().zip(y).zip(z).skip(1) {
            for (k, c) in [x, y, z].into_iter().enumerate() { p[k] += c * p_now; v[k] += c * q_now; }
            let p_older = p_old;
            p_old = p_now;
            p_now = 2.0 * t * p_old - p_older;
            let q_older = q_old;
            q_old = q_now;
            q_now = 2.0 * t * q_old + 2.0 * p_old - q_older;
        }
        let scale = 2.0 / track.duration;
        (Vector3::new(p[0], p[1], p[2]), Vector3::new(v[0] * scale, v[1] * scale, v[2] * scale))
    }

    /// Position and velocity in GCRF. Needs the Moon and the Earth-Moon barycenter as well, except for the Moon itself.
    pub fn position_velocity(&self, body: Body, at: Moment) -> (Vector3, Vector3) {
        let (p, v) = self.raw(body, at);
        if body == Body::Moon { return (p, v); }
        let (barycenter, sun_side) = (self.raw(Body::Moon, at), if body == Body::EarthMoon { (p, v) } else { self.raw(Body::EarthMoon, at) });
        let k = 1.0 / (1.0 + self.earth_moon_ratio);
        let (bp, bv) = (barycenter.0.scale(k), barycenter.1.scale(k));
        if body == Body::EarthMoon { return (bp, bv); }
        ((bp - sun_side.0) + p, (bv - sun_side.1) + v)
    }

    pub fn position(&self, body: Body, at: Moment) -> Vector3 { self.position_velocity(body, at).0 }

    /// Position and velocity of the Earth from the Sun, along the axes of GCRF.
    pub(crate) fn earth_from_sun(&self, at: Moment) -> (Vector3, Vector3) {
        let (moon, barycenter, sun) = (self.raw(Body::Moon, at), self.raw(Body::EarthMoon, at), self.raw(Body::Sun, at));
        let k = 1.0 / (1.0 + self.earth_moon_ratio);
        (-moon.0.scale(k) + (barycenter.0 - sun.0), -moon.1.scale(k) + (barycenter.1 - sun.1))
    }

    /// Acceleration of the Earth from the barycenter of the solar system.
    pub(crate) fn acceleration_of_earth(&self, at: Moment) -> Vector3 {
        -self.raw_acceleration(Body::Moon, at).scale(1.0 / (1.0 + self.earth_moon_ratio)) + self.raw_acceleration(Body::EarthMoon, at)
    }

    /// Second derivative of the coordinates in the file.
    fn raw_acceleration(&self, body: Body, at: Moment) -> Vector3 {
        let Some((track, t, c)) = self.piece(body, at) else { return Vector3::new(f64::NAN, f64::NAN, f64::NAN) };
        let (mut p_old, mut p, mut q_old, mut q, mut r_old, mut r) = (1.0, t, 0.0, 1.0, 0.0, 0.0);
        let mut a = [0.0; 3];
        for i in 1..track.terms {
            for (k, a) in a.iter_mut().enumerate() { *a += c[k * track.terms + i] * r; }
            (p_old, p) = (p, 2.0 * t * p - p_old);
            (q_old, q) = (q, 2.0 * t * q + 2.0 * p_old - q_old);
            (r_old, r) = (r, 2.0 * t * r + 4.0 * q_old - r_old);
        }
        let scale = 2.0 / track.duration;
        let scale = scale * scale;
        Vector3::new(a[0] * scale, a[1] * scale, a[2] * scale)
    }

    /// The same position before the last sum: where the origin of the ephemeris of the body is, and the position from there.
    pub(crate) fn about_origin(&self, body: Body, at: Moment) -> (Vector3, Vector3) {
        if matches!(body, Body::Moon | Body::EarthMoon) { return (Vector3::ZERO, self.position(body, at)); }
        let barycenter = self.raw(Body::Moon, at).0.scale(1.0 / (1.0 + self.earth_moon_ratio));
        (barycenter - self.raw(Body::EarthMoon, at).0, self.raw(body, at).0)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The smallest file with Mercury only: one term and one piece per record, whose data start at `first`.
    fn file(first: i32, terms: i32, pieces: i32) -> Vec<u8> {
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
        for first in [0, 1, 2, 4, 1000, i32::MAX] { assert!(read(first, 1, 1).unwrap_err().contains("outside"), "{first}"); }
    }
}
