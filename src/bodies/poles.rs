//! Rotation of the Sun, the Moon and the planets: poles and prime meridians of the IAU working group's report, as in Orekit's
//! `PredefinedIAUPoles`.
use super::formula::Plain;
use super::{Center, Ephemeris, Moment};
use crate::frames::dual::Dual;
use crate::lof::{from_axes_with, Number};
use crate::math::fast;
use crate::math::second::Second;
use crate::math::Vector3;
use crate::time::{Epoch, Scale, TimeOffset, JULIAN_CENTURY, JULIAN_DAY};
use std::ops::{Add, Mul};

/// Numbers an angle can be given in.
pub(super) trait Angle: Copy + Add<Output = Self> + Mul<Output = Self> + Mul<f64, Output = Self> {
    fn constant(v: f64) -> Self;
    fn plus(self, c: f64) -> Self;
    fn radians(self) -> Self;
    fn sin_cos(self) -> (Self, Self);
}

/// Such numbers for any date: plain, or with the first or the first two derivatives by time.
pub(super) trait Clock: Angle + Number {
    /// Time since J2000 in some unit.
    fn time(seconds: f64, unit: f64) -> Self;
    fn root(self) -> Self { self.sqrt() }
}

impl Clock for f64 { fn time(seconds: f64, unit: f64) -> Self { seconds / unit } }

impl Clock for Dual {
    fn time(seconds: f64, unit: f64) -> Self { Self { v: seconds, d: 1.0 } * (1.0 / unit) }
    fn root(self) -> Self { self.sqrt() }
}

impl Clock for Second { fn time(seconds: f64, unit: f64) -> Self { Self { v: seconds, d: 1.0, dd: 0.0 } * (1.0 / unit) } }

impl Angle for f64 {
    fn constant(v: f64) -> Self { v }
    fn plus(self, c: f64) -> Self { self + c }
    fn radians(self) -> Self { fast::to_radians(self) }
    fn sin_cos(self) -> (Self, Self) { fast::sin_cos(self) }
}

impl Angle for Dual {
    fn constant(v: f64) -> Self { Self::constant(v) }
    fn plus(self, c: f64) -> Self { Self { v: self.v + c, ..self } }
    fn radians(self) -> Self { Self { v: fast::to_radians(self.v), d: fast::to_radians(self.d) } }
    fn sin_cos(self) -> (Self, Self) { self.sin_cos() }
}

impl Angle for Second {
    fn constant(v: f64) -> Self { Self { v, d: 0.0, dd: 0.0 } }
    fn plus(self, c: f64) -> Self { Self { v: self.v + c, ..self } }
    fn radians(self) -> Self { Self { v: fast::to_radians(self.v), d: fast::to_radians(self.d), dd: fast::to_radians(self.dd) } }
    fn sin_cos(self) -> (Self, Self) { crate::frames::dual::Timed::sin_cos(self) }
}

/// An angle that turns evenly: its value at J2000 and its rate (degrees).
type Line = (f64, f64);

/// Waves in the right ascension (sine) or the declination (cosine) of a pole, or in the angle of a prime meridian (sine).
type Waves = &'static [(Line, f64)];

fn line<T: Angle>((start, rate): Line, t: T) -> T { (t * rate).plus(start) }

fn sines<T: Angle>(sum: T, waves: Waves, t: T) -> T { waves.iter().fold(sum, |sum, &(w, k)| sum + line(w, t).radians().sin_cos().0 * k) }

fn cosines<T: Angle>(sum: T, waves: Waves, t: T) -> T { waves.iter().fold(sum, |sum, &(w, k)| sum + line(w, t).radians().sin_cos().1 * k) }

const MERCURY: Waves = &[((174.7910857, 4.092335), 0.01067257), ((349.5821714, 8.184670), -0.00112309), ((164.3732571, 12.277005), -0.00011040),
    ((339.1643429, 16.369340), -0.00002539), ((153.9554286, 20.461675), -0.00000571)];

/// The arguments of the Moon.
const E: [Line; 13] = [(125.045, -0.0529921), (250.089, -0.1059842), (260.008, 13.0120009), (176.625, 13.3407154), (357.529, 0.9856003),
    (311.589, 26.4057084), (134.963, 13.0649930), (276.617, 0.3287146), (34.226, 1.7484877), (15.134, -0.1589763), (119.743, 0.0036096),
    (239.961, 0.1643573), (25.053, 12.9590088)];
const MOON_ALPHA: Waves = &[(E[0], -3.8787), (E[1], -0.1204), (E[2], 0.0700), (E[3], -0.0172), (E[5], 0.0072), (E[9], -0.0052), (E[12], 0.0043)];
const MOON_DELTA: Waves = &[(E[0], 1.5419), (E[1], 0.0239), (E[2], -0.0278), (E[3], 0.0068), (E[5], -0.0029), (E[6], 0.0009), (E[9], 0.0008),
    (E[12], -0.0009)];
const MOON_W: Waves = &[(E[0], 3.5610), (E[1], 0.1208), (E[2], -0.0642), (E[3], 0.0158), (E[4], 0.0252), (E[5], -0.0066), (E[6], -0.0047),
    (E[7], -0.0046), (E[8], 0.0028), (E[9], 0.0052), (E[10], 0.0040), (E[11], 0.0019), (E[12], -0.0044)];

const MARS_ALPHA: Waves = &[((198.991226, 19139.4819985), 0.000068), ((226.292679, 38280.8511281), 0.000238), ((249.663391, 57420.7251593), 0.000052),
    ((266.183510, 76560.6367950), 0.000009), ((79.398797, 0.5042615), 0.419057)];
const MARS_DELTA: Waves = &[((122.433576, 19139.9407476), 0.000051), ((43.058401, 38280.8753272), 0.000141), ((57.663379, 57420.7517205), 0.000031),
    ((79.476401, 76560.6495004), 0.000005), ((166.325722, 0.5042615), 1.591274)];
const MARS_W: Waves = &[((129.071773, 19140.0328244), 0.000145), ((36.352167, 38281.0473591), 0.000157), ((56.668646, 57420.9295360), 0.000040),
    ((67.364003, 76560.2552215), 0.000001), ((104.792680, 95700.4387578), 0.000001), ((95.391654, 0.5042615), 0.584542)];

/// The arguments of Jupiter.
const J: [Line; 5] = [(99.360714, 4850.4046), (175.895369, 1191.9605), (300.323162, 262.5475), (114.012305, 6070.2476), (49.511251, 64.3000)];
const JUPITER_ALPHA: Waves = &[(J[0], 0.000117), (J[1], 0.000938), (J[2], 0.001432), (J[3], 0.000030), (J[4], 0.002150)];
const JUPITER_DELTA: Waves = &[(J[0], 0.000050), (J[1], 0.000404), (J[2], 0.000617), (J[3], -0.000013), (J[4], 0.000926)];

const NEPTUNE: Line = (357.85, 52.316);

/// An angle (degrees) that varies with time as in the reports of the IAU working group: a polynomial and waves.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Series {
    /// Coefficients for time since J2000 in units of `unit`.
    pub terms: [f64; 3],
    /// Seconds.
    pub unit: f64,
    pub waves: Vec<Wave>,
    /// The unit of time of the waves (seconds).
    pub wave_unit: f64,
}

/// `sine` times the sine and `cosine` times the cosine of an angle that starts at `start` and turns by `rate` in a unit of time (degrees).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Wave { pub start: f64, pub rate: f64, pub sine: f64, pub cosine: f64 }

impl Series {
    pub fn constant(angle: f64) -> Self { Self { terms: [angle, 0.0, 0.0], unit: JULIAN_CENTURY, waves: Vec::new(), wave_unit: JULIAN_DAY } }

    /// In radians.
    pub(super) fn at<T: Angle>(&self, time: impl Fn(f64) -> T) -> T {
        let (t, [a, b, c]) = (time(self.unit), self.terms);
        let sum = (t * (t * c).plus(b)).plus(a);
        let t = time(self.wave_unit);
        self.waves.iter().fold(sum, |sum, w| {
            let (s, c) = line((w.start, w.rate), t).radians().sin_cos();
            sum + s * w.sine + c * w.cosine
        }).radians()
    }
}

/// The rotation of a body as given by the user, for [`Ephemeris::set_pole`](super::Ephemeris::set_pole).
#[derive(Clone, Debug, PartialEq)]
pub struct Pole {
    /// Right ascension and declination of the north pole in ICRF.
    pub north: [Series; 2],
    /// The same for the direction from which the prime meridian is measured, if that is not the node of the equator with that of ICRF.
    pub node: Option<[Series; 2]>,
    /// Angle of the prime meridian from the node.
    pub meridian: Series,
}

impl Pole {
    fn vectors<T: Clock>(&self, seconds: f64) -> [[T; 3]; 2] {
        let direction = |[alpha, delta]: &[Series; 2]| direction([alpha, delta].map(|a| a.at(|unit| T::time(seconds, unit))));
        let north = direction(&self.north);
        [north, self.node.as_ref().map_or_else(|| node(north), direction)]
    }
}

impl Ephemeris {
    /// Quaternion of the change from ICRF to axes along the equator of a body.
    pub(super) fn equator<T: Clock + Plain>(&self, center: Center, at: Moment) -> [T; 4] {
        if let Some(turns) = self.formula_of(center) { return <T as Plain>::equator(turns, at.date); }
        equator(center, self.pole_of(center), at)
    }

    /// Angle of the prime meridian of a body from the node (rad), or zero for a point that is not a body.
    pub fn prime_meridian(&self, center: Center, at: Moment) -> f64 {
        if let Some(turns) = self.formula_of(center) { return turns.meridian(&at.date.into()); }
        self.pole_of(center).map_or_else(|| prime_meridian(center, at), |p| p.meridian.at(|unit| since_j2000(at) / unit))
    }

    /// The prime meridian now, and its rate over the next ten seconds.
    pub(super) fn turning_meridian(&self, center: Center, at: Moment) -> (f64, f64) {
        let (now, later) = (self.prime_meridian(center, at), self.prime_meridian(center, Moment::new(at.date.shifted_exact(TimeOffset { seconds: 10, attos: 0 }))));
        (now, (later - now) / 10.0)
    }
}

/// Seconds of TDB since the instant J2000.
pub(super) fn since_j2000(at: Moment) -> f64 {
    let epoch = Epoch::J2000;
    (at.tdb - (epoch.0 + Scale::Tdb.offset_from_tai(epoch))).to_f64()
}

/// Right ascension and declination (degrees) of the north pole of a body whose axis stays where it is.
pub(super) fn still(center: Center) -> Option<[f64; 2]> {
    Some(match center {
        Center::Sun => [286.13, 63.87],
        Center::Venus => [272.76, 67.16],
        Center::Uranus => [257.311, -15.175],
        Center::Pluto => [132.993, -6.163],
        _ => return None,
    })
}

/// Right ascension and declination (rad) of the north pole of a body that has one, by the time since J2000 in some unit.
pub(super) fn angles<T: Angle>(center: Center, time: impl Fn(f64) -> T) -> Option<[T; 2]> {
    if let Some(angles) = still(center) { return Some(angles.map(|a| T::constant(fast::to_radians(a)))); }
    let t = time(JULIAN_CENTURY);
    let moving = |alpha: Line, delta: Line| [line(alpha, t).radians(), line(delta, t).radians()];
    Some(match center {
        Center::Mercury => moving((281.0103, -0.0328), (61.4155, -0.0049)),
        Center::Earth => moving((0.0, -0.641), (90.0, -0.557)),
        Center::Moon => {
            let d = time(JULIAN_DAY);
            [sines(line((269.9949, 0.0031), t), MOON_ALPHA, d).radians(), cosines(line((66.5392, 0.0130), t), MOON_DELTA, d).radians()]
        }
        Center::Mars => [sines(line((317.269202, -0.10927547), t), MARS_ALPHA, t).radians(), cosines(line((54.432516, -0.05827105), t), MARS_DELTA, t).radians()],
        Center::Jupiter => [sines(line((268.056595, -0.006499), t), JUPITER_ALPHA, t).radians(),
            cosines(line((64.495303, 0.002413), t), JUPITER_DELTA, t).radians()],
        Center::Saturn => moving((40.589, -0.036), (83.537, -0.004)),
        Center::Neptune => {
            let (s, c) = line(NEPTUNE, t).radians().sin_cos();
            [(s * 0.70).plus(299.36).radians(), (c * -0.51).plus(43.46).radians()]
        }
        _ => return None,
    })
}

/// Right ascension of the node of the Earth's equator, which the report gives (rad).
pub(super) fn node_of_earth<T: Angle>(time: impl Fn(f64) -> T) -> T { (time(JULIAN_CENTURY) * -0.641).plus(90.0).radians() }

/// Angle of the prime meridian from the node (rad), or zero for a point that is not a body.
pub fn prime_meridian(center: Center, at: Moment) -> f64 {
    let seconds = since_j2000(at);
    meridian(center, |unit| seconds / unit).unwrap_or(0.0)
}

/// The same by the time since J2000 in some unit; none for a point that is not a body.
pub(super) fn meridian<T: Angle>(center: Center, time: impl Fn(f64) -> T) -> Option<T> {
    let (d, century) = (time(JULIAN_DAY), || time(JULIAN_CENTURY));
    Some(match center {
        Center::Sun => line((84.176, 14.1844000), d),
        Center::Mercury => sines(line((329.5988, 6.1385108), d), MERCURY, d),
        Center::Venus => line((160.20, -1.4813688), d),
        Center::Earth => line((190.147, 360.9856235), d),
        Center::Moon => sines((d * (d * -1.4e-12).plus(13.17635815)).plus(38.3213), MOON_W, d),
        Center::Mars => sines(line((176.049863, 350.891982443297), d), MARS_W, century()),
        Center::Jupiter => line((284.95, 870.5360000), d),
        Center::Saturn => line((38.90, 810.7939024), d),
        Center::Uranus => line((203.81, -501.1600928), d),
        Center::Neptune => (d * 541.1397757 + line(NEPTUNE, century()).radians().sin_cos().0 * -0.48).plus(249.978),
        Center::Pluto => line((302.695, 56.3625225), d),
        Center::EarthMoon | Center::SolarSystem => return None,
    }.radians())
}

pub(super) fn direction<T: Angle>([alpha, delta]: [T; 2]) -> [T; 3] {
    let ((sa, ca), (sd, cd)) = (alpha.sin_cos(), delta.sin_cos());
    [ca * cd, sa * cd, sd]
}

/// Unit vectors along the rotation axis and towards the node of the equator with that of ICRF, except that the node of the Earth is
/// the one given by the report. `None` for a point that is not a body.
fn pole_and_node<T: Clock>(center: Center, seconds: f64) -> Option<[[T; 3]; 2]> {
    let pole = direction(angles(center, |unit| T::time(seconds, unit))?);
    if center == Center::Earth {
        return Some([pole, direction([node_of_earth(|unit| T::time(seconds, unit)), T::constant(0.0)])]);
    }
    Some([pole, node(pole)])
}

/// Where the equator of a pole ascends through that of ICRF.
fn node<T: Clock>(pole: [T; 3]) -> [T; 3] { cross([Vector3::PLUS_K.x, Vector3::PLUS_K.y, Vector3::PLUS_K.z].map(|c| <T as Angle>::constant(c)), pole) }

/// The direction of the north pole and that of the node, which need not have the length 1.
pub fn pole(center: Center, at: Moment) -> [Vector3; 2] {
    let vectors = pole_and_node::<f64>(center, since_j2000(at)).unwrap_or([[0.0, 0.0, 1.0], [1.0, 0.0, 0.0]]);
    vectors.map(|[x, y, z]| Vector3::new(x, y, z))
}

fn cross<T: Number>(a: [T; 3], b: [T; 3]) -> [T; 3] {
    [T::combine([a[1], -a[2]], [b[2], b[1]]), T::combine([a[2], -a[0]], [b[0], b[2]]), T::combine([a[0], -a[1]], [b[1], b[0]])]
}

fn normalize<T: Clock>(a: [T; 3]) -> [T; 3] {
    let inverse = (a[0].square() + a[1].square() + a[2].square()).root().inverse();
    a.map(|c| c * inverse)
}

/// Quaternion of the change from ICRF to axes with z along the pole and x towards the node.
pub(super) fn equator<T: Clock>(center: Center, given: Option<&Pole>, at: Moment) -> [T; 4] {
    let seconds = since_j2000(at);
    let Some([pole, node]) = given.map(|p| p.vectors(seconds)).or_else(|| pole_and_node::<T>(center, seconds)) else { return [1.0, 0.0, 0.0, 0.0].map(T::constant) };
    let y = normalize(cross(pole, node));
    from_axes_with([normalize(cross(y, pole)), y, normalize(pole)], T::root)
}
