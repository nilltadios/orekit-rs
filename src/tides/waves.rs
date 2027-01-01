//! Ocean tide models read from FES files.
use super::tables::{LOAD_GEGOUT, LOAD_IERS_2010};
use crate::math::fast::{sin_cos, to_radians};
use std::collections::HashMap;
use std::f64::consts::PI;

/// Waves of an ocean tide model up to some degree and order.
#[derive(Clone, Debug)]
pub struct Waves { pub degree: usize, pub order: usize, waves: Vec<Wave> }

#[derive(Clone, Debug)]
struct Wave {
    doodson: i32,
    /// Largest degree and order found in the file.
    degree: usize, order: usize,
    /// C+, S+, C- and S- by degree and order, NaN if not in the file.
    terms: Vec<[f64; 4]>,
}

/// How the solid Earth yields to the weight of the water, by degree.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Load {
    /// IERS conventions, up to degree 6 (the values of 1996, 2003 and 2010 are the same).
    Iers,
    /// Computed by P. Gegout, up to degree 250.
    Gegout,
}

impl Load {
    fn coefficients(self) -> &'static [f64] { match self { Self::Iers => LOAD_IERS_2010, Self::Gegout => LOAD_GEGOUT } }
}

fn fields(line: &str) -> impl Iterator<Item = &str> { line.split(|c: char| c == '\x0b' || c.is_ascii_whitespace()).filter(|f| !f.is_empty()) }

/// "55.565" as 55565.
fn doodson(s: &str) -> Option<i32> {
    let (a, b) = s.split_once(['.', ','])?;
    let digits = |s: &str| s.bytes().all(|c| c.is_ascii_digit());
    ((2..=3).contains(&a.len()) && b.len() == 3 && digits(a) && digits(b)).then(|| Some(a.parse::<i32>().ok()? * 1000 + b.parse::<i32>().ok()?))?
}

/// A plain number, unlike `parse`, which also takes "inf" and "nan".
fn number(s: &str) -> Option<f64> { s.parse().ok().filter(|_| s.bytes().all(|c| matches!(c, b'0'..=b'9' | b'+' | b'-' | b'.' | b'e' | b'E'))) }

/// A line with a Doodson number, a name, degree, order and `N` numbers.
struct Line<const N: usize> { doodson: i32, degree: usize, order: usize, values: [f64; N] }

impl<const N: usize> Line<N> {
    fn parse(line: &str) -> Option<Self> {
        let mut f = fields(line);
        let doodson = doodson(f.next()?)?;
        f.next()?;
        let (degree, order) = (f.next()?.parse().ok()?, f.next()?.parse().ok()?);
        let mut values = [0.0; N];
        for v in &mut values { *v = number(f.next()?)?; }
        f.next().is_none().then_some(Self { doodson, degree, order, values })
    }
}

/// Why there are no waves in a file: something in it is wrong, or it ends below the degree or order that is wanted.
pub(crate) enum NoWaves { Wrong(String), Short(String) }

impl From<String> for NoWaves { fn from(why: String) -> Self { Self::Wrong(why) } }

impl From<NoWaves> for String { fn from(why: NoWaves) -> Self { match why { NoWaves::Wrong(why) | NoWaves::Short(why) => why } } }

impl Waves {
    /// Reads a file of coefficients, such as `fes2004_Cnm-Snm.dat`, in units of 1e-11.
    pub fn parse_coefficients(text: &str, degree: usize, order: usize) -> Result<Self, String> { Self::read_coefficients(text, degree, order)?.whole() }

    /// The same, also if no wave goes up to this degree and order; Orekit looks for another file then.
    pub(crate) fn read_coefficients(text: &str, degree: usize, order: usize) -> Result<Self, NoWaves> {
        let mut reader = Reader::new(degree, order);
        for (i, line) in text.lines().enumerate() {
            match Line::<4>::parse(line) {
                Some(l) => reader.add(&l, |v| Ok(v.map(|v| 1.0e-11 * v)))?,
                None if !reader.waves.is_empty() => return Err(format!("ocean tides line {}: cannot parse {line:?}", i + 1).into()),
                None => {}
            }
        }
        reader.finish()
    }

    /// Reads a file of water heights (cm) and phases (degrees), such as `fes2004.dat`. `amplitudes` comes from
    /// [`read_amplitudes`].
    pub fn parse_heights(text: &str, degree: usize, order: usize, load: Load, amplitudes: &HashMap<i32, f64>) -> Result<Self, String> { Self::read_heights(text, degree, order, load, amplitudes)?.whole() }

    /// The same, also if no wave goes up to this degree and order.
    pub(crate) fn read_heights(text: &str, degree: usize, order: usize, load: Load, amplitudes: &HashMap<i32, f64>) -> Result<Self, NoWaves> {
        const WATER: f64 = 4.0 * PI * 6.67428e-11 * 1025.0 / 9.7803278;
        let load = load.coefficients();
        let to_radian = to_radians(1.0);
        let mut reader = Reader::new(degree, order);
        for l in text.lines().filter_map(Line::<8>::parse) {
            let up = amplitudes.get(&l.doodson).is_some_and(|&a| a > 0.0);
            let bias = match l.doodson / 100_000 {
                0 => if up { PI } else { 0.0 },
                1 => if up { 0.5 * PI } else { -0.5 * PI },
                2 => if up { 0.0 } else { PI },
                _ => 0.0,
            };
            reader.add(&l, |[.., plus, plus_phase, minus, minus_phase]| {
                // equation 6.21
                let Some(k) = load.get(l.degree) else { return Err(NoWaves::Short(format!("load deformation is only known up to degree {}", load.len() - 1))) };
                let factor = (1.0 + k) / (2 * l.degree + 1) as f64;
                let ((sin_p, cos_p), (sin_m, cos_m)) = (sin_cos(to_radian * plus_phase + bias), sin_cos(to_radian * minus_phase + bias));
                let (plus, minus) = (WATER * factor * (0.01 * plus), WATER * factor * (0.01 * minus));
                // zonal terms are doubled in the prograde part instead (IERS update of 2012-08-10)
                Ok(if l.order == 0 { [plus * sin_p, plus * cos_p, 0.0, 0.0] } else { [plus * sin_p, plus * cos_p, minus * sin_m, minus * cos_m] })
            })?;
        }
        reader.finish()
    }

    /// Whether the waves together go up to this degree and order, and not beyond.
    pub(crate) fn ends_at(&self, degree: usize, order: usize) -> bool {
        self.waves.iter().map(|w| w.degree).max() == Some(degree) && self.waves.iter().map(|w| w.order).max() == Some(order)
    }

    fn whole(self) -> Result<Self, String> { if self.ends_at(self.degree, self.order) { Ok(self) } else { Err("no ocean tides for this degree and order".into()) } }

    /// Doodson number and coefficients (C+, S+, C-, S-) by degree and order of each wave.
    pub fn iter(&self) -> impl Iterator<Item = (i32, impl Fn(usize, usize) -> Option<[f64; 4]> + '_)> {
        let rows = self.order + 1;
        self.waves.iter().map(move |w| (w.doodson, move |n, m| (n <= w.degree && m <= w.order).then(|| w.terms[n * rows + m])))
    }
}

/// Collects the lines of a file.
struct Reader { degree: usize, order: usize, found: (usize, usize), waves: Vec<Wave> }

impl Reader {
    fn new(degree: usize, order: usize) -> Self { Self { degree, order, found: (0, 0), waves: Vec::new() } }

    fn add<const N: usize>(&mut self, l: &Line<N>, terms: impl Fn([f64; N]) -> Result<[f64; 4], NoWaves>) -> Result<(), NoWaves> {
        self.found = (self.found.0.max(l.degree), self.found.1.max(l.order));
        if l.degree > self.degree || l.order > self.order { return Ok(()); }
        if l.order > l.degree { return Err(format!("ocean tides: order {} is above degree {}", l.order, l.degree).into()); }
        // files list one wave after the other
        let i = self.waves.iter().rposition(|w| w.doodson == l.doodson).unwrap_or_else(|| {
            let terms = vec![[f64::NAN; 4]; (self.degree + 1) * (self.order + 1)];
            self.waves.push(Wave { doodson: l.doodson, degree: 0, order: 0, terms });
            self.waves.len() - 1
        });
        let w = &mut self.waves[i];
        (w.degree, w.order) = (w.degree.max(l.degree), w.order.max(l.order));
        w.terms[l.degree * (self.order + 1) + l.order] = terms(l.values)?;
        Ok(())
    }

    fn finish(mut self) -> Result<Waves, NoWaves> {
        let (degree, order) = (self.degree, self.order);
        if self.found.0 < degree || self.found.1 < order {
            return Err(NoWaves::Short(format!("this ocean tide model ends at degree {} and order {}", self.found.0, self.found.1)));
        }
        // Orekit adds the waves in the order of a Java hash map, and the last bits of the sums depend on it
        let mut buckets = 16;
        while 4 * self.waves.len() > 3 * buckets { buckets *= 2; }
        self.waves.sort_by_key(|w| (w.doodson ^ w.doodson >> 16) as usize & (buckets - 1));
        Ok(Waves { degree, order, waves: self.waves })
    }
}

/// Reads the astronomical amplitudes (m) of waves by Doodson number, from a table such as `hf-fes2004.dat` with
/// a name (which may be blank), the Doodson number, the amplitude and up to two other columns.
pub fn read_amplitudes(text: &str) -> HashMap<i32, f64> {
    let mut all = HashMap::new();
    for line in text.lines() {
        let line = line.replace('\u{2212}', "-");
        let mut f = fields(&line).take(6).collect::<Vec<_>>();
        if f.len() > 1 && doodson(f[1]).is_some() { f.remove(0); }
        if !(2..=4).contains(&f.len()) { continue; }
        if let (Some(d), Some(a)) = (doodson(f[0]), number(f[1])) { all.insert(d, a); }
    }
    all
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn where_waves_end() {
        let wave = |degree, order| Wave { doodson: 0, degree, order, terms: Vec::new() };
        let waves = Waves { degree: 4, order: 3, waves: vec![wave(4, 1), wave(2, 2)] };
        assert_eq!([(4, 2), (4, 1), (2, 2), (4, 3)].map(|(n, m)| waves.ends_at(n, m)), [true, false, false, false]);
        assert_eq!(Reader::new(4, 3).found, (0, 0));
    }
}
