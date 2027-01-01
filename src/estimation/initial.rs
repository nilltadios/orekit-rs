//! First orbits from three observations, as by Orekit's `IodGibbs`, `IodHerrickGibbs`, `IodLaplace`, `IodGauss` and `IodGooding`, or from two positions, as by `IodLambert`.
//! But for the last, all give position and velocity at the date of the second observation in the inertial frame of the vectors, or the error that
//! Orekit has. Laplace and Gauss may find no orbit without an error. For two positions, see [`crate::lambert`].
use crate::errors::{Error, Hipparchus, Message, Orekit};
use crate::lambert::Lambert;
use crate::math::fast::acos;
use crate::math::field_vector::Triple;
use crate::math::polynomial::roots;
use crate::math::scalar::Scalar;
use crate::math::Vector3;
use crate::orbits::cartesian::shifted;
use crate::time::{Epoch, FieldEpoch};
use std::f64::consts::FRAC_PI_2;

type Orbit = (Vector3, Vector3);

/// From three positions, best more than some degrees apart (Gibbs).
pub fn gibbs(mu: f64, dates: [Epoch; 3], [r1, r2, r3]: [Vector3; 3]) -> Result<Orbit, Error> {
    check(dates, [r1, r2, r3], 5.0)?;
    let (n1, n2, n3) = (r1.norm(), r2.norm(), r3.norm());
    let d = r1.cross(r2) + (r2.cross(r3) + r3.cross(r1));
    let n = r2.cross(r3).scale(n1) + r3.cross(r1).scale(n2) + r1.cross(r2).scale(n3);
    let b = d.cross(r2);
    let s = r1.scale(n2 - n3) + (r2.scale(n3 - n1) + r3.scale(n1 - n2));
    let vm = (mu / (n.norm() * d.norm())).sqrt();
    let v = b.scale(vm / n2) + s.scale(vm);
    // the direction that leads to the third position
    let dt = dates[2].since(dates[1]);
    let miss = |v: Vector3| Ok::<_, Error>((shifted(r2, v, mu, dt)?.0 - r3).norm());
    let back = v.scale(-1.0);
    let (forward, backward) = (miss(v)?, miss(back)?);
    Ok((r2, if forward <= backward { v } else { back }))
}

/// From two positions and the number of full revolutions between them, by [`Lambert`]'s problem: of the two orbits with revolutions the low one, or the high one for a retrograde orbit. Gives position and
/// velocity at the first date.
pub fn lambert(mu: f64, dates: [Epoch; 2], [r1, r2]: [Vector3; 2], posigrade: bool, revolutions: u32) -> Result<Orbit, Error> {
    let dt = dates[1].since(dates[0]);
    if dt < 0.0 { return Err(Error::new(Orekit::NonChronologicalDatesForObservations, [dates[0].into(), dates[1].into(), (-dt).into()])); }
    let found = Lambert::new(mu, posigrade, r1, r2, dt)?.solutions(Some(revolutions))?;
    Ok((r1, found[usize::from(revolutions > 0 && !posigrade)].start))
}

/// From three positions close to each other (Herrick and Gibbs).
pub fn herrick_gibbs(mu: f64, dates: [Epoch; 3], [r1, r2, r3]: [Vector3; 3]) -> Result<Orbit, Error> {
    check(dates, [r1, r2, r3], 3.0)?;
    let (t32, t31, t21) = (dates[2].since(dates[1]), dates[2].since(dates[0]), dates[1].since(dates[0]));
    let pull = |r: Vector3| { let n = r.norm(); mu / 12.0 / (n * n * n) };
    let c1 = -t32 * (1.0 / (t21 * t31) + pull(r1));
    let c2 = (t32 - t21) * (1.0 / (t21 * t32) + pull(r2));
    let c3 = t21 * (1.0 / (t32 * t31) + pull(r3));
    Ok((r2, r1.scale(c1) + r2.scale(c2) + r3.scale(c3)))
}

/// The same with derivatives, with the rounding that Orekit has then.
pub fn field_herrick_gibbs<T: Scalar>(mu: f64, dates: [FieldEpoch<T>; 3], [r1, r2, r3]: [Triple<T>; 3]) -> Result<(Triple<T>, Triple<T>), Error> {
    check(dates.map(|d| d.date), [r1, r2, r3].map(Triple::plain), 3.0)?;
    let (t32, t31, t21) = (dates[2].since(&dates[1]), dates[2].since(&dates[0]), dates[1].since(&dates[0]));
    let pull = |r: Triple<T>| { let n = r.norm(); (n * n * n).inverse() * (mu / 12.0) };
    let c1 = -t32 * ((t21 * t31).inverse() + pull(r1));
    let c2 = (t32 - t21) * ((t21 * t32).inverse() + pull(r2));
    let c3 = t21 * ((t32 * t31).inverse() + pull(r3));
    Ok((r2, r1.by(c1) + r2.by(c2) + r3.by(c3)))
}

/// Whether the dates are different and the positions in one plane, with so many degrees to spare.
fn check([a, b, c]: [Epoch; 3], [r1, r2, r3]: [Vector3; 3], degrees: f64) -> Result<(), Error> {
    if a == b || a == c || b == c {
        return Err(Error::new(Orekit::NonDifferentDatesForObservations, [a.into(), b.into(), c.into(), b.since(a).into(), c.since(a).into(), c.since(b).into()]));
    }
    let out = FRAC_PI_2 - acos(unit(r1)?.dot(unit(r2)?.cross(unit(r3)?)));
    // a comparison that lets pass what is not a number, as Orekit's
    if out.abs() > degrees * (std::f64::consts::PI / 180.0) { Err(Orekit::NonCoplanarPoints.into()) } else { Ok(()) }
}

fn unit(v: Vector3) -> Result<Vector3, Error> {
    let norm = v.norm();
    if norm == 0.0 { Err(Hipparchus::CannotNormalizeAZeroNormVector.into()) } else { Ok(v.scale(1.0 / norm)) }
}

/// From three directions close to each other, and the position, velocity and acceleration of the observer at the second one (Laplace).
pub fn laplace(mu: f64, dates: [Epoch; 3], sights: [Vector3; 3], [position, velocity, acceleration]: [Vector3; 3]) -> Result<Option<Orbit>, Error> {
    let (t2, t3) = (dates[1].since(dates[0]), dates[2].since(dates[0]));
    let [l1, l2, l3] = sights;
    let rate = l1.scale((t2 - t3) / (t2 * t3)) + l2.scale((2.0 * t2 - t3) / (t2 * (t2 - t3))) + l3.scale(t2 / (t3 * (t3 - t2)));
    let bend = l1.scale(2.0 / (t2 * t3)) + l2.scale(2.0 / (t2 * (t2 - t3))) + l3.scale(2.0 / (t3 * (t3 - t2)));
    let d = 2.0 * determinant([l2, rate, bend]);
    if d.abs() < 1e-14 { return Ok(None); }
    let (d_sq, r, along) = (d * d, position.norm(), position.dot(l2));
    let (d1, d2) = (determinant([l2, rate, acceleration]), determinant([l2, rate, position]));
    let Some(distance) = largest_root([-4.0 * mu * mu * d2 * d2 / d_sq, 0.0, 0.0, 4.0 * mu * d2 * (along / d - 2.0 * d1 / d_sq), 0.0, 0.0,
        4.0 * d1 * along / d - 4.0 * d1 * d1 / d_sq - r * r, 0.0, 1.0], 5.0 * r)? else { return Ok(None) };
    let cubed = distance * distance * distance;
    let rho = -2.0 * d1 / d - 2.0 * mu * d2 / (d * cubed);
    let (d3, d4) = (determinant([l2, acceleration, bend]), determinant([l2, position, bend]));
    let rho_rate = -d3 / d - mu * d4 / (d * cubed);
    Ok(Some((l2.scale(rho) + position, l2.scale(rho_rate) + rate.scale(rho) + velocity)))
}

/// From three directions and the positions of the observer (Gauss).
pub fn gauss(mu: f64, dates: [Epoch; 3], sights: [Vector3; 3], observers: [Vector3; 3]) -> Result<Option<Orbit>, Error> {
    let (t1, t3) = (dates[0].since(dates[1]), dates[2].since(dates[1]));
    let span = t3 - t1;
    let (a1, a3) = (t3 / span, -t1 / span);
    let a1u = t3 * ((span * span) - t3 * t3) / (6.0 * span);
    let a3u = -t1 * ((span * span) - t1 * t1) / (6.0 * span);
    let mut inverse = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    Lu::new(sights).ok_or(Hipparchus::SingularMatrix)?.solve(&mut inverse);
    let sites = observers.map(components);
    let m: [[f64; 3]; 3] = inverse.map(|row| sites.map(|site| (0..3).fold(0.0, |sum, k| sum + row[k] * site[k])));
    let d1 = m[1][0] * a1 - m[1][1] + m[1][2] * a3;
    let d2 = m[1][0] * a1u + m[1][2] * a3u;
    let (c, r) = (sights[1].dot(observers[1]), observers[1].norm());
    let Some(distance) = largest_root([-mu * mu * d2 * d2, 0.0, 0.0, -2.0 * mu * (c * d2 + d1 * d2), 0.0, 0.0, -(d1 * d1 + 2.0 * c * d1 + r * r), 0.0, 1.0], 5.0 * r)? else { return Ok(None) };
    let u = mu / (distance * distance * distance);
    let factors = [a1 + a1u * u, -1.0, a3 + a3u * u];
    if factors.iter().any(|f| f.abs() < 1e-11) { return Err(Hipparchus::SingularMatrix.into()); }
    // the positions
    let [p1, p2, p3]: [[f64; 3]; 3] = std::array::from_fn(|i| {
        let range = (0..3).fold(0.0, |sum, k| sum + m[i][k] * -factors[k]) / factors[i];
        let sight = components(sights[i]);
        std::array::from_fn(|k| sight[k] * range + sites[i][k])
    });
    let norm = p2.iter().fold(0.0, |sum, x| sum + x * x).sqrt();
    let cubed = norm * norm * norm;
    let f = |t: f64| 1.0 - (0.5 * mu * t * t / cubed);
    let g = |t: f64| t - ((1.0 / 6.0) * mu * t * t * t / cubed);
    let (f1, f3) = (f(t1), f(t3));
    let scale = 1.0 / (f1 * g(t3) - f3 * g(t1));
    let [x, y, z] = std::array::from_fn(|k| (p1[k] * -f3 + p3[k] * f1) * scale);
    Ok(Some((Vector3::new(p2[0], p2[1], p2[2]), Vector3::new(x, y, z))))
}

fn components(v: Vector3) -> [f64; 3] { [v.x, v.y, v.z] }

/// The largest positive real root, if there is one.
fn largest_root(coefficients: [f64; 9], initial: f64) -> Result<Option<f64>, Error> {
    const ACCURACY: f64 = 1e-10;
    let largest = roots(coefficients, initial, ACCURACY).ok_or_else(|| Error::new(Hipparchus::MaxCountExceeded, [crate::math::polynomial::MOST_STEPS.into()]))?.into_iter().fold(0.0, |max, z| if z.re > max && z.im.abs() < ACCURACY { z.re } else { max });
    Ok((largest != 0.0).then_some(largest))
}

/// Decomposition with pivots of a matrix given by its columns, as Hipparchus' `LUDecomposition`.
struct Lu { rows: [[f64; 3]; 3], pivot: [usize; 3], even: bool }

impl Lu {
    fn new(columns: [Vector3; 3]) -> Option<Self> {
        let c = columns.map(components);
        let mut a: [[f64; 3]; 3] = std::array::from_fn(|i| std::array::from_fn(|j| c[j][i]));
        let (mut pivot, mut even) = ([0, 1, 2], true);
        for col in 0..3 {
            let (mut max, mut largest) = (col, f64::NEG_INFINITY);
            for row in 0..3 {
                let sum = (0..row.min(col)).fold(a[row][col], |sum, i| sum - a[row][i] * a[i][col]);
                a[row][col] = sum;
                if row >= col && sum.abs() > largest { (max, largest) = (row, sum.abs()); }
            }
            if a[max][col].abs() < 1e-11 { return None; }
            if max != col {
                a.swap(max, col);
                pivot.swap(max, col);
                even = !even;
            }
            for row in col + 1..3 { a[row][col] /= a[col][col]; }
        }
        Some(Self { rows: a, pivot, even })
    }

    fn determinant(&self) -> f64 { (0..3).fold(if self.even { 1.0 } else { -1.0 }, |d, i| d * self.rows[i][i]) }

    /// Replaces each column of `b` by the solution for it.
    fn solve(&self, b: &mut [[f64; 3]; 3]) {
        *b = self.pivot.map(|p| b[p]);
        let a = &self.rows;
        for col in 0..3 { for i in col + 1..3 { for j in 0..3 { b[i][j] -= b[col][j] * a[i][col]; } } }
        for col in (0..3).rev() {
            for x in &mut b[col] { *x /= a[col][col]; }
            for i in 0..col { for j in 0..3 { b[i][j] -= b[col][j] * a[i][col]; } }
        }
    }
}

fn determinant(columns: [Vector3; 3]) -> f64 { Lu::new(columns).map_or(0.0, |lu| lu.determinant()) }

/// How [`gooding`] may guess the first and last distance from the observer.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum RangeGuess {
    /// Twice the sum of the distances of the observer from the centre.
    Far,
    /// Where the directions come closest to the centre.
    Projection,
    /// Where the first and last direction come closest to each other.
    CommonPerpendicular,
    /// A thousandth of the distances of the observer from the centre.
    Near,
    /// By the method of Gauss.
    Gauss,
    Constant(f64, f64),
}

impl RangeGuess { pub const USUAL: [Self; 5] = [Self::Far, Self::Projection, Self::CommonPerpendicular, Self::Near, Self::Gauss]; }

/// An orbit found by [`gooding`], with the distances from the observer and the iterations after the last new guess.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Sighted { pub position: Vector3, pub velocity: Vector3, pub ranges: [f64; 3], pub iterations: u32 }

/// From three directions at increasing dates and the positions of the observer, with some full revolutions between the first and the last (Gooding).
/// Tries the guesses one after the other, with the low paths first, then with the high ones.
pub fn gooding(mu: f64, dates: [Epoch; 3], sights: [Vector3; 3], observers: [Vector3; 3], revolutions: u32, posigrade: bool, guesses: &[RangeGuess]) -> Result<Sighted, Error> {
    let [s1, s2, s3] = sights;
    let sights = [unit(s1)?, unit(s2)?, unit(s3)?];
    let problem = Gooding { mu, dates, sights, observers, revolutions, posigrade };
    let mut tries = [false, true].into_iter().flat_map(|high| guesses.iter().map(move |&g| (high, g)));
    let (mut high, mut guess) = tries.next().ok_or_else(restarts)?;
    let (mut r1, mut r3) = problem.guess(guess)?;
    let (mut r2, mut iterations, mut miss) = (0.0, 0, f64::INFINITY);
    while iterations < 100 && miss.abs() > 1e-14 {
        let p2 = match problem.orbit(r1, r3, high) {
            Ok((p2, _)) => p2,
            // other errors than Orekit's own end the search
            Err(why) if !matches!(why.message(), Message::Orekit(_)) => return Err(why),
            Err(_) => {
                (high, guess) = tries.next().ok_or_else(restarts)?;
                (r1, r3) = problem.guess(guess)?;
                iterations = 0;
                continue;
            }
        };
        let c = p2 - observers[1];
        r2 = c.norm();
        let along = sights[1].dot(c);
        let p = unit(sights[1].cross(c).cross(sights[1]))?;
        let e = sights[1].cross(p);
        if e.norm() == 0.0 { break; }
        let e = e.normalize();
        let off = p.dot(c);
        // how both errors change with the first and the last distance
        let (p, e) = (p.normalize(), e.normalize());
        let slope = |x: [f64; 2], y: [f64; 2], step: f64| {
            let [before, after] = [problem.orbit(x[0], y[0], high)?.0 - observers[1], problem.orbit(x[1], y[1], high)?.0 - observers[1]];
            Ok::<_, Error>(((p.dot(after) - p.dot(before)) / (2.0 * step), (e.dot(after) - e.dot(before)) / (2.0 * step)))
        };
        let (dx, dy) = (1e-6 * r1, 1e-6 * r3);
        let (f1, g1) = slope([r1 - dx, r1 + dx], [r3, r3], dx)?;
        let (f3, g3) = slope([r1, r1], [r3 - dy, r3 + dy], dy)?;
        let determinant = f1 * g3 - f3 * g1;
        r1 += -g3 * off / determinant;
        r3 += g1 * off / determinant;
        miss = off / along.max(p2.norm());
        iterations += 1;
    }
    if iterations >= 100 { return Err(Error::new(Orekit::IodGoodingIterationLimitExceeded, [100.0.into()])); }
    let (position, velocity) = problem.orbit(r1, r3, high)?;
    Ok(Sighted { position, velocity, ranges: [r1, r2, r3], iterations })
}

#[cold]
fn restarts() -> Error { Orekit::IodGoodingTooManyRestarts.into() }

struct Gooding { mu: f64, dates: [Epoch; 3], sights: [Vector3; 3], observers: [Vector3; 3], revolutions: u32, posigrade: bool }

impl Gooding {
    /// Position and velocity at the second date for the first and last distance.
    fn orbit(&self, r1: f64, r3: f64, high: bool) -> Result<Orbit, Error> {
        let [p1, p3] = [(0, r1), (2, r3)].map(|(i, r)| self.observers[i] + self.sights[i].scale(r));
        let lambert = Lambert::new(self.mu, self.posigrade, p1, p3, self.dates[2].since(self.dates[0]))?;
        let found = lambert.solutions(Some(self.revolutions))?;
        let Some(transfer) = found.get(usize::from(high)) else { return Err(Error::unchecked("without a full revolution there is no second orbit")) };
        shifted(p1, transfer.start, self.mu, self.dates[1].since(self.dates[0]))
    }

    fn guess(&self, guess: RangeGuess) -> Result<(f64, f64), Error> {
        let ([o1, _, o3], [l1, _, l3]) = (self.observers, self.sights);
        Ok(match guess {
            // Orekit gives these the third position of the observer as the second one too (F90 in docs/UPSTREAM-FINDINGS.md)
            RangeGuess::Far => { let r = 2.0 * (o1.norm() + o3.norm() + o3.norm()); (r, r) }
            RangeGuess::Gauss => {
                let (p, v) = gauss(self.mu, self.dates, self.sights, [o1, o3, o3])?.ok_or_else(|| Error::unchecked("the method of Gauss finds no orbit"))?;
                let distance = |i: usize| Ok::<_, Error>(self.observers[i].distance(shifted(p, v, self.mu, self.dates[i].since(self.dates[1]))?.0));
                (distance(0)?, distance(2)?)
            }
            RangeGuess::Projection => (-l1.dot(o1), -l3.dot(o3)),
            RangeGuess::CommonPerpendicular => {
                let between = o3 - o1;
                let (d1, d3, d2) = (between.dot(l1), between.dot(l3), l1.dot(l3));
                let d4 = 1.0 - d2 * d2;
                ((d1 - d3 * d2) / d4, (d1 * d2 - d3) / d4)
            }
            RangeGuess::Near => (o1.norm() * 1e-3, o3.norm() * 1e-3),
            RangeGuess::Constant(r1, r3) => (r1, r3),
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const MU: f64 = 3.986004415e14;

    #[test]
    fn find_the_orbit_that_was_observed() {
        let (p, v) = (Vector3::new(7e6, 1e5, 0.0), Vector3::new(0.0, 5e3, 5.6e3));
        for (step, method) in [(900.0, 0), (30.0, 1), (30.0, 2), (30.0, 3), (300.0, 4)] {
            let dates = [-step, 0.0, step].map(|t| Epoch::J2000.shifted(t));
            let positions = [-step, 0.0, step].map(|t| shifted(p, v, MU, t).unwrap().0);
            let observer = Vector3::new(6.2e6, 1e6, 1e6);
            let sights = positions.map(|p| (p - observer).normalize());
            let (q, w) = match method {
                0 => gibbs(MU, dates, positions),
                1 => herrick_gibbs(MU, dates, positions),
                2 => laplace(MU, dates, sights, [observer, Vector3::ZERO, Vector3::ZERO]).map(Option::unwrap),
                3 => gauss(MU, dates, sights, [observer; 3]).map(Option::unwrap),
                _ => gooding(MU, dates, sights, [observer; 3], 0, true, &RangeGuess::USUAL).map(|f| (f.position, f.velocity)),
            }.unwrap();
            assert!(q.distance(p) < 3e4 && w.distance(v) < 100.0, "{method}: {} {}", q.distance(p), w.distance(v));
        }
    }

    #[test]
    fn no_orbit_from_equal_dates() {
        let positions = [Vector3::PLUS_I.scale(7e6), Vector3::PLUS_J.scale(7e6), Vector3::MINUS_I.scale(7e6)];
        assert!(gibbs(MU, [Epoch::J2000; 3], positions).is_err_and(|e| e.is(Orekit::NonDifferentDatesForObservations)) && herrick_gibbs(MU, [Epoch::J2000; 3], positions).is_err());
    }
}
