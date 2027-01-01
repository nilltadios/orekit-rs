//! Sets of orbital elements with derivatives, as Orekit's `FieldKeplerianParameters`, `FieldCircularParameters` and `FieldEquinoctialParameters`, and what converts
//! them to coordinates and back.
use crate::coordinates::{FieldPlace, Triple};
use crate::errors::{Error, Hipparchus};
use crate::math::scalar::Scalar;
use crate::orbits::smooth::{anomaly_on, argument, Origin};
use crate::orbits::{no_angle, not_closed, Anomaly};
use crate::propagation::Variables;
use std::array::from_fn;

/// Values in the order of [`crate::orbits::Elements::elements`]; for Cartesian variables, position and velocity.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FieldElements<T> { pub variables: Variables, pub values: [T; 6] }

/// Converts the angle `x` of elements. That of an open orbit follows other equations, but only Keplerian elements have one. Kepler's equation may have
/// no solution.
pub(super) fn turn<T: Scalar>(variables: Variables, open: bool, [e, ex, ey]: [T; 3], x: T, to: Anomaly) -> Result<T, Error> {
    match variables {
        Variables::Cartesian => Err(no_angle()),
        Variables::Keplerian(from) => anomaly_on(open, from, x, e, to),
        Variables::Circular(from) => argument(Origin::Latitude, from, x, ex, ey, to),
        Variables::Equinoctial(from) => argument(Origin::Longitude, from, x, ex, ey, to),
    }
}

/// The unit vector across the reference plane.
pub(super) fn north<T: Scalar>() -> Triple<T> { Triple([T::ZERO, T::ZERO, T::ONE]) }

/// Whether the inclination is so near half a turn that the node cannot be described by the inclination vector.
pub(super) fn is_backward<T: Scalar>(i: T) -> bool { (i - T::from(std::f64::consts::PI)).value().abs() < 1.0e-10 }

impl<T: Scalar> FieldElements<T> {
    /// Elements without derivatives.
    pub fn fixed(variables: Variables, values: [f64; 6]) -> Self { Self { variables, values: values.map(T::from) } }

    pub fn plain(&self) -> [f64; 6] { self.values.map(T::value) }

    /// The angle of the elements as another kind. Kepler's equation may have no solution, and Cartesian variables have no angle.
    pub fn angle(&self, kind: Anomaly) -> Result<T, Error> {
        let [_, e, ey, .., x] = self.values;
        turn(self.variables, e.value() > 1.0, [e, e, ey], x, kind)
    }

    /// The same elements with another kind of angle.
    pub fn with_angle(self, kind: Anomaly) -> Result<Self, Error> {
        if self.variables == Variables::Cartesian { return Ok(self); }
        let mut values = self.values;
        values[5] = self.angle(kind)?;
        Ok(Self { variables: self.variables.with_angle(kind), values })
    }

    /// The elements of a position and velocity. Orekit refuses them on a straight line, and for circular and equinoctial elements of open orbits.
    pub fn from_place(variables: Variables, place: &FieldPlace<T>, mu: T) -> Result<Self, Error> {
        let (kind, values) = match variables {
            Variables::Cartesian => return Ok(Self { variables, values: join(place.position, place.velocity) }),
            Variables::Keplerian(_) => (Anomaly::Eccentric, keplerian(place, mu)?),
            Variables::Circular(_) => (Anomaly::True, circular(place, mu)?),
            Variables::Equinoctial(_) => (Anomaly::True, equinoctial(place, mu)?),
        };
        Self { variables: variables.with_angle(kind), values }.with_angle(variables.angle().unwrap_or(kind))
    }

    /// Position and velocity.
    pub fn motion(&self, mu: T) -> Result<[Triple<T>; 2], Error> { self.state::<true>(mu) }

    /// The position alone.
    pub fn position(&self) -> Result<Triple<T>, Error> { self.state::<false>(T::ZERO).map(|[position, _]| position) }

    fn state<const VELOCITY: bool>(&self, mu: T) -> Result<[Triple<T>; 2], Error> {
        let y = self.values;
        match self.variables {
            Variables::Cartesian => Ok([Triple([y[0], y[1], y[2]]), Triple([y[3], y[4], y[5]])]),
            Variables::Keplerian(_) => self.in_orbital_plane::<VELOCITY>(mu),
            Variables::Circular(_) => {
                let [ex, ey] = self.eccentricity_vector();
                let [hx, hy] = self.inclination_vector();
                Ok(from_longitude::<T, VELOCITY>(Origin::Latitude, y[0], [ex, ey], [hx, hy], self.angle(Anomaly::Eccentric)? + y[4], mu))
            }
            Variables::Equinoctial(_) => Ok(from_longitude::<T, VELOCITY>(Origin::Longitude, y[0], [y[1], y[2]], [y[3], y[4]], self.angle(Anomaly::Eccentric)?, mu)),
        }
    }

    /// The eccentricity vector of equinoctial elements, from Keplerian or circular ones.
    pub(super) fn eccentricity_vector(&self) -> [T; 2] {
        let [_, e, ey, w, node, _] = self.values;
        if let Variables::Keplerian(_) = self.variables { let x = w + node; return [e * Scalar::cos(x), e * Scalar::sin(x)]; }
        let (s, c) = node.sin_cos();
        [e * c - ey * s, ey * c + e * s]
    }

    /// The inclination vector of equinoctial elements, from Keplerian or circular ones. Not a number for an equatorial orbit that goes backwards.
    pub(super) fn inclination_vector(&self) -> [T; 2] {
        let (i, node) = (if let Variables::Keplerian(_) = self.variables { self.values[2] } else { self.values[3] }, self.values[4]);
        if is_backward(i) { return [T::from(f64::NAN); 2]; }
        let t = (i / 2.0).tan();
        [Scalar::cos(node) * t, Scalar::sin(node) * t]
    }

    fn in_orbital_plane<const VELOCITY: bool>(&self, mu: T) -> Result<[Triple<T>; 2], Error> {
        let [a, e, i, w, node, _] = self.values;
        let ((sn, cn), (sw, cw), (si, ci)) = (node.sin_cos(), w.sin_cos(), i.sin_cos());
        let (crcp, crsp, srcp, srsp) = (cn * cw, cn * sw, sn * cw, sn * sw);
        let axes = [Triple([crcp - ci * srsp, srcp + ci * crsp, si * sw]), Triple([-(crsp + ci * srcp), ci * crcp - srsp, si * cw])];
        let combine = |x: T, y: T| Triple::combine([x, y], axes);
        if a.value() > 0.0 {
            let width = ((-e + 1.0) * (e + 1.0)).sqrt();
            let (s, c) = self.angle(Anomaly::Eccentric)?.sin_cos();
            let position = combine(a * (c - e), a * s * width);
            if !VELOCITY { return Ok([position, Triple::ZERO]); }
            let factor = (mu / a).sqrt() / (-e * c + 1.0);
            Ok([position, combine(-s * factor, c * width * factor)])
        } else {
            let (s, c) = self.angle(Anomaly::True)?.sin_cos();
            let f = a * (-e.square() + 1.0);
            let r = f / (e * c + 1.0);
            let position = combine(r * c, r * s);
            if !VELOCITY { return Ok([position, Triple::ZERO]); }
            let speed = (mu / f).sqrt();
            Ok([position, combine(-(speed * s), speed * (e + c))])
        }
    }
}

pub(super) fn join<T: Copy>(Triple([a, b, c]): Triple<T>, Triple([d, e, f]): Triple<T>) -> [T; 6] { [a, b, c, d, e, f] }

/// Position and velocity from the elements with an eccentric longitude argument. Circular elements add in another order, which shows in zeros and last digits.
fn from_longitude<T: Scalar, const VELOCITY: bool>(origin: Origin, a: T, [ex, ey]: [T; 2], [hx, hy]: [T; 2], longitude: T, mu: T) -> [Triple<T>; 2] {
    let circular = origin == Origin::Latitude;
    let square = |x: T| if circular { x * x } else { x.square() };
    let inverse = |x: T| if circular { x.inverse() } else { T::ONE / x };
    let rest = |x: T| if circular { -x + 1.0 } else { T::ONE - x };
    let rest_of = |x: T, y: T| if circular { -x * y + 1.0 } else { T::ONE - x * y };
    let (hx2, hy2) = (square(hx), square(hy));
    let h = inverse(hx2 + 1.0 + hy2);
    let uy = if circular { hx * 2.0 * hy * h } else { hx * hy * h * 2.0 };
    let u = [(hx2 + 1.0 - hy2) * h, uy, hy * -2.0 * h];
    let v = [uy, (hy2 - hx2 + 1.0) * h, hx * h * 2.0];
    let place = |x: T, y: T| Triple(from_fn(|i| x * u[i] + y * v[i]));
    let (exey, ex2, ey2) = (ex * ey, ex.square(), ey.square());
    let beta = inverse(rest(ex2 + ey2).sqrt() + 1.0);
    let (s, c) = longitude.sin_cos();
    let position = place(a * (rest_of(beta, ey2) * c + beta * exey * s - ex), a * (rest_of(beta, ex2) * s + beta * exey * c - ey));
    if !VELOCITY { return [position, Triple::ZERO]; }
    let along = ex * c + ey * s;
    let factor = (mu / a).sqrt() / rest(along);
    let x = if circular { beta * ey * along - s } else { -s + beta * ey * along };
    [position, place(factor * x, factor * (c - beta * ex * along))]
}

/// The size of the orbit, the distance and what the eccentricity follows from: r v^2 / mu.
fn size<T: Scalar>(place: &FieldPlace<T>, mu: T) -> [T; 3] {
    let r = place.position.norm();
    let share = r * place.velocity.norm_sq() / mu;
    [r / (-share + 2.0), r, share]
}

/// Keplerian elements with the eccentric anomaly.
fn keplerian<T: Scalar>(place: &FieldPlace<T>, mu: T) -> Result<[T; 6], Error> {
    let (momentum, north) = (place.momentum(), north());
    let m2 = momentum.norm_sq();
    let i = momentum.angle_to(north).ok_or(Hipparchus::ZeroNorm)?;
    let node = north.cross(momentum).alpha();
    let [a, _, share] = size(place, mu);
    let (mu_a, pv, ce) = (a * mu, place.position.dot(place.velocity), share - 1.0);
    let (e, eccentric) = if a.value() > 0.0 {
        let se = pv / mu_a.sqrt();
        ((se * se + ce * ce).sqrt(), se.atan2(ce))
    } else {
        let sh = pv / (-mu_a).sqrt();
        ((-m2 / mu_a + 1.0).sqrt(), ((ce + sh) / (ce - sh)).log() / 2.0)
    };
    let towards = Triple::from_angles(node, T::ZERO);
    let x = place.position.dot(towards);
    let y = place.position.dot(momentum.cross(towards)) / m2.sqrt();
    let truth = anomaly_on(e.value() > 1.0, Anomaly::Eccentric, eccentric, e, Anomaly::True)?;
    Ok([a, e, i, y.atan2(x) - truth, node, eccentric])
}

/// Circular elements with the true latitude argument.
fn circular<T: Scalar>(place: &FieldPlace<T>, mu: T) -> Result<[T; 6], Error> {
    let [a, r, share] = size(place, mu);
    if !(a.value() > 0.0) { return Err(not_closed("FieldCircularOrbit")); }
    let (momentum, north) = (place.momentum(), north());
    let i = momentum.angle_to(north).ok_or(Hipparchus::ZeroNorm)?;
    let node = north.cross(momentum).alpha();
    let ((sn, cn), (si, ci), [x, y, z]) = (node.sin_cos(), i.sin_cos(), place.position.0);
    let x2 = (x * cn + y * sn) / a;
    let y2 = ((y * cn - x * sn) * ci + z * si) / a;
    let se = place.position.dot(place.velocity) / (a * mu).sqrt();
    let ce = share - 1.0;
    let e2 = ce * ce + se * se;
    let f = ce - e2;
    let g = se * (-e2 + 1.0).sqrt();
    let scale = (a / r).square();
    let ex = scale * (f * x2 + g * y2);
    let ey = scale * (f * y2 - g * x2);
    let beta = (((-(ex * ex + ey * ey)) + 1.0).sqrt() + 1.0).inverse();
    let eccentric = (y2 + ey + se * beta * ex).atan2(x2 + ex - se * beta * ey);
    Ok([a, ex, ey, i, node, argument(Origin::Latitude, Anomaly::Eccentric, eccentric, ex, ey, Anomaly::True)?])
}

/// Equinoctial elements with the true longitude argument.
fn equinoctial<T: Scalar>(place: &FieldPlace<T>, mu: T) -> Result<[T; 6], Error> {
    let [a, r, share] = size(place, mu);
    if a.value() < 0.0 { return Err(not_closed("FieldEquinoctialParametersConverter")); }
    let (Triple([wx, wy, wz]), [x, y, z]) = (place.momentum().unit().ok_or(Hipparchus::CannotNormalizeAZeroNormVector)?, place.position.0);
    let d = T::ONE / (T::ONE + wz);
    let c = (x - d * z * wx) / r;
    let s = (y - d * z * wy) / r;
    let se = place.position.dot(place.velocity) / (a * mu).sqrt();
    let ce = share - 1.0;
    let e2 = ce.square() + se.square();
    let f = ce - e2;
    let g = (-e2 + 1.0).sqrt() * se;
    Ok([a, a * (f * c + g * s) / r, a * (f * s - g * c) / r, -d * wy, d * wx, s.atan2(c)])
}
