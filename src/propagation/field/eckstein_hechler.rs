//! The model of Eckstein and Hechler with derivatives, as `FieldEcksteinHechlerPropagator`: zonal terms to degree 6 for nearly circular orbits.
use super::zonal::{Averaged, Theory};
use super::{Error, Orekit};
use crate::analytical::Zonal;
use crate::coordinates::{FieldPlace, Triple};
use crate::lof::Number;
use crate::math::scalar::{Derivative2, Scalar};
use crate::orbits::field::{normalize_angle, Element, FieldElements, FieldOrbit};
use crate::orbits::Anomaly;
use crate::propagation::Variables;
use crate::time::FieldEpoch;
use std::array::from_fn;
use std::f64::consts::PI;

pub type EcksteinHechler<T> = Averaged<T, Model<T>>;

/// Mean elements with all that follows from them.
#[derive(Clone, Debug)]
pub struct Model<T> {
    mean: FieldOrbit<T>,
    /// Mean motion, then the rates of perigee, node and latitude argument relative to it.
    n: T, perigee_rate: [T; 2], node_rate: T, latitude_rate: T,
    eps1: T, eps2: T, kh: T, kl: T,
    // factors of the periodic terms of each element
    a: [T; 9], ex: [T; 5], ey: [T; 5], node: [T; 5], i: [T; 5], latitude: [T; 5],
}

impl<T: Scalar> Theory<T> for Model<T> {
    const VARIABLES: Variables = Variables::Circular(Anomaly::True);
    const TRIES: u32 = 100;
    const NAME: &str = "Eckstein-Hechler";
    fn mean_variables(_: Variables) -> Variables { Self::VARIABLES }

    fn new(mean: FieldOrbit<T>, field: &Zonal, mu: T, _: T) -> Result<Self, Error> {
        let [a, _, _, i, ..] = mean.values;
        let [c20, c30, c40, c50, c60] = field.c;
        let q = T::from(field.radius) / a;
        let mut power = q * q;
        let g2 = power * c20;
        let mut next = |c: f64| { power = power * q; power * c };
        let (g3, g4, g5, g6) = (next(c30), next(c40), next(c50), next(c60));

        let (s1, c1) = i.sin_cos();
        let s2 = s1 * s1;
        let s4 = s2 * s2;
        let s6 = s2 * s4;
        if s2.value() < 1.0e-10 { return Err(Error::new(Orekit::AlmostEquatorialOrbit, [i.value().to_degrees().into()])); }
        if (s2.value() - 4.0 / 5.0).abs() < 1.0e-3 { return Err(Error::new(Orekit::AlmostCriticallyInclinedOrbit, [i.value().to_degrees().into()])); }
        let e = mean.get(Element::Eccentricity)?.value();
        if e > 0.1 { return Err(Error::new(Orekit::TooLargeEccentricityForPropagationModel, [e.into()])); }

        // secular terms
        let rdpom = g2 * -0.75 * (s2 * -5.0 + 4.0);
        let rdpomp = g4 * 7.5 * (s2 * (-31.0 / 8.0) + 1.0 + s4 * (49.0 / 16.0)) - g6 * 13.125 * (T::ONE - s2 * 8.0 + s4 * (129.0 / 8.0) - s6 * (297.0 / 32.0));
        let q = T::from(3.0) / (rdpom * 32.0);
        let eps1 = q * g4 * s2 * (s2 * -35.0 + 30.0) - q * 175.0 * g6 * s2 * (s2 * -3.0 + s4 * 2.0625 + 1.0);
        let q = s1 * 3.0 / (rdpom * 8.0);
        let eps2 = q * g3 * (s2 * -5.0 + 4.0) - q * g5 * (s2 * -35.0 + s4 * 26.25 + 10.0);
        let node_rate = c1 * (g2 * 1.50 - g2 * 2.25 * g2 * (s2 * (-19.0 / 6.0) + 2.5) + g4 * 0.9375 * (s2 * 7.0 - 4.0) + g6 * 3.28125 * (s2 * -9.0 + 2.0 + s4 * 8.25));
        let rdl = g2 * -1.50 * (s2 * -4.0 + 3.0) + 1.0;
        let latitude_rate = rdl + g2 * 2.25 * (g2 * (s2 * (-263.0 / 12.0) + 9.0 + s4 * (341.0 / 24.0)))
            + g4 * (15.0 / 16.0) * (s2 * -31.0 + 8.0 + s4 * 24.5)
            + g6 * (105.0 / 32.0) * (s2 * 25.0 + -10.0 / 3.0 - s4 * 48.75 + s6 * 27.5);

        // periodic terms
        let qq = g2 / rdl * -1.5;
        let qa = g2 * 0.75 * g2 * s2;
        let qb = g4 * 0.25 * s2;
        let qc = g6 * (105.0 / 16.0) * s2;
        let qd = g3 * -0.75 * s1;
        let qe = g5 * 3.75 * s1;
        let kh = T::from(0.375) / rdpom;
        let (third, fourth) = (qq * (7.0 / 12.0) * s2, qq * (17.0 / 8.0) * s2);
        let q = -(c1 * qq);
        let p = qq * 0.5 * s1 * c1;
        Ok(Self {
            n: (mu / a).sqrt() / a, perigee_rate: [rdpom, rdpomp], node_rate, latitude_rate, eps1, eps2, kh, kl: kh / s1,
            a: [
                qq * (s2 * -3.5 + 2.0),
                qq * (s2 * -2.5 + 2.0),
                qd * (s2 * -5.0 + 4.0) + qe * (s4 * 2.625 + s2 * -3.5 + 1.0),
                qq * s2 + qa * 7.0 * (s2 * -3.0 + 2.0) + qb * (s2 * -17.5 + 15.0) + qc * (s2 * 3.0 - 1.0 - s4 * (33.0 / 16.0)),
                qq * 3.5 * s2,
                qd * (5.0 / 3.0) * s2 + qe * (7.0 / 6.0) * s2 * (s2 * -1.125 + 1.0),
                qa * s2 + qb * 4.375 * s2 + qc * 0.75 * (s4 * 1.1 - s2),
                qe * (21.0 / 80.0) * s4,
                qc * (-11.0 / 80.0) * s4,
            ],
            ex: [qq * (s2 * -1.25 + 1.0), qq * 0.5 * (s2 * -5.0 + 3.0), qq * (s2 * -1.5 + 2.0), third, fourth],
            ey: [qq * (s2 * -1.75 + 1.0), qq * (s2 * -3.0 + 1.0), qq * (s2 * 2.0 - 1.5), third, fourth],
            node: [q * 3.5, q * -2.5, q * -0.5, q * (7.0 / 6.0), g3 * c1 * (s2 * -15.0 + 4.0) - g5 * 2.5 * c1 * (s2 * -42.0 + 4.0 + s4 * 52.5)],
            i: [p, -p, p, p * (7.0 / 3.0), -g3 * c1 * (s2 * -5.0 + 4.0) + g5 * 2.5 * c1 * (s2 * -14.0 + 4.0 + s4 * 10.5)],
            latitude: [
                qq * (s2 * (-77.0 / 8.0) + 7.0), qq * (s2 * (55.0 / 8.0) - 7.50), qq * (s2 * 1.25 - 0.5), qq * (s2 * (77.0 / 24.0) - 7.0 / 6.0),
                g3 * (s2 * 53.0 - 4.0 + s4 * -57.5) + g5 * 2.5 * (s2 * -96.0 + 4.0 + (s4 * 269.5 - s6 * 183.75)),
            ],
            mean,
        })
    }

    fn osculating(&self, at: &FieldEpoch<T>, mu: T) -> Result<FieldOrbit<T>, Error> {
        let values = self.elements(at)?.map(|x| T::whole(x.v));
        FieldOrbit::new(FieldElements { variables: Variables::Circular(Anomaly::Mean), values }, *at, mu)
    }
    /// Its velocity and acceleration are the derivatives of the position.
    fn orbit(&self, at: &FieldEpoch<T>, mu: T) -> Result<FieldOrbit<T>, Error> { FieldOrbit::from_place(Variables::Cartesian, self.place(at)?, *at, mu) }
}

impl<T: Scalar> Model<T> {
    /// Osculating a, ex, ey, i, node and mean latitude argument, with their rates.
    fn elements(&self, at: &FieldEpoch<T>) -> Result<[Derivative2<T::Part>; 6], Error> {
        type By<T> = Derivative2<<T as Scalar>::Part>;
        let [a, ex, ey, i, node, _] = self.mean.values;
        let latitude = self.mean.angle(Anomaly::Mean)?;
        let Self { eps1, eps2, .. } = *self;
        let n = Derivative2::<T::Part>::variable(at.since(&self.mean.at).part()).times(self.n.part());
        let turn = n.times((self.perigee_rate[0] + self.perigee_rate[1]).part());
        let (cx, sx) = (Scalar::cos(turn), Scalar::sin(turn));
        let more = |x: By<T>, c: T| Derivative2 { v: x.v + c.part(), ..x };
        let exm = cx.times(ex.part()) + sx.times((eps2 - (T::ONE - eps1) * ey).part());
        let eym = more(sx.times(((eps1 + 1.0) * ex).part()) + cx.times((ey - eps2).part()), eps2);
        let angle = |start: T, rate: T| Derivative2 { v: normalize_angle(start + rate * T::whole(n.v), T::from(PI)).part(), d: (rate * self.n).part(), dd: T::Part::ZERO };
        let (node, latitude) = (angle(node, self.node_rate), angle(latitude, self.latitude_rate));

        let (c1, s1) = (Scalar::cos(latitude), Scalar::sin(latitude));
        let next = |(c, s): (By<T>, By<T>)| (c * c1 - s * s1, c * s1 + s * c1);
        let (c2, s2) = next((c1, s1));
        let (c3, s3) = next((c2, s2));
        let (c4, s4) = next((c3, s3));
        let (c5, s5) = next((c4, s4));
        let c6 = c5 * c1 - s5 * s1;
        let (qh, ql) = (Derivative2 { v: eym.v - eps2.part(), ..eym }.times(self.kh.part()), exm.times(self.kl.part()));
        let (xc1, xs1, yc1, ys1) = (exm * c1, exm * s1, eym * c1, eym * s1);
        let (xc2, xs2, yc2, ys2) = (exm * c2, exm * s2, eym * c2, eym * s2);
        let (xc3, xs3, yc3, ys3) = (exm * c3, exm * s3, eym * c3, eym * s3);
        let (xc4, xs4, yc4, ys4) = (exm * c4, exm * s4, eym * c4, eym * s4);
        let sum = |x: &[By<T>], k: &[T]| x[1..].iter().zip(&k[1..]).fold(x[0].times(k[0].part()), |sum, (x, k)| sum + x.times(k.part()));
        Ok([
            (sum(&[xc1, ys1, s1, c2, xc3 + ys3, s3, c4, s5, c6], &self.a) + 1.0).times(a.part()),
            sum(&[c1, xc2, ys2, c3, xc4 + ys4], &self.ex) + exm,
            sum(&[s1, xs2, yc2, s3, xs4 - yc4], &self.ey) + eym,
            more(sum(&[ys1, xc1, c2, xc3 + ys3, qh], &self.i), i),
            sum(&[xs1, yc1, s2, yc3 - xs3, ql], &self.node) + node,
            sum(&[xs1, yc1, s2, xs3 - yc3, ql], &self.latitude) + latitude,
        ])
    }

    fn place(&self, at: &FieldEpoch<T>) -> Result<FieldPlace<T>, Error> {
        let [a, ex, ey, i, node, latitude] = self.elements(at)?;
        let (co, so, ci, si) = (Scalar::cos(node), Scalar::sin(node), Scalar::cos(i), Scalar::sin(i));
        let eccentric = eccentric::<T>(latitude, ex, ey);
        let (c, s) = (Scalar::cos(eccentric), Scalar::sin(eccentric));
        let (ex2, ey2, exy) = (ex.square(), ey.square(), ex * ey);
        let beta = ((-(ex2 + ey2 - 1.0)).sqrt() + 1.0).inverse();
        let (bx2, by2, bxy) = (beta * ex2, beta * ey2, beta * exy);
        let x = a * (bxy * s - (ex + (by2 - 1.0) * c));
        let y = a * (bxy * c - (ey + (bx2 - 1.0) * s));
        let p = [x * co - y * (ci * so), x * so + y * (ci * co), y * si];
        let part = |f: fn(&Derivative2<T::Part>) -> T::Part| Triple(from_fn(|i| T::whole(f(&p[i]))));
        Ok(FieldPlace { position: part(|x| x.v), velocity: part(|x| x.d), acceleration: part(|x| x.dd) })
    }
}

/// The eccentric latitude argument.
fn eccentric<T: Scalar>(mean: Derivative2<T::Part>, ex: Derivative2<T::Part>, ey: Derivative2<T::Part>) -> Derivative2<T::Part> {
    let zero = Derivative2::fixed(T::Part::ZERO);
    let (mut all, mut above) = (mean, zero);
    let (mut c, mut s) = (Scalar::cos(all), Scalar::sin(all));
    for _ in 0..50 {
        let f2 = ex * s - ey * c;
        let f1 = Derivative2::fixed(T::Part::ONE) - ex * c - ey * s;
        let f0 = above - f2;
        let f12 = f1 * 2.0;
        let shift = f0 * f12 / (f1 * f12 - f0 * f2);
        above = above - shift;
        all = mean + above;
        (c, s) = (Scalar::cos(all), Scalar::sin(all));
        if shift.v.value().abs() <= 1.0e-12 || shift.v.value().is_nan() { break; }
    }
    all
}

