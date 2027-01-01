//! Derivatives of orbital elements by position and velocity, whose terms are added in the order of Orekit's classes with derivatives.
use super::elements::north;
use super::FieldOrbit;
use crate::coordinates::Triple;
use crate::errors::{Error, Hipparchus};
use crate::math::scalar::Scalar;
use crate::orbits::Anomaly;
use crate::propagation::Variables;
use std::array::from_fn;

pub(super) type Rows<T> = [[T; 6]; 6];

pub(super) fn identity<T: Scalar>() -> Rows<T> { from_fn(|i| from_fn(|j| if i == j { T::ONE } else { T::ZERO })) }

fn row<T: Copy>(Triple([a, b, c]): Triple<T>, Triple([d, e, f]): Triple<T>) -> [T; 6] { [a, b, c, d, e, f] }

/// Derivatives of the components of the momentum by a vector: those by the position from the velocity, and the opposite of those by the velocity from the position.
fn momentum_slopes<T: Scalar>(Triple([x, y, z]): Triple<T>) -> [Triple<T>; 3] { [Triple([T::ZERO, z, -y]), Triple([-z, T::ZERO, x]), Triple([y, -x, T::ZERO])] }
fn momentum_slopes_back<T: Scalar>(Triple([x, y, z]): Triple<T>) -> [Triple<T>; 3] { [Triple([T::ZERO, -z, y]), Triple([z, T::ZERO, -x]), Triple([-y, x, T::ZERO])] }

impl<T: Scalar> FieldOrbit<T> {
    /// Derivatives of the elements with this kind of angle by position and velocity, one row for each element; for Cartesian variables, of these themselves.
    /// Kepler's equation may have no solution.
    pub fn jacobian(&self, kind: Anomaly) -> Result<[[T; 6]; 6], Error> {
        let [p, v] = if self.variables == Variables::Cartesian { return Ok(identity()) } else { self.motion()? };
        let open = !self.is_elliptical();
        let mut rows = match self.variables {
            Variables::Circular(_) => self.circular_rows(p, v),
            Variables::Equinoctial(_) => self.equinoctial_rows(p, v)?,
            _ if open => self.hyperbolic_rows(p, v),
            _ => self.elliptic_rows(p, v),
        };
        if kind == Anomaly::Mean { return Ok(rows); }
        let [_, ex, ey, ..] = self.values;
        let eccentric = self.angle(Anomaly::Eccentric)?;
        if let Variables::Keplerian(_) = self.variables {
            let e = ex;
            let (s, c) = if open { (Scalar::sinh(eccentric), Scalar::cosh(eccentric)) } else { eccentric.sin_cos() };
            let near = if open { e * c - 1.0 } else { -e * c + 1.0 }.inverse();
            rows[5] = from_fn(|j| { let x = s * rows[1][j]; near * if open { rows[5][j] - x } else { rows[5][j] + x } });
            if kind == Anomaly::Eccentric { return Ok(rows); }
            let (width, near) = if open { ((e.square() - 1.0).sqrt(), near) } else { ((-e.square() + 1.0).sqrt(), (-(e * c) + 1.0).inverse()) };
            let (slope, by_e) = (width * near, s * near / width);
            rows[5] = from_fn(|j| { let (x, y) = (slope * rows[5][j], by_e * rows[1][j]); if open { x - y } else { x + y } });
            return Ok(rows);
        }
        let (s, c) = eccentric.sin_cos();
        let near = T::ONE / (T::ONE - ex * c - ey * s);
        rows[5] = from_fn(|j| near * (rows[5][j] + s * rows[1][j] - c * rows[2][j]));
        if kind == Anomaly::Eccentric { return Ok(rows); }
        let circular = matches!(self.variables, Variables::Circular(_));
        let (es, ec) = (ex * s - ey * c, ex * c + ey * s);
        let e2 = if circular { ex * ex + ey * ey } else { ex.square() + ey.square() };
        let width = (T::ONE - e2).sqrt();
        let more = if circular { T::ONE + width } else { width + 1.0 };
        let d = more - ec;
        let t = (d * d + es * es) / 2.0;
        let by_ex = (ex * es / width - ey + s * more) / t;
        let by_ey = (ey * es / width + ex - c * more) / t;
        let slope = (t + (ec * more - e2)) / t;
        rows[5] = from_fn(|j| slope * rows[5][j] + by_ex * rows[1][j] + by_ey * rows[2][j]);
        Ok(rows)
    }

    /// Keplerian elements of an ellipse with the mean anomaly.
    #[inline(never)]
    fn elliptic_rows(&self, p: Triple<T>, v: Triple<T>) -> Rows<T> {
        let ([a, e, i, w, ..], mu, north) = (self.values, self.mu, north());
        let ([px, py, pz], [vx, vy, vz], [mx, my, mz]) = (p.0, v.0, p.cross(v).0);
        let (v2, r2) = (v.norm_sq(), p.norm_sq());
        let r = r2.sqrt();
        let r3 = r * r2;
        let (sma, soa) = ((a * mu).sqrt(), (a / mu).sqrt());
        let (a2, twice) = (a.square(), a * 2.0);
        let open = -e.square() + 1.0;
        let rec = open.sqrt().inverse();
        let ((si, ci), (sw, cw)) = (i.sin_cos(), w.sin_cos());
        let pv = p.dot(v);
        let c = (a - r) / (a * e);
        let s = pv / (e * sma);
        let half = (mu / 2.0).inverse();
        let a_p = p.by(a2 * 2.0 / r3);
        let a_v = v.scale(a2 * half);
        let factor = pv / twice;
        let e_p = Triple::sum([c * v2 / (r * mu), s / sma, -factor * s / sma], [p, v, a_p]);
        let e_v = Triple::sum([s / sma, c * half * r, -factor * s / sma], [p, v, a_v]);
        let ce = c / (e * sma);
        let anomaly_p = Triple::sum([-s * v2 / (e * r * mu), ce, -factor * ce], [p, v, a_p]);
        let anomaly_v = Triple::sum([s * -2.0 * r / (e * mu), ce, -factor * ce], [v, p, a_v]);
        let s1 = -s * pz / r - c * vz * soa;
        let s2 = -c * pz / r3;
        let s3 = s * vz / (sma * -2.0);
        let t1 = rec * (c * pz / r - s * vz * soa);
        let t2 = rec * (-s * pz / r3);
        let t3 = rec * (c - e) * vz / (sma * 2.0);
        let t4 = rec * (e * si * cw * rec - vz * soa);
        let s_p = Triple::sum([c / r, s1, s2, s3], [north, anomaly_p, p, a_p]);
        let s_v = Triple::sum([-s * soa, s1, s3], [north, anomaly_v, a_v]);
        let t_p = north.by(rec * s / r) + Triple::sum([t1, t2, t3, t4], [anomaly_p, p, a_p, e_p]);
        let t_v = Triple::sum([rec * (c - e) * soa, t1, t3, t4], [north, anomaly_v, a_v, e_v]);
        let i1 = -si * rec / sma;
        let i2 = -i1 * mz / twice;
        let i3 = i1 * mz * e / open;
        let (i4, i5) = (ci * sw, ci * cw);
        let i_p = Triple::sum([i1, i2, i3, i4], [Triple([vy, -vx, T::ZERO]), a_p, e_p, s_p]) + t_p.by(i5);
        let i_v = Triple::sum([i1, i2, i3, i4], [Triple([-py, px, T::ZERO]), a_v, e_v, s_v]) + t_v.by(i5);
        let of_w = [cw / si, -sw / si];
        let node = (a * mu * open * si * si).inverse();
        let of_node = [-node * my, node * mx];
        let of_m = [r / a, -s];
        [row(a_p.by(T::ONE), a_v.by(T::ONE)), row(e_p.by(T::ONE), e_v.by(T::ONE)), row(i_p, i_v), row(Triple::sum(of_w, [s_p, t_p]), Triple::sum(of_w, [s_v, t_v])),
            row(Triple::sum(of_node, [Triple([T::ZERO, vz, -vy]), Triple([-vz, T::ZERO, vx])]), Triple::sum(of_node, [Triple([T::ZERO, -pz, py]), Triple([pz, T::ZERO, -px])])),
            row(Triple::sum(of_m, [anomaly_p, e_p]), Triple::sum(of_m, [anomaly_v, e_v]))]
    }

    /// Keplerian elements of a hyperbola with the mean anomaly.
    #[inline(never)]
    fn hyperbolic_rows(&self, p: Triple<T>, v: Triple<T>) -> Rows<T> {
        let ([a, e, i, ..], mu, momentum) = (self.values, self.mu, p.cross(v));
        let ([x, y, z], [mx, my, mz]) = (p.0, momentum.0);
        let r2 = p.norm_sq();
        let r = r2.sqrt();
        let r3 = r * r2;
        let size = -a;
        let sma = (size * mu).sqrt();
        let a2 = a.square();
        let (si, ci) = i.sin_cos();
        let pv = p.dot(v);
        let a_p = p.by(a2 * -2.0 / r3);
        let a_v = v.scale(a2 * -2.0 / mu);
        let m = momentum.norm();
        let rec = m.inverse();
        let ([xp, yp, zp], [xv, yv, zv]) = (momentum_slopes(v), momentum_slopes_back(p));
        let m_p = Triple::sum([mx * rec, my * rec, mz * rec], [xp, yp, zp]);
        let m_v = Triple::sum([mx * rec, my * rec, mz * rec], [xv, yv, zv]);
        let m_mu = m / mu;
        let (p_p, p_v) = (m_p.by(m_mu * 2.0), m_v.by(m_mu * 2.0));
        let q = m * m_mu;
        let by_q = (size * 2.0 * e).inverse();
        let of_e = [by_q, -q / size * by_q];
        let c1 = (m * si).inverse();
        let of_i = [ci * c1, -c1];
        let w1 = y * rec;
        let w2 = -x * rec;
        let w3 = -(mx * w1 + my * w2);
        let w4 = w3 * rec;
        let w5 = (-(r2 * si * si)).inverse();
        let (w6, w7) = (z * w5, w3 * w5);
        let ac_p = Triple::sum([w1, w2, w4, rec], [xp, yp, m_p, Triple([-my, mx, T::ZERO])]);
        let ac_v = Triple::sum([w1, w2, w4], [xv, yv, m_v]);
        let po_p = Triple::sum([w6, w7], [ac_p, north()]);
        let po_v = ac_v.by(w6);
        let re2 = r2 * e.square();
        let c = (q - r) / re2;
        let s = pv * m_mu / re2;
        let re_p = Triple::sum([m_mu, pv / mu], [v, m_p]);
        let re_v = Triple::sum([m_mu, pv / mu], [p, m_v]);
        let true_p = Triple::sum([-s, c, s / r], [p_p, re_p, p]);
        let true_v = Triple::sum([-s, c], [p_v, re_v]);
        let of_w = [T::ONE, -T::ONE];
        let c0 = c1.square();
        let of_node = [mx * c0, -my * c0];
        let s2a = pv / (size * 2.0);
        let b = (m.square() + size * mu).sqrt().inverse();
        let sb = pv * b;
        let u_p = Triple::sum([sma.inverse(), -s2a / sma], [v, a_p]);
        let u_v = Triple::sum([sma.inverse(), -s2a / sma], [p, a_v]);
        let b_p = Triple::sum([b * (mu / 2.0), m * b], [a_p, m_p]);
        let b_v = Triple::sum([b * (mu / 2.0), m * b], [a_v, m_v]);
        let c_p = Triple::sum([b, -sb * b], [v, b_p]);
        let c_v = Triple::sum([b, -sb * b], [p, b_v]);
        let of_m = [T::ONE, -e / (r / size + 1.0)];
        [row(a_p.by(-T::ONE), a_v.by(-T::ONE)), row(Triple::sum(of_e, [p_p, a_p]), Triple::sum(of_e, [p_v, a_v])), row(Triple::sum(of_i, [m_p, zp]), Triple::sum(of_i, [m_v, zv])),
            row(Triple::sum(of_w, [po_p, true_p]), Triple::sum(of_w, [po_v, true_v])), row(Triple::sum(of_node, [yp, xp]), Triple::sum(of_node, [yv, xv])),
            row(Triple::sum(of_m, [u_p, c_p]), Triple::sum(of_m, [u_v, c_v]))]
    }

    /// Equinoctial elements with the mean longitude argument.
    #[inline(never)]
    fn equinoctial_rows(&self, p: Triple<T>, v: Triple<T>) -> Result<Rows<T>, Error> {
        let ([a, ex, ey, hx, hy, _], mu) = (self.values, self.mu);
        let r2 = p.norm_sq();
        let r3 = r2.sqrt() * r2;
        let sma = (a * mu).sqrt();
        let a2 = a.square();
        let width = (T::ONE - (ex.square() + ey.square())).sqrt();
        let beta = T::ONE / (width + 1.0);
        let ratio = width * beta;
        let (hx2, hy2, hxhy) = (hx.square(), hy.square(), hx * hy);
        let f = Triple([hx2 - hy2 + 1.0, hxhy * 2.0, hy * -2.0]).unit().ok_or(Hipparchus::CannotNormalizeAZeroNormVector)?;
        let g = Triple([hxhy * 2.0, hy2 + 1.0 - hx2, hx * 2.0]).unit().ok_or(Hipparchus::CannotNormalizeAZeroNormVector)?;
        let w = p.cross(v).unit().ok_or(Hipparchus::CannotNormalizeAZeroNormVector)?;
        let (x, y, dx, dy) = (p.dot(f), p.dot(g), v.dot(f), v.dot(g));
        let c1 = a / (sma * width);
        let c2 = a * sma * beta / r3;
        let c3 = sma / (r3 * width);
        let by_ex = Triple::sum([c1 * dx * dy - c2 * ey * x - c3 * x * y, -c1 * dx * dx - c2 * ey * y + c3 * x * x], [f, g]);
        let by_ey = Triple::sum([c1 * dy * dy + c2 * ex * x - c3 * y * y, -c1 * dx * dy + c2 * ex * y + c3 * x * y], [f, g]);
        let a_p = p.by(a2 * 2.0 / r3);
        let a_v = v.by(a2 * 2.0 / mu);
        let d1 = -a * ratio / r3;
        let d2 = (hy * dx - hx * dy) / (sma * width);
        let d3 = (hx * y - hy * x) / sma;
        let ex_v = Triple::sum([(x * 2.0 * dy - dx * y) / mu, -y * dy / mu, -ey * d3 / width], [g, f, w]);
        let ey_v = Triple::sum([(dx * 2.0 * y - x * dy) / mu, -x * dx / mu, ex * d3 / width], [f, g, w]);
        let h = (hx2 + 1.0 + hy2) / (sma * 2.0 * width);
        let l = -ratio / sma;
        Ok([row(a_p.by(T::ONE), a_v.by(T::ONE)), row(Triple::sum([ex * d1, -ey * d2, width / sma], [p, w, by_ey]), ex_v.by(T::ONE)),
            row(Triple::sum([ey * d1, ex * d2, -width / sma], [p, w, by_ex]), ey_v.by(T::ONE)), row(w.by(-h * dx), w.by(h * x)), row(w.by(-h * dy), w.by(h * y)),
            row(Triple::sum([-T::ONE / sma, d2, l * ex, l * ey], [v, w, by_ex, by_ey]), Triple::sum([T::from(-2.0) / sma, ex * beta, -ey * beta, d3], [p, ey_v, ex_v, w]))])
    }

    /// Circular elements with the mean latitude argument.
    #[inline(never)]
    fn circular_rows(&self, p: Triple<T>, v: Triple<T>) -> Rows<T> {
        let ([a, ex, ey, i, node, _], mu) = (self.values, self.mu);
        let [x, y, z] = p.0;
        let pv = p.dot(v);
        let r2 = p.norm_sq();
        let r = r2.sqrt();
        let v2 = v.norm_sq();
        let rec_ma = T::ONE / (a * mu).sqrt();
        let (a_r, a_r2, a2) = (a / r, a / r2, a.square());
        let e2 = ex.square() + ey.square();
        let width = (-e2 + 1.0).sqrt();
        let beta = (width + 1.0).inverse();
        let ec = -(r / a) + 1.0;
        let es = pv * rec_ma;
        let ((si, ci), (sn, cn)) = (i.sin_cos(), node.sin_cos());
        let n_p = Triple::sum([v2, -pv], [p, v]);
        let n_v = Triple::sum([r2, -pv], [v, p]);
        let rec = p.cross(v).norm().inverse();
        let rec2 = rec * rec;
        let of_w = [-rec2 * sn * si, rec2 * cn * si, -rec2 * ci];
        let ([xp, yp, zp], [xv, yv, zv]) = (momentum_slopes(v), momentum_slopes_back(p));
        let [wx_p, wy_p, wz_p] = [(xp, of_w[0]), (yp, of_w[1]), (zp, of_w[2])].map(|(m, k)| Triple::sum([rec, k], [m, n_p]));
        let [wx_v, wy_v, wz_v] = [(xv, of_w[0]), (yv, of_w[1]), (zv, of_w[2])].map(|(m, k)| Triple::sum([rec, k], [m, n_v]));
        let of_i = [sn * ci, -cn * ci, -si];
        let of_node = [sn / si, cn / si];
        let u = x * cn + y * sn;
        let cv = -x * sn + y * cn;
        let w = cv * ci + z * si;
        let of_u = [cv * cn / si, cv * sn / si];
        let u_p = Triple::sum([of_u[0], of_u[1], T::ONE], [wx_p, wy_p, Triple([cn, sn, T::ZERO])]);
        let u_v = Triple::sum(of_u, [wx_v, wy_v]);
        let of_v = [-u * cn * ci / si + sn * z, -u * sn * ci / si - cn * z, cv];
        let v_p = Triple::sum([of_v[0], of_v[1], cv, T::ONE], [wx_p, wy_p, wz_p, Triple([-sn * ci, cn * ci, si])]);
        let v_v = Triple::sum(of_v, [wx_v, wy_v, wz_v]);
        let c1 = a_r2 * -2.0 * es * rec_ma;
        let c1_p = Triple::sum([a_r2 * (es * es * 2.0 + 1.0 - ec) / r2, c1], [p, v]);
        let c1_v = Triple::sum([c1, T::from(2.0) / mu], [p, v]);
        let rest = -e2 + 1.0;
        let c2 = a_r2 * (rest - es * es) * rec_ma / width;
        let c2_p = Triple::sum([a_r2 * es * (es * es - rest) / (r2 * width), c2], [p, v]);
        let c2_v = Triple::sum([c2, es / (width * mu)], [p, v]);
        let f1 = a_r2 * (ec - e2);
        let f2 = a_r2 * width * es;
        let ex_p = Triple::sum([u, w, f1, f2], [c1_p, c2_p, u_p, v_p]);
        let ex_v = Triple::sum([u, w, f1, f2], [c1_v, c2_v, u_v, v_v]);
        let ey_p = Triple::sum([w, -u, f1, -f2], [c1_p, c2_p, v_p, u_p]);
        let ey_v = Triple::sum([w, -u, f1, -f2], [c1_v, c2_v, v_v, u_v]);
        let cl = u / a + ex - es * beta * ey;
        let sl = w / a + ey + es * beta * ex;
        let m1 = beta * ec;
        let m2 = -(m1 * ec) + 1.0;
        let m3 = u * ey - w * ex + es * beta * (u * ex + w * ey);
        let m4 = -sl + cl * es * beta;
        let m5 = cl + sl * es * beta;
        let kk = (m3 * 2.0 / r + a_r * es + m1 * es * (m1 + 1.0 - (a_r + 1.0) * m2) / width) / r2;
        let jj = (m1 * m2 / width - 1.0) * rec_ma;
        let mm = (m3 * 2.0 + es * a + m1 * es * r * (ec * beta * 2.0 - a_r * m2) / width) / mu;
        let last = [-sl / a, cl / a];
        [row(p.by(a_r * 2.0 * a_r2), v.by(a2 * (mu / 2.0).inverse())), row(ex_p.by(T::ONE), ex_v.by(T::ONE)), row(ey_p.by(T::ONE), ey_v.by(T::ONE)),
            row(Triple::sum(of_i, [wx_p, wy_p, wz_p]), Triple::sum(of_i, [wx_v, wy_v, wz_v])), row(Triple::sum(of_node, [wy_p, wx_p]), Triple::sum(of_node, [wy_v, wx_v])),
            row(Triple::sum([kk, jj, m4, m5], [p, v, ex_p, ey_p]) + Triple::sum(last, [u_p, v_p]), Triple::sum([jj, mm, m4, m5], [p, v, ex_v, ey_v]) + Triple::sum(last, [u_v, v_v]))]
    }
}
