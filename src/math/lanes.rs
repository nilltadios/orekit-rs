//! Fixed-width groups of doubles that compilers turn into vector instructions on any CPU.
//!
//! Every operation works lane by lane with ordinary IEEE arithmetic, so a lane holds exactly the
//! bits the scalar code in `fast` would give. The code is plain Rust: the width only affects speed.
use super::fast;
use super::tables::{EXP_FRAC, EXP_INT, LN_MANT};
use std::array::from_fn;
use std::ops::{Add, BitAnd, BitOr, Div, Mul, Neg, Not, Sub};

/// Whether to use the copies of the hot loops compiled for AVX2. Building with `--cfg orekit_rs_portable`
/// turns them off, to test the path other CPUs take.
#[cfg(target_arch = "x86_64")]
#[inline]
pub fn has_avx2() -> bool { cfg!(not(orekit_rs_portable)) && std::arch::is_x86_feature_detected!("avx2") }

#[derive(Clone, Copy, Debug)]
#[repr(transparent)]
pub struct Lanes<const W: usize>(pub [f64; W]);

/// One all-ones or all-zeros word per lane.
#[derive(Clone, Copy, Debug)]
pub struct Mask<const W: usize>([u64; W]);

macro_rules! op {
    ($t:ident, $f:ident, $o:tt) => {
        impl<const W: usize> $t for Lanes<W> {
            type Output = Self;
            #[inline(always)] fn $f(self, r: Self) -> Self { Self(from_fn(|i| self.0[i] $o r.0[i])) }
        }
        impl<const W: usize> $t<f64> for Lanes<W> {
            type Output = Self;
            #[inline(always)] fn $f(self, r: f64) -> Self { Self(from_fn(|i| self.0[i] $o r)) }
        }
        impl<const W: usize> $t<Lanes<W>> for f64 {
            type Output = Lanes<W>;
            #[inline(always)] fn $f(self, r: Lanes<W>) -> Lanes<W> { Lanes(from_fn(|i| self $o r.0[i])) }
        }
    };
}
op!(Add, add, +);
op!(Sub, sub, -);
op!(Mul, mul, *);
op!(Div, div, /);

impl<const W: usize> From<f64> for Lanes<W> {
    #[inline(always)] fn from(v: f64) -> Self { Self::splat(v) }
}
impl<const W: usize> Neg for Lanes<W> {
    type Output = Self;
    #[inline(always)] fn neg(self) -> Self { Self(from_fn(|i| -self.0[i])) }
}
impl<const W: usize> Not for Mask<W> {
    type Output = Self;
    #[inline(always)] fn not(self) -> Self { Self(from_fn(|i| !self.0[i])) }
}
impl<const W: usize> BitAnd for Mask<W> {
    type Output = Self;
    #[inline(always)] fn bitand(self, r: Self) -> Self { Self(from_fn(|i| self.0[i] & r.0[i])) }
}
impl<const W: usize> BitOr for Mask<W> {
    type Output = Self;
    #[inline(always)] fn bitor(self, r: Self) -> Self { Self(from_fn(|i| self.0[i] | r.0[i])) }
}

impl<const W: usize> Mask<W> {
    #[inline(always)] fn from_bool(f: impl Fn(usize) -> bool) -> Self { Self(from_fn(|i| (f(i) as u64).wrapping_neg())) }
    #[inline(always)] pub fn all_set() -> Self { Self([!0; W]) }
    #[inline(always)] pub fn all(self) -> bool { self.0.iter().fold(!0, |a, b| a & b) != 0 }
    #[inline(always)] pub fn any(self) -> bool { self.0.iter().fold(0, |a, b| a | b) != 0 }
    #[inline(always)] pub fn pick(self, yes: Lanes<W>, no: Lanes<W>) -> Lanes<W> {
        Lanes(from_fn(|i| f64::from_bits(self.0[i] & yes.0[i].to_bits() | !self.0[i] & no.0[i].to_bits())))
    }
    /// Flips the sign of `x` in the selected lanes.
    #[inline(always)] fn negate(self, x: Lanes<W>) -> Lanes<W> {
        Lanes(from_fn(|i| f64::from_bits(x.0[i].to_bits() ^ self.0[i] & (1 << 63))))
    }
}

const SPLIT: f64 = 1073741824.0;
const PIO2_HI: f64 = 1.5707963267948966;
const PIO2_LO: f64 = 6.123233995736766E-17;

#[inline(always)]
fn split_hi<const W: usize>(x: Lanes<W>) -> Lanes<W> { let t = x * SPLIT; x + t - t }

#[inline(always)]
fn two_sum<const W: usize>(a: Lanes<W>, t: Lanes<W>) -> (Lanes<W>, Lanes<W>) { let c = a + t; (c, -(c - a - t)) }

impl<const W: usize> Lanes<W> {
    #[inline(always)] pub fn splat(v: f64) -> Self { Self([v; W]) }
    #[inline(always)] pub fn map(self, f: impl Fn(f64) -> f64) -> Self { Self(self.0.map(f)) }
    #[inline(always)] pub fn abs(self) -> Self { self.map(f64::abs) }
    #[inline(always)] pub fn sqrt(self) -> Self { self.map(f64::sqrt) }
    #[inline(always)] pub fn lt(self, r: Self) -> Mask<W> { Mask::from_bool(|i| self.0[i] < r.0[i]) }
    #[inline(always)] pub fn gt(self, r: Self) -> Mask<W> { Mask::from_bool(|i| self.0[i] > r.0[i]) }
    #[inline(always)] pub fn le(self, r: Self) -> Mask<W> { Mask::from_bool(|i| self.0[i] <= r.0[i]) }

    /// Truncation of values known to fit an i32.
    #[inline(always)]
    fn to_i32(self) -> [i32; W] {
        // SAFETY: callers pass finite values whose magnitude is below 2^31
        from_fn(|i| unsafe { self.0[i].to_int_unchecked::<i32>() })
    }

    #[inline(always)]
    pub fn normalize_angle(self, center: f64) -> Self {
        self - fast::TWO_PI * ((self + std::f64::consts::PI - center) / fast::TWO_PI).map(f64::floor)
    }

    /// Sine of `self + xb`, for `self` in [0, pi/2].
    #[inline(always)]
    fn sin_q(self, xb: Self) -> Self {
        let idx = (self * 8.0 + 0.5).to_i32();
        let eps = self - Lanes(from_fn(|i| idx[i] as f64)) * 0.125;
        let t: [_; W] = from_fn(|i| &fast::EIGHTH[idx[i] as usize & 15]);
        let (sa, sb) = (Lanes(from_fn(|i| t[i].sa)), Lanes(from_fn(|i| t[i].sb)));
        let (ca, cb) = (Lanes(from_fn(|i| t[i].ca)), Lanes(from_fn(|i| t[i].cb)));
        let x2 = eps * eps;
        let p = 2.479773539153719E-5 * x2 + -0.0013888888689039883;
        let p = p * x2 + 0.041666666666621166;
        let cos_eb = (p * x2 + -0.49999999999999994) * x2;
        let p = 2.7553817452272217E-6 * x2 + -1.9841269659586505E-4;
        let p = p * x2 + 0.008333333333329196;
        let p = p * x2 + -0.16666666666666666;
        let sin_ea = split_hi(eps);
        let sin_eb = p * x2 * eps + (eps - sin_ea);
        let (a, d) = two_sum(sa, ca * sin_ea);
        let b = 0.0 + d;
        let b = b + sa * cos_eb + ca * sin_eb;
        let b = b + sb + cb * sin_ea + sb * cos_eb + cb * sin_eb;
        // for xb = 0 this adds signed zeros to a non-zero sum, which changes nothing
        let v = ((ca + cb) * (1.0 + cos_eb) - (sa + sb) * (sin_ea + sin_eb)) * xb;
        let (a, d) = two_sum(a, v);
        a + (b + d)
    }

    /// (sin, cos) of every lane.
    #[inline(always)]
    pub fn sin_cos(self) -> (Self, Self) {
        let ax = self.abs();
        if !ax.le(Self::splat(3294198.0)).all() { return self.sin_cos_scalar(); }
        // Cody-Waite reduction; quadrant 0 falls out as k = 0
        let k = (ax * 0.6366197723675814).to_i32();
        let kf = -Lanes(from_fn(|i| k[i] as f64));
        let (r, e) = two_sum(ax, kf * 1.570796251296997);
        let a = kf * 7.549789948768648E-8;
        let r2 = a + r;
        let e = e + -(r2 - r - a);
        let a = kf * 6.123233995736766E-17;
        let xa = a + r2;
        let xb = e + -(xa - r2 - a);
        // k was one too large, or the argument is zero: rare, so leave it to the scalar code
        if !xa.gt(Self::splat(0.0)).all() { return self.sin_cos_scalar(); }
        let c = PIO2_HI - xa;
        let cb = -(c - PIO2_HI + xa) + (PIO2_LO - xb);
        let (s, c) = (xa.sin_q(xb), c.sin_q(cb));
        let odd = Mask::<W>::from_bool(|i| k[i] & 1 != 0);
        let upper = Mask::<W>::from_bool(|i| k[i] & 2 != 0);
        let below = Mask::<W>::from_bool(|i| self.0[i] < 0.0);
        let sin = odd.pick(c, s);
        let cos = odd.pick(s, c);
        (Mask(from_fn(|i| upper.0[i] ^ below.0[i])).negate(sin), Mask(from_fn(|i| upper.0[i] ^ odd.0[i])).negate(cos))
    }

    #[cold]
    #[inline(never)]
    fn sin_cos_scalar(self) -> (Self, Self) {
        let r = self.0.map(fast::sin_cos);
        (Self(r.map(|v| v.0)), Self(r.map(|v| v.1)))
    }

    /// Four-quadrant arctangent of `self / x`.
    #[inline(always)]
    pub fn atan2(self, x: Self) -> Self {
        let y = self;
        let r = y / x;
        let ar = r.abs();
        // ordinary ratios only; zeros, infinities, NaN and extreme values take the scalar path
        let tame = |v: Self| v.abs().gt(Self::splat(1e-280)) & v.abs().lt(Self::splat(1e280));
        if !(tame(y) & tame(x) & ar.gt(Self::splat(1e-280)) & ar.lt(Self::splat(1e16))).all() { return y.atan2_scalar(x); }
        let high = |v: Self| Lanes(from_fn(|i| f64::from_bits(v.0[i].to_bits() & 0xFFFF_FFFF_C000_0000)));
        let ra = high(r);
        let xa = high(x);
        let xb = x - xa;
        let rb = r - ra;
        let rb = rb + (y - ra * xa - ra * xb - rb * xa - rb * xb) / x;
        let (ra, rb) = two_sum(ra, rb);
        let negate = Mask::<W>::from_bool(|i| ra.0[i] < 0.0);
        let left = Mask::<W>::from_bool(|i| x.0[i] < 0.0);
        let (xa, xb) = (negate.negate(ra), negate.negate(rb));

        let small = xa.lt(Self::splat(1.0));
        let inv = small.pick(xa, 1.0 / xa);
        let g = (-1.7168146928204136 * inv * inv + 8.0) * inv;
        let idx = small.pick(g + 0.5, -g + 13.07).to_i32();
        let tta = Lanes(from_fn(|i| fast::TAN_A[idx[i] as usize & 15]));
        let ttb = Lanes(from_fn(|i| fast::TAN_B[idx[i] as usize & 15]));
        let ea = xa - tta;
        let eb = -(ea - xa + tta) + (xb - ttb);
        let (ea, eb) = two_sum(ea, eb);
        let ya = split_hi(xa);
        let xb = xb + (xb + xa - ya);
        let xa = ya;
        // gentle slope (first table entry) and general case
        let first = Mask::<W>::from_bool(|i| idx[i] == 0);
        let denom = 1.0 / (1.0 + (xa + xb) * (tta + ttb));
        let (za, zb) = two_sum(Self::splat(1.0), xa * tta);
        let (za, e) = two_sum(za, xb * tta + xa * ttb);
        let zb = zb + e + xb * ttb;
        let ya = ea / za;
        let yaa = split_hi(ya);
        let yab = ya - yaa;
        let zaa = split_hi(za);
        let zab = za - zaa;
        let yb = (ea - yaa * zaa - yaa * zab - yab * zaa - yab * zab) / za;
        let yb = yb + -ea * zb / za / za;
        let yb = yb + eb / za;
        let (ea, eb) = (first.pick(ea * denom, ya), first.pick(eb * denom, yb));

        let e2 = ea * ea;
        let p = 0.07490822288864472 * e2 - 0.09088450866185192;
        let p = p * e2 + 0.11111095942313305;
        let p = p * e2 - 0.1428571423679182;
        let p = p * e2 + 0.19999999999923582;
        let p = p * e2 - 0.33333333333333287;
        let (ya, yb) = two_sum(ea, p * e2 * ea);
        let yb = yb + eb / (1.0 + ea * ea);
        let (za, zb) = two_sum(Lanes(from_fn(|i| idx[i] as f64)) * 0.125, ya);
        let (za, e) = two_sum(za, yb);
        let zb = zb + e;
        let result = za + zb;
        // left half-plane: pi - result, in extended precision
        let rb = -(result - za - zb);
        let (pia, pib) = (PIO2_HI * 2.0, PIO2_LO * 2.0);
        let l = pia - result;
        let lb = -(l - pia + result) + (pib - rb);
        let result = left.pick(l + lb, result);
        Mask(from_fn(|i| negate.0[i] ^ left.0[i])).negate(result)
    }

    #[cold]
    #[inline(never)]
    fn atan2_scalar(self, x: Self) -> Self { Self(from_fn(|i| fast::atan2(self.0[i], x.0[i]))) }

    /// `self` to a power that is not a whole number.
    #[inline(always)]
    pub fn pow(self, y: f64) -> Self {
        // ordinary values only: no zeros, subnormals or results out of range
        if !(self.gt(Self::splat(1e-20)) & self.lt(Self::splat(1e20))).all() || !(y.abs() > 1e-10 && y.abs() < 10.0) || y.trunc() == y { return self.pow_scalar(y); }
        let bits = self.0.map(f64::to_bits);
        let word = |table: &'static [[u64; 2]], i: [usize; W], k: usize| Lanes(from_fn(|j| f64::from_bits(table[i[j]][k])));
        // logarithm, as a pair
        let row = bits.map(|b| (b >> 42) as usize & 0x3ff);
        let (ma, mb) = (word(&LN_MANT, row, 0), word(&LN_MANT, row, 1));
        let numer = Lanes(bits.map(|b| (b & 0x3ff_ffff_ffff) as i64 as f64));
        let denom = Lanes(bits.map(|b| f64::from_bits(b & 0x000f_fc00_0000_0000 | 0x4330_0000_0000_0000)));
        let eps = numer / denom;
        let xa = split_hi(eps);
        let xb = eps - xa;
        let xb = xb + (numer - xa * denom - xb * denom) / denom;
        let mul = |ya: Self, yb: Self| (ya * xa, ya * xb + yb * xa + yb * xb);
        let resplit = |a: Self, b: Self| { let y = split_hi(a); (y, a - y + b) };
        let [last @ .., top] = &fast::LN_HI_PREC;
        let (mut ya, mut yb) = (Self::splat(top[0]), Self::splat(top[1]));
        for k in last.iter().rev() {
            let (a, b) = mul(ya, yb);
            let (y, z) = resplit(a, b);
            (ya, yb) = resplit(y + k[0], z + k[1]);
        }
        let (a, b) = mul(ya, yb);
        let (za, zb) = two_sum(a, b);
        let e = Lanes(bits.map(|b| ((b >> 52) as i32 - 1023) as f64));
        let (mut la, mut lb) = (0.693147063255310059 * e, Self::splat(0.0));
        for t in [ma, za, 1.17304635250823482e-7 * e, mb, zb] {
            let (s, d) = two_sum(la, t);
            la = s;
            lb = lb + d;
        }
        // times the exponent
        let hi = split_hi(la);
        let lb = lb + (la - hi);
        let y_hi = split_hi(Lanes([y])).0[0];
        let y_lo = y - y_hi;
        let (x, e) = two_sum(hi * y_hi, hi * y_lo + lb * y_hi + lb * y_lo);
        let z = 1.0 / 120.0 * e + 1.0 / 24.0;
        let z = z * e + 1.0 / 6.0;
        let z = z * e + 0.5;
        let extra = (z * e + 1.0) * e;
        // exponential
        let int = x.to_i32();
        let int: [i32; W] = from_fn(|i| int[i] - (x.0[i] < 0.0) as i32);
        let whole = Lanes(int.map(|i| i as f64));
        let frac = ((x - whole) * 1024.0).to_i32();
        let (i, f) = (int.map(|i| (750 + i) as usize), frac.map(|f| f as usize));
        let ((ia, ib), (fa, fb)) = ((word(&EXP_INT, i, 0), word(&EXP_INT, i, 1)), (word(&EXP_FRAC, f, 0), word(&EXP_FRAC, f, 1)));
        let eps = x - (whole + Lanes(frac.map(|f| f as f64)) / 1024.0);
        let z = 0.04168701738764507 * eps + 0.1666666505023083;
        let z = z * eps + 0.5000000000042687;
        let z = z * eps + 1.0;
        let z = z * eps + -3.940510424527919E-20;
        let ta = ia * fa;
        let tb = ia * fb + ib * fa + ib * fb;
        let tc = tb + ta;
        // an `extra` of zero adds nothing
        tc * extra * z + tc * extra + tc * z + tb + ta
    }

    #[cold]
    #[inline(never)]
    fn pow_scalar(self, y: f64) -> Self { self.map(|x| fast::pow(x, y)) }
}

/// Accurate a*x + b*y, the lane version of `vector::linear_combination`.
#[inline(always)]
pub fn sum_of_products<const W: usize>(a: Lanes<W>, x: impl Into<Lanes<W>>, b: Lanes<W>, y: impl Into<Lanes<W>>) -> Lanes<W> {
    let (x, y) = (x.into(), y.into());
    let top = |v: Lanes<W>| Lanes(from_fn(|i| f64::from_bits(v.0[i].to_bits() & (!0u64 << 27))));
    let product = |a: Lanes<W>, b: Lanes<W>| {
        let (ah, bh) = (top(a), top(b));
        let (al, bl) = (a - ah, b - bh);
        let p = a * b;
        (p, al * bl - (((p - ah * bh) - al * bh) - ah * bl))
    };
    let ((p, pl), (q, ql)) = (product(a, x), product(b, y));
    let s = p + q;
    let t = s - q;
    let r = s + ((pl + ql) + ((q - (s - t)) + (p - t)));
    let plain = Mask::<W>::from_bool(|i| r.0[i] == 0.0 || r.0[i].is_nan());
    plain.pick(p + q, r)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn powers_match_the_scalar_function() {
        let mut state = 7u64;
        let mut next = || { state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407); (state >> 11) as f64 / (1u64 << 53) as f64 };
        for i in 0..200_000 {
            let x: [f64; 4] = from_fn(|j| match (i + j) % 5 { 0 => fast::exp(60.0 * next() - 30.0), 1 => 1.0 + (next() - 0.5) * 1e-6, 2 => (next() * 50.0).floor(), _ => 2000.0 * next() });
            let y = [2.5, 0.25, -1.7, 1.0 / 3.0][i % 4];
            let (got, want) = (Lanes(x).pow(y).0, x.map(|x| fast::pow(x, y)));
            assert_eq!(got.map(f64::to_bits), want.map(f64::to_bits), "{x:?} to the {y}");
        }
    }

    #[test]
    fn angles_match_the_scalar_function() {
        for i in 0..400_000 {
            let x: [f64; 4] = from_fn(|j| (f64::from(i) + 0.25 * j as f64) * 1e-5 - 2.0);
            for y in [1.0, -0.3] {
                let (got, want) = (Lanes::splat(y).atan2(Lanes(x)).0, x.map(|x| fast::atan2(y, x)));
                assert_eq!(got.map(f64::to_bits), want.map(f64::to_bits), "{y} and {x:?}");
            }
        }
    }

    #[test]
    fn equal_numbers_are_not_less() {
        let (a, b) = (Lanes([1.0, 1.0, 2.0, f64::NAN]), Lanes([1.0, 2.0, 1.0, 1.0]));
        assert_eq!([a.lt(b), a.le(b)].map(|m| m.pick(Lanes::splat(1.0), Lanes::splat(0.0)).0), [[0.0, 1.0, 0.0, 0.0], [1.0, 1.0, 0.0, 0.0]]);
    }

    /// Products whose sum is exactly 1, which is not what it is with every step rounded.
    #[test]
    fn a_sum_of_products_keeps_what_is_rounded() {
        let (a, x, b, y) = (1.0245493006038635, 1.3173727628392975, 0.6487390999498397, -0.5390662329873771);
        assert_eq!((a * x + b * y, sum_of_products(Lanes([a]), Lanes([x]), Lanes([b]), Lanes([y])).0), (0.9999999999999999, [1.0]));
    }
}
