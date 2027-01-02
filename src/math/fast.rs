//! Elementary functions with the exact rounding of Hipparchus `FastMath`.
//!
//! Operation order matters everywhere in this file: reassociating a sum or using a fused
//! multiply-add changes the last bit and breaks compatibility with Java.
use super::tables::{EXP_FRAC, EXP_INT, LN_MANT};
use std::f64::consts::PI;

pub const TWO_PI: f64 = 2.0 * PI;
const SPLIT: f64 = 1073741824.0; // 2^30
const TWO_52: f64 = 4503599627370496.0;
const PIO2_HI: f64 = 1.5707963267948966;
const PIO2_LO: f64 = 6.123233995736766E-17;

/// Rounds to the leading ~22 bits, so products of two such values are exact.
#[inline(always)]
fn split_hi(x: f64) -> f64 {
    let t = x * SPLIT;
    x + t - t
}

/// Drops the low 30 mantissa bits (values too small to split are returned unchanged).
#[inline(always)]
fn high_part(d: f64) -> f64 {
    if d > -f64::MIN_POSITIVE && d < f64::MIN_POSITIVE { return d; }
    f64::from_bits(d.to_bits() & 0xFFFF_FFFF_C000_0000)
}

/// Error-free sum: returns the rounded sum and its rounding error.
#[inline(always)]
fn two_sum(a: f64, t: f64) -> (f64, f64) {
    let c = a + t;
    (c, -(c - a - t))
}

// ---------------------------------------------------------------- trigonometry

/// sin/cos of k/8 for k = 0..13 as high/low pairs; padded to 16 so the index mask removes bounds checks.
pub(super) struct Eighth { pub sa: f64, pub sb: f64, pub ca: f64, pub cb: f64 }
const fn e8(sa: f64, sb: f64, ca: f64, cb: f64) -> Eighth { Eighth { sa, sb, ca, cb } }
pub(super) static EIGHTH: [Eighth; 16] = [
    e8(0.0, 0.0, 1.0, 0.0),
    e8(0.1246747374534607, -4.068233003401932E-9, 0.9921976327896118, 3.4439717236742845E-8),
    e8(0.24740394949913025, 9.755392680573412E-9, 0.9689123630523682, 5.865827662008209E-8),
    e8(0.366272509098053, 1.9987994582857286E-8, 0.9305076599121094, -3.7999795083850525E-8),
    e8(0.4794255495071411, -1.0902938113007961E-8, 0.8775825500488281, 1.184154459111628E-8),
    e8(0.5850973129272461, -3.9986783938944604E-8, 0.8109631538391113, -3.43338934259355E-8),
    e8(0.6816387176513672, 4.23719669792332E-8, 0.7316888570785522, 1.1795268640216787E-8),
    e8(0.7675435543060303, -5.207000323380292E-8, 0.6409968137741089, 4.438921624363781E-8),
    e8(0.8414709568023682, 2.800552834259E-8, 0.5403022766113281, 2.925681159240093E-8),
    e8(0.902267575263977, 1.883511811213715E-8, 0.4311765432357788, -2.6437112632041807E-8),
    e8(0.9489846229553223, -3.5997360512765566E-9, 0.3153223395347595, 2.2860509143963117E-8),
    e8(0.9808930158615112, 4.116164446561962E-8, 0.19454771280288696, -4.813899778443457E-9),
    e8(0.9974949359893799, 5.0614674548127384E-8, 0.07073719799518585, 3.6725170580355583E-9),
    e8(0.9985313415527344, -1.0129027912496858E-9, -0.05417713522911072, 2.0217439756338078E-10),
    e8(0.0, 0.0, 0.0, 0.0),
    e8(0.0, 0.0, 0.0, 0.0),
];
pub(super) static TAN_A: [f64; 16] = [0.0, 0.1256551444530487, 0.25534194707870483, 0.3936265707015991, 0.5463024377822876,
    0.7214844226837158, 0.9315965175628662, 1.1974215507507324, 1.5574076175689697, 2.092571258544922,
    3.0095696449279785, 5.041914939880371, 14.101419448852539, -18.430862426757812, 0.0, 0.0];
pub(super) static TAN_B: [f64; 16] = [0.0, -7.877917738262007E-9, -2.5857668567479893E-8, 5.2240336371356666E-9,
    5.206150291559893E-8, 1.8307188599677033E-8, -5.7618793749770706E-8, 7.848361555046424E-8,
    1.0708593250394448E-7, 1.7827257129423813E-8, 2.893485277253286E-8, 3.1660099222737955E-7,
    4.983191803254889E-7, -3.356118100840571E-7, 0.0, 0.0];

#[inline(always)]
fn poly_sine(x: f64) -> f64 {
    let x2 = x * x;
    let p = 2.7553817452272217E-6;
    let p = p * x2 + -1.9841269659586505E-4;
    let p = p * x2 + 0.008333333333329196;
    let p = p * x2 + -0.16666666666666666;
    p * x2 * x
}

#[inline(always)]
fn poly_cosine(x: f64) -> f64 {
    let x2 = x * x;
    let p = 2.479773539153719E-5;
    let p = p * x2 + -0.0013888888689039883;
    let p = p * x2 + 0.041666666666621166;
    let p = p * x2 + -0.49999999999999994;
    p * x2
}

/// Sine of `xa + xb` for `0 <= xa <= pi/2`.
#[inline(always)]
fn sin_q(xa: f64, xb: f64) -> f64 {
    let idx = ((xa * 8.0) + 0.5) as i32 as usize & 15;
    let eps = xa - idx as f64 * 0.125;
    let t = &EIGHTH[idx];
    let cos_eb = poly_cosine(eps);
    let sin_ea = split_hi(eps);
    let sin_eb = poly_sine(eps) + (eps - sin_ea);
    let (a, d) = two_sum(t.sa, t.ca * sin_ea);
    let mut b = 0.0 + d;
    b = b + t.sa * cos_eb + t.ca * sin_eb;
    b = b + t.sb + t.cb * sin_ea + t.sb * cos_eb + t.cb * sin_eb;
    if xb != 0.0 {
        let v = ((t.ca + t.cb) * (1.0 + cos_eb) - (t.sa + t.sb) * (sin_ea + sin_eb)) * xb;
        let (a2, d2) = two_sum(a, v);
        return a2 + (b + d2);
    }
    a + b
}

#[inline(always)]
fn cos_q(xa: f64, xb: f64) -> f64 {
    let a = PIO2_HI - xa;
    let mut b = -(a - PIO2_HI + xa);
    b += PIO2_LO - xb;
    sin_q(a, b)
}

fn tan_q(xa: f64, xb: f64, cotan: bool) -> f64 {
    let idx = ((xa * 8.0) + 0.5) as i32 as usize & 15;
    let eps = xa - idx as f64 * 0.125;
    let t = &EIGHTH[idx];
    let cos_eb = poly_cosine(eps);
    let sin_ea = split_hi(eps);
    let sin_eb = poly_sine(eps) + (eps - sin_ea);

    let (a, d) = two_sum(t.sa, t.ca * sin_ea);
    let mut b = 0.0 + d;
    b += t.sa * cos_eb + t.ca * sin_eb;
    b += t.sb + t.cb * sin_ea + t.sb * cos_eb + t.cb * sin_eb;
    let mut sina = a + b;
    let mut sinb = -(sina - a - b);

    let (a, d) = two_sum(t.ca * 1.0, -t.sa * sin_ea);
    let mut b = 0.0 + d;
    b += t.cb * 1.0 + t.ca * cos_eb + t.cb * cos_eb;
    b -= t.sb * sin_ea + t.sa * sin_eb + t.sb * sin_eb;
    let mut cosa = a + b;
    let mut cosb = -(cosa - a - b);
    if cotan {
        std::mem::swap(&mut sina, &mut cosa);
        std::mem::swap(&mut sinb, &mut cosb);
    }
    let est = sina / cosa;
    let esta = split_hi(est);
    let estb = est - esta;
    let cosaa = split_hi(cosa);
    let cosab = cosa - cosaa;
    let mut err = (sina - esta * cosaa - esta * cosab - estb * cosaa - estb * cosab) / cosa;
    err += sinb / cosa;
    err += -sina * cosb / cosa / cosa;
    if xb != 0.0 {
        let adj = xb + est * est * xb;
        err += if cotan { -adj } else { adj };
    }
    est + err
}

/// Bits of 1/(2 pi), most significant word first.
static RECIP_2PI: [u64; 18] = [
    0x28be60db_9391054a, 0x7f09d5f4_7d4d3770, 0x36d8a566_4f10e410, 0x7f9458ea_f7aef158, 0x6dc91b8e_909374b8,
    0x01924bba_82746487, 0x3f877ac7_2c4a69cf, 0xba208d7d_4baed121, 0x3a671c09_ad17df90, 0x4e64758e_60d4ce7d,
    0x272117e2_ef7e4a0e, 0xc7fe25ff_f7816603, 0xfbcbc462_d6829b47, 0xdb4d9fb3_c9f2c26d, 0xd3d18fd9_a797fa8b,
    0x5d49eeb1_faf97c5e, 0xcf41ce7d_e294a4ba, 0x9afed7ec_00000000,
];
const PI_O_4: [u64; 2] = [0xc90fdaa2_2168c234, 0xc4c6628b_80dc1cd1];

/// Upper word of a 64x64 product as the reference computes it: the cross terms are summed
/// modulo 2^64 and the low product is ignored, so it can differ from the true upper word.
#[inline]
fn approx_high(x: u64, y: u64) -> u64 {
    let (a, b, c, d) = (x >> 32, x & 0xffff_ffff, y >> 32, y & 0xffff_ffff);
    (a * c).wrapping_add((b * c).wrapping_add(a * d) >> 32)
}

/// Payne-Hanek reduction for large arguments. Returns (quadrant, high, low).
#[cold]
fn reduce_payne_hanek(x: f64) -> (i32, f64, f64) {
    let bits = x.to_bits();
    let exponent = ((bits >> 52) & 0x7ff) as i32 - 1023 + 1;
    let m = ((bits & 0x000f_ffff_ffff_ffff) | 0x0010_0000_0000_0000) << 11;
    let idx = (exponent as u32 >> 6) as usize;
    let shift = exponent as u32 & 63;
    let word = |i: usize| -> u64 {
        // word i of 1/(2 pi) shifted left by the exponent, with i = 0 the bits above the point
        let cur = if i == 0 { 0 } else { RECIP_2PI[i - 1] };
        if shift == 0 { cur } else { (cur << shift) | (RECIP_2PI[i] >> (64 - shift)) }
    };
    let (s0, sa, sb) = (word(idx), word(idx + 1), word(idx + 2));
    let mut prod = m as u128 * sa as u128;
    prod = prod.wrapping_add(approx_high(m, sb) as u128);
    prod = prod.wrapping_add((m.wrapping_mul(s0) as u128) << 64);
    let quadrant = (prod >> 126) as i32;
    prod <<= 2;
    let (pa, pb) = ((prod >> 64) as u64, prod as u64);
    let mut p2 = pa as u128 * PI_O_4[0] as u128;
    p2 = p2.wrapping_add(approx_high(pa, PI_O_4[1]) as u128);
    p2 = p2.wrapping_add(approx_high(pb, PI_O_4[0]) as u128);
    let (p2a, p2b) = ((p2 >> 64) as u64, p2 as u64);
    let ta = (p2a >> 12) as f64 / TWO_52;
    let tb = (((p2a & 0xfff) << 40) + (p2b >> 24)) as f64 / TWO_52 / TWO_52;
    let (sum, err) = two_sum(ta, tb);
    (quadrant, sum * 2.0, err * 2.0)
}

#[inline]
fn cody_waite(xa: f64) -> (i32, f64, f64) {
    let mut k = (xa * 0.6366197723675814) as i32;
    loop {
        let kf = -k as f64;
        let (ra, rb) = two_sum(xa, kf * 1.570796251296997);
        let a = kf * 7.549789948768648E-8;
        let rem = a + ra;
        let rb = rb + -(rem - ra - a);
        let a = kf * 6.123233995736766E-17;
        let rem2 = a + rem;
        let rb = rb + -(rem2 - rem - a);
        if rem2 > 0.0 { return (k, rem2, rb); }
        k -= 1;
    }
}

/// Reduces a positive finite argument to (quadrant 0..3, high, low).
#[inline(always)]
fn reduce(xa: f64) -> (i32, f64, f64) {
    if xa > 3294198.0 {
        let (q, a, b) = reduce_payne_hanek(xa);
        (q & 3, a, b)
    } else if xa > PIO2_HI {
        let (q, a, b) = cody_waite(xa);
        (q & 3, a, b)
    } else {
        (0, xa, 0.0)
    }
}

pub fn sin(x: f64) -> f64 {
    if x == 0.0 { return x; }
    if !x.is_finite() { return f64::NAN; }
    let (mut q, a, b) = reduce(x.abs());
    if x < 0.0 { q ^= 2; }
    let v = if q & 1 == 0 { sin_q(a, b) } else { cos_q(a, b) };
    if q & 2 == 0 { v } else { -v }
}

pub fn cos(x: f64) -> f64 {
    if !x.is_finite() { return f64::NAN; }
    let (q, a, b) = reduce(x.abs());
    let v = if q & 1 == 0 { cos_q(a, b) } else { sin_q(a, b) };
    if q == 0 || q == 3 { v } else { -v }
}

/// Returns (sin x, cos x).
pub fn sin_cos(x: f64) -> (f64, f64) {
    if x == 0.0 { return (x, 1.0); }
    if !x.is_finite() { return (f64::NAN, f64::NAN); }
    let (q, a, b) = reduce(x.abs());
    let (s, c) = (sin_q(a, b), cos_q(a, b));
    let (s, c) = match q { 0 => (s, c), 1 => (c, -s), 2 => (-s, -c), _ => (-c, s) };
    (if x < 0.0 { -s } else { s }, c)
}

pub fn tan(x: f64) -> f64 {
    if x == 0.0 { return x; }
    if !x.is_finite() { return f64::NAN; }
    let mut negative = x < 0.0;
    let (mut q, mut xa, mut xb) = reduce(x.abs());
    if xa > 1.5 {
        let a = PIO2_HI - xa;
        let mut b = -(a - PIO2_HI + xa);
        b += PIO2_LO - xb;
        xa = a + b;
        xb = -(xa - a - b);
        q ^= 1;
        negative = !negative;
    }
    let r = if q & 1 == 0 { tan_q(xa, xb, false) } else { -tan_q(xa, xb, true) };
    if negative { -r } else { r }
}

fn atan_split(xa: f64, xb: f64, left: bool) -> f64 {
    if xa == 0.0 { return if left { PI.copysign(xa) } else { xa }; }
    let negate = xa < 0.0;
    let (mut xa, mut xb) = if negate { (-xa, -xb) } else { (xa, xb) };
    if xa > 1.633123935319537E16 {
        return if negate ^ left { -PI * 0.5 } else { PI * 0.5 };
    }
    let idx = if xa < 1.0 {
        ((-1.7168146928204136 * xa * xa + 8.0) * xa + 0.5) as i32
    } else {
        let inv = 1.0 / xa;
        (-((-1.7168146928204136 * inv * inv + 8.0) * inv) + 13.07) as i32
    } as usize & 15;
    let (tta, ttb) = (TAN_A[idx], TAN_B[idx]);
    let ea = xa - tta;
    let mut eb = -(ea - xa + tta);
    eb += xb - ttb;
    let (ea, eb) = two_sum(ea, eb);

    let ya = split_hi(xa);
    let yb = xb + xa - ya;
    xa = ya;
    xb += yb;
    let (ea, eb) = if idx == 0 {
        let denom = 1.0 / (1.0 + (xa + xb) * (tta + ttb));
        (ea * denom, eb * denom)
    } else {
        let (za, zb) = two_sum(1.0, xa * tta);
        let (za, e) = two_sum(za, xb * tta + xa * ttb);
        let zb = zb + e + xb * ttb;
        let ya = ea / za;
        let yaa = split_hi(ya);
        let yab = ya - yaa;
        let zaa = split_hi(za);
        let zab = za - zaa;
        let mut yb = (ea - yaa * zaa - yaa * zab - yab * zaa - yab * zab) / za;
        yb += -ea * zb / za / za;
        yb += eb / za;
        (ya, yb)
    };
    let e2 = ea * ea;
    let p = 0.07490822288864472;
    let p = p * e2 - 0.09088450866185192;
    let p = p * e2 + 0.11111095942313305;
    let p = p * e2 - 0.1428571423679182;
    let p = p * e2 + 0.19999999999923582;
    let p = p * e2 - 0.33333333333333287;
    let p = p * e2 * ea;
    let (ya, mut yb) = two_sum(ea, p);
    yb += eb / (1.0 + ea * ea);
    let (za, zb) = two_sum(idx as f64 * 0.125, ya);
    let (za, e) = two_sum(za, yb);
    let zb = zb + e;
    let mut result = za + zb;
    if left {
        let rb = -(result - za - zb);
        let (pia, pib) = (PIO2_HI * 2.0, PIO2_LO * 2.0);
        let za = pia - result;
        let mut zb = -(za - pia + result);
        zb += pib - rb;
        result = za + zb;
    }
    if negate ^ left { -result } else { result }
}

pub fn atan(x: f64) -> f64 { atan_split(x, 0.0, false) }

pub fn atan2(y: f64, x: f64) -> f64 {
    if x.is_nan() || y.is_nan() { return f64::NAN; }
    if y == 0.0 {
        let invx = 1.0 / x;
        if invx == 0.0 { return if x > 0.0 { y } else { PI.copysign(y) }; }
        return if x < 0.0 || invx < 0.0 { PI.copysign(y) } else { x * y };
    }
    if y.is_infinite() {
        let m = if x == f64::INFINITY { PI * 0.25 } else if x == f64::NEG_INFINITY { PI * 0.75 } else { PI * 0.5 };
        return m.copysign(y);
    }
    if x == f64::INFINITY { return 0f64.copysign(y); }
    if x == f64::NEG_INFINITY { return PI.copysign(y); }
    if x == 0.0 { return (PI * 0.5).copysign(y); }
    let r = y / x;
    if r.is_infinite() { return atan_split(r, 0.0, x < 0.0); }
    let ra = high_part(r);
    let mut rb = r - ra;
    let xa = high_part(x);
    let xb = x - xa;
    rb += (y - ra * xa - ra * xb - rb * xa - rb * xb) / x;
    let (mut ra, rb) = two_sum(ra, rb);
    if ra == 0.0 { ra = 0f64.copysign(y); }
    atan_split(ra, rb, x < 0.0)
}

/// 1 - x*x as a high/low pair, also returning the split of x.
#[inline(always)]
fn one_minus_square(x: f64) -> (f64, f64, f64, f64) {
    let xa = split_hi(x);
    let xb = x - xa;
    let ya = -(xa * xa);
    let yb = -(xa * xb * 2.0 + xb * xb);
    let (za, zb) = two_sum(1.0, ya);
    let (za, e) = two_sum(za, yb);
    (za, zb + e, xa, xb)
}

pub fn asin(x: f64) -> f64 {
    if x.is_nan() || !(-1.0..=1.0).contains(&x) { return f64::NAN; }
    if x == 1.0 { return PI / 2.0; }
    if x == -1.0 { return -PI / 2.0; }
    if x == 0.0 { return x; }
    let (za, zb, _, _) = one_minus_square(x);
    let y = za.sqrt();
    let ya = split_hi(y);
    let mut yb = y - ya;
    yb += (za - ya * ya - 2.0 * ya * yb - yb * yb) / (2.0 * y);
    let dx = zb / (2.0 * y);
    let r = x / y;
    let ra = split_hi(r);
    let mut rb = r - ra;
    rb += (x - ra * ya - ra * yb - rb * ya - rb * yb) / y;
    rb += -x * dx / y / y;
    let (ra, rb) = two_sum(ra, rb);
    atan_split(ra, rb, false)
}

pub fn acos(x: f64) -> f64 {
    if x.is_nan() || !(-1.0..=1.0).contains(&x) { return f64::NAN; }
    if x == -1.0 { return PI; }
    if x == 1.0 { return 0.0; }
    if x == 0.0 { return PI / 2.0; }
    let (za, zb, xa, xb) = one_minus_square(x);
    let y = za.sqrt();
    let ya = split_hi(y);
    let mut yb = y - ya;
    yb += (za - ya * ya - 2.0 * ya * yb - yb * yb) / (2.0 * y);
    yb += zb / (2.0 * y);
    let (y, yb) = two_sum(ya, yb);
    let r = y / x;
    if r.is_infinite() { return PI / 2.0; }
    let ra = high_part(r);
    let mut rb = r - ra;
    rb += (y - ra * xa - ra * xb - rb * xa - rb * xb) / x;
    rb += yb / x;
    let (ra, rb) = two_sum(ra, rb);
    atan_split(ra, rb, x < 0.0)
}

// ---------------------------------------------------------------- exp, log, pow

pub fn exp(x: f64) -> f64 { exp_extra(x, 0.0) }

/// exp(x + ln(1 + extra)) for a tiny `extra`, as needed by `pow`.
fn exp_extra(x: f64, extra: f64) -> f64 {
    let mut int = x as i32;
    if x < 0.0 {
        if x < -746.0 { return 0.0; }
        if int < -709 { return exp_extra(x + 40.19140625, extra) / 285040095144011776.0; }
        if int == -709 { return exp_extra(x + 1.494140625, extra) / 4.455505956692756620; }
        int -= 1;
    } else if int > 709 {
        return f64::INFINITY;
    }
    let [ia, ib] = EXP_INT[(750 + int) as usize].map(f64::from_bits);
    let frac = ((x - int as f64) * 1024.0) as i32;
    let [fa, fb] = EXP_FRAC[frac as usize].map(f64::from_bits);
    let eps = x - (int as f64 + frac as f64 / 1024.0);
    let z = 0.04168701738764507;
    let z = z * eps + 0.1666666505023083;
    let z = z * eps + 0.5000000000042687;
    let z = z * eps + 1.0;
    let z = z * eps + -3.940510424527919E-20;
    let ta = ia * fa;
    let tb = ia * fb + ib * fa + ib * fb;
    let tc = tb + ta;
    if tc == f64::INFINITY { return tc; }
    if extra != 0.0 {
        tc * extra * z + tc * extra + tc * z + tb + ta
    } else {
        tc * z + tb + ta
    }
}

const LN_QUICK: [[f64; 2]; 9] = [[1.0, 5.669184079525E-24], [-0.25, -0.25],
    [0.3333333134651184, 1.986821492305628E-8], [-0.25, -6.663542893624021E-14],
    [0.19999998807907104, 1.1921056801463227E-8], [-0.1666666567325592, -7.800414592973399E-9],
    [0.1428571343421936, 5.650007086920087E-9], [-0.12502530217170715, -7.44321345601866E-11],
    [0.11113807559013367, 9.219544613762692E-9]];
pub(super) const LN_HI_PREC: [[f64; 2]; 6] = [[1.0, -6.032174644509064E-23], [-0.25, -0.25],
    [0.3333333134651184, 1.9868161777724352E-8], [-0.2499999701976776, -2.957007209750105E-8],
    [0.19999954104423523, 1.5830993332061267E-10], [-0.16624879837036133, -2.6033824355191673E-8]];

/// Evaluates x * P(x) with split coefficients; returns the unsplit pair of the final product.
#[inline(always)]
fn split_poly<const N: usize>(c: &[[f64; 2]; N], xa: f64, xb: f64) -> (f64, f64) {
    let mul = |ya: f64, yb: f64| (ya * xa, ya * xb + yb * xa + yb * xb);
    let resplit = |a: f64, b: f64| { let y = split_hi(a); (y, a - y + b) };
    let [mut ya, mut yb] = c[N - 1];
    for k in c[..N - 1].iter().rev() {
        let (a, b) = mul(ya, yb);
        let (y, z) = resplit(a, b);
        (ya, yb) = resplit(y + k[0], z + k[1]);
    }
    mul(ya, yb)
}

pub fn log(x: f64) -> f64 {
    if x == 0.0 { return f64::NEG_INFINITY; }
    if x < 0.0 || x.is_nan() { return f64::NAN; }
    if x == f64::INFINITY { return x; }
    if x < 1.01 && x > 0.99 {
        let d = x - 1.0;
        let xa = split_hi(d);
        let (a, b) = split_poly(&LN_QUICK, xa, d - xa);
        let ya = split_hi(a);
        return ya + (a - ya + b);
    }
    let (a, b) = log_pair::<false>(x);
    a + b
}

/// ln(x) as an unevaluated pair, for positive finite x. `HI` selects the higher-precision path.
fn log_pair<const HI: bool>(x: f64) -> (f64, f64) {
    let mut bits = x.to_bits();
    let mut e = (bits >> 52) as i32 - 1023;
    if bits & 0x7ff0_0000_0000_0000 == 0 {
        bits <<= 1;
        while bits & 0x0010_0000_0000_0000 == 0 { e -= 1; bits <<= 1; }
    }
    let [ma, mb] = LN_MANT[((bits & 0x000f_fc00_0000_0000) >> 42) as usize].map(f64::from_bits);
    let numer = (bits & 0x3ff_ffff_ffff) as f64;
    let denom = TWO_52 + (bits & 0x000f_fc00_0000_0000) as f64;
    let eps = numer / denom;
    let (za, zb) = if HI {
        let xa = split_hi(eps);
        let mut xb = eps - xa;
        xb += (numer - xa * denom - xb * denom) / denom;
        let (a, b) = split_poly(&LN_HI_PREC, xa, xb);
        two_sum(a, b)
    } else {
        let z = -0.16624882440418567;
        let z = z * eps + 0.19999954120254515;
        let z = z * eps + -0.2499999997677497;
        let z = z * eps + 0.3333333333332802;
        let z = z * eps + -0.5;
        let z = z * eps + 1.0;
        (z * eps, 0.0)
    };
    let e = e as f64;
    let (mut a, mut b) = (0.693147063255310059 * e, 0.0);
    for t in [ma, za, 1.17304635250823482e-7 * e, mb, zb] {
        let (s, d) = two_sum(a, t);
        a = s;
        b += d;
    }
    (a, b)
}

pub fn log10(x: f64) -> f64 {
    if x.is_nan() || x <= 0.0 || x == f64::INFINITY { return log(x); }
    let (a, b) = log_pair::<true>(x);
    let lna = split_hi(a);
    let lnb = a - lna + b;
    const RA: f64 = 0.4342944622039795;
    const RB: f64 = 1.9699272335463627E-8;
    RB * lnb + RB * lna + RA * lnb + RA * lna
}

pub fn log1p(x: f64) -> f64 {
    if x == -1.0 { return f64::NEG_INFINITY; }
    if x == f64::INFINITY { return f64::INFINITY; }
    if x > 1e-6 || x < -1e-6 {
        let xpa = 1.0 + x;
        let xpb = -(xpa - 1.0 - x);
        if xpa == 0.0 { return f64::NEG_INFINITY; }
        if xpa < 0.0 || xpa.is_nan() { return f64::NAN; }
        if xpa == f64::INFINITY { return f64::INFINITY; }
        let (hi0, hi1) = log_pair::<true>(xpa);
        let fx1 = xpb / xpa;
        let epsilon = 0.5 * fx1 + 1.0;
        epsilon * fx1 + hi1 + hi0
    } else {
        let y = (x * (1.0 / 3.0) - 0.5) * x + 1.0;
        y * x
    }
}

/// A double with its 26/27-bit split, used for accurate integer powers.
#[derive(Clone, Copy)]
struct Split { full: f64, high: f64, low: f64 }

impl Split {
    #[inline(always)]
    fn new(x: f64) -> Self {
        let high = f64::from_bits(x.to_bits() & (!0u64 << 27));
        Split { full: x, high, low: x - high }
    }
    #[inline(always)]
    fn pair(high: f64, low: f64) -> Self {
        let full = if high == 0.0 {
            if low == 0.0 && high.is_sign_negative() { -0.0 } else { low }
        } else { high + low };
        Split { full, high, low }
    }
    #[inline(always)]
    fn mul(self, b: Split) -> Split {
        let m = Split::new(self.full * b.full);
        let err = self.low * b.low - (((m.full - self.high * b.high) - self.low * b.high) - self.high * b.low);
        Split::pair(m.high, m.low + err)
    }
    fn reciprocal(self) -> Split {
        let inv = Split::new(1.0 / self.full);
        let p = self.mul(inv);
        let err = (p.high - 1.0) + p.low;
        if err.is_nan() { inv } else { Split::pair(inv.high, inv.low - err / self.full) }
    }
    fn pow(self, e: u64) -> f64 {
        let mut r = Split::new(1.0);
        let mut d2p = self;
        let mut p = e;
        while p != 0 {
            if p & 1 != 0 { r = r.mul(d2p); }
            p >>= 1;
            if p != 0 { d2p = d2p.mul(d2p); }
        }
        if !r.full.is_nan() || self.full.is_nan() { return r.full; }
        if self.full.abs() < 1.0 { 0f64.copysign(self.full) }
        else if self.full < 0.0 && e & 1 == 1 { f64::NEG_INFINITY }
        else { f64::INFINITY }
    }
}

/// Integer power with extended intermediate precision.
pub fn powi(d: f64, e: i64) -> f64 {
    match e {
        0 => 1.0,
        1.. => Split::new(d).pow(e as u64),
        _ => Split::new(d).reciprocal().pow(e.unsigned_abs()),
    }
}

pub fn pow(x: f64, y: f64) -> f64 {
    if y == 0.0 { return 1.0; }
    if x.is_nan() || y.is_nan() { return f64::NAN; }
    let y_exp = ((y.to_bits() >> 52) & 0x7ff) as i32;
    if y_exp > 1085 {
        // |y| is so large that the result is 0, 1 or infinite
        let ax = x.to_bits() & 0x7fff_ffff_ffff_ffff;
        if ax == 1f64.to_bits() { return if y.is_infinite() { f64::NAN } else { 1.0 }; }
        return if (y > 0.0) ^ (x.abs() < 1.0) { f64::INFINITY } else { 0.0 };
    }
    if y.trunc() == y { return powi(x, y as i64); }
    if x == 0.0 { return if y < 0.0 { f64::INFINITY } else { 0.0 }; }
    if x.is_infinite() { return if y < 0.0 { 0.0 } else { f64::INFINITY }; }
    if x < 0.0 { return f64::NAN; }
    let ya = split_hi(y);
    let yb = y - ya;
    let (la, mut lb) = log_pair::<true>(x);
    let hi = split_hi(la);
    lb += la - hi;
    let aa = hi * ya;
    let ab = hi * yb + lb * ya + lb * yb;
    let (l, e) = two_sum(aa, ab);
    let z = 1.0 / 120.0;
    let z = z * e + (1.0 / 24.0);
    let z = z * e + (1.0 / 6.0);
    let z = z * e + 0.5;
    let z = z * e + 1.0;
    exp_extra(l, z * e)
}

pub fn cbrt(mut x: f64) -> f64 {
    let mut bits = x.to_bits();
    let mut e = ((bits >> 52) & 0x7ff) as i32 - 1023;
    let mut subnormal = false;
    if e == -1023 {
        if x == 0.0 { return x; }
        subnormal = true;
        x *= 1.8014398509481984E16;
        bits = x.to_bits();
        e = ((bits >> 52) & 0x7ff) as i32 - 1023;
    }
    if e == 1024 { return x; }
    let p2 = f64::from_bits((bits & (1 << 63)) | (((e / 3 + 1023) & 0x7ff) as u64) << 52);
    let mant = f64::from_bits((bits & 0x000f_ffff_ffff_ffff) | 0x3ff0_0000_0000_0000);
    let est = -0.010714690733195933;
    let est = est * mant + 0.0875862700108075;
    let est = est * mant + -0.3058015757857271;
    let est = est * mant + 0.7249995199969751;
    let mut est = est * mant + 0.5039018405998233;
    est *= [0.6299605249474366, 0.7937005259840998, 1.0, 1.2599210498948732, 1.5874010519681994][(e % 3 + 2) as usize];
    let xs = x / (p2 * p2 * p2);
    est += (xs - est * est * est) / (3.0 * est * est);
    est += (xs - est * est * est) / (3.0 * est * est);
    let ya = split_hi(est);
    let yb = est - ya;
    let z = ya * ya;
    let za = split_hi(z);
    let mut zb = ya * yb * 2.0 + yb * yb;
    zb += z - za;
    zb = za * yb + ya * zb + zb * yb;
    let za = za * ya;
    let na = xs - za;
    let mut nb = -(na - xs + za);
    nb -= zb;
    est += (na + nb) / (3.0 * est * est);
    est *= p2;
    if subnormal { est * 3.814697265625E-6 } else { est }
}

// ---------------------------------------------------------------- angles and rounding

#[inline]
pub fn to_radians(x: f64) -> f64 {
    if x.is_infinite() || x == 0.0 { return x; }
    const A: f64 = 0.01745329052209854;
    const B: f64 = 1.997844754509471E-9;
    let xa = high_part(x);
    let xb = x - xa;
    let r = xb * B + xb * A + xa * B + xa * A;
    if r == 0.0 { r * x } else { r }
}

#[inline]
pub fn to_degrees(x: f64) -> f64 {
    if x.is_infinite() || x == 0.0 { return x; }
    const A: f64 = 57.2957763671875;
    const B: f64 = 3.145894820876798E-6;
    let xa = high_part(x);
    let xb = x - xa;
    xb * B + xb * A + xa * B + xa * A
}

/// Brings an angle into the 2 pi wide interval centred on `center`.
#[inline]
pub fn normalize_angle(a: f64, center: f64) -> f64 {
    a - TWO_PI * ((a + PI - center) / TWO_PI).floor()
}

/// The smaller number, or not a number if either is not; -0 counts as smaller than 0.
pub fn min(a: f64, b: f64) -> f64 {
    if a.is_nan() || b.is_nan() { f64::NAN } else if a < b || a == b && a.is_sign_negative() { a } else { b }
}
/// The larger number, or not a number if either is not.
pub fn max(a: f64, b: f64) -> f64 {
    if a.is_nan() || b.is_nan() { f64::NAN } else if a > b || a == b && a.is_sign_positive() { a } else { b }
}

/// Nearest integer, ties to even. Like the reference, -0.5 gives +0.0 rather than -0.0.
#[inline]
pub fn rint(x: f64) -> f64 {
    if x == -0.5 { 0.0 } else { x.round_ties_even() }
}

/// Nearest integer, ties upwards.
#[inline]
pub fn round(x: f64) -> i64 {
    let below = x.floor();
    (if x - below >= 0.5 { below + 1.0 } else { below }) as i64
}

/// x * 2^n.
#[inline(always)]
pub fn scalb(x: f64, n: i32) -> f64 {
    if n > -1023 && n < 1024 { x * f64::from_bits(((n + 1023) as u64) << 52) } else { scalb_extreme(x, n) }
}

/// Scaling by a power of two that is not itself a normal number; subnormal results round half up.
#[cold]
fn scalb_extreme(x: f64, n: i32) -> f64 {
    if x.is_nan() || x.is_infinite() || x == 0.0 { return x; }
    if n < -2098 { return 0f64.copysign(x); }
    if n > 2097 { return f64::INFINITY.copysign(x); }
    let bits = x.to_bits();
    let sign = bits & (1 << 63);
    let exponent = ((bits >> 52) & 0x7ff) as i32;
    let mut m = bits & 0x000f_ffff_ffff_ffff;
    let mut e = exponent + n;
    if n < 0 {
        if e > 0 { return f64::from_bits(sign | (e as u64) << 52 | m); }
        if e <= -53 { return 0f64.copysign(x); }
        m |= 1 << 52;
        let round_up = m & (1 << -e) != 0;
        return f64::from_bits(sign | ((m >> (1 - e)) + round_up as u64));
    }
    if exponent == 0 {
        while m >> 52 != 1 { m <<= 1; e -= 1; }
        e += 1;
        m &= 0x000f_ffff_ffff_ffff;
    }
    if e < 2047 { f64::from_bits(sign | (e as u64) << 52 | m) } else { f64::INFINITY.copysign(x) }
}

pub fn hypot(x: f64, y: f64) -> f64 {
    if x.is_infinite() || y.is_infinite() { return f64::INFINITY; }
    if x.is_nan() || y.is_nan() { return f64::NAN; }
    let ex = |v: f64| ((v.to_bits() >> 52) & 0x7ff) as i32 - 1023;
    let (a, b) = (ex(x), ex(y));
    if a > b + 27 { return x.abs(); }
    if b > a + 27 { return y.abs(); }
    let mid = (a + b) / 2;
    let (sx, sy) = (scalb(x, -mid), scalb(y, -mid));
    scalb((sx * sx + sy * sy).sqrt(), mid)
}

// ---------------------------------------------------------------- hyperbolic functions

/// exp(x) as an unevaluated pair, for 0 <= x <= 40.
fn exp_pair(x: f64) -> (f64, f64) {
    let int = x as i32;
    let [ia, ib] = EXP_INT[(750 + int) as usize].map(f64::from_bits);
    let frac = ((x - int as f64) * 1024.0) as i32;
    let [fa, fb] = EXP_FRAC[frac as usize].map(f64::from_bits);
    let eps = x - (int as f64 + frac as f64 / 1024.0);
    let z = 0.04168701738764507;
    let z = z * eps + 0.1666666505023083;
    let z = z * eps + 0.5000000000042687;
    let z = z * eps + 1.0;
    let z = z * eps + -3.940510424527919E-20;
    let ta = ia * fa;
    let tb = ia * fb + ib * fa + ib * fb;
    two_sum(ta, (tb + ta) * z + tb)
}

/// exp(x) - 1 as an unevaluated pair, for 0 < x < 1.
fn expm1_pair(x: f64) -> (f64, f64) {
    let frac = (x * 1024.0) as i32;
    let [a, b] = EXP_FRAC[frac as usize].map(f64::from_bits);
    let (a, b) = two_sum(a - 1.0, b);
    let base_a = split_hi(a);
    let base_b = b + (a - base_a);
    let eps = x - frac as f64 / 1024.0;
    let z = 0.008336750013465571;
    let z = z * eps + 0.041666663879186654;
    let z = z * eps + 0.16666666666745392;
    let z = z * eps + 0.49999999999999994;
    let (a, b) = two_sum(eps, z * eps * eps);
    let za = split_hi(a);
    let zb = b + (a - za);
    let (mut ya, mut yb) = (za * base_a, 0.0);
    for t in [za * base_b, zb * base_a, zb * base_b] {
        let (s, d) = two_sum(ya, t);
        ya = s;
        yb += d;
    }
    let s = ya + base_a;
    yb += -(s - base_a - ya);
    ya = s;
    for t in [za, base_b, zb] {
        let (s, d) = two_sum(ya, t);
        ya = s;
        yb += d;
    }
    two_sum(ya, yb)
}

/// exp(v) - 1 and 1 - exp(-v), each in two parts, for a small positive number.
fn small(v: f64) -> ((f64, f64), (f64, f64)) {
    let (y, yb) = expm1_pair(v);
    let den = 1.0 + y;
    let recip = 1.0 / den;
    let den_b = -(den - 1.0 - y) + yb;
    let ratio = y * recip;
    let ra = split_hi(ratio);
    let mut rb = ratio - ra;
    let za = split_hi(den);
    let zb = den - za;
    rb += (y - za * ra - za * rb - zb * ra - zb * rb) * recip;
    rb += yb * recip;
    rb += -y * den_b * recip * recip;
    ((y, yb), (ra, rb))
}

pub fn sinh(x: f64) -> f64 {
    if x.is_nan() || x == 0.0 { return x; }
    let v = x.abs();
    let r = if v > 20.0 {
        if v >= 709.782712893384 { let t = exp(0.5 * v); 0.5 * t * t } else { 0.5 * exp(v) }
    } else if v > 0.25 {
        let (y, yb) = exp_pair(v);
        let ya = split_hi(y);
        let yab = y - ya;
        let recip = 1.0 / y;
        let ra = split_hi(recip);
        let mut rb = recip - ra;
        rb += (1.0 - ya * ra - ya * rb - yab * ra - yab * rb) * recip;
        rb += -yb * recip * recip;
        let (s, d) = two_sum(y, -ra);
        let (s, e) = two_sum(s, -rb);
        (s + (yb + d + e)) * 0.5
    } else {
        let ((y, yb), (ra, rb)) = small(v);
        let (s, d) = two_sum(y, ra);
        let (s, e) = two_sum(s, rb);
        (s + (yb + d + e)) * 0.5
    };
    if x < 0.0 { -r } else { r }
}

pub fn cosh(x: f64) -> f64 {
    if x.is_nan() { return x; }
    let v = x.abs();
    if v > 20.0 { return if v >= 709.782712893384 { let t = exp(0.5 * v); 0.5 * t * t } else { 0.5 * exp(v) }; }
    let (y, yb) = exp_pair(v);
    let ya = split_hi(y);
    let yab = y - ya;
    let recip = 1.0 / y;
    let ra = split_hi(recip);
    let mut rb = recip - ra;
    rb += (1.0 - ya * ra - ya * rb - yab * ra - yab * rb) * recip;
    rb += -yb * recip * recip;
    let (s, d) = two_sum(y, ra);
    let (s, e) = two_sum(s, rb);
    (s + (yb + d + e)) * 0.5
}

/// Both functions at once. The hyperbolic cosine of a small number is rounded differently from [`cosh`], as in `FastMath`.
pub fn sinh_cosh(x: f64) -> (f64, f64) {
    let v = x.abs();
    if !(v > 0.0 && v <= 0.25) { return (sinh(x), cosh(x)); }
    let ((y, yb), (ra, rb)) = small(v);
    let (s, d) = two_sum(y, -ra);
    let (s, e) = two_sum(s, -rb);
    (sinh(x), (s + (yb + d + e) + 2.0) * 0.5)
}

pub fn tanh(x: f64) -> f64 {
    if x.is_nan() || x == 0.0 { return x; }
    let v = x.abs();
    let r = if v > 20.0 { 1.0 } else {
        let ((na, nb), (da, db)) = if v >= 0.5 {
            let (y, yb) = exp_pair(v * 2.0);
            let n = -1.0 + y;
            let (na, d) = two_sum(n, yb);
            let m = 1.0 + y;
            let (da, e) = two_sum(m, yb);
            ((na, -(n + 1.0 - y) + d), (da, -(m - 1.0 - y) + e))
        } else {
            let (y, yb) = expm1_pair(v * 2.0);
            let m = 2.0 + y;
            let (da, e) = two_sum(m, yb);
            ((y, yb), (da, -(m - 2.0 - y) + e))
        };
        let daa = split_hi(da);
        let dab = da - daa;
        let ratio = na / da;
        let ra = split_hi(ratio);
        let mut rb = ratio - ra;
        rb += (na - daa * ra - daa * rb - dab * ra - dab * rb) / da;
        rb += nb / da;
        rb += -db * na / da / da;
        ra + rb
    };
    if x < 0.0 { -r } else { r }
}

pub fn asinh(x: f64) -> f64 {
    let a = if x < 0.0 { -x } else { x };
    let r = if a > 0.167 { log((a * a + 1.0).sqrt() + a) } else {
        let a2 = a * a;
        // number of series terms
        let n = if a > 0.097 { 8 } else if a > 0.036 { 6 } else if a > 0.0036 { 4 } else { 2 };
        let t = (1..n).rev().fold(1.0 / (2 * n + 1) as f64, |t, k| {
            let odd = (2 * k + 1) as f64;
            1.0 / odd - a2 * t * (odd / (odd + 1.0))
        });
        a * (1.0 - a2 * t * 0.5)
    };
    if x < 0.0 { -r } else { r }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A number that changes with every bit of these values.
    fn hash(values: impl Iterator<Item = f64>) -> u64 { values.fold(0, |h: u64, v| h.wrapping_mul(6364136223846793005).wrapping_add(v.to_bits())) }

    #[test]
    fn logarithm_of_infinity() { assert_eq!(log1p(f64::INFINITY), f64::INFINITY); }

    /// Every entry of the tables, with the values of `FastMath`: `tools/unit-values.sh`.
    #[test]
    fn tables_entry_by_entry() {
        assert_eq!(hash((-745..=709).map(|k| exp(f64::from(k) + 0.37))), 0x5fdcb3d92632c1cf);
        assert_eq!(hash((0..1024).map(|k| exp(3.0 + f64::from(k) / 1024.0))), 0xea99ceabbd954285);
        assert_eq!(hash((0..1024).map(|k| log(3.0 + 3.0 * f64::from(k) / 1024.0))), 0x35e2336cb64aed34);
    }

    /// Exponents near the largest one that is a whole number of 64 bits, also from `FastMath`.
    #[test]
    fn powers_of_numbers_close_to_one() {
        let (x, large) = (1.0 - f64::EPSILON / 2.0, 2f64.powi(62));
        assert_eq!([pow(x, large), pow(x, -large), pow(x, 2.0 * large)].map(f64::to_bits), [0x11c44109ed8987da, 0x6e19476504ba817f, 0]);
    }

    /// The last number that is reduced in the short way.
    #[test]
    fn where_reductions_change() {
        let limit = 3294198.0;
        let parts = |(q, a, b): (i32, f64, f64)| (q & 3, a, b);
        assert_eq!(reduce(limit), parts(cody_waite(limit)));
        assert_eq!(reduce(limit + 1.0), parts(reduce_payne_hanek(limit + 1.0)));
        assert_ne!(parts(cody_waite(limit)), parts(reduce_payne_hanek(limit)));
    }
}
