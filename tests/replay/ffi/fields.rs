//! Numbers and dates with derivatives. The Java side names the type of the numbers by a code; each number is a row of doubles: the value and its partial derivatives,
//! and where the number also has derivatives by one variable, the same for each of these.
use crate::coordinates::{FieldPlace, FieldRotation, FieldTurn, Triple};
use crate::frames::dual::Timed;
use crate::math::gradient::{Gradient, Real};
use crate::math::plain::Plain;
use crate::math::scalar::{Derivative1, Derivative2, Scalar};
use super::slice;

/// A number as doubles.
pub(super) trait Row: Scalar {
    const SIZE: usize;
    /// Reads a number that starts at `x[0]`.
    fn read(x: &[f64]) -> Self;
    fn write(self, out: &mut [f64]);
}

impl Row for f64 {
    const SIZE: usize = 1;
    fn read(x: &[f64]) -> Self { x[0] }
    fn write(self, out: &mut [f64]) { out[0] = self; }
}

impl Row for Plain {
    const SIZE: usize = 1;
    fn read(x: &[f64]) -> Self { Self(x[0]) }
    fn write(self, out: &mut [f64]) { out[0] = self.0; }
}

impl<const N: usize> Row for Gradient<N> {
    const SIZE: usize = 1 + N;
    fn read(x: &[f64]) -> Self { Self { v: x[0], d: std::array::from_fn(|i| x[i + 1]) } }
    fn write(self, out: &mut [f64]) { out[0] = self.v; out[1..=N].copy_from_slice(&self.d); }
}

impl<T: Row> Row for Derivative1<T> {
    const SIZE: usize = 2 * T::SIZE;
    fn read(x: &[f64]) -> Self { Self { v: T::read(x), d: T::read(&x[T::SIZE..]) } }
    fn write(self, out: &mut [f64]) { self.v.write(out); self.d.write(&mut out[T::SIZE..]); }
}

impl<T: Row> Row for Derivative2<T> {
    const SIZE: usize = 3 * T::SIZE;
    fn read(x: &[f64]) -> Self { Self { v: T::read(x), d: T::read(&x[T::SIZE..]), dd: T::read(&x[2 * T::SIZE..]) } }
    fn write(self, out: &mut [f64]) { self.v.write(out); self.d.write(&mut out[T::SIZE..]); self.dd.write(&mut out[2 * T::SIZE..]); }
}

/// Calls a function for the type of number with this code.
macro_rules! for_kind { ($kind:expr, $f:ident $arguments:tt) => {
    match $kind {
        0 => $f::<f64> $arguments,
        1 => $f::<crate::math::gradient::Gradient<0>> $arguments,
        2 => $f::<crate::math::gradient::Gradient<1>> $arguments,
        3 => $f::<crate::math::gradient::Gradient<6>> $arguments,
        4 => $f::<crate::math::gradient::Gradient<20>> $arguments,
        5 => $f::<crate::math::scalar::Derivative1> $arguments,
        6 => $f::<crate::math::scalar::Derivative2> $arguments,
        7 => $f::<crate::math::scalar::Derivative1<crate::math::gradient::Gradient<6>>> $arguments,
        _ => $f::<crate::math::scalar::Derivative2<crate::math::gradient::Gradient<6>>> $arguments,
    }
}; }

pub(super) use for_kind;

/// How many doubles a number of this kind has.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_field_size(kind: i32) -> usize {
    fn size<T: Row>() -> usize { T::SIZE }
    for_kind!(kind, size())
}

/// How many results [`orekit_rs_field_functions`] has for each item.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_field_function_count() -> usize { FUNCTIONS }

const ARGUMENTS: usize = 8;
const FUNCTIONS: usize = 70;

fn functions<T: Scalar>(x: &[T; ARGUMENTS], p: &[f64; 4]) -> [T; FUNCTIONS] {
    let [a, b, c, d, e, f, g, h] = *x;
    let n = p[3] as i32;
    let flag = |yes: bool| T::from(f64::from(u8::from(yes)));
    let (sine, cosine) = a.sin_cos();
    let (sinh, cosh) = a.sinh_cosh();
    [
        a + b, a - b, -a, a * b, a / b, a + p[0], a - p[0], a * p[0], a / p[0], a.addendum(),
        T::combine([a, b], [c, d]), T::combine3([a, b, e], [c, d, f]), T::sum::<false>(&[(a, c), (b, d), (e, f), (g, h)]),
        T::sum::<true>(&[(a, c), (b, d)]), T::sum::<true>(&[(a, c), (b, d), (e, f)]), T::sum::<true>(&[(a, c), (b, d), (e, f), (g, h)]),
        T::weighted::<false>(&[(p[0], a), (p[1], b)]), T::weighted::<false>(&[(p[0], a), (p[1], b), (p[2], c)]), T::weighted::<false>(&[(p[0], a), (p[1], b), (p[2], c), (p[3], d)]),
        T::weighted::<true>(&[(p[0], a), (p[1], b), (p[2], c)]),
        a.square(), a.sqrt(), a.inverse(), a.under(p[0]), a.cbrt(), a.nth_root(n), a.nth_root(2), a.nth_root(3), a.exp(), a.log(), a.log10(), a.log1p(),
        Scalar::sin(a), Scalar::cos(a), sine, cosine, a.tan(), a.asin(), a.acos(), a.atan(), a.atan2(b), a.sinh(), a.cosh(), sinh, cosh, a.tanh(), a.asinh(),
        a.pow(p[1]), a.powi(n), a.power(b), a.exponential(p[2]), a.hypot(b), a.remainder(b), a.remainder_of(p[0]),
        Real::copysign(a, b), Timed::copysign(a, p[0]), a.scalb(n), Real::abs(a), a.to_degrees(), a.to_radians(),
        a.floor(), a.ceil(), a.rint(), a.sign(), a.ulp(), T::from(a.size()), flag(a.is_zero()), flag(a.is_small(b, p[1])) + flag(a.same(b)) * 2.0,
        // infinities whose difference is not a number, but has derivatives
        Real::abs(a - b), T::sum::<true>(&[(a, b)]),
    ]
}

/// Writes for each of `n` items, eight numbers and four plain ones, what the functions of numbers give.
/// # Safety
/// The arrays must have as many items as said, `out` [`orekit_rs_field_function_count`] numbers for each.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_field_functions(kind: i32, n: usize, x: *const f64, p: *const [f64; 4], out: *mut f64) {
    unsafe fn run<T: Row>(n: usize, x: *const f64, p: *const [f64; 4], out: *mut f64) {
        let (x, p) = unsafe { (slice::from_raw_parts(x, n * ARGUMENTS * T::SIZE), slice::from_raw_parts(p, n)) };
        write_rows::<T, FUNCTIONS, ()>(unsafe { slice::from_raw_parts_mut(out, n * FUNCTIONS * T::SIZE) }, 1, || (), |(), i| {
            functions(&std::array::from_fn(|k| T::read(&x[(i * ARGUMENTS + k) * T::SIZE..])), &p[i])
        });
    }
    unsafe { for_kind!(kind, run(n, x, p, out)) }
}

/// Fills rows of `K` numbers, shared among threads.
pub(super) fn write_rows<T: Row, const K: usize, M>(out: &mut [f64], threads: i32, memory: impl Fn() -> M + Sync, f: impl Fn(&mut M, usize) -> [T; K] + Sync) {
    let row = K * T::SIZE;
    let run = |first: usize, out: &mut [f64]| {
        let mut memory = memory();
        for (i, out) in out.chunks_exact_mut(row).enumerate() {
            for (number, out) in f(&mut memory, first + i).into_iter().zip(out.chunks_exact_mut(T::SIZE)) { number.write(out); }
        }
    };
    if threads < 2 { return run(0, out); }
    let share = (out.len() / row).div_ceil(threads as usize).max(1);
    std::thread::scope(|s| for (part, out) in out.chunks_mut(share * row).enumerate() { let run = &run; s.spawn(move || run(part * share, out)); });
}

/// Numbers that are read from a row one after the other.
pub(super) struct Numbers<'a>(pub &'a [f64]);

impl Numbers<'_> {
    pub fn next<T: Row>(&mut self) -> T {
        let (first, rest) = self.0.split_at(T::SIZE);
        self.0 = rest;
        T::read(first)
    }
    pub fn some<T: Row, const N: usize>(&mut self) -> [T; N] { std::array::from_fn(|_| self.next()) }
    pub fn vector<T: Row>(&mut self) -> Triple<T> { Triple(self.some()) }
    pub fn place<T: Row>(&mut self) -> FieldPlace<T> { FieldPlace { position: self.vector(), velocity: self.vector(), acceleration: self.vector() } }
    pub fn turn<T: Row>(&mut self) -> FieldTurn<T> { FieldTurn { rotation: FieldRotation(self.some()), rate: self.vector(), acceleration: self.vector() } }
}

/// Numbers that are written into a row one after the other.
pub(super) struct Results<'a>(pub &'a mut [f64]);

impl Results<'_> {
    pub fn put<T: Row>(&mut self, x: T) {
        let (first, rest) = std::mem::take(&mut self.0).split_at_mut(T::SIZE);
        x.write(first);
        self.0 = rest;
    }
    pub fn all<T: Row>(&mut self, x: impl IntoIterator<Item = T>) { for x in x { self.put(x); } }
    pub fn vector<T: Row>(&mut self, v: Triple<T>) { self.all(v.0); }
    pub fn place<T: Row>(&mut self, p: FieldPlace<T>) { for v in [p.position, p.velocity, p.acceleration] { self.vector(v); } }
    pub fn turn<T: Row>(&mut self, t: FieldTurn<T>) {
        self.all(t.rotation.0);
        for v in [t.rate, t.acceleration] { self.vector(v); }
    }
    /// `n` numbers that are none, where there is no result.
    pub fn nothing<T: Row>(&mut self, n: usize) { for _ in 0..n { self.put(T::from(f64::NAN)); } }
    /// No numbers in the rest of the row, as where a kind of something has an unknown number.
    pub fn unknown(&mut self) { std::mem::take(&mut self.0).fill(f64::NAN); }
    /// The end of the row, which must be full.
    pub fn end(self) { assert!(self.0.is_empty(), "{} doubles are missing", self.0.len()); }
}
