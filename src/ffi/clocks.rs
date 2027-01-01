//! Clock models. A clock is kept with and without derivatives; a number with derivatives is five doubles, the value first.
use super::environment::fill;
use super::events::Reader;
use super::parameters::Out;
use crate::clocks::{interpolate, Clock, Model, Offset, Samples, Term, When};
use crate::errors::{Error, Orekit, Part};
use crate::ellipsoid::Ellipsoid;
use crate::math::gradient::Gradient;
use crate::parameters::{Driver, Drivers, List};
use crate::time::Epoch;
use super::slice;

type Moving = Gradient<4>;
type Row = [f64; 5];

pub struct Clocks { plain: Clock<f64>, moving: Clock<Moving> }

fn number(&[v, a, b, c, d]: &Row) -> Moving { Gradient { v, d: [a, b, c, d] } }
fn row(Gradient { v, d: [a, b, c, d] }: Moving) -> Row { [v, a, b, c, d] }
fn when(date: Epoch, d: [f64; 4]) -> When<Moving> { When { date, shift: Gradient { v: 0.0, d } } }

fn new(moving: Clock<Moving>) -> *mut Clocks { Box::into_raw(Box::new(Clocks { plain: moving.map(&|g| g.v), moving })) }

/// Offsets as they are given: date, its derivatives, and three numbers.
unsafe fn offsets(n: usize, epochs: *const Epoch, slopes: *const [f64; 4], values: *const [Row; 3]) -> Vec<Offset<Moving>> {
    let (epochs, slopes, values) = unsafe { (slice::from_raw_parts(epochs, n), slice::from_raw_parts(slopes, n), slice::from_raw_parts(values, n)) };
    (0..n).map(|i| {
        let [bias, rate, acceleration] = values[i].each_ref().map(number);
        Offset { at: when(epochs[i], slopes[i]), bias, rate, acceleration }
    }).collect()
}

fn plain(o: &Offset<Moving>) -> Offset<f64> { Offset { at: o.at.date.into(), bias: o.bias.v, rate: o.rate.v, acceleration: o.acceleration.v } }

/// Writes for `n` dates the three numbers that `plain` gives, or if there are `slopes` those of `moving` with derivatives; NaN if there are none.
unsafe fn write(n: usize, epochs: *const Epoch, slopes: *const [f64; 4], out: *mut f64, threads: i32,
        plain: impl Fn(&When<f64>) -> Option<Offset<f64>> + Sync, moving: impl Fn(&When<Moving>) -> Option<Offset<Moving>> + Sync) {
    let epochs = unsafe { slice::from_raw_parts(epochs, n) };
    if slopes.is_null() {
        fill(unsafe { slice::from_raw_parts_mut(out.cast::<[f64; 3]>(), n) }, threads, |i| plain(&epochs[i].into()).map_or([f64::NAN; 3], |o| [o.bias, o.rate, o.acceleration]));
    } else {
        let slopes = unsafe { slice::from_raw_parts(slopes, n) };
        fill(unsafe { slice::from_raw_parts_mut(out.cast::<[Row; 3]>(), n) }, threads,
            |i| moving(&when(epochs[i], slopes[i])).map_or([[f64::NAN; 5]; 3], |o| [o.bias, o.rate, o.acceleration].map(row)));
    }
}

/// A clock with a constant offset.
/// # Safety
/// Free it with `orekit_rs_clock_free`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_clock_constant(value: &Row) -> *mut Clocks { new(Clock::Constant(number(value))) }

/// A polynomial of the time since a date, which may be null for a single term.
/// # Safety
/// `terms` must point to `n` numbers. Free it with `orekit_rs_clock_free`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_clock_polynomial(reference: Option<&Epoch>, slopes: &[f64; 4], n: usize, terms: *const Row) -> *mut Clocks {
    new(Clock::Polynomial { reference: reference.map(|&date| when(date, *slopes)), terms: unsafe { slice::from_raw_parts(terms, n) }.iter().map(number).collect() })
}

/// Interpolates `points` samples; null if there are fewer.
/// # Safety
/// The arrays must have `n` items. Free it with `orekit_rs_clock_free`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_clock_sampled(n: usize, epochs: *const Epoch, slopes: *const [f64; 4], values: *const [Row; 3], points: usize) -> *mut Clocks {
    match Samples::new(unsafe { offsets(n, epochs, slopes, values) }, points) { Ok(s) => new(Clock::Sampled(s)), Err(e) => { super::errors::keep(e); std::ptr::null_mut() } }
}

/// The sum (0) or difference (1) of two clocks, or (2) `n` clocks one after the other, each from its start on, where a null one is a gap.
/// # Safety
/// `clocks` and, for the last kind, `starts` must have `n` items. Free it with `orekit_rs_clock_free`; the clocks are copied.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_clock_combined(kind: i32, n: usize, clocks: *const Option<&Clocks>, starts: *const Epoch) -> *mut Clocks {
    let clocks = unsafe { slice::from_raw_parts(clocks, n) };
    let moving = match (kind, clocks) {
        (0, &[Some(a), Some(b)]) => Clock::Sum(Box::new([a.moving.clone(), b.moving.clone()])),
        (1, &[Some(a), Some(b)]) => Clock::Difference(Box::new([a.moving.clone(), b.moving.clone()])),
        (2, _) => Clock::Aggregated(unsafe { slice::from_raw_parts(starts, n) }.iter().zip(clocks).map(|(&s, c)| (s, c.map(|c| c.moving.clone()))).collect()),
        _ => return std::ptr::null_mut(),
    };
    new(moving)
}

/// # Safety
/// `clock` must come from one of the functions above and not be used afterwards.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_clock_free(clock: *mut Clocks) { if !clock.is_null() { drop(unsafe { Box::from_raw(clock) }); } }

/// First and last date of a clock, 1 if there is none.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_clock_validity(clock: &Clocks, out: &mut [Epoch; 2]) -> i32 { clock.plain.validity().map(|v| *out = v).is_err().into() }

/// Offset, rate and acceleration of a clock at `n` dates, with derivatives if `slopes` is not null.
/// # Safety
/// The arrays must have `n` items, and `out` 3 or 15 doubles for each.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_clock_model_offsets(clock: &Clocks, n: usize, epochs: *const Epoch, slopes: *const [f64; 4], out: *mut f64, threads: i32) {
    unsafe { write(n, epochs, slopes, out, threads, |at| clock.plain.offset(at).ok(), |at| clock.moving.offset(at).ok()); }
}

/// Interpolates `points` of `samples` sorted samples at `n` dates, which may be up to `threshold` seconds outside of them.
/// # Safety
/// The arrays must have as many items as said, and `out` 3 or 15 doubles for each date.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_clock_interpolate(samples: usize, sample_epochs: *const Epoch, sample_slopes: *const [f64; 4], values: *const [Row; 3], points: usize,
        threshold: f64, n: usize, epochs: *const Epoch, slopes: *const [f64; 4], out: *mut f64, threads: i32) {
    let moving = unsafe { offsets(samples, sample_epochs, sample_slopes, values) };
    let numbers: Vec<_> = moving.iter().map(plain).collect();
    unsafe { write(n, epochs, slopes, out, threads, |at| interpolate(&numbers, points, threshold, at).ok(), |at| interpolate(&moving, points, threshold, at).ok()); }
}

/// The value of each of `n` offsets at another date, continued with its rate and acceleration: without derivatives, then with them.
/// # Safety
/// The arrays must have `n` items.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_clock_values(n: usize, epochs: *const Epoch, slopes: *const [f64; 4], values: *const [Row; 3], others: *const Epoch, other_slopes: *const [f64; 4],
        out: *mut [f64; 6]) {
    let offsets = unsafe { offsets(n, epochs, slopes, values) };
    let (others, other_slopes) = unsafe { (slice::from_raw_parts(others, n), slice::from_raw_parts(other_slopes, n)) };
    fill(unsafe { slice::from_raw_parts_mut(out, n) }, 1, |i| {
        let [v, a, b, c, d] = row(offsets[i].value(&when(others[i], other_slopes[i])));
        [plain(&offsets[i]).value(&others[i].into()), v, a, b, c, d]
    });
}

/// Clock models that are read, so that others can have the same parameters.
#[derive(Default)]
pub(super) struct Made(Vec<Model>);

impl Made {
    /// A model: 0 a constant offset; 1 a polynomial by its reference date, if it has one, the name of the clock and the terms; 2 that of a station or satellite with a name; 3 a polynomial of parameters by their numbers;
    /// 4 samples, by how many of them are used and what they are; 5 others one after the other, each by its start and whether there is one; 6 the sum and 7 the difference of two; 8 one of those that were read before; 9 a constant offset that is a parameter by its number.
    pub fn read(&mut self, c: &mut Reader, all: &mut Drivers) -> Option<Result<Model, Error>> {
        let made = match c.int()? {
            0 => Ok(Model::constant(all, c.double()?)),
            1 => { let reference = if c.flag()? { Some(c.date()?) } else { None }; Model::polynomial(all, reference, &c.text()?, &c.list(Reader::double)?) }
            2 => Ok(Model::of_participant(all, &c.text()?)),
            3 => Model::from_parameters(all, c.list(|c| usize::try_from(c.int()?).ok())?),
            4 => {
                let points = usize::try_from(c.int()?).ok()?;
                let samples = c.list(|c| Some(Offset { at: c.date()?.into(), bias: c.double()?, rate: c.double()?, acceleration: c.double()? }))?;
                Ok(Model::Sampled(Samples::new(samples, points).ok()?))
            }
            5 => Ok(Model::Aggregated(c.list(|c| Some((c.date()?, if c.flag()? { Some(self.read(c, all)?.ok()?) } else { None })))?)),
            kind @ 6..8 => {
                let pair = Box::new([self.read(c, all)?.ok()?, self.read(c, all)?.ok()?]);
                Ok(if kind == 6 { Model::Sum(pair) } else { Model::Difference(pair) })
            }
            8 => return Some(Ok(self.0.get(usize::try_from(c.int()?).ok()?)?.clone())),
            9 => Ok(Model::Constant(usize::try_from(c.int()?).ok()?)),
            _ => return None,
        };
        if let Ok(model) = &made { self.0.push(model.clone()); }
        Some(made)
    }
}

/// How many parameters of a model can be selected here.
const SELECTED: usize = 8;

/// Makes parameters and a clock model of them, then changes its parameters, and tells what they and the clock are after each change. Writes as many results to `out` as there is `room` and returns how many there are, or -1 if it makes no sense.
/// # Safety
/// `code` must point to `n` numbers, and `out` to `room` numbers.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_clock_parameters(code: *const i64, n: usize, out: *mut i64, room: usize) -> i64 {
    let code = Reader::new(unsafe { slice::from_raw_parts(code, n) }, Ellipsoid { radius: f64::NAN, flattening: f64::NAN });
    with_parameters(code).map_or(-1, |results| unsafe { results.give(out, room) })
}

fn with_parameters(mut c: Reader) -> Option<Out> {
    let (mut all, mut out) = (Drivers::new(), Out::default());
    // parameters by themselves, with their names, values and reference dates
    for _ in 0..c.int()? {
        let mut d = Driver::new(&c.text()?, 0.0, 1.0, Driver::FREE).ok()?.with(c.double()?);
        d.reference_date = if c.flag()? { Some(c.date()?) } else { None };
        all.insert(d);
    }
    let model = match Made::default().read(&mut c, &mut all)? {
        Ok(model) => { out.int(0); model }
        Err(e) => {
            out.int(if e.is(Orekit::NoReferenceDateForParameter) { 1 } else { 2 });
            for part in e.parts() { if let Part::Text(name) = part { out.name(name); } }
            return Some(out);
        }
    };
    let ids = model.parameters();
    let mut list = List::default();
    loop {
        // then the numbers of terms and dates for which to tell something
        for _ in 0..c.int()? {
            let term = usize::try_from(c.int()?).ok()?;
            out.int(model.term(&all, term).ok().and_then(|id| ids.iter().position(|&k| k == id)).map_or(-1, |k| k as i64));
        }
        out.int(ids.len() as i64);
        for &id in &ids { out.driver(&all[id]); }
        let validity = model.validity(&all);
        out.int(validity.is_ok().into());
        for date in validity.into_iter().flatten() { out.date(date); }
        let mut names: Vec<&str> = Vec::new();
        for &id in &ids { if all[id].selected && !names.contains(&all[id].name.as_str()) { names.push(&all[id].name); } }
        if names.len() > SELECTED { return None; }
        let clock = model.read(&all, &|d| names.iter().position(|name| *name == d.name)).clock;
        let variable = |t: &Term| t.variable().map_or(Gradient::constant(t.value), |i| Gradient::<SELECTED>::variable(i, t.value));
        for _ in 0..c.int()? {
            let date = c.date()?;
            let plain = clock.offset_by(&date.into(), &|t| t.value);
            out.int(plain.is_ok().into());
            if let Ok(o) = plain { for x in [o.bias, o.rate, o.acceleration] { out.double(x); } }
            let changing = clock.offset_with_derivatives(&date.into(), &variable);
            out.int(changing.is_ok().into());
            if let Ok(o) = changing { for x in [o.bias, o.rate, o.acceleration] { out.double(x.v); for d in &x.d[..names.len()] { out.double(*d); } } }
        }
        if c.at_end() { return Some(out); }
        let what = c.int()?;
        let id = if what == 4 { 0 } else { *ids.get(usize::try_from(c.int()?).ok()?)? };
        match what {
            0 => all.set(id, c.double()?),
            1 => all.select(id, c.flag()?),
            2 => { let date = if c.flag()? { Some(c.date()?) } else { None }; all.set_reference_date(id, date); }
            3 => { let validity = [c.date()?, c.date()?]; all.set_validity(id, validity); }
            // from now on parameters with the same name have the same value
            4 => for &id in &ids { all.add(&mut list, id).ok()?; },
            _ => return None,
        }
    }
}
