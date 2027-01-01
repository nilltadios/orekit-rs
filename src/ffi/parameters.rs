//! Parameters, their lists and their sequences: a list of things to do with them, and what they are afterwards.
use super::events::Reader;
use super::fields::{for_kind, Results, Row};
use super::Context;
use crate::ellipsoid::Ellipsoid;
use crate::measurements::ZenithSpan;
use crate::errors::{Error, Hipparchus, Orekit, Part};
use crate::parameters::{named, with_part, DateDriver, Dates, Driver, Drivers, List, Sequence, SequenceBuilder};
use crate::time::{Epoch, FieldEpoch, Scale, TimeOffset};
use crate::troposphere::{Delay, Factors, Whole, Zenith, ZenithDelay};
use super::slice;

/// Numbers for the caller: doubles as their bits, dates as seconds and attoseconds, names as their length and their bytes, eight to a number.
#[derive(Default)]
pub(super) struct Out(pub Vec<i64>);

/// How numbers and dates of a kind are in scripts and results: one with derivatives is its value followed by these.
pub(super) trait Written: Dates<Number: Row> {
    fn number(c: &mut Reader) -> Option<Self::Number> {
        let mut parts = Vec::new();
        for _ in 0..<Self::Number as Row>::SIZE { parts.push(c.double()?); }
        Some(<Self::Number as Row>::read(&parts))
    }
    /// The date itself, and with derivatives a further shift (s).
    fn date(c: &mut Reader) -> Option<Self>;
    fn put(&self, out: &mut Out);
}

impl Written for Epoch {
    fn date(c: &mut Reader) -> Option<Self> { c.date() }
    fn put(&self, out: &mut Out) { out.date(*self); }
}

impl<T: Row> Written for FieldEpoch<T> {
    fn date(c: &mut Reader) -> Option<Self> { let at = FieldEpoch::from(c.date()?); Some(at.shifted_by(Self::number(c)?)) }
    /// As the time since a fixed date.
    fn put(&self, out: &mut Out) { out.number(self.since(&Epoch(TimeOffset::new(0, 0)).shifted(7.6e8).into())); }
}

impl Out {
    fn number<T: Row>(&mut self, x: T) {
        let mut parts = vec![0.0; T::SIZE];
        Results(&mut parts).put(x);
        for x in parts { self.double(x); }
    }
    pub fn int(&mut self, i: i64) { self.0.push(i); }
    pub fn double(&mut self, x: f64) { self.int(if x.is_nan() { f64::NAN } else { x }.to_bits() as i64); }
    pub fn date(&mut self, d: Epoch) { self.int(d.0.seconds); self.int(d.0.attos); }
    pub fn name(&mut self, name: &str) {
        self.int(name.len() as i64);
        for part in name.as_bytes().chunks(8) { let mut eight = [0; 8]; eight[..part.len()].copy_from_slice(part); self.int(i64::from_le_bytes(eight)); }
    }
    pub fn driver<D: Written>(&mut self, d: &Driver<D>) {
        self.name(&d.name);
        let [least, most] = d.limits();
        self.number(d.reference);
        for x in [d.scale, least, most] { self.double(x); }
        for x in [d.value(), d.normalized()] { self.number(x); }
        self.int(d.selected.into());
        for date in d.validity { self.date(date); }
        self.int(d.reference_date.is_some().into());
        if let Some(date) = &d.reference_date { date.put(self); }
    }
    /// 0, or the number of an error, of which 5 has two dates and 7 has two.
    fn done<T>(&mut self, result: &Result<T, Error>) {
        let Err(why) = result else { return self.int(0) };
        let known = [(1, Orekit::TooSmallScaleForParameter), (4, Orekit::NoReferenceValuesSet), (5, Orekit::MissingReferenceValue), (6, Orekit::NonChronologicallySortedEntries), (7, Orekit::OutOfRangeDate),
            (8, Orekit::UnsupportedParameterName), (9, Orekit::NoCachedEntries)];
        let number = if why.is(Hipparchus::NumberTooLarge) { 2 } else if why.is(Hipparchus::NumberTooSmall) { 3 } else { known.iter().find(|k| why.is(k.1)).map_or(-1, |k| k.0) };
        self.int(number);
        let dates = why.parts().iter().filter_map(|p| if let Part::Date(date) = p { Some(*date) } else { None });
        for date in dates.skip(match number { 5 => 0, 7 => 1, _ => 3 }) { self.date(date); }
    }
    /// Writes as many numbers as there is room for, and says how many there are.
    /// # Safety
    /// `out` must point to `room` numbers.
    pub unsafe fn give(&self, out: *mut i64, room: usize) -> i64 {
        unsafe { std::ptr::copy_nonoverlapping(self.0.as_ptr(), out, self.0.len().min(room)) };
        self.0.len() as i64
    }
    fn place(&mut self, result: Result<usize, Error>) {
        self.done(&result);
        if let Ok(k) = result { self.int(k as i64); }
    }
}

/// Changes some of the parameters of a model.
pub(super) fn edit(c: &mut Reader, drivers: &mut [Driver]) -> Option<()> {
    for _ in 0..c.int()? {
        let driver = drivers.get_mut(usize::try_from(c.int()?).ok()?)?;
        driver.name = c.text()?;
        driver.selected = c.flag()?;
        // a reference may be outside the limits, and stays there as long as nothing is set
        let (limits, value) = ([c.double()?, c.double()?], c.double()?);
        if limits[0] != driver.limits()[0] { driver.set_least(limits[0]).ok()?; }
        if limits[1] != driver.limits()[1] { driver.set_most(limits[1]).ok()?; }
        if value != driver.value() { driver.set(value); }
    }
    Some(())
}

/// Reads what to do.
struct Script<'a> { code: Reader<'a>, names: Vec<&'a str> }

impl<'a> Script<'a> {
    fn name(&mut self) -> Option<&'a str> { self.names.get(usize::try_from(self.code.int()?).ok()?).copied() }
    fn place(&mut self) -> Option<usize> { usize::try_from(self.code.int()?).ok() }
    fn limits(&mut self) -> Option<[f64; 2]> { Some([self.code.double()?, self.code.double()?]) }
    fn driver<D: Written>(&mut self) -> Option<Result<Driver<D>, Error>> { Some(Driver::made(self.name()?, D::number(&mut self.code)?, self.code.double()?, self.limits()?)) }

    /// Changes one parameter by itself.
    fn alone<D: Written>(&mut self, out: &mut Out) -> Option<()> {
        let made = self.driver::<D>()?;
        out.done(&made);
        let Ok(mut d) = made else { return Some(()) };
        out.driver(&d);
        while let Some(what) = self.code.int() {
            let done = match what {
                0 => { d.set(D::number(&mut self.code)?); Ok(()) }
                1 => { d.set_normalized(D::number(&mut self.code)?); Ok(()) }
                2 => d.set_least(self.code.double()?),
                3 => d.set_most(self.code.double()?),
                4 => { d.scale = self.code.double()?; Ok(()) }
                5 => { d.reference = D::number(&mut self.code)?; Ok(()) }
                _ => return None,
            };
            out.done(&done);
            out.driver(&d);
        }
        Some(())
    }

    fn date(&mut self, out: &mut Out) -> Option<()> {
        let mut d = DateDriver::new(self.code.date()?, self.name()?, self.code.flag()?);
        out.driver(&d.driver);
        out.int(d.start.into());
        while !self.code.at_end() {
            d.driver.set(self.code.double()?);
            out.double(d.driver.value());
            out.date(d.date());
        }
        Some(())
    }

    /// Changes parameters that are joined by lists. Those that were given come first, then those of the lists.
    fn joined<D: Written>(&mut self, out: &mut Out) -> Option<()> {
        let mut all = Drivers::<D>::default();
        let mut given = Vec::new();
        for _ in 0..self.code.int()? { let d = self.driver()?.ok()?; given.push(all.insert(d)); }
        let mut lists = vec![List::default(); self.place()?];
        while let Some(what) = self.code.int() {
            // a list and a place in it, or -1 and one of those that were given
            let list = self.code.int()?;
            let place = self.place()?;
            let id = if list < 0 { *given.get(place)? } else { let list = lists.get(list as usize)?; all.of(list).nth(place)? };
            let mut found = None;
            let done = match what {
                0 => { all.set(id, D::number(&mut self.code)?); Ok(()) }
                1 => { all.set_normalized(id, D::number(&mut self.code)?); Ok(()) }
                2 => all.set_least(id, self.code.double()?),
                3 => all.set_most(id, self.code.double()?),
                4 => { all.set_scale(id, self.code.double()?); Ok(()) }
                5 => { all.set_reference(id, D::number(&mut self.code)?); Ok(()) }
                6 => { all.select(id, self.code.flag()?); Ok(()) }
                7 => { let date = if self.code.flag()? { Some(D::date(&mut self.code)?) } else { None }; all.set_reference_date(id, date); Ok(()) }
                8 => { all.rename(id, self.name()?); Ok(()) }
                9 => { all.set_validity(id, [self.code.date()?, self.code.date()?]); Ok(()) }
                10 => { let to = self.place()?; all.add(lists.get_mut(to)?, id) }
                11 => { let of = self.place()?; all.sort(lists.get_mut(of)?); Ok(()) }
                12 => { let (of, selected) = (self.place()?, self.code.flag()?); all.filter(lists.get_mut(of)?, selected); Ok(()) }
                13 => { let (of, name) = (self.place()?, self.name()?); let list = lists.get(of)?; found = Some(all.find(list, name).and_then(|id| all.of(list).position(|k| k == id))); Ok(()) }
                _ => return None,
            };
            out.done(&done);
            if let Some(found) = found { out.int(found.map_or(-1, |k| k as i64)); }
            for &id in &given { out.driver(&all[id]); }
            for list in &lists {
                out.int(all.of(list).len() as i64);
                for id in all.of(list) {
                    out.driver(&all[id]);
                    let members = all.members(id);
                    out.int(members.len() as i64);
                    for m in members { out.int(given.iter().position(|g| g == m)? as i64); }
                }
            }
        }
        Some(())
    }

    fn sequence<D: Written>(&mut self) -> Option<Result<Sequence<D>, Error>> {
        let (name, scale, limits) = (self.name()?, self.code.double()?, self.limits()?);
        let default = if self.code.flag()? { Some(D::number(&mut self.code)?) } else { None };
        let mut builder = SequenceBuilder::<D>::made(name, scale, limits, default);
        for _ in 0..self.code.int()? {
            let value = if self.code.flag()? { Some(D::number(&mut self.code)?) } else { None };
            builder = builder.add(value, self.code.date()?, self.code.date()?);
        }
        Some(builder.build())
    }

    /// Makes a sequence, asks for its parameters at some dates, and by some names and parts of names.
    fn along_time<D: Written>(&mut self, out: &mut Out) -> Option<()> {
        let made = self.sequence::<D>()?;
        out.done(&made);
        let Ok(s) = made else { return Some(()) };
        out.int(s.drivers.len() as i64);
        for d in &s.drivers { out.driver(d); }
        for _ in 0..self.code.int()? {
            let date = self.code.date()?;
            let at = s.at(date).and_then(|d| s.drivers.iter().position(|o| std::ptr::eq(o, d)));
            out.int(at.map_or(-1, |k| k as i64));
            out.place(s.number(date));
        }
        while !self.code.at_end() {
            let name = self.name()?;
            out.place(named(&s.drivers, name));
            out.place(with_part(&s.drivers, name));
        }
        Some(())
    }
}

/// Runs a script of `n` numbers for parameters without derivatives (`kind` -1) or with numbers of a kind: 0 for one parameter, 1 for a date, 2 for joined parameters or 3 for a sequence, followed by what to do. `names` has the names that it speaks of, with zeros between them. Writes as many
/// results to `out` as there is `room` and returns how many there are, or -1 for a script that makes no sense.
/// # Safety
/// `code` must point to `n` numbers, `names` to `len` bytes, and `out` to `room` numbers.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_parameters(kind: i32, code: *const i64, n: usize, names: *const u8, len: usize, out: *mut i64, room: usize) -> i64 {
    let (code, names) = unsafe { (slice::from_raw_parts(code, n), slice::from_raw_parts(names, len)) };
    let Ok(names) = std::str::from_utf8(names) else { return -1 };
    let mut script = Script { code: Reader::new(code, Ellipsoid { radius: f64::NAN, flattening: f64::NAN }), names: names.split('\0').collect() };
    let mut results = Out::default();
    fn run<D: Written>(script: &mut Script, out: &mut Out) -> Option<()> {
        match script.code.int() {
            Some(0) => script.alone::<D>(out),
            Some(1) => script.date(out),
            Some(2) => script.joined::<D>(out),
            Some(3) => script.along_time::<D>(out),
            _ => None,
        }
    }
    fn with_derivatives<T: Row>(script: &mut Script, out: &mut Out) -> Option<()> { run::<FieldEpoch<T>>(script, out) }
    let done = if kind < 0 { run::<Epoch>(&mut script, &mut results) } else { for_kind!(kind, with_derivatives(&mut script, &mut results)) };
    if done.is_none() { return -1; }
    unsafe { results.give(out, room) }
}

/// Delays at zenith that follow each other in time, as in Orekit's `TimeSpanEstimatedModel`. `code` has the names of the numbers that are to be found; then a model, which is its delay (m) and what is changed of its parameter; and
/// then others that take its place before or after a date. Gives for each span of time its start, which model it has, its delay and which of the numbers this is, or -1; and then all parameters. `out` gets as many numbers as there is
/// `room`; returns how many there are, or -1 for models that make no sense.
/// # Safety
/// `code` must point to `n` numbers, and `out` to `room` numbers.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_zenith_parameters(ctx: &Context, code: *const i64, n: usize, out: *mut i64, room: usize) -> i64 {
    let code = Reader::new(unsafe { slice::from_raw_parts(code, n) }, Ellipsoid { radius: f64::NAN, flattening: f64::NAN });
    zenith(code, Scale::Utc(&ctx.earth.utc)).map_or(-1, |results| unsafe { results.give(out, room) })
}

fn zenith(mut c: Reader, utc: Scale) -> Option<Out> {
    let names = c.list(Reader::text)?;
    let mut count = 0.0;
    // the hydrostatic delay tells which one it is
    let mut next = |c: &mut Reader| {
        let hydrostatic = Zenith::Of(Whole::Constant(Delay { zenith: [count, 0.0], slant: [0.0; 2] }));
        count += 1.0;
        let (model, mut drivers) = ZenithSpan::always(ZenithDelay { delay: c.double()?, hydrostatic, factors: Factors::One });
        edit(c, &mut drivers)?;
        Some((model, drivers))
    };
    let mut models = ZenithSpan::followed(next(&mut c)?);
    for _ in 0..c.int()? {
        let (before, date, model) = (c.flag()?, c.date()?, next(&mut c)?);
        if before { models.before(model, date, utc); } else { models.after(model, date, utc); }
    }
    let (drivers, spans) = ZenithSpan::following(models, |d| names.iter().position(|n| *n == d.name));
    let mut out = Out::default();
    out.int(spans.len() as i64);
    for s in &spans {
        let Zenith::Of(Whole::Constant(Delay { zenith: [k, _], .. })) = s.model.hydrostatic else { return None };
        out.date(s.since);
        out.int(k as i64);
        out.double(s.model.delay);
        out.int(s.found.map_or(-1, |k| k as i64));
    }
    out.int(drivers.len() as i64);
    for d in &drivers { out.driver(d); }
    Some(out)
}
