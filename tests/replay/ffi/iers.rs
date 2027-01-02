//! Tables in the form of those of the IERS conventions.
use super::ccsds::Text;
use super::crd::Lines;
use crate::frames::Conventions;
use crate::iers::{Arguments, Columns, Compiled, NutationArguments, Polynomial, PolynomialUnit, PoissonSeries};
use crate::time::{Epoch, FieldEpoch};
use super::fields::{for_kind, Row};
use super::slice;

const UNITS: [PolynomialUnit; 6] = [PolynomialUnit::Radians, PolynomialUnit::Degrees, PolynomialUnit::ArcSeconds, PolynomialUnit::MilliArcSeconds, PolynomialUnit::MicroArcSeconds, PolynomialUnit::None];

/// `None` if there is no such character or unit.
fn polynomial(variable: i32, unit: i32) -> Option<Polynomial> { Some(Polynomial { variable: char::from_u32(variable as u32)?, unit: *UNITS.get(usize::try_from(unit).ok()?)? }) }

fn give(text: Result<String, String>) -> *mut Text { Box::into_raw(Box::new(text)) }

/// The coefficients of a polynomial for each line of a text, as a line `polynomial|...`, `none` or `error`. All results here are to be read with `orekit_rs_ccsds_text_length` and
/// `orekit_rs_ccsds_text_take`.
/// # Safety
/// `text` must point to `len` bytes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_iers_polynomials(variable: i32, unit: i32, text: *const u8, len: usize) -> *mut Text {
    let text = String::from_utf8_lossy(unsafe { slice::from_raw_parts(text, len) });
    let Some(form) = polynomial(variable, unit) else { return give(Err("no such unit".into())) };
    let mut out = Lines::default();
    for line in text.split('\n') {
        match form.read(line) { Ok(Some(all)) => { out.line("polynomial").number(&all); } Ok(None) => { out.line("none"); } Err(_) => { out.line("error"); } }
    }
    give(Ok(out.0))
}

/// The dates, for each UT1-TAI, and the conventions for the sidereal time; without conventions there is none. Then the kind of numbers with derivatives and for each date the
/// number of this kind that has its derivatives.
#[repr(C)]
pub struct IersDates { year: i32, count: i32, dates: *const Epoch, ut1_tai: *const f64, shifts: *const f64, kind: i32 }

/// What is asked for at the dates with derivatives.
struct Asked<'a> { dates: &'a [Epoch], ut1_tai: &'a [f64], shifts: &'a [f64], conventions: Option<Conventions>, arguments: &'a NutationArguments, series: Option<(&'a [PoissonSeries], &'a Compiled)> }

/// Lines `field|...` with the arguments, or with the values of each series and the values and rates of all together.
fn with_derivatives<T: Row>(asked: &Asked, out: &mut Lines) {
    let mut line = |numbers: &[T]| {
        let mut row = vec![0.0; T::SIZE * numbers.len()];
        for (n, to) in numbers.iter().zip(row.chunks_exact_mut(T::SIZE)) { n.write(to); }
        out.line("field").number(&row);
    };
    for ((&date, &ut1_tai), shift) in asked.dates.iter().zip(asked.ut1_tai).zip(asked.shifts.chunks_exact(T::SIZE)) {
        let at = asked.arguments.at_date(&FieldEpoch::from(date).shifted_by(T::read(shift)), asked.conventions.map(|c| (c, ut1_tai)));
        match asked.series {
            None => { line(&[at.tc]); line(&at.angle); line(&at.rate); }
            Some((all, together)) => {
                line(&all.iter().map(|s| s.value_at(&at)).collect::<Vec<_>>());
                line(&together.values_at(&at));
                line(&together.rates_at(&at));
            }
        }
    }
}

impl IersDates {
    unsafe fn given(&self) -> (&[Epoch], &[f64]) { let n = self.count as usize; unsafe { (slice::from_raw_parts(self.dates, n), slice::from_raw_parts(self.ut1_tai, n)) } }

    unsafe fn arguments(&self, text: &str) -> Result<(NutationArguments, Vec<Arguments>), String> {
        let file = NutationArguments::read(text)?;
        let (dates, ut1_tai) = unsafe { self.given() };
        let all = dates.iter().zip(ut1_tai).map(|(&d, &u)| match Conventions::from_year(self.year) { Some(c) => file.with_sidereal_time(c, d, u), None => file.at(d) }).collect();
        Ok((file, all))
    }

    unsafe fn with_derivatives(&self, arguments: &NutationArguments, series: Option<(&[PoissonSeries], &Compiled)>, out: &mut Lines) {
        let (dates, ut1_tai) = unsafe { self.given() };
        let shifts = unsafe { slice::from_raw_parts(self.shifts, dates.len() * super::fields::orekit_rs_field_size(self.kind)) };
        let asked = Asked { dates, ut1_tai, shifts, conventions: Conventions::from_year(self.year), arguments, series };
        for_kind!(self.kind, with_derivatives(&asked, out));
    }
}

/// The arguments of the nutation and their rates at some dates, with the definitions from a file.
/// # Safety
/// `text` must point to `len` bytes, and the dates to as many items as they say.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_iers_arguments(at: &IersDates, text: *const u8, len: usize) -> *mut Text {
    let text = String::from_utf8_lossy(unsafe { slice::from_raw_parts(text, len) });
    give(unsafe { at.arguments(&text) }.map(|(file, all)| {
        let mut out = Lines::default();
        for a in all { out.line("at").number(&[a.tc]).number(&a.angle).number(&a.rate); }
        unsafe { at.with_derivatives(&file, None, &mut out) };
        out.0
    }))
}

/// Reads tables and gives for each its polynomial, number of terms and values at the dates, and then the values and rates of all together. `text` has the definitions of the arguments and
/// the tables, with a zero between two of them. `columns` has for each table: all columns, the optional one, those of gamma, of the Doodson multipliers and number, of the first Delaunay and
/// planetary multiplier (or -1), the variable and the unit of the polynomial (or -1), the number of powers and for each the columns of sine and cosine (or -1), whose units are in `factors`.
/// # Safety
/// `text` must point to `len` bytes, `columns` and `factors` to what the tables need, and the dates to as many items as they say.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_iers_series(at: &IersDates, columns: *const i32, factors: *const f64, text: *const u8, len: usize) -> *mut Text {
    let text = String::from_utf8_lossy(unsafe { slice::from_raw_parts(text, len) });
    let mut files = text.split('\0');
    let (definitions, arguments) = match unsafe { at.arguments(files.next().unwrap_or_default()) } { Ok(a) => a, Err(e) => return give(Err(e)) };
    let (mut columns, mut factors) = (columns, factors);
    let mut next = || { let c = unsafe { *columns }; columns = unsafe { columns.add(1) }; c };
    let mut factor = || { let f = unsafe { *factors }; factors = unsafe { factors.add(1) }; f };
    let column = |c: i32| usize::try_from(c).ok();
    let mut all = Vec::new();
    for file in files {
        let total = next() as usize;
        let [optional, gamma, doodson, number, delaunay, planetary, variable, unit] = std::array::from_fn(|_| next());
        let sin_cos = (0..next()).map(|_| std::array::from_fn(|_| { let f = factor(); column(next()).map(|c| (c, f)) })).collect();
        let form = Columns { total, optional: column(optional), gamma: column(gamma), doodson: column(doodson).zip(column(number)), delaunay: column(delaunay), planetary: column(planetary), sin_cos, polynomial: polynomial(variable, unit) };
        match form.read(file) { Ok(s) => all.push(s), Err(e) => return give(Err(e)) }
    }
    let mut out = Lines::default();
    for s in &all { out.line("polynomial").number(&s.polynomial); out.line("terms").text(s.terms.len()).number(&arguments.iter().map(|a| s.value(a)).collect::<Vec<_>>()); }
    let together = Compiled::new(&all.iter().collect::<Vec<&PoissonSeries>>());
    for a in &arguments { out.line("together").number(&together.values(a)).number(&together.rates(a)); }
    unsafe { at.with_derivatives(&definitions, Some((&all, &together)), &mut out) };
    give(Ok(out.0))
}
