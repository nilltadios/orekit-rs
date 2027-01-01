//! Tables in the form of those of the IERS conventions.
use super::ccsds::Text;
use super::crd::Lines;
use super::errors::{line, said};
use crate::errors::Error;
use crate::frames::Conventions;
use crate::iers::{Arguments, Columns, Compiled, NutationArguments, Polynomial, PolynomialUnit, PoissonSeries};
use crate::time::Epoch;
use super::slice;

const UNITS: [PolynomialUnit; 6] = [PolynomialUnit::Radians, PolynomialUnit::Degrees, PolynomialUnit::ArcSeconds, PolynomialUnit::MilliArcSeconds, PolynomialUnit::MicroArcSeconds, PolynomialUnit::None];

/// `None` if there is no such character or unit.
fn polynomial(variable: i32, unit: i32) -> Option<Polynomial> { Some(Polynomial { variable: char::from_u32(variable as u32)?, unit: *UNITS.get(usize::try_from(unit).ok()?)? }) }

fn give(text: Result<String, Error>) -> *mut Text { Box::into_raw(Box::new(text.map_err(said))) }

/// The coefficients of a polynomial for each line of a text, as a line `polynomial|...`, `none` or an error. All results here are to be read with `orekit_rs_ccsds_text_length` and
/// `orekit_rs_ccsds_text_take`.
/// # Safety
/// `text` must point to `len` bytes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_iers_polynomials(variable: i32, unit: i32, text: *const u8, len: usize) -> *mut Text {
    let text = String::from_utf8_lossy(unsafe { slice::from_raw_parts(text, len) });
    let Some(form) = polynomial(variable, unit) else { return give(Err(Error::refused("no such unit"))) };
    let mut out = Lines::default();
    for text in text.split('\n') {
        match form.read(text) { Ok(Some(all)) => { out.line("polynomial").number(&all); } Ok(None) => { out.line("none"); } Err(e) => { out.line(&line(e, None)); } }
    }
    give(Ok(out.0))
}

/// The dates, for each UT1-TAI, and the conventions for the sidereal time; without conventions there is none.
#[repr(C)]
pub struct IersDates { year: i32, count: i32, dates: *const Epoch, ut1_tai: *const f64 }

impl IersDates {
    unsafe fn arguments(&self, text: &str) -> Result<Vec<Arguments>, Error> {
        let file = NutationArguments::read(text)?;
        let n = self.count as usize;
        let (dates, ut1_tai) = unsafe { (slice::from_raw_parts(self.dates, n), slice::from_raw_parts(self.ut1_tai, n)) };
        Ok(dates.iter().zip(ut1_tai).map(|(&d, &u)| match Conventions::from_year(self.year) { Some(c) => file.with_sidereal_time(c, d, u), None => file.at(d) }).collect())
    }
}

/// The arguments of the nutation and their rates at some dates, with the definitions from a file.
/// # Safety
/// `text` must point to `len` bytes, and the dates to as many items as they say.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_iers_arguments(at: &IersDates, text: *const u8, len: usize) -> *mut Text {
    let text = String::from_utf8_lossy(unsafe { slice::from_raw_parts(text, len) });
    give(unsafe { at.arguments(&text) }.map(|all| {
        let mut out = Lines::default();
        for a in all { out.line("at").number(&[a.tc]).number(&a.angle).number(&a.rate); }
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
    let arguments = match unsafe { at.arguments(files.next().unwrap_or_default()) } { Ok(a) => a, Err(e) => return give(Err(e)) };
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
    give(Ok(out.0))
}
