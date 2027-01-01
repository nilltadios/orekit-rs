//! Gravity fields and ocean tides.
use super::{locked, names, Named, Outcome, Source};
use crate::data::{Data, Stop};
use crate::errors::{Error, Orekit, Part};
use crate::propagation::{GravityFile, GravityFormat, TideSystem};
use crate::reading::Reading;
use crate::tides::{read_amplitudes, Load, Waves};
use std::collections::HashMap;
use std::sync::{Arc, Mutex};

/// Files with gravity fields in one format.
#[derive(Clone)]
pub struct GravityReader { pub format: GravityFormat, pub named: Named, /// Whether coefficients that a file does not have are zero.
    pub missing: bool }

/// Gravity fields and models of the ocean tides.
///
/// As in Orekit, the first file with the wanted degree and order counts, and it is kept for later wishes: which file is used for a small field can depend on the larger ones that were
/// wanted before. Whoever does not want this asks for the largest field first, or uses only one file.
pub struct GravityFields { source: Source, load: Load, fields: Mutex<Vec<(GravityReader, Option<GravityFile>)>>, tides: Mutex<Vec<TideReader>> }

impl GravityFields {
    pub fn new(source: &Source) -> Self {
        let usual: [(GravityFormat, Named); 5] = [(GravityFormat::Icgem, Arc::new(names::icgem)), (GravityFormat::Shm, Arc::new(names::shm)), (GravityFormat::Egm, Arc::new(names::egm)),
            (GravityFormat::Grgs, Arc::new(names::grgs)), (GravityFormat::Sha, Arc::new(names::sha))];
        Self::of_files(source, usual.map(|(format, named)| GravityReader { format, named, missing: false }).into())
    }

    /// Gravity fields from files with names of the user. The first kind with a file of the wanted degree and order counts.
    pub fn of_files(source: &Source, readers: Vec<GravityReader>) -> Self {
        Self { source: source.clone(), load: Load::Iers, fields: Mutex::new(readers.into_iter().map(|r| (r, None)).collect()), tides: Mutex::default() }
    }

    /// The same with other numbers for how the solid Earth yields to the ocean tides, for models that give the height of the water.
    pub fn with_load(self, load: Load) -> Self { Self { load, tides: Mutex::default(), ..self } }

    /// Normalized coefficients up to a degree and order.
    pub fn normalized(&self, degree: usize, order: usize) -> Outcome<GravityFile> { self.field(degree, order, true) }

    /// Coefficients without normalization, up to degree 85 or so.
    pub fn plain(&self, degree: usize, order: usize) -> Outcome<GravityFile> { self.field(degree, order, false) }

    fn field(&self, degree: usize, order: usize, normalized: bool) -> Outcome<GravityFile> {
        let mut readers = locked(&self.fields);
        self.source.read(|data, how| {
            for (reader, kept) in readers.iter_mut() {
                let enough = |kept: &Option<GravityFile>| kept.as_ref().is_some_and(|f| f.degree >= degree && f.order >= order);
                if enough(kept) { data.nothing(how).map_err(Stop::why)?; } else {
                    let kept = std::cell::RefCell::new(&mut *kept);
                    // these are always read as a whole
                    let [most, orders] = if reader.format == GravityFormat::Sha { [usize::MAX; 2] } else { [degree, order] };
                    data.each(|name| (reader.named)(name), how, |file, how| {
                        // a file that cannot be read does not leave the one before it
                        **kept.borrow_mut() = None;
                        let read = GravityFile::read_raw(reader.format, &file.content, most, orders, reader.missing, how);
                        // for a line of such a file Orekit has an exception of the kind that keeps it from reading the other files of a folder
                        let breaks = reader.format == GravityFormat::Grgs && read.as_ref().is_err_and(|e| e.is(Orekit::UnableToParseLineInFile));
                        let mut field = file.closed(read, how).map_err(|e| match e { Stop::File(why) if breaks => Stop::Place(why), e => e })?;
                        if matches!(reader.format, GravityFormat::Egm | GravityFormat::EgmWgs84) { field.tides = TideSystem::of_egm(&file.path); }
                        **kept.borrow_mut() = Some(field);
                        Ok(())
                    }, |_, ()| !enough(*kept.borrow())).map_err(Stop::why)?;
                }
                if let Some(file) = kept && file.degree >= degree && file.order >= order { return file.limited(degree, order, normalized); }
            }
            Err(Orekit::NoGravityFieldDataLoaded.into())
        })
    }

    /// Ocean tides from the first file that goes up to a degree and order: one with coefficients, or else one with the height of the water, which is read with the amplitudes in `hf-fes2004.dat`
    /// if there are any.
    pub fn ocean_tides(&self, degree: usize, order: usize) -> Outcome<Arc<Waves>> {
        let mut readers = locked(&self.tides);
        self.source.read(|data, how| {
            if readers.is_empty() {
                // Orekit keeps this one if the amplitudes cannot be read, and never looks for heights again then
                readers.push(TideReader { heights: None, kept: None });
                match amplitudes(data, how) {
                    Ok(amplitudes) => readers.push(TideReader { heights: Some((self.load, amplitudes)), kept: None }),
                    Err(why) => { if how.is_strict() { readers.clear(); } return Err(why); }
                }
            }
            let mut short = None;
            for reader in readers.iter_mut() { if let Some(waves) = reader.read(data, degree, order, how, &mut short)? { return Ok(waves); } }
            Err(short.unwrap_or_else(|| Orekit::NoOceanTideDataLoaded.into()))
        })
    }
}

/// A reader of coefficients, or of heights with the amplitudes of the waves; and what it read last.
struct TideReader { heights: Option<(Load, HashMap<i32, f64>)>, kept: Option<Arc<Waves>> }

impl TideReader {
    /// The last file that is only too small is left in `short`, if no other reader had one.
    fn read(&mut self, data: &Data, degree: usize, order: usize, how: &mut Reading, short: &mut Option<Error>) -> Outcome<Option<Arc<Waves>>> {
        let Self { heights, kept } = self;
        let mut small = None;
        let fits = |kept: &Option<Arc<Waves>>| kept.as_ref().is_some_and(|w| w.ends_at(degree, order));
        if fits(kept) { data.nothing(how).map_err(Stop::why)?; } else {
            let kept = std::cell::RefCell::new(&mut *kept);
            data.each(if heights.is_some() { names::tide_heights } else { names::tide_coefficients }, how, |file, how| {
                **kept.borrow_mut() = None;
                let read = match &heights { None => Waves::read_coefficients(&file.text(), degree, order, how), Some((load, amplitudes)) => Waves::read_heights(&file.text(), degree, order, *load, amplitudes, how) };
                // nothing is wrong with a file that is only too small
                let is_short = |e: &Error| e.is(Orekit::OceanTideDataDegreeOrderLimits) || e.is(Orekit::OceanTideLoadDeformationLimits);
                if how.is_strict() && file.damage.is_none() && let Err(e) = &read && is_short(e) {
                    small = Some(e.clone().in_file(&file.path));
                    return Err(Stop::Unfit);
                }
                **kept.borrow_mut() = Some(Arc::new(file.closed(read, how)?));
                Ok(())
            }, |_, ()| !fits(*kept.borrow())).map_err(Stop::why)?;
        }
        if short.is_none() { *short = small; }
        Ok(kept.clone().filter(|_| fits(kept)))
    }
}

/// The amplitudes of the first file that has some.
fn amplitudes(data: &Data, how: &mut Reading) -> Outcome<HashMap<i32, f64>> {
    let mut all = HashMap::new();
    data.each(names::tide_amplitudes, how, |file, how| {
        let read = Some(read_amplitudes(&file.text())).filter(|a| !a.is_empty()).ok_or_else(|| Error::new(Orekit::NotASupportedIersDataFile, [Part::File]));
        file.closed(read, how)
    }, |_, found| { all = found; false }).map_err(Stop::why)?;
    Ok(all)
}
