//! The magnetic field of the Earth.
use super::{names, Kept, Named, Outcome, Source};
use crate::data::Stop;
use crate::errors::{Error, Orekit};
use crate::magnetic::{Field, MagneticModels};
use std::sync::Arc;

/// The models of the magnetic field in `IGRF.COF` and `WMM.COF`.
pub struct MagneticFields { from: Option<(Source, [Named; 2])>, igrf: Kept<MagneticModels>, wmm: Kept<MagneticModels> }

impl MagneticFields {
    pub fn new(source: &Source) -> Self { Self::of_files(source, Arc::new(names::igrf), Arc::new(names::wmm)) }

    pub fn of_files(source: &Source, igrf: Named, wmm: Named) -> Self { Self { from: Some((source.clone(), [igrf, wmm])), igrf: Kept::default(), wmm: Kept::default() } }

    pub fn given(igrf: MagneticModels, wmm: MagneticModels) -> Self { Self { from: None, igrf: igrf.into(), wmm: wmm.into() } }

    /// The international reference field for all years.
    pub fn igrf_models(&self) -> Outcome<&MagneticModels> { self.igrf.get(|| self.read(0)) }

    /// The world magnetic model for all years.
    pub fn wmm_models(&self) -> Outcome<&MagneticModels> { self.wmm.get(|| self.read(1)) }

    /// The international reference field in some year (with decimals).
    pub fn igrf(&self, year: f64) -> Outcome<Field> { self.igrf_models()?.at(year) }

    /// The world magnetic model in some year (with decimals).
    pub fn wmm(&self, year: f64) -> Outcome<Field> { self.wmm_models()?.at(year) }

    fn read(&self, which: usize) -> Outcome<MagneticModels> {
        let (source, named) = self.from.as_ref().ok_or_else(|| super::not_given("models of the magnetic field"))?;
        let (kind, names) = [("IGRF", "^IGRF\\.COF$"), ("WMM", "^WMM\\.COF$")][which];
        let mut found = None;
        source.read(|data, how| data.each(|name| named[which](name), how, |file, how| {
            let read = MagneticModels::read_any(&file.text(), how);
            Stop::of(read, how, file.damage.as_ref())?.ok_or(Stop::Unfit)
        }, |_, models| { found = Some(models); false }).map_err(Stop::why))?;
        found.map(|mut models| { models.kind = kind; models }).ok_or_else(|| Error::new(Orekit::UnableToFindResource, [names.into()]))
    }
}
