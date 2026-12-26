//! Solar and geomagnetic activity.
use super::{names, Kept, Named, Outcome, Source, Times};
use crate::atmosphere::{Days, Forecast, Indexed, SolarIndices, SpaceWeather, Strength};
use crate::data::{Data, DataFile, Stop};
use crate::reading::Reading;
use crate::time::Utc;
use std::sync::Arc;

/// The files that the models of the upper atmosphere need. All files of a kind are put together.
///
/// Orekit has no context for them: it has classes that are made with a time scale and the names of the files, and those are used here.
pub struct Weather { from: From, observed: Kept<SpaceWeather>, indices: Kept<SolarIndices>, forecasts: [Kept<Forecast>; 3] }

struct From { source: Source, times: Arc<Times>, files: [Named; 4] }

impl Weather {
    pub fn new(source: &Source, times: &Arc<Times>) -> Self { Self::of_files(source, times, [Arc::new(names::cssi), Arc::new(names::solfsmy), Arc::new(names::dtc), Arc::new(names::marshall)]) }

    /// With the names of the files for [`Self::observed`], the two for [`Self::indices`], and those for [`Self::forecast`].
    pub fn of_files(source: &Source, times: &Arc<Times>, files: [Named; 4]) -> Self {
        Self { from: From { source: source.clone(), times: Arc::clone(times), files }, observed: Kept::default(), indices: Kept::default(), forecasts: Default::default() }
    }

    /// The leap seconds with which the files are read. Those who ask for values at a date give the same ones, also in a set that has been put together from several.
    pub fn utc(&self) -> Outcome<&Utc> { self.from.times.utc() }

    /// Observed and predicted activity from files of CSSI, such as `SpaceWeather-All-v1.2.txt`.
    pub fn observed(&self) -> Outcome<&SpaceWeather> {
        self.observed.get(|| self.from.read(|data, utc, how| {
            let mut days = Days::default();
            self.from.all(0, data, how, |file, how| days.add(&file.text(), file.is_whole(), utc, how))?;
            days.finish(how)
        }))
    }

    /// The indices for the atmosphere of Jacchia and Bowman of 2008, from `SOLFSMY.TXT` and `DTCFILE.TXT`.
    pub fn indices(&self) -> Outcome<&SolarIndices> {
        self.indices.get(|| self.from.read(|data, utc, how| {
            let mut all = Indexed::default();
            self.from.all(1, data, how, |file, how| all.add_fluxes(&file.text(), file.is_whole(), utc, how))?;
            // without them Orekit does not look for the other files
            if !all.has_fluxes() { return Err("no solar indices".into()); }
            self.from.all(2, data, how, |file, how| all.add_storms(&file.text(), utc, how))?;
            all.finish()
        }))
    }

    /// Predictions of the Marshall Space Flight Center, from files such as `Jul2021F10.txt`. For each month the latest one counts.
    pub fn forecast(&self, strength: Strength) -> Outcome<&Forecast> {
        self.forecasts[strength as usize].get(|| self.from.read(|data, utc, how| {
            let mut all = Forecast::new(strength);
            self.from.all(3, data, how, |file, _| all.collect(&file.text(), file.is_whole(), utc).map_err(|line| if line == 0 { "there are no predictions".into() } else { format!("cannot read line {line}") }))?;
            if all.dates().is_none() { return Err("there is no file with predictions of the solar activity".into()); }
            if all.has_one_month() { return Err("the predictions of the solar activity have only one month".into()); }
            all.finish(utc);
            Ok(all)
        }))
    }
}

impl From {
    fn read<T>(&self, read: impl FnOnce(&Data, &Utc, &mut Reading) -> Outcome<T>) -> Outcome<T> { let utc = self.times.utc()?; self.source.read(|data, how| read(data, utc, how)) }

    fn all(&self, kind: usize, data: &Data, how: &mut Reading, mut add: impl FnMut(&DataFile, &mut Reading) -> Outcome<()>) -> Outcome<()> {
        data.each(|name| self.files[kind](name), how, |file, how| file.closed(add(file, how), how), |_, ()| true).map_err(Stop::why)
    }
}
