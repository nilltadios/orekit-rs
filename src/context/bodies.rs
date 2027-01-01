//! Ephemerides of the Sun, the Moon and the planets.
use super::{names, not_given, Kept, Named, Outcome, Source};
use crate::bodies::files::{At, Files};
use crate::bodies::{Constants, Ephemeris};
use crate::data::Stop;
use crate::errors::Orekit;
use crate::time::Epoch;
use std::sync::Arc;

/// The Sun, the Moon and the planets from the files of the JPL and the IMCCE.
///
/// All files of the first kind that there is are put together; where they overlap, the first one counts. Orekit reads those around a date when it is needed: at least fifty days before it and
/// after it. Then it matters which dates were asked for before, but only if files that overlap do not agree.
pub struct Bodies { from: Option<(Source, Vec<Named>)>, span: Option<(Epoch, Epoch)>, kept: Kept<(Ephemeris, Constants)> }

impl Bodies {
    pub fn new(source: &Source) -> Self { Self::of_files(source, vec![Arc::new(names::jpl), Arc::new(names::jpl_2021), Arc::new(names::inpop)]) }

    /// Ephemerides from files with names of the user. The first name counts for which there is a file with constants.
    pub fn of_files(source: &Source, kinds: Vec<Named>) -> Self { Self { from: Some((source.clone(), kinds)), span: None, kept: Kept::default() } }

    pub fn given(ephemeris: Ephemeris, constants: Constants) -> Self { Self { from: None, span: None, kept: (ephemeris, constants).into() } }

    /// The same with only what is needed between two dates, which takes less memory: all of them take about 200 kB per year.
    pub fn between(self, from: Epoch, to: Epoch) -> Self { Self { from: self.from, span: Some((from, to)), kept: Kept::default() } }

    pub fn ephemeris(&self) -> Outcome<&Ephemeris> { self.both().map(|b| &b.0) }

    /// The constants of the first file.
    pub fn constants(&self) -> Outcome<&Constants> { self.both().map(|b| &b.1) }

    fn both(&self) -> Outcome<&(Ephemeris, Constants)> {
        self.kept.get(|| {
            let (source, kinds) = self.from.as_ref().ok_or_else(|| not_given("ephemerides"))?;
            source.read(|data, how| {
                let mut last = None;
                for named in kinds {
                    let mut files = Files::default();
                    let read = if how.is_strict() {
                        data.each(|name| named(name), how, |file, how| files.add(&file.content, how).map_err(Stop::File), |_, ()| true).map_err(Stop::why)?;
                        Ok(())
                    } else {
                        let (mut read, before) = (Ok(()), how.problems().len());
                        let dead = data.by_place(|name| named(name), how, |place, file, how| {
                            let at = At { place, archive: file.path.split_once("!/").map(|p| p.0.to_string()), ending: file.ending.clone() };
                            let (used, why) = files.add_like_orekit(file.records(), at, file.damage.is_some(), how);
                            let why = why.or_else(|| file.damage.clone()).map(|why| why.of_file(&file.path));
                            if let Some(why) = why { let text = why.to_string(); _ = how.note(0, if text.contains(&file.path) { text } else { format!("{}: {text}", file.path) }); read = Err(why); }
                            used
                        });
                        files.end_archives(&dead);
                        // Orekit looks for the constants first and is content with one file, but what is damaged behind that is an error, and then it does not look into another place
                        if how.problems().len() > before {
                            let constants = data.each(|name| named(name), how, |file, _| Files::check_header(file.records()).map_err(|why| if file.damage.is_some() && Files::is_cut(file.records()) { Stop::Place(why) } else { Stop::File(why) }), |_, ()| false);
                            if let Err(why) = constants { last = Some(why.why()); continue; }
                        }
                        read
                    };
                    // Orekit takes constants also from a file that it cannot use otherwise
                    if let Some(both) = files.finish(self.span, how) { return Ok(both); }
                    // the error of the last names counts, also if it is only that there is no such file
                    last = read.err();
                }
                Err(last.unwrap_or_else(|| Orekit::NoJplEphemeridesBinaryFilesFound.into()))
            })
        })
    }
}
