//! Earth orientation.
use super::{names, not_given, Kept, Outcome, Source, Times};
use crate::frames::{Conventions, Earth, EopFormat};
use crate::time::{Utc, JULIAN_DAY};
use std::sync::Arc;

type Files = Arc<dyn Fn(&str, Conventions, EopFormat) -> bool + Send + Sync>;

/// What frames of the Earth and UT1 need, for the conventions of 1996, 2003 and 2010, with the corrections by ocean tides or without them.
///
/// It is what the frames of [`Tree::earth`](crate::frames::tree::Tree::earth) are made with. In Orekit, all frames CIRF, TIRF, ITRF, TOD and GTOD need these files, except TOD and GTOD
/// "without EOP corrections", and so VEIS 1950; none do MOD, EME2000, the ecliptic and TEME. Those that need none can be made with [`Times::utc`] alone, see
/// [`Tree::uncorrected`](crate::frames::tree::Tree::uncorrected).
pub struct Earths { from: Option<From>, kept: [Kept<Arc<Earth>>; 6] }

struct From { source: Source, times: Arc<Times>, files: Files, longest_gap: f64 }

const CONVENTIONS: [Conventions; 3] = [Conventions::Iers1996, Conventions::Iers2003, Conventions::Iers2010];

fn place(conventions: Conventions, tides: bool) -> usize { 2 * CONVENTIONS.iter().position(|&c| c == conventions).unwrap() + tides as usize }

impl Earths {
    pub fn new(source: &Source, times: &Arc<Times>) -> Self { Self::of_files(source, times, names::orientation) }

    /// Earth orientation from files with names of the user, who says for which conventions and in which format each is.
    pub fn of_files(source: &Source, times: &Arc<Times>, files: impl Fn(&str, Conventions, EopFormat) -> bool + Send + Sync + 'static) -> Self {
        Self { from: Some(From { source: source.clone(), times: Arc::clone(times), files: Arc::new(files), longest_gap: 5.0 * JULIAN_DAY }), kept: Default::default() }
    }

    /// The same with an error only if there is more time (s) between two days of the Earth orientation, and not already with more than five days.
    pub fn with_longest_gap(self, seconds: f64) -> Self { Self { from: self.from.map(|f| From { longest_gap: seconds, ..f }), kept: Default::default() } }

    /// Only these, each for its own conventions and with tides or without them.
    pub fn given(earths: impl IntoIterator<Item = Earth>) -> Self {
        let mut own = Self { from: None, kept: Default::default() };
        for earth in earths { let at = place(earth.eop.conventions, earth.eop.tides); own.kept[at] = Arc::new(earth).into(); }
        own
    }

    /// The leap seconds with which the files are read: also here those of the set may be others if it has been put together from several.
    pub fn utc(&self) -> Outcome<&Utc> {
        match &self.from { Some(from) => from.times.utc(), None => self.kept.iter().find_map(|k| k.get(|| Err(not_given(""))).ok()).map(|earth| &earth.utc).ok_or_else(|| not_given("Earth orientation")) }
    }

    /// Earth orientation for some conventions. Without `tides` it is what Orekit calls simple. If there are no files at all it is an error, or as in Orekit one without any corrections.
    pub fn earth(&self, conventions: Conventions, tides: bool) -> Outcome<&Arc<Earth>> {
        self.kept[place(conventions, tides)].get(|| {
            let From { source, times, files, longest_gap } = self.from.as_ref().ok_or_else(|| not_given("Earth orientation for these conventions"))?;
            source.read(|data, how| data.read_earth_of(|_| times.utc().cloned(), conventions, tides, |name, format| files(name, conventions, format), *longest_gap, how)).map(Arc::new)
        })
    }
}
