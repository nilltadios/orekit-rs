//! Leap seconds.
use super::{names, Kept, Named, Outcome, Source};
use crate::data::{Data, Stop};
use crate::errors::Orekit;
use crate::reading::Reading;
use crate::time::Utc;
use std::sync::Arc;

/// The formats of files with leap seconds.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum LeapSeconds {
    /// `tai-utc.dat` of the USNO.
    Usno,
    /// `UTC-TAI.history` of the IERS.
    Iers,
    /// `LeapSecond.dat` of AGI.
    Agi,
}

/// What time scales need: only UTC, UT1 and those that follow them need files. UT1 is with the Earth orientation, see [`super::Earths`].
pub struct Times { from: Option<(Source, Vec<(LeapSeconds, Named)>)>, utc: Kept<Utc> }

impl Times {
    pub fn new(source: &Source) -> Self {
        Self::of_files(source, vec![(LeapSeconds::Usno, Arc::new(names::tai_utc)), (LeapSeconds::Iers, Arc::new(names::utc_tai_history)), (LeapSeconds::Agi, Arc::new(names::agi_leap_seconds))])
    }

    /// Leap seconds from files with names of the user. The first kind of which there is a file counts.
    pub fn of_files(source: &Source, kinds: Vec<(LeapSeconds, Named)>) -> Self { Self { from: Some((source.clone(), kinds)), utc: Kept::default() } }

    pub fn given(utc: Utc) -> Self { Self { from: None, utc: utc.into() } }

    /// Leap seconds. A file that cannot be read is an error, or left out like in Orekit, which goes on with the next file of the same kind then, but not with those of the next kind.
    pub fn utc(&self) -> Outcome<&Utc> { self.utc.get(|| self.from.as_ref().map_or(Err(super::not_given("leap seconds")), |(source, kinds)| source.read(|data, how| read(data, kinds, how)))) }
}

fn read(data: &Data, kinds: &[(LeapSeconds, Named)], how: &mut Reading) -> Outcome<Utc> {
    for (kind, named) in kinds {
        let read = match kind { LeapSeconds::Usno => Utc::read_tai_utc_dat, LeapSeconds::Iers => Utc::read_history, LeapSeconds::Agi => Utc::read_agi };
        let mut found = None;
        data.each(|name| named(name), how, |file, how| file.closed(read(&file.text(), how), how), |_, utc| { found = Some(utc); false }).map_err(Stop::why)?;
        if let Some(utc) = found { return Ok(utc); }
    }
    Err(Orekit::NoIersUtcTaiHistoryDataLoaded.into())
}
