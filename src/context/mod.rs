//! Sets of data: what files say about time, the Earth, the planets and the weather in space, found by their names and read when it is first needed.
//!
//! A [`DataSet`] has the parts of Orekit's data contexts, and [`Weather`], for which Orekit has no context. There is none that all of a program shares: whoever wants one keeps it in a
//! value, or in a [`OnceLock`] of its own. Several can be used at once, and be made of parts of others.
//!
//! ```
//! use orekit_rs::{context::{DataSet, Source}, data::{Data, Filters, Place, Source as File}};
//! use std::sync::Arc;
//! let leap_seconds = " 1972 JAN  1 =JD 2441317.5  TAI-UTC=  10.0       S + (MJD - 41317.) X 0.0      S\n";
//! let place = Place::Files(vec![File::Content { name: "tai-utc.dat".into(), content: leap_seconds.as_bytes().into() }]);
//! let time_only = DataSet::new(&Source::strict(Data::with([place], Filters::default())));
//! assert!(time_only.times.utc().is_ok() && time_only.bodies.ephemeris().is_err());
//! // all else from another set
//! let both = DataSet { times: Arc::clone(&time_only.times), ..DataSet::empty() };
//! assert!(std::ptr::eq(both.times.utc().unwrap(), time_only.times.utc().unwrap()));
//! ```
//!
//! What has been read is given as a reference to a value that does not change, so that threads use it without locks. Only those that ask while it is read have to wait. If it cannot be
//! read, the error is given and not kept: the next one who asks looks for files again, as in Orekit.
//!
//! Where Orekit looks at the files again and again, here they are read once: Orekit reads the Earth orientation for each frame and time scale anew, and the ephemerides for a hundred days at
//! a time. It makes a difference only if the files change.
mod bodies;
mod earths;
mod gravity;
mod magnetic;
pub mod names;
mod times;
mod weather;
pub use bodies::Bodies;
pub use earths::Earths;
pub use gravity::{GravityFields, GravityReader};
pub use magnetic::MagneticFields;
pub use times::{LeapSeconds, Times};
pub use weather::Weather;

use crate::data::Data;
use crate::errors::{Error, Orekit};
use crate::reading::{Problem, Reading};
use std::path::Path;
use std::sync::{Arc, Mutex, MutexGuard, OnceLock, PoisonError};

type Outcome<T> = Result<T, Error>;

/// For a part of a set that was given, and does not have what is asked for.
#[cold]
fn not_given(what: &str) -> Error { Error::refused(format!("{what} that was not given")) }

/// Says whether a file has the name of some kind of files; those of Orekit are in [`names`].
pub type Named = Arc<dyn Fn(&str) -> bool + Send + Sync>;

/// Where parts of a set look for files, and how they read them. Clones share the places and the problems.
#[derive(Clone)]
pub struct Source { data: Arc<Data>, like_orekit: bool, problems: Arc<Mutex<Vec<Problem>>> }

impl Source {
    /// Refuses files that cannot be read as a whole, see [`crate::reading`].
    pub fn strict(data: impl Into<Arc<Data>>) -> Self { Self { data: data.into(), like_orekit: false, problems: Arc::default() } }

    /// Reads damaged files as Orekit does, and goes on with others as it does.
    pub fn like_orekit(data: impl Into<Arc<Data>>) -> Self { Self { like_orekit: true, ..Self::strict(data) } }

    pub fn data(&self) -> &Data { &self.data }

    /// What was wrong with files that were read like Orekit so far.
    pub fn problems(&self) -> Vec<Problem> { locked(&self.problems).clone() }

    fn read<T>(&self, read: impl FnOnce(&Data, &mut Reading) -> Outcome<T>) -> Outcome<T> {
        let mut how = if self.like_orekit { Reading::like_orekit() } else { Reading::strict() };
        let read = read(&self.data, &mut how);
        if self.like_orekit { locked(&self.problems).extend_from_slice(how.problems()); }
        read
    }
}

/// A thread that ended while it had the lock leaves nothing half done here.
fn locked<T>(m: &Mutex<T>) -> MutexGuard<'_, T> { m.lock().unwrap_or_else(PoisonError::into_inner) }

/// Something that is read when it is first asked for, and again after an error.
struct Kept<T> { value: OnceLock<T>, reading: Mutex<()> }

impl<T> Default for Kept<T> { fn default() -> Self { Self { value: OnceLock::new(), reading: Mutex::new(()) } } }

impl<T> Kept<T> {
    fn get(&self, read: impl FnOnce() -> Outcome<T>) -> Outcome<&T> {
        if let Some(value) = self.value.get() { return Ok(value); }
        let _only_one = locked(&self.reading);
        if let Some(value) = self.value.get() { return Ok(value); }
        let value = read()?;
        Ok(self.value.get_or_init(|| value))
    }
}

impl<T> From<T> for Kept<T> { fn from(value: T) -> Self { Self { value: value.into(), ..Self::default() } } }

/// All parts of a set. Clones share them.
#[derive(Clone)]
pub struct DataSet {
    pub times: Arc<Times>,
    pub earths: Arc<Earths>,
    pub bodies: Arc<Bodies>,
    pub gravity: Arc<GravityFields>,
    pub magnetic: Arc<MagneticFields>,
    pub weather: Arc<Weather>,
}

impl DataSet {
    /// Parts that find the usual files.
    pub fn new(source: &Source) -> Self {
        let times = Arc::new(Times::new(source));
        Self {
            earths: Earths::new(source, &times).into(),
            bodies: Bodies::new(source).into(),
            gravity: GravityFields::new(source).into(),
            magnetic: MagneticFields::new(source).into(),
            weather: Weather::new(source, &times).into(),
            times,
        }
    }

    /// The usual files of a folder such as `orekit-data`, or an error if there is no such folder.
    pub fn from_folder(folder: impl AsRef<Path>) -> Outcome<Self> {
        let folder = folder.as_ref();
        if !folder.is_dir() { return Err(Error::new(if folder.exists() { Orekit::NotADirectory } else { Orekit::DataRootDirectoryDoesNotExist }, [folder.display().to_string().into()])); }
        Ok(Self::new(&Source::strict(Data::new([folder]))))
    }

    /// The usual files of the folders and archives in the variable `OREKIT_DATA_PATH` of the environment, see [`Data::from_environment`]. Orekit does so with the property
    /// `orekit.data.path` of the Java machine if nothing else is said.
    pub fn from_environment() -> Outcome<Self> { Ok(Self::new(&Source::strict(Data::from_environment()?))) }

    /// Without any files: all that is asked for is an error. For the parts that a program should not use, as Orekit's `ExceptionalDataContext`.
    pub fn empty() -> Self { Self::new(&Source::strict(Data::new([] as [&Path; 0]))) }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::data::{FileFilter, Filters, Place, Source as File};
    use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};

    /// Counts how often files are read, and damages them for as long as it is told to.
    struct Counting { reads: Arc<AtomicUsize>, damaged: Arc<AtomicBool> }

    impl FileFilter for Counting {
        fn name(&self, name: &str) -> Option<String> { name.strip_suffix(".counted").map(Into::into) }

        fn content(&self, content: Vec<u8>) -> Outcome<Vec<u8>> {
            self.reads.fetch_add(1, Ordering::SeqCst);
            if self.damaged.load(Ordering::SeqCst) { Err(Error::damaged("damaged")) } else { Ok(content) }
        }
    }

    const LEAPS: &[u8] = b" 1972 JAN  1 =JD 2441317.5  TAI-UTC=  10.0       S + (MJD - 41317.) X 0.0      S\n";

    fn counted() -> (Source, Arc<AtomicUsize>, Arc<AtomicBool>) {
        let (reads, damaged) = (Arc::new(AtomicUsize::new(0)), Arc::new(AtomicBool::new(false)));
        let place = Place::Files(vec![File::Content { name: "tai-utc.dat.counted".into(), content: LEAPS.into() }]);
        let filters = Filters::default().and(Counting { reads: reads.clone(), damaged: damaged.clone() });
        (Source::strict(Data::with([place], filters)), reads, damaged)
    }

    #[test]
    fn many_threads_read_a_file_once() {
        let (source, reads, _) = counted();
        let set = DataSet::new(&source);
        assert_eq!(reads.load(Ordering::SeqCst), 0);
        let shared = DataSet { bodies: DataSet::empty().bodies, ..set.clone() };
        let first = std::thread::scope(|s| {
            let threads: Vec<_> = (0..16).map(|k| { let set = if k % 2 == 0 { &set } else { &shared }; s.spawn(move || std::ptr::from_ref(set.times.utc().unwrap()) as usize) }).collect();
            threads.into_iter().map(|t| t.join().unwrap()).collect::<Vec<_>>()
        });
        assert!(first.windows(2).all(|w| w[0] == w[1]));
        assert_eq!(reads.load(Ordering::SeqCst), 1);
        assert_eq!(source.data().loaded(), ["tai-utc.dat.counted"]);
    }

    #[test]
    fn an_error_is_not_kept() {
        let (source, reads, damaged) = counted();
        let set = DataSet::new(&source);
        damaged.store(true, Ordering::SeqCst);
        for _ in 0..2 { assert!(set.times.utc().is_err_and(|why| why.to_string().contains("damaged"))); }
        damaged.store(false, Ordering::SeqCst);
        assert!(set.times.utc().is_ok());
        assert_eq!(reads.load(Ordering::SeqCst), 3);
    }

    #[test]
    fn sets_can_go_to_other_threads() {
        fn shared<T: Send + Sync>() {}
        shared::<DataSet>();
        shared::<Source>();
    }
}
