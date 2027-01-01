//! Where files come from, and the filters through which they go.
use super::{content, file_name, Data, Filter, Outcome};
use crate::errors::{Error, Orekit};
use std::ffi::OsStr;
use std::path::PathBuf;
use std::sync::{Arc, Mutex, PoisonError};

/// A place with files.
#[derive(Clone, Debug)]
pub enum Place {
    /// A folder with all folders and archives in it, an archive, or a single file.
    Path(PathBuf),
    /// Files and archives in the order in which they are to be read. As in Orekit, a list with an archive that can be read counts as one with a wanted file, so that no other place
    /// after it is searched.
    Files(Vec<Source>),
}

/// A file in a list.
#[derive(Clone, Debug)]
pub enum Source { Path(PathBuf), Content { name: String, content: Arc<[u8]> } }

impl Source {
    pub(super) fn name_and_path(&self) -> (String, String) {
        match self { Self::Path(path) => (file_name(path), path.to_string_lossy().into_owned()), Self::Content { name, .. } => (name.rsplit('/').next().unwrap_or_default().into(), name.clone()) }
    }

    pub(super) fn content(&self) -> Outcome<Vec<u8>> { match self { Self::Path(path) => content(path), Self::Content { content, .. } => Ok(content.to_vec()) } }
}

impl<P: Into<PathBuf>> From<P> for Source { fn from(path: P) -> Self { Self::Path(path.into()) } }

/// Something that makes another file of one before it is read, such as one that was compressed in a way of its own.
///
/// ```
/// use orekit_rs::{data::{Data, FileFilter, Filters, Place, Source}, errors::Error};
/// /// Files that end with `.upper` are read in small letters.
/// struct Small;
/// impl FileFilter for Small {
///     fn name(&self, name: &str) -> Option<String> { name.strip_suffix(".upper").map(Into::into) }
///     fn content(&self, content: Vec<u8>) -> Result<Vec<u8>, Error> { Ok(content.to_ascii_lowercase()) }
/// }
/// let place = Place::Files(vec![Source::Content { name: "a.txt.upper".into(), content: b"HELLO".as_slice().into() }]);
/// let data = Data::with([place], Filters::default().and(Small));
/// assert_eq!(data.first(|name| name == "a.txt").unwrap().unwrap().text(), "hello");
/// ```
pub trait FileFilter: Send + Sync {
    /// The name of the file behind one with this name, or nothing if the filter is not for this one.
    fn name(&self, name: &str) -> Option<String>;

    /// The content behind a content. After an error the rest of the place or archive is not read, as when a file cannot be uncompressed.
    fn content(&self, content: Vec<u8>) -> Result<Vec<u8>, Error>;
}

/// Filters in the order in which they are tried. The first that is for a file makes another one of it, and then all are tried again, until none is for it.
#[derive(Clone)]
pub struct Filters { order: Vec<Filter>, given: Vec<Arc<dyn FileFilter>> }

/// Those for `.gz` files, `.Z` files and Hatanaka compressed RINEX files.
impl Default for Filters { fn default() -> Self { Self { order: vec![Filter::Gzip, Filter::Unix, Filter::Hatanaka], given: Vec::new() } } }

impl Filters {
    /// More than a file name can call for. A filter that is for the files that it makes would never end.
    const MOST: usize = 1000;

    /// All files are read as they are.
    pub fn none() -> Self { Self { order: Vec::new(), given: Vec::new() } }

    /// Another filter after these.
    pub fn and(mut self, filter: impl FileFilter + 'static) -> Self {
        self.order.push(Filter::Given(self.given.len()));
        self.given.push(Arc::new(filter));
        self
    }

    /// The usual filters after these.
    pub fn and_usual(mut self) -> Self { self.order.extend(Self::default().order); self }

    /// The filters that a file with this name goes through, and its name then.
    pub(super) fn of(&self, name: &str) -> Outcome<(Vec<Filter>, String)> {
        let (mut filters, mut name) = (Vec::new(), name.to_string());
        while let Some((filter, plain)) = self.order.iter().find_map(|&f| Some((f, match f { Filter::Given(k) => self.given[k].name(&name)?, f => f.name(&name)? }))) {
            if filters.len() == Self::MOST { return Err(Error::refused("filters that never end")); }
            filters.push(filter);
            name = plain;
        }
        Ok((filters, name))
    }

    /// The name of a file before some of its filters, which is the one that they know.
    #[cold]
    pub(super) fn name_before(&self, name: &str, filters: usize) -> String {
        (0..filters).fold(name.to_string(), |name, _| self.order.iter().find_map(|&f| match f { Filter::Given(k) => self.given[k].name(&name), f => f.name(&name) }).unwrap_or(name))
    }

    pub(super) fn apply(&self, given: usize, content: Vec<u8>) -> Outcome<Vec<u8>> { self.given[given].content(content) }
}

/// The variable of the environment that [`Data::from_environment`] looks at.
pub const DATA_PATH: &str = "OREKIT_DATA_PATH";

impl Data {
    /// Data from these places, one after the other, through some filters.
    pub fn with(places: impl IntoIterator<Item = Place>, filters: Filters) -> Self { Self { places: places.into_iter().collect(), filters, loaded: Mutex::default() } }

    /// Folders and archives (`.zip` or `.jar`) in a text with `:` between them (`;` on Windows), as in Orekit's property `orekit.data.path`. Empty names are left out. An error
    /// if one does not exist, or is something else.
    pub fn from_paths(paths: &OsStr) -> Outcome<Self> {
        let mut roots = Vec::new();
        for path in std::env::split_paths(paths).filter(|p| !p.as_os_str().is_empty()) {
            let is_archive = super::is_archive(&path.to_string_lossy());
            if !path.exists() { return Err(Error::new(if is_archive { Orekit::UnableToFindFile } else { Orekit::DataRootDirectoryDoesNotExist }, [path.display().to_string().into()])); }
            if !path.is_dir() && !is_archive { return Err(Error::new(Orekit::NeitherDirectoryNorZipOrJar, [path.display().to_string().into()])); }
            roots.push(path);
        }
        Ok(Self::new(roots))
    }

    /// The places in the variable `OREKIT_DATA_PATH` of the environment, see [`Self::from_paths`]; none if it is not set. It is read now, and not when the data are first needed.
    pub fn from_environment() -> Outcome<Self> { Self::from_paths(&std::env::var_os(DATA_PATH).unwrap_or_default()) }

    pub fn places(&self) -> &[Place] { &self.places }

    /// The files that were read so far, in the order in which each was first read, by their paths.
    pub fn loaded(&self) -> Vec<String> { self.loaded.lock().unwrap_or_else(PoisonError::into_inner).clone() }

    /// Forgets the files that were read.
    pub fn forget_loaded(&self) { self.loaded.lock().unwrap_or_else(PoisonError::into_inner).clear(); }

    pub(super) fn note(&self, path: &str) {
        let mut loaded = self.loaded.lock().unwrap_or_else(PoisonError::into_inner);
        if !loaded.iter().any(|l| l == path) { loaded.push(path.into()); }
    }
}

/// The first lines of a text, each with its end, and what Orekit's `TruncatingFilter` adds to the name of the file. It counts lines, whatever dates they are for.
///
/// Orekit cannot use that filter in a search for files: it would be for the files that it makes too, and never end.
pub fn truncated(name: &str, text: &str, lines: i32) -> (String, String) {
    let most = usize::try_from(lines).unwrap_or(0);
    (format!("{name}-truncated-after-line-{lines}"), crate::gnss::Lines(text).take(most).flat_map(|line| [line, "\n"]).collect())
}
