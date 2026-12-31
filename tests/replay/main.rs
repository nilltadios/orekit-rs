//! Asks the library what comparisons with Java have asked it, and compares all bits with what they have found equal to Orekit's results. Needs no Java: the
//! questions and answers are on tapes, in `tests/tapes`. See `docs/PURE-RUST.md`.
#[allow(unused_imports)]
use orekit_rs::*;

mod ffi;
mod own;
mod table;
mod tape;

macro_rules! tapes { ($($test:ident $name:literal)*) => { $(#[test] fn $test() { tape::play(&tape::folder(), $name); })* } }
tapes! {
    math "MathParity"
    geometry "GeometryParity"
}

/// Tapes of another folder, for trying them: `TAPES=folder` plays all that are there, with `TAPE=name` only one.
#[test]
fn others() {
    let Some(folder) = std::env::var_os("TAPES").map(std::path::PathBuf::from) else { return };
    let mut names: Vec<String> = std::fs::read_dir(&folder).unwrap().filter_map(|f| f.unwrap().file_name().to_str()?.strip_suffix(".tape.gz").map(str::to_string)).collect();
    names.sort();
    let only = std::env::var("TAPE").unwrap_or_default();
    let mut bad = 0;
    for name in names.iter().filter(|n| only.is_empty() || **n == only) {
        let start = std::time::Instant::now();
        let done = std::panic::catch_unwind(|| tape::play(&folder, name));
        println!("{} {name} {:.2} s", if done.is_ok() { "PASS" } else { "FAIL" }, start.elapsed().as_secs_f64());
        bad += done.is_err() as usize;
    }
    assert_eq!(bad, 0);
}
