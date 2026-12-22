//! Times the exact GCRF to ITRF transform without Java: `examples/frames <orekit-data folder>`.
use orekit_rs::frames::{Earth, Eop};
use orekit_rs::time::{Epoch, Utc};
use std::{fs, path::Path, time::Instant};

fn main() {
    let dir = std::env::args().nth(1).expect("orekit-data folder");
    let read = |f: &str| fs::read_to_string(Path::new(&dir).join(f)).unwrap();
    let utc = Utc::parse_tai_utc_dat(&read("tai-utc.dat")).unwrap();
    let eop = Eop::parse_finals2000a(&read("Earth-Orientation-Parameters/IAU-2000/finals2000A.all"), &utc, false).unwrap();
    let earth = Earth { utc, eop };
    let start = Epoch::J2000.shifted(7.6e8);
    let n = 100_000;
    let t = Instant::now();
    let sum: f64 = (0..n).map(|i| earth.gcrf_to_itrf(start.shifted(60.0 * i as f64)).rotation.q0).sum();
    println!("{:.2} us/date (checksum {sum})", t.elapsed().as_secs_f64() / n as f64 * 1e6);
}
