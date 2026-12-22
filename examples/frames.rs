//! Times the exact GCRF to ITRF transform without Java: `examples/frames <orekit-data folder>`.
use orekit_rs::frames::{Earth, Eop, NutationGrid};
use orekit_rs::math::Convention;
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
    let grid = NutationGrid::new(start, start.shifted(60.0 * n as f64));
    for (name, grid) in [("exact", None), ("grid", Some(&grid))] {
        let t = Instant::now();
        let sum: f64 = (0..n).map(|i| earth.gcrf_to_itrf(start.shifted(60.0 * i as f64), grid).rotation.q0).sum();
        println!("{name}: {:.2} us/date (checksum {sum})", t.elapsed().as_secs_f64() / n as f64 * 1e6);
    }
    let worst = (0..n / 10).map(|i| {
        let d = start.shifted(601.7 * i as f64);
        let q = earth.gcrf_to_itrf(d, None).rotation.compose_inverse(earth.gcrf_to_itrf(d, Some(&grid)).rotation, Convention::VectorOperator);
        2.0 * (q.q1 * q.q1 + q.q2 * q.q2 + q.q3 * q.q3).sqrt()
    }).fold(0.0, f64::max);
    println!("grid differs from exact by at most {worst:.1e} rad, or {:.1e} m at the Earth's surface", worst * 6.4e6);
}
