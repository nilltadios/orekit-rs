//! Moves a file of two-line elements over one day to Earth-fixed coordinates, without Java:
//! `catalogue <orekit-data folder> <TLE file> <threads>`. Used by tools/bench-process.sh.
use orekit_rs::frames::{map_dates, teme_to_gcrf, Earth, Eop, Spin};
use orekit_rs::math::{Rotation, Vector3};
use orekit_rs::time::Utc;
use orekit_rs::tle::{propagate_grid, Sgp4, Tle};
use std::sync::atomic::{AtomicUsize, Ordering::Relaxed};
use std::{fs, path::Path};

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let threads: usize = args[2].parse().unwrap();
    let read = |f: &str| fs::read_to_string(Path::new(&args[0]).join(f)).unwrap();
    let utc = Utc::parse_tai_utc_dat(&read("tai-utc.dat")).unwrap();
    let eop = Eop::parse_finals2000a(&read("Earth-Orientation-Parameters/IAU-2000/finals2000A.all"), &utc, false).unwrap();
    let text = fs::read_to_string(&args[1]).unwrap();
    let lines: Vec<&str> = text.lines().collect();
    let models: Vec<Sgp4> = lines.chunks_exact(2).map(|l| Sgp4::new(Tle::parse(l[0], l[1], &utc).unwrap())).collect();
    let earth = Earth { utc, eop };
    let dates: Vec<_> = (0..1440).map(|i| models[0].tle().epoch.shifted(60.0 * i as f64)).collect();
    let mut spins = vec![Spin { rotation: Rotation::IDENTITY, rate: Vector3::ZERO }; dates.len()];
    map_dates(&dates, &mut spins, threads, |d| teme_to_gcrf(d).then(&earth.gcrf_to_itrf(d, None)));
    let next = AtomicUsize::new(0);
    let mut sums = vec![0.0; models.len()];
    let done: Vec<(usize, f64)> = std::thread::scope(|s| {
        let workers: Vec<_> = (0..threads).map(|_| s.spawn(|| {
            let (mut out, mut done) = (vec![0.0; 6 * dates.len()], Vec::new());
            loop {
                let i = next.fetch_add(1, Relaxed);
                if i >= models.len() { return done; }
                propagate_grid(&models[i..=i], &dates, &mut out, 1);
                let sum = out.chunks_exact(6).zip(&spins).fold(0.0, |a, (s, t)| {
                    let (p, v) = t.position_velocity(Vector3::new(s[0], s[1], s[2]), Vector3::new(s[3], s[4], s[5]));
                    a + p.x + p.y + p.z + v.x + v.y + v.z
                });
                done.push((i, sum));
            }
        })).collect();
        workers.into_iter().flat_map(|w| w.join().unwrap()).collect()
    });
    for (i, s) in done { sums[i] = s; }
    println!("{} points, checksum {:e}", models.len() * dates.len(), sums.iter().sum::<f64>());
}
