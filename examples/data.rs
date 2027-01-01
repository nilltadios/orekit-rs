//! One set of data for a whole program, which the library itself does not have: the program keeps it in a `OnceLock` of its own. Several threads use it without locks, and a
//! second set takes some of its parts and one from elsewhere.
//!
//! `cargo run --release --example data -- ~/Documents/orekit-data`, or without a folder and with `OREKIT_DATA_PATH` set.
use orekit_rs::bodies::{Body, Moment};
use orekit_rs::context::{DataSet, Times};
use orekit_rs::frames::Conventions;
use orekit_rs::time::{Epoch, Utc};
use std::sync::{Arc, OnceLock};

/// The set of this program, made when it is first asked for. Its files are read later, each when it is needed.
fn data() -> &'static DataSet {
    static DATA: OnceLock<DataSet> = OnceLock::new();
    DATA.get_or_init(|| {
        let set = match std::env::args().nth(1) { Some(folder) => DataSet::from_folder(folder), None => DataSet::from_environment() };
        set.unwrap_or_else(|why| { eprintln!("no data: {why}"); std::process::exit(1) })
    })
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    // read once, by the thread that comes first; the others wait for it
    let (earth, planets) = std::thread::scope(|s| {
        let threads = [1, 2].map(|_| s.spawn(|| (data().earths.earth(Conventions::Iers2010, false), data().bodies.ephemeris())));
        threads.map(|t| t.join().unwrap())[0].clone()
    });
    let (earth, planets) = (earth?, planets?);

    // from here on there are only references to values that do not change
    let distances = std::thread::scope(|s| {
        let threads: Vec<_> = (0..4).map(|k| s.spawn(move || planets.position(Body::Moon, Moment::new(Epoch::J2000.shifted(k as f64 * 7.0 * 86400.0))).norm())).collect();
        threads.into_iter().map(|t| t.join().unwrap()).collect::<Vec<f64>>()
    });
    for (k, d) in distances.iter().enumerate() { println!("Moon {} days after J2000: {:.0} km", 7 * k, d / 1000.0); }
    println!("Earth orientation for {} days", earth.eop.entries().len());
    println!("gravity field: GM = {:e} m^3/s^2", data().gravity.normalized(8, 8)?.mu);

    // another set with its own leap seconds, which shares all else with the first
    let other = DataSet { times: Arc::new(Times::given(Utc::parse_tai_utc_dat(OWN)?)), ..data().clone() };
    println!("TAI - UTC at J2000: {} s in one set, {} s in the other", -data().times.utc()?.offset_from_tai(Epoch::J2000).to_f64(), -other.times.utc()?.offset_from_tai(Epoch::J2000).to_f64());
    println!("both have one ephemeris in memory: {}", std::ptr::eq(planets, other.bodies.ephemeris()?));
    Ok(())
}

const OWN: &str = " 1972 JAN  1 =JD 2441317.5  TAI-UTC=  10.0       S + (MJD - 41317.) X 0.0      S\n 1972 JUL  1 =JD 2441499.5  TAI-UTC=  11.0       S + (MJD - 41317.) X 0.0      S\n";
