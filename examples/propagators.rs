//! Different propagators in one list, all asked by the same function: when and where is a satellite farthest north in the next hours? Needs no files:
//! `cargo run --release --example propagators`.
use orekit_rs::analytical::{flight::Theory, Zonal};
use orekit_rs::attitude::{Law, Motion};
use orekit_rs::dsst::{self, Kind};
use orekit_rs::errors::{Error, Orekit};
use orekit_rs::frames::{Conventions, Earth, EarthFrame, Eop, Frame, Tree};
use orekit_rs::math::Rotation;
use orekit_rs::orbits::{Anomaly, Orbit};
use orekit_rs::propagation::{Forces, Gravity, Steps, Variables};
use orekit_rs::propagator::{Along, Analytical, Averaging, Each, FixedStepHandler, Handlers, Integrated, Path, Propagator, Recorder, State, World};
use orekit_rs::time::{Epoch, Utc};
use orekit_rs::tle::{Sgp4, Tle};

const MU: f64 = 3.986004415e14;
const RADIUS: f64 = 6378136.3;
/// J2 to J6 as coefficients without normalization, with their signs.
const C: [f64; 5] = [-1.0826e-3, 2.532e-6, 1.619e-6, 2.27e-7, -5.4e-7];

/// Remembers the northernmost state.
struct Northernmost<'x, 'a> { tree: &'x Tree<'a>, frame: Frame, best: Option<(Epoch, f64)> }

impl FixedStepHandler for Northernmost<'_, '_> {
    fn step(&mut self, state: &State) -> Result<(), Error> {
        let z = state.position_in(self.tree, self.frame).z;
        if self.best.is_none_or(|(_, best)| z > best) { self.best = Some((state.date, z)); }
        Ok(())
    }
}

/// Knows nothing of the kind of the propagator. Three handlers see the same propagation: two at equal distances, one that keeps the states at the ends of all steps.
fn report<'a>(name: &str, satellite: &mut dyn Propagator<'a>, seconds: f64) -> Result<(), Error> {
    let World { tree, ground, .. } = satellite.world();
    let start = satellite.start().ok_or(Orekit::InitialStateNotSpecifiedForOrbitPropagation)?;
    let (mut north, mut recorder, mut points) = (Northernmost { tree, frame: ground, best: None }, Recorder::default(), 0);
    let mut all = Handlers::new();
    all.every(10.0, &mut north)?;
    all.every(60.0, Each(|_: &State| points += 1))?;
    all.add(&mut recorder)?;
    let end = satellite.go(start.shifted(seconds), Along { steps: Some(&mut all), keep: true, ..Along::default() })?;
    drop(all);
    let (date, z) = north.best.expect("there is a state at the start");
    println!("{name:28} {points} points, {:3} steps; farthest north after {:5} s, {:8.3} km above the equator", recorder.states.len(), date.since(start), z / 1000.0);
    // what is left can be asked at any date between, and goes on without the propagator
    let mut way = satellite.ephemeris().expect("it was asked for");
    let half = way.propagate(start.shifted(seconds / 2.0))?.position();
    println!("{:28} halfway at {:.3} km, at the end at {:.3} km from the Earth's centre", "", half.norm() / 1000.0, end.position().norm() / 1000.0);
    Ok(())
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let utc = Utc::parse_tai_utc_dat(" 1972 JAN  1 =JD 2441317.5  TAI-UTC=  10.0       S + (MJD - 41317.) X 0.0      S\n 2017 JAN  1 =JD 2457754.5  TAI-UTC=  37.0       S + (MJD - 41317.) X 0.0      S\n")?;
    let earth = Earth { utc: utc.clone(), eop: Eop::uncorrected(Conventions::Iers2010) };
    let mut tree = Tree::new(&utc);
    let (ground, teme) = (tree.earth(&earth, EarthFrame::Itrf), tree.teme());
    let world = World { tree: &tree, ground, earth: &earth, ephemeris: None };

    let tle = Tle::parse("1 25544U 98067A   24001.50000000  .00016717  00000-0  30000-3 0  9990", "2 25544  51.6400 208.9163 0006703 130.5360 325.0288 15.50000000000011", &utc)?;
    let date = tle.epoch;
    let orbit = Orbit::new(Variables::Keplerian(Anomaly::Mean), [6.8e6, 1.0e-3, 0.9, 2.2, 3.6, 5.6], MU)?;
    let law = Law::Fixed(Rotation::IDENTITY);
    let first = State::new(date, Tree::GCRF, Path::Orbit(orbit), Motion::still(Rotation::IDENTITY), 1000.0);
    let zonal = Zonal { radius: RADIUS, mu: MU, c: C };

    let gravity = Gravity::new(6, 0, RADIUS, MU, |n, m| if m == 0 && n >= 2 { [C[n - 2] / f64::from(2 * n as u32 + 1).sqrt(), 0.0] } else { [f64::from(n == 0), 0.0] });
    let rows = |scale: f64| (0..=6).map(|n| (0..=6).map(|m| if m == 0 && n >= 2 { scale * C[n - 2] } else { 0.0 }).collect()).collect::<Vec<Vec<f64>>>();
    let harmonics = dsst::Harmonics { mu: MU, radius: RADIUS, degree: 6, order: 0, c: rows(1.0), s: rows(0.0), varying: None };
    let steps = Steps { min: 1e-3, max: 300.0, absolute: [1e-2, 1e-5, 1e-5, 1e-5, 1e-5, 1e-5, 1e-4], relative: [1e-9; 7] };
    let mut numerical = Integrated::numerical(world, Forces { mu: MU, gravity: Some((&gravity, &earth)), ..Forces::default() }, Variables::Equinoctial(Anomaly::Mean), steps, law.clone());
    numerical.reset(&first)?;

    let averaged = dsst::Forces { mu: MU, zonal: Some(&harmonics), tesseral: None, j2_squared: None, earth: Some(&earth), bodies: None, sunlight: None, drag: None, central: Default::default(), seen: None, grid: Default::default() };
    let mut mean = Integrated::mean(world, Averaging::new(averaged, Steps { min: 60.0, max: 43200.0, ..steps }, Kind::Osculating, Kind::Osculating), law.clone());
    mean.reset(&first)?;

    let mut all: Vec<(&str, Box<dyn Propagator>)> = vec![
        ("two-body motion", Box::new(Analytical::kepler(world, Tree::GCRF, date, &orbit, MU, law.clone(), 1000.0)?)),
        ("Eckstein-Hechler", Box::new(Analytical::new(world, Tree::GCRF, Theory::EcksteinHechler(zonal), date, &orbit, law.clone(), 1000.0)?)),
        ("Brouwer-Lyddane", Box::new(Analytical::new(world, Tree::GCRF, Theory::BrouwerLyddane(zonal, 0.0), date, &orbit, law.clone(), 1000.0)?)),
        ("two-line elements", Box::new(Analytical::tle(world, teme, Sgp4::new(tle), law, 1000.0)?)),
        ("numerical propagation", Box::new(numerical)),
        ("mean elements (DSST)", Box::new(mean)),
    ];
    // what a propagation has kept is a propagator like the others
    all[4].1.go(date.shifted(7200.0), Along { keep: true, ..Along::default() })?;
    let kept = all[4].1.ephemeris().ok_or("nothing was kept")?;
    all[4].1.reset(&first)?;
    all.push(("steps kept of that one", kept));
    // each can go to a thread of its own
    std::thread::scope(|s| all.iter_mut().map(|(name, satellite)| s.spawn(move || report(name, &mut **satellite, 7200.0))).collect::<Vec<_>>().into_iter().try_for_each(|t| t.join().expect("no panic")))?;
    Ok(())
}
