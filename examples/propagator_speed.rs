//! What the one interface for all propagators costs, next to the functions behind it, on one thread. Needs no files: `cargo run --release --example propagator_speed`.
use orekit_rs::analytical::flight::{Flight, State as Orbiting, Theory};
use orekit_rs::analytical::Zonal;
use orekit_rs::attitude::{Law, Motion};
use orekit_rs::dsst::{self, Kind};
use orekit_rs::frames::{Conventions, Earth, EarthFrame, Eop, Tree};
use orekit_rs::math::Rotation;
use orekit_rs::orbits::{Anomaly, Orbit};
use orekit_rs::propagation::{self, Forces, Gravity, Steps, Variables};
use orekit_rs::propagator::{Along, Analytical, Averaging, Error, Integrated, Path, Propagator, State, Step, StepHandler, World};
use orekit_rs::time::{Epoch, Utc};
use orekit_rs::tle::{propagate_grid, Sgp4, Tle};
use std::hint::black_box;
use std::time::Instant;

const MU: f64 = 3.986004415e14;
const RADIUS: f64 = 6378136.3;
const C: [f64; 5] = [-1.0826e-3, 2.532e-6, 1.619e-6, 2.27e-7, -5.4e-7];

/// Nanoseconds for each of `n`, the best of some rounds.
fn time(n: usize, mut all: impl FnMut()) -> f64 {
    (0..15).map(|_| { let start = Instant::now(); all(); start.elapsed().as_nanos() as f64 / n as f64 }).fold(f64::INFINITY, f64::min)
}

struct Count(usize);
impl StepHandler for Count {
    fn step(&mut self, _: &dyn Step) -> Result<(), Error> { self.0 += 1; Ok(()) }
}

fn formula(name: &str, dates: &[Epoch], mut satellite: Analytical<'_, Flight>, flight: &Flight, earth: &Earth) {
    let mut out = vec![[0.0; 7]; dates.len()];
    let functions = time(dates.len(), || flight.states(dates, earth, black_box(&mut out)));
    let single = time(dates.len(), || for &d in dates { flight.states(&[d], earth, black_box(&mut out[..1])); });
    let states = time(dates.len(), || satellite.states(dates, |_, s| { black_box(s.is_ok()); }));
    let each: &mut dyn Propagator = &mut satellite;
    let calls = time(dates.len(), || for &d in dates { black_box(each.propagate(d).is_ok()); });
    println!("{name}: {functions:.0} ns for a date with the function for many dates, {single:.0} ns for one at a time; whole states {states:.0} ns, by `&mut dyn Propagator` {calls:.0} ns");
}

fn integrated<'a>(name: &str, first: &State, seconds: f64, mut satellite: Box<dyn Propagator<'a> + 'a>, mut function: impl FnMut()) {
    let end = first.date.shifted(seconds);
    let mut run = |along: fn() -> Along<'static>| { satellite.reset(first).expect("a good state"); black_box(satellite.go(end, along()).is_ok()); };
    let function = time(1000, &mut function);
    let plain = time(1000, || run(Along::default));
    let kept = time(1000, || run(|| Along { keep: true, ..Along::default() }));
    let steps = time(1000, || {
        let mut count = Count(0);
        satellite.reset(first).expect("a good state");
        black_box((satellite.go(end, Along { steps: Some(&mut count), ..Along::default() }).is_ok(), count.0));
    });
    println!("{name}: function {function:.1} us, interface {plain:.1} us, with its steps kept {kept:.1} us, with a handler of steps {steps:.1} us");
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let utc = Utc::parse_tai_utc_dat(" 1972 JAN  1 =JD 2441317.5  TAI-UTC=  10.0       S + (MJD - 41317.) X 0.0      S\n 2017 JAN  1 =JD 2457754.5  TAI-UTC=  37.0       S + (MJD - 41317.) X 0.0      S\n")?;
    let earth = Earth { utc: utc.clone(), eop: Eop::uncorrected(Conventions::Iers2010) };
    let mut tree = Tree::new(&utc);
    let (ground, teme) = (tree.earth(&earth, EarthFrame::Itrf), tree.teme());
    let world = World { tree: &tree, ground, earth: &earth, ephemeris: None };
    let tle = Tle::parse("1 25544U 98067A   24001.50000000  .00016717  00000-0  30000-3 0  9990", "2 25544  51.6400 208.9163 0006703 130.5360 325.0288 15.50000000000011", &utc)?;
    let date = tle.epoch;
    let orbit = Orbit::new(Variables::Keplerian(Anomaly::Mean), [6.8e6, 1.0e-3, 0.9, 2.2, 3.6, 5.6], MU).ok_or("no orbit")?;
    let law = Law::Fixed(Rotation::IDENTITY);
    let first = State::new(date, Tree::GCRF, Path::Orbit(orbit), Motion::still(Rotation::IDENTITY), 1000.0);
    let zonal = Zonal { radius: RADIUS, mu: MU, c: C };
    let dates: Vec<Epoch> = (0..20_000).map(|i| date.shifted(60.0 * f64::from(i))).collect();

    for (name, theory) in [("Two-body motion", Theory::Kepler(MU)), ("Eckstein-Hechler", Theory::EcksteinHechler(zonal)), ("Brouwer-Lyddane", Theory::BrouwerLyddane(zonal, 0.0))] {
        let flight = Flight::new(theory.clone(), &Orbiting { date, orbit, mass: 1000.0 }).map_err(|e| format!("{e:?}"))?;
        formula(name, &dates, Analytical::new(world, Tree::GCRF, theory, date, &orbit, law.clone(), 1000.0)?, &flight, &earth);
    }
    let model = Sgp4::new(tle);
    let mut out = vec![0.0; 6 * dates.len()];
    let grid = time(dates.len(), || { black_box(propagate_grid(std::slice::from_ref(&model), &dates, &mut out, 1)); });
    let mut satellite = Analytical::tle(world, teme, model, law.clone(), 1000.0)?;
    let states = time(dates.len(), || satellite.states(&dates, |_, s| { black_box(s.is_ok()); }));
    let each: &mut dyn Propagator = &mut satellite;
    let calls = time(dates.len(), || for &d in &dates { black_box(each.propagate(d).is_ok()); });
    println!("Two-line elements: {grid:.0} ns for a date with the function for many dates; whole states {states:.0} ns, by `&mut dyn Propagator` {calls:.0} ns");

    let gravity = Gravity::new(6, 0, RADIUS, MU, |n, m| if m == 0 && n >= 2 { [C[n - 2] / f64::from(2 * n as u32 + 1).sqrt(), 0.0] } else { [f64::from(n == 0), 0.0] });
    let rows = |scale: f64| (0..=6).map(|n| (0..=6).map(|m| if m == 0 && n >= 2 { scale * C[n - 2] } else { 0.0 }).collect()).collect::<Vec<Vec<f64>>>();
    let harmonics = dsst::Harmonics { mu: MU, radius: RADIUS, degree: 6, order: 0, c: rows(1.0), s: rows(0.0), varying: None };
    let steps = Steps { min: 1e-3, max: 300.0, absolute: [1e-2, 1e-5, 1e-5, 1e-5, 1e-5, 1e-5, 1e-4], relative: [1e-9; 7] };
    let elements = Variables::Equinoctial(Anomaly::Mean);
    let [a, ex, ey, hx, hy, l] = orbit.convert(elements).ok_or("no orbit")?.values;
    let start = [a, ex, ey, hx, hy, l, 1000.0];
    let forces = || Forces { mu: MU, gravity: Some((&gravity, &earth)), ..Forces::default() };
    integrated("Numerical propagation of a day, 6 zonal terms", &first, 86400.0, Box::new(Integrated::numerical(world, forces(), elements, steps, law.clone())),
        || { black_box(propagation::propagate(&forces(), elements, date, &start, date.shifted(86400.0), &steps, &[], |_, _| ()).is_ok()); });

    let averaged = || dsst::Forces { mu: MU, zonal: Some(&harmonics), tesseral: None, j2_squared: None, earth: Some(&earth), bodies: None, sunlight: None, drag: None, central: Default::default(), seen: None, grid: Default::default() };
    let steps = Steps { min: 60.0, max: 43200.0, ..steps };
    integrated("Mean elements for 30 days, 6 zonal terms", &first, 30.0 * 86400.0, Box::new(Integrated::mean(world, Averaging::new(averaged(), steps, Kind::Mean, Kind::Mean), law)),
        || { black_box(dsst::propagate(averaged(), [Kind::Mean; 2], date, &start, date.shifted(30.0 * 86400.0), &steps, &[], |_, _| ()).is_ok()); });
    Ok(())
}
