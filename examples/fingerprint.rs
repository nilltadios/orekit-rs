//! Prints one hash per part of the library, over the exact bits of its results on fixed inputs, to compare machines:
//! `fingerprint <orekit-data folder> <folder with tles, orbits.sp3, navigation/, oem/, earth/, gnss/ and ccsds/> [threads]`. Used by tools/check-machine.sh.
//! Times go to standard error.
use orekit_rs::analytical::{self, BrouwerLyddane, Circular, EcksteinHechler, Search as Mean, Zonal};
use orekit_rs::atmosphere::jacchia_bowman::{Indices, Version as Jacchia};
use orekit_rs::atmosphere::{dtm2000, jacchia_bowman, Activities, Atmosphere, Drag, SpaceWeather};
use orekit_rs::bodies::{Body, Ephemeris, Moment};
use orekit_rs::ccsds::{Aem, Apm, Cdm, Defaults, Dump, Message, Ocm, Omm, Opm, Tdm};
use orekit_rs::covariance::{self, Place, Representation};
use orekit_rs::attitude::Attitude;
use orekit_rs::displacement::{Loading, OceanMoment, SolidTide};
use orekit_rs::ellipsoid::{Ellipsoid, Geodetic};
use orekit_rs::ephemeris::Oem;
use orekit_rs::events::{self, Angle, Detector, Field, Frame, Measure, Object, Polygon, Refraction, Scene, Turn, Watching};
use orekit_rs::frames::{map_dates, teme_to_gcrf, Conventions, Earth, EarthFrame, Eop, NutationGrid, Spin, TemeGrid};
use orekit_rs::geoid::{Geoid, Reference};
use orekit_rs::gnss::antenna::AntennaFile;
use orekit_rs::gnss::clock::ClockFile;
use orekit_rs::gnss::combination::Combination;
use orekit_rs::gnss::observation::Observations;
use orekit_rs::gnss::sinex::Sinex;
use orekit_rs::gnss::{self, glonass, Messages};
use orekit_rs::ionosphere::{Interpolation, Ionex, Klobuchar, NeQuick, Path as Signal, ToEarth, Version};
use orekit_rs::lambert::Lambert;
use orekit_rs::lof::{Axes, Lof};
use orekit_rs::magnetic::MagneticModels;
use orekit_rs::math::matrix::{inverse, IDENTITY};
use orekit_rs::math::{fast, Convention, Rotation, Vector3};
use orekit_rs::orbits::{propagate_kepler, Anomaly, Elements, Equinoctial, Keplerian};
use orekit_rs::passes::{Fleet, Plane, Search, Target, Watch};
use orekit_rs::propagation::{self, propagate, propagate_watching, propagate_with_partials, Burn, Cost, Forces, GravityFile, Impulse, Maneuvers, Parameter, Steps, Sunlight, Trigger, Variables};
use orekit_rs::sp3::Sp3;
use orekit_rs::tides::{OceanTides, SolidTides, Tides, Waves};
use orekit_rs::time::{DateTime, Epoch, Scale, Utc};
use orekit_rs::tle::{propagate_grid, Sgp4, Tle};
use orekit_rs::troposphere::{day_of_year, Gpt, Humidity, Mapping, Model, Seasonal, Site, Weather};
use std::{fs, path::Path, time::Instant};

const MU: f64 = 3.986004415e14;
const RADIUS: f64 = 6378136.46;

struct Random(u64);

impl Random {
    /// SplitMix64.
    fn bits(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e3779b97f4a7c15);
        let z = (self.0 ^ (self.0 >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
        let z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
        z ^ (z >> 31)
    }
    fn between(&mut self, a: f64, b: f64) -> f64 { a + (b - a) * ((self.bits() >> 11) as f64 / (1u64 << 53) as f64) }
    fn orbit(&mut self, e: f64) -> Keplerian {
        let perigee = self.between(6.75e6, 8.0e6);
        let e = self.between(0.0, e);
        Keplerian::new([perigee / (1.0 - e), e, self.between(0.1, 3.0), self.between(0.0, 6.2), self.between(0.0, 6.2), self.between(-3.0, 3.0)], Anomaly::Mean)
    }
}

/// FNV-1a over the bits of the results.
struct Hash { name: &'static str, value: u64, count: u64, nans: u64, start: Instant }

impl Hash {
    fn new(name: &'static str) -> Self { Self { name, value: 0xcbf29ce484222325, count: 0, nans: 0, start: Instant::now() } }
    fn add(&mut self, x: f64) {
        // the sign of a new NaN differs between processors
        let bits = if x.is_nan() { self.nans += 1; f64::NAN.to_bits() } else { x.to_bits() };
        for b in bits.to_le_bytes() { self.value = (self.value ^ b as u64).wrapping_mul(0x100000001b3); }
        self.count += 1;
    }
    fn all(&mut self, x: &[f64]) { for &x in x { self.add(x); } }
    fn vector(&mut self, v: Vector3) { self.all(&[v.x, v.y, v.z]); }
    fn spin(&mut self, s: &Spin) { self.all(&[s.rotation.q0, s.rotation.q1, s.rotation.q2, s.rotation.q3]); self.vector(s.rate); }
}

/// The files of a folder, in the order of their names.
fn files(folder: &Path) -> Vec<Vec<u8>> {
    let mut all: Vec<_> = fs::read_dir(folder).unwrap().map(|f| f.unwrap().path()).collect();
    all.sort();
    all.iter().map(|f| fs::read(f).unwrap()).collect()
}

impl Drop for Hash {
    fn drop(&mut self) {
        println!("{:<28} {:016x} {} values, {} NaN", self.name, self.value, self.count, self.nans);
        eprintln!("{:<28} {:9.1} ms", self.name, self.start.elapsed().as_secs_f64() * 1e3);
    }
}

fn functions(r: &mut Random) {
    let one: [(&'static str, fn(f64) -> f64); 17] = [("sin", fast::sin), ("cos", fast::cos), ("tan", fast::tan), ("atan", fast::atan), ("asin", fast::asin),
        ("acos", fast::acos), ("exp", fast::exp), ("log", fast::log), ("log10", fast::log10), ("cbrt", fast::cbrt), ("sinh", fast::sinh), ("cosh", fast::cosh),
        ("tanh", fast::tanh), ("asinh", fast::asinh), ("rint", fast::rint), ("to_radians", fast::to_radians), ("to_degrees", fast::to_degrees)];
    for (name, f) in one {
        let mut h = Hash::new(name);
        for _ in 0..100_000 {
            h.add(f(r.between(-1.0, 1.0)));
            h.add(f(r.between(-800.0, 800.0)));
            h.add(f(f64::from_bits(r.bits())));
        }
    }
    let two: [(&'static str, fn(f64, f64) -> f64); 4] = [("atan2", fast::atan2), ("pow", fast::pow), ("hypot", fast::hypot), ("normalize_angle", fast::normalize_angle)];
    for (name, f) in two {
        let mut h = Hash::new(name);
        for _ in 0..100_000 {
            h.add(f(r.between(-50.0, 50.0), r.between(-50.0, 50.0)));
            h.add(f(f64::from_bits(r.bits()), f64::from_bits(r.bits())));
        }
    }
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let threads: usize = args.get(2).map_or(4, |t| t.parse().unwrap());
    let path = |f: &str| Path::new(&args[0]).join(f);
    let input = |f: &str| Path::new(&args[1]).join(f);
    let read = |f: &str| fs::read_to_string(path(f)).unwrap();
    let mut r = Random(1);
    functions(&mut r);

    let utc = Utc::parse_tai_utc_dat(&read("tai-utc.dat")).unwrap();
    let finals = read("Earth-Orientation-Parameters/IAU-2000/finals2000A.all");
    let sp3 = Sp3::parse(&fs::read_to_string(input("orbits.sp3")).unwrap(), &utc).unwrap();
    let weather = SpaceWeather::parse(&read("CSSI-Space-Weather-Data/SpaceWeather-All-v1.2.txt"), &utc).unwrap();
    let start = Scale::Tt.to_epoch(&DateTime::new(2024, 3, 1, 0, 0, 0.0).unwrap());
    let planets = Ephemeris::parse(&fs::read(path("DE-440-ephemerides/lnxp1990.440")).unwrap(), &Body::ALL, Some((start.shifted(-4e7), start.shifted(4e7)))).unwrap();
    let ocean = OceanTides::new(RADIUS, MU, &Waves::parse_coefficients(&read("fes2004_Cnm-Snm.dat"), 12, 12).unwrap(), true);
    let solid = SolidTides::new(RADIUS, MU, true, true);
    let gravity = GravityFile::parse(&fs::read(path("Potential/eigen-6s.gfc")).unwrap(), 36, 36).unwrap().gravity(start).unwrap();
    let tles: Vec<Tle> = {
        let text = fs::read_to_string(input("tles")).unwrap();
        let lines: Vec<&str> = text.lines().filter(|l| l.is_ascii() && l.len() >= 69).map(|l| &l[..69]).collect();
        lines.windows(2).filter(|l| l[0].starts_with("1 ") && l[1].starts_with("2 ")).map(|l| Tle::parse(l[0], l[1], &utc).unwrap()).collect()
    };
    let earths = [false, true].map(|tides| Earth { eop: Eop::parse_finals2000a(&finals, &utc, tides).unwrap(), utc: utc.clone() });
    let earth = &earths[0];

    for (earth, name) in earths.iter().zip(["Earth rotation", "Earth rotation, tides"]) {
        let mut h = Hash::new(name);
        let dates: Vec<Epoch> = (0..2000).map(|_| start.shifted(r.between(-1.5e9, 6e8))).collect();
        let mut spins = vec![Spin { rotation: Rotation::IDENTITY, rate: Vector3::ZERO }; dates.len()];
        map_dates(&dates, &mut spins, threads, |d| teme_to_gcrf(d).then(&earth.gcrf_to_itrf(d, None)));
        for s in &spins { h.spin(s); }
    }
    {
        let mut h = Hash::new("Earth rotation, fast");
        let grid = NutationGrid::new(start, start.shifted(1e6));
        for _ in 0..2000 { h.spin(&earth.gcrf_to_itrf(start.shifted(r.between(0.0, 1e6)), Some(&grid))); }
    }
    {
        let mut h = Hash::new("Sun, Moon and planets");
        for _ in 0..5000 {
            let at = Moment::new(start.shifted(r.between(-3.9e7, 3.9e7)));
            for b in Body::ALL { let (p, v) = planets.position_velocity(b, at); h.vector(p); h.vector(v); }
        }
    }
    let models: Vec<Sgp4> = tles.iter().map(|t| Sgp4::new(t.clone())).collect();
    {
        let mut h = Hash::new("two-line elements");
        let mut out = vec![0.0; 6 * 2001];
        for m in &models {
            let dates: Vec<Epoch> = (0..2001).map(|i| m.tle().epoch.shifted(60.0 * (i as f64 - 500.0))).collect();
            propagate_grid(std::slice::from_ref(m), &dates, &mut out, threads);
            h.all(&out);
        }
    }
    let dates: Vec<Epoch> = (0..500).map(|i| start.shifted(700.0 * i as f64)).collect();
    let orbits: Vec<(Epoch, Keplerian)> = (0..200).map(|_| (start.shifted(r.between(-1e5, 1e5)), r.orbit(0.8))).collect();
    let mut out = vec![[0.0; 6]; orbits.len() * dates.len()];
    {
        let mut h = Hash::new("Keplerian orbits");
        propagate_kepler(&orbits, MU, &dates, &mut out, threads);
        h.all(out.as_flattened());
    }
    {
        let mut h = Hash::new("element conversions");
        for s in out.iter().step_by(3) {
            let (p, v) = (Vector3::new(s[0], s[1], s[2]), Vector3::new(s[3], s[4], s[5]));
            for kind in [Anomaly::Mean, Anomaly::Eccentric, Anomaly::True] {
                h.all(&Keplerian::from_state(p, v, MU, kind).unwrap().elements());
                h.all(&orekit_rs::orbits::Circular::from_state(p, v, MU, kind).unwrap().elements());
                h.all(&Equinoctial::from_state(p, v, MU, kind).unwrap().elements());
            }
        }
    }
    {
        let mut h = Hash::new("Lambert's problem");
        for s in out.windows(2).step_by(2) {
            let v = |s: &[f64; 6]| Vector3::new(s[0], s[1], s[2]);
            let Ok(l) = Lambert::new(MU, r.bits() & 1 == 0, v(&s[0]), v(&s[1]), r.between(1e3, 2e5)) else { continue };
            let some = (0..=l.max_revolutions().min(3)).flat_map(|n| if n == 0 { [l.direct().ok(), None] } else { l.with_revolutions(n).map(Result::ok) });
            for t in some.flatten() { h.vector(t.start); h.vector(t.end); }
        }
    }
    let field = Zonal { radius: RADIUS, mu: MU, c: [-1.08262631303e-3, 2.53248017972e-6, 1.61994537014e-6, 2.27888264414e-7, -5.40618601332e-7] };
    let mean = Mean { tolerance: 1e-11, limit: 200 };
    {
        let mut h = Hash::new("Brouwer-Lyddane");
        let models: Vec<_> = (0..200).map(|_| BrouwerLyddane::from_osculating(start, r.orbit(0.3), MU, &field, 1e-14, mean)).collect();
        analytical::propagate(&models, &dates, &mut out, threads);
        h.all(out.as_flattened());
    }
    {
        let mut h = Hash::new("Eckstein-Hechler");
        let models: Vec<_> = (0..200).map(|_| {
            let k = r.orbit(0.03);
            EcksteinHechler::from_osculating(start, Circular::new([k.a, k.e * fast::cos(k.perigee), k.e * fast::sin(k.perigee), k.i, k.node, k.perigee + k.anomaly], Anomaly::Mean), &field, mean)
        }).collect();
        analytical::propagate(&models, &dates, &mut out, threads);
        h.all(out.as_flattened());
    }
    {
        let mut h = Hash::new("SP3 orbits");
        for (satellite, s) in sp3.satellites.iter().enumerate() {
            let Some((from, to)) = s.span() else { continue };
            for _ in 0..200 {
                let Ok(s) = sp3.state(satellite, from.shifted(r.between(0.0, to.since(from))), 7) else { continue };
                h.all(&s.position); h.all(&s.velocity); h.all(&s.acceleration); h.all(&[s.clock, s.clock_rate]);
            }
        }
    }
    let ellipsoid = Ellipsoid::WGS84;
    for (name, fleet, from) in [("passes, two-line elements", Fleet::Tle(&models), models[0].tle().epoch), ("passes, Keplerian orbits", Fleet::Kepler { orbits: &orbits[..40], mu: MU }, start)] {
        let mut h = Hash::new(name);
        let watch = |target| Watch { target, max_check: 600.0, threshold: 1e-6, max_calls: 100 };
        let watches = [Target::Elevation(events::Site::new(&ellipsoid, 0.84, 0.2, 600.0), 0.09), Target::Elevation(events::Site::new(&ellipsoid, -1.36, 2.9, 10.0), 0.0),
            Target::Umbra(0.0), Target::Penumbra(0.0), Target::Node(Plane::Itrf), Target::Node(Plane::Gcrf)].map(watch);
        // the planets are only read around `start`
        let watches = if matches!(fleet, Fleet::Tle(_)) { &watches[..2] } else { &watches[..] };
        let (found, failed) = Search { fleet, watches, earth, grids: None, ellipsoid, ephemeris: Some(&planets), from, to: from.shifted(2e5), together: true }.run(threads);
        for f in &found { h.all(&[f.satellite as f64, f.watch as f64, f.date.since(from), f.increasing as i32 as f64]); }
        h.add(failed.len() as f64);
    }
    let bodies = [Body::Moon, Body::Sun].map(|b| (b, planets.gm(b)));
    let drag = |atmosphere| Some(Drag { atmosphere, earth, ellipsoid, area: 5.0, coefficient: 2.2, factor: 1.0 });
    let grid = NutationGrid::new(start.shifted(-1e5), start.shifted(1e5));
    let full = || Forces { mu: MU, gravity: Some((&gravity, earth)), bodies: Some((&planets, &bodies)), relativity: true,
        sunlight: Some((Sunlight { area: 10.0, reflection: 1.3, factor: 1.0, radius: ellipsoid.radius, flattening: ellipsoid.flattening }, &planets, earth)),
        drag: drag(Atmosphere::HarrisPriester { ephemeris: &planets, exponent: 4.0 }), tides: Some(Tides { earth, solid: Some((&solid, &planets)), ocean: Some(&ocean) }), ..Forces::default() };
    for (name, variables, forces) in [("numerical, all forces", Variables::Cartesian, full()),
        ("numerical, NRLMSISE-00", Variables::Cartesian, Forces { drag: drag(Atmosphere::Nrlmsise00(Activities::Measured(&weather))), ..full() }),
        ("numerical, fast", Variables::Cartesian, Forces { grid: Some(&grid), ..full() }),
        ("numerical, equinoctial", Variables::Equinoctial(Anomaly::Eccentric), full()),
        ("numerical, circular", Variables::Circular(Anomaly::True), full()),
        ("numerical, Keplerian", Variables::Keplerian(Anomaly::Mean), full())] {
        let mut h = Hash::new(name);
        for i in 0..6 {
            let (p, v) = r.orbit(0.2).position_velocity(MU);
            let y = variables.from_cartesian(&[p.x, p.y, p.z, v.x, v.y, v.z, 500.0], MU).unwrap();
            let scale = if variables == Variables::Cartesian { [1e-2, 1e-2, 1e-2, 1e-5, 1e-5, 1e-5, 1e-6] } else { [1e-2, 1e-9, 1e-9, 1e-9, 1e-9, 1e-9, 1e-6] };
            let steps = Steps { min: 1e-3, max: 1000.0, absolute: scale, relative: [1e-14; 7] };
            let span = if i % 3 == 0 { -5e4 } else { 7e4 };
            let wanted: Vec<Epoch> = (0..50).map(|k| start.shifted(span * k as f64 / 50.0)).collect();
            match propagate(&forces, variables, start, &y, start.shifted(span), &steps, &wanted, |_, y| h.all(y)) {
                Ok(o) => { h.all(&o.y); h.add(o.calls as f64); }
                Err(_) => h.add(f64::NAN),
            }
        }
    }
    // new parts go here, so that the random inputs of the others stay the same
    for (name, conventions) in [("Earth frames, 1996", Conventions::Iers1996), ("Earth frames, 2003", Conventions::Iers2003), ("Earth frames, 2010", Conventions::Iers2010)] {
        let mut h = Hash::new(name);
        let mut eop = earths[1].eop.clone();
        eop.conventions = conventions;
        let earth = Earth { eop, utc: utc.clone() };
        for id in (0..12).chain([1993, 2014, 2020]) {
            let frame = EarthFrame::from_id(id).unwrap();
            for _ in 0..100 {
                let t = earth.transform(EarthFrame::Gcrf, frame, start.shifted(r.between(-7e8, 5e7)));
                h.vector(t.translation); h.vector(t.velocity); h.spin(&t.spin);
            }
        }
    }
    let all_axes = [Axes::Tnw, Axes::Qsw, Axes::LvlhCcsds, Axes::Vnc, Axes::Eqw, Axes::Ntw, Axes::Enu, Axes::Ned];
    {
        let mut h = Hash::new("local orbital frames");
        for _ in 0..2000 {
            let (p, v) = r.orbit(0.7).position_velocity(MU);
            let a = p.scale(-MU / (p.norm_sq() * p.norm()));
            for axes in all_axes { for a in [a, Vector3::ZERO] { h.spin(&Lof { axes, inertial: false }.transform(p, v, a).spin); } }
        }
    }
    {
        let mut h = Hash::new("manoeuvres");
        for i in 0..8 {
            let (p, v) = r.orbit(0.2).position_velocity(MU);
            let span = if i % 2 == 0 { 4e4 } else { -4e4 };
            let watch = propagation::Watch { max_check: 300.0, threshold: 1e-6, max_calls: 100, increasing: Some(true) };
            let offset = Rotation::from_axis_angle(Vector3::new(1.0, 2.0, 3.0), 0.3, Convention::VectorOperator);
            let local = |k: usize| Attitude::Local(Lof { axes: all_axes[k % 8], inertial: false }, offset);
            let push = Vector3::new(0.1, 0.02, -0.03);
            let impulse = |trigger, attitude| Impulse { trigger, aim: push.into(), isp: 300.0, cost: Cost::Norm, attitude: Some(attitude), own: false };
            let maneuvers = Maneuvers { earth, names: vec![],
                burns: vec![Burn::new(start.shifted(0.2 * span), 900.0, 2.0, 250.0, push, Cost::SumOfComponents, local(i)), Burn::new(start.shifted(0.6 * span), 1500.0, 1.0, 250.0, push, Cost::Norm, Attitude::Nadir(ellipsoid))],
                impulses: vec![impulse(Trigger::Date(start.shifted(0.4 * span)), Attitude::Centre(ellipsoid)), impulse(Trigger::Node(watch), local(i + 1)), impulse(Trigger::Apside(watch), Attitude::Fixed(offset))] };
            let steps = Steps { min: 1e-6, max: 1000.0, absolute: [1e-2, 1e-2, 1e-2, 1e-5, 1e-5, 1e-5, 1e-6], relative: [1e-14; 7] };
            let wanted: Vec<Epoch> = (0..50).map(|k| start.shifted(span * k as f64 / 50.0)).collect();
            match propagate(&Forces { maneuvers: Some(&maneuvers), ..full() }, Variables::Cartesian, start, &[p.x, p.y, p.z, v.x, v.y, v.z, 500.0], start.shifted(span), &steps, &wanted, |_, y| h.all(y)) {
                Ok(o) => { h.all(&o.y); h.add(o.calls as f64); }
                Err(_) => h.add(f64::NAN),
            }
        }
    }
    let navigation: Vec<Messages> = files(&input("navigation")).iter().filter_map(|f| Messages::rinex(&String::from_utf8_lossy(f), &utc, None).ok()).collect();
    {
        let mut h = Hash::new("broadcast orbits and clocks");
        for b in navigation.iter().flat_map(|m| &m.broadcasts) {
            let dates: Vec<Epoch> = (0..20).map(|i| b.toe.date.shifted(400.0 * i as f64)).collect();
            let (mut states, mut clocks) = ([[0.0; 6]; 20], [[0.0; 3]; 20]);
            gnss::propagate(&[*b], &dates, None, &mut states, 1);
            gnss::clocks(&[*b], &dates, &states, &mut clocks, 1);
            h.all(b.elements.as_slice()); h.all(b.harmonics.as_flattened()); h.all(states.as_flattened()); h.all(clocks.as_flattened());
        }
        for s in navigation.iter().flat_map(|m| &m.sbas) {
            let mut state = [[0.0; 6]];
            gnss::propagate(&[*s], &[s.date.shifted(100.0)], None, &mut state, 1);
            h.all(&state[0]);
        }
    }
    {
        let mut h = Hash::new("GLONASS orbits");
        let settings = glonass::Settings { step: 60.0, moon: planets.gm(Body::Moon), sun: planets.gm(Body::Sun) };
        for s in navigation.iter().flat_map(|m| &m.glonass).step_by(5) {
            let dates: Vec<Epoch> = (0..10).map(|i| s.date.shifted(500.0 * i as f64)).collect();
            let mut states = [[0.0; 6]; 10];
            glonass::propagate(&[*s], &utc, settings, &dates, &mut states, 1);
            h.all(states.as_flattened());
        }
    }
    {
        let mut h = Hash::new("ephemeris messages");
        for f in files(&input("oem")) {
            let Ok(oem) = Oem::parse(&f, &utc, 1) else { h.add(-1.0); continue };
            for s in &oem.file.segments {
                h.all(s.points.iter().flat_map(|p| p.state).collect::<Vec<_>>().as_flattened());
                for _ in 0..50 { h.add(s.state(s.start.shifted(r.between(0.0, s.stop.since(s.start)))).map_or(-1.0, |s| s.as_flattened().iter().sum())); }
            }
        }
    }
    let place = |r: &mut Random, h: f64| Geodetic { latitude: r.between(-1.5, 1.5), longitude: r.between(-3.1, 3.1), altitude: r.between(0.0, h) };
    let grids = |f: &str| fs::read_to_string(input("earth").join(f)).unwrap();
    {
        let mut h = Hash::new("troposphere");
        let gpt = Gpt::parse(&grids("gpt3_5.grd"), Seasonal::Gpt3).unwrap();
        for _ in 0..2000 {
            let (date, point, elevation) = (start.shifted(r.between(-3e7, 3e7)), place(&mut r, 3e3), r.between(0.05, 1.5));
            let w = Weather::standard().at_altitude(point.altitude, Humidity::Cipm2007);
            for m in [Model::CanonicalSaastamoinen, Model::ModifiedSaastamoinen, Model::marini_murray(0.532), Model::mendes_pavlis(0.532), Model::ModifiedHopfield] {
                let d = m.delay(elevation, &point, &w);
                h.all(&d.zenith); h.all(&d.slant);
            }
            let c = gpt.at(&utc, date, &point);
            h.all(&[c.weather.pressure, c.weather.temperature, c.weather.vapor]); h.all(&c.a); h.all(&c.gradients);
            for m in [Mapping::Niell, Mapping::Global, Mapping::Chao, Mapping::RevisedChao, Mapping::ViennaOne, Mapping::ViennaThree] {
                h.all(&Site::new(m, point).factors(elevation, day_of_year(&utc, date), [1.2e-3, 5e-4]));
            }
        }
    }
    {
        let mut h = Hash::new("ionosphere");
        let mut maps = Ionex::default();
        maps.add(&grids("gpsg0150.19i"), &utc).unwrap();
        let noon = Scale::Utc(&utc).to_epoch(&DateTime::new(2019, 1, 15, 12, 0, 0.0).unwrap());
        for i in 0..200 {
            let (date, base) = (noon.shifted(r.between(-3e4, 3e4)), place(&mut r, 1e3));
            let path = Signal { base, ends: [Vector3::ZERO, Vector3::from_angles(r.between(-3.0, 3.0), r.between(0.1, 1.5)).scale(2.2e7)] };
            let to_earth = ToEarth::new(&ellipsoid, &base);
            h.add(Klobuchar { alpha: [1.1e-8, 0.0, -6e-8, 0.0], beta: [9e4, 0.0, -2e5, 0.0] }.path_delay(date, &path, 1.57542e9));
            h.add(maps.path_delay(&ellipsoid, &to_earth, Interpolation::Linear, date, &path, 1.57542e9).unwrap_or(f64::NAN));
            if i % 4 == 0 { for m in [NeQuick(Version::Galileo([236.831641, -0.39362878, 0.00402826613])), NeQuick(Version::Itu(120.0))] { h.add(m.path_delay(&ellipsoid, &to_earth, &m.day(&utc, date), &path, 1.57542e9)); } }
        }
    }
    {
        let mut h = Hash::new("magnetic field and geoid");
        let field = MagneticModels::parse(&grids("IGRF.COF")).unwrap().at(2014.3).unwrap();
        let geoid = Geoid::new(Reference { shape: ellipsoid, mu: 3.986004418e14, spin: 7.292115e-5 }, 6, 6, RADIUS, MU, |n, m| [1e-6 / (n * n + m) as f64, -2e-6 / (n * n + 2 * m + 1) as f64]);
        let (mut a, mut b) = (Default::default(), Default::default());
        for _ in 0..5000 {
            let at = place(&mut r, 6e5);
            let e = field.at(&at, &mut a);
            h.vector(e.field); h.all(&[e.inclination, e.declination, e.total, e.horizontal, geoid.undulation(at.latitude, at.longitude, &mut b)]);
        }
    }
    {
        let mut h = Hash::new("air density models");
        for _ in 0..5000 {
            let date = start.shifted(r.between(-3e7, 3e7));
            let (p, sun) = (ellipsoid.position(&Geodetic { altitude: r.between(1.3e5, 1.2e6), ..place(&mut r, 1.0) }), Vector3::from_angles(r.between(0.0, 6.2), r.between(-0.4, 0.4)).scale(1.496e11));
            let indices = Indices { f10: 150.0, f10b: 140.0, s10: 130.0, s10b: 135.0, m10: 120.0, m10b: 125.0, y10: 110.0, y10b: 115.0, storm: 30.0 };
            for v in [Jacchia::Jb2006, Jacchia::Jb2008] { h.add(jacchia_bowman(v, &utc, &ellipsoid, date, p, sun, &indices)); }
            h.add(dtm2000(&utc, &ellipsoid, date, p, sun, &weather.for_dtm2000(date, &utc).unwrap(), &mut None));
        }
    }
    {
        let mut h = Hash::new("station displacement");
        let tide = SolidTide::new(RADIUS, 332946.048, 81.30056, true);
        let sites = Loading::parse(&grids("complete-format.blq")).unwrap();
        for _ in 0..300 {
            let (date, at) = (start.shifted(r.between(-3e7, 3e7)), place(&mut r, 1e3));
            let (solid, ocean) = (tide.at(earth, None, &planets, date), OceanMoment::at(earth, None, date));
            h.vector(solid.displacement(ellipsoid.position(&at)));
            for s in &sites { h.vector(s.displacement(&ocean, &at)); }
        }
    }
    {
        let mut h = Hash::new("GNSS observation and station files");
        let text = |name: &str| fs::read_to_string(input("gnss").join(name)).unwrap();
        for name in ["ZIMM.crx", "GANP.crx", "brca083.06o"] {
            let file = Observations::parse(&text(name), &utc).unwrap();
            h.all(&file.values);
            let mut combined = Vec::new();
            for id in 0..5 { file.combine(Combination::from_id(id).unwrap(), 0..file.satellites.len(), &mut combined); }
            for c in &combined { h.all(&[c.value, c.frequency]); }
        }
        let clocks = ClockFile::parse(&text("igr21101_truncated_300.clk"), &utc).unwrap();
        h.all(&clocks.values);
        for line in clocks.lines.iter().step_by(7) { if let Some(offset) = clocks.offset(line.clock as usize, 2, line.date.shifted(0.0)) { h.all(&offset); } }
        for p in AntennaFile::parse(&text("igs20-small.atx")).unwrap().antennas.iter().flat_map(|a| &a.patterns) {
            h.all(&p.center);
            for _ in 0..200 { h.add(p.variation(Vector3::from_angles(r.between(-3.1, 3.1), r.between(-1.5, 1.5))).unwrap_or(f64::NAN)); }
        }
        for name in ["ITRF2020-psd-gnss.snx", "SLRF2008_150928_2015.09.28.snx"] {
            for b in Sinex::parse(&text(name), &utc).unwrap().describe().0.bytes() { h.add(b as f64); }
        }
    }
    {
        let mut h = Hash::new("state transition matrices");
        for i in 0..8 {
            let (p, v) = r.orbit(0.2).position_velocity(MU);
            let variables = [Variables::Cartesian, Variables::Keplerian(Anomaly::Mean), Variables::Circular(Anomaly::True), Variables::Equinoctial(Anomaly::Eccentric)][i % 4];
            let y = variables.from_cartesian(&[p.x, p.y, p.z, v.x, v.y, v.z, 500.0], MU).unwrap();
            let first = if i % 4 == 0 { IDENTITY } else { inverse(&variables.jacobian(&y, MU).unwrap(), f64::MIN_POSITIVE).unwrap() };
            let span = if i < 4 { 3e4 } else { -3e4 };
            let push = Vector3::new(0.1, 0.02, -0.03);
            let maneuvers = Maneuvers { earth, names: vec![], burns: vec![Burn::new(start.shifted(0.3 * span), 900.0, 2.0, 250.0, push, Cost::Norm, Attitude::Local(Lof { axes: Axes::Tnw, inertial: false }, Rotation::IDENTITY))],
                impulses: vec![Impulse { trigger: Trigger::Date(start.shifted(0.6 * span)), aim: push.into(), isp: 300.0, cost: Cost::Norm, attitude: Some(Attitude::Centre(ellipsoid)), own: false }] };
            let forces = Forces { maneuvers: Some(&maneuvers), drag: if i % 2 == 0 { full().drag } else { drag(Atmosphere::Nrlmsise00(Activities::Measured(&weather))) }, ..full() };
            let scale = if i % 4 == 0 { [1e-2, 1e-2, 1e-2, 1e-5, 1e-5, 1e-5, 1e-6] } else { [1e-2, 1e-9, 1e-9, 1e-9, 1e-9, 1e-9, 1e-6] };
            let steps = Steps { min: 1e-6, max: 1000.0, absolute: scale, relative: [1e-14; 7] };
            let wanted: Vec<Epoch> = (0..20).map(|k| start.shifted(span * k as f64 / 20.0)).collect();
            let parameters = [Parameter::CentralAttraction, Parameter::DragCoefficient, Parameter::ReflectionCoefficient, Parameter::Thrust(0)];
            let mut values = Vec::new();
            let mut end = Vec::new();
            let outcome = propagate_with_partials(&forces, variables, start, &y, &first, &parameters, start.shifted(span), &steps, &wanted, |_, y, t| {
                values.extend(y.iter().copied().chain(t.matrix().into_iter().flatten()).chain((0..4).flat_map(|k| t.column(k))));
            }, |y, t| end.extend(y.iter().copied().chain(t.matrix().into_iter().flatten()).chain((0..4).flat_map(|k| t.column(k)))));
            h.all(&values);
            h.all(&end);
            h.add(outcome.map_or(f64::NAN, |o| o.calls as f64));
        }
    }
    {
        let mut h = Hash::new("covariances");
        let kinds = [Variables::Cartesian, Variables::Keplerian(Anomaly::Mean), Variables::Circular(Anomaly::True), Variables::Equinoctial(Anomaly::Eccentric)].map(Representation::Inertial);
        for i in 0..500 {
            let (p, v) = r.orbit(0.7).position_velocity(MU);
            let at = Place { position: p, velocity: v, acceleration: p.scale(-MU / (p.norm_sq() * p.norm())) };
            let factor: [[f64; 6]; 6] = std::array::from_fn(|j| std::array::from_fn(|_| r.between(-1.0, 1.0) * if j < 3 { 100.0 } else { 0.1 }));
            let start = covariance::propagate(&IDENTITY, &factor);
            let local = Representation::Local(Lof { axes: all_axes[i % 8], inertial: i % 3 == 0 });
            for to in kinds.into_iter().chain([local]) {
                let there = covariance::convert(&start, &at, MU, kinds[0], to).unwrap();
                there.iter().chain(&covariance::convert(&there, &at, MU, to, kinds[i % 4]).unwrap()).for_each(|row| h.all(row));
            }
        }
    }
    {
        let station = |latitude, longitude| events::Site::new(&ellipsoid, latitude, longitude, 200.0);
        let sun = Object::Body(Body::Sun);
        let square = Polygon::regular(Vector3::PLUS_K, Vector3::PLUS_I, 0.4, 4, true).unwrap();
        let measures = [Measure::Apside, Measure::Node(Frame::Itrf), Measure::Plane(Frame::Teme, Vector3::new(0.3, -0.5, 0.8)), Measure::Altitude(9e5), Measure::Latitude(0.4),
            Measure::LongitudeCrossing(1.2), Measure::LatitudeRate, Measure::LongitudeRate, Measure::Between(start.shifted(5e3), start.shifted(3e4)),
            Measure::Elevation { station: station(0.7, 0.3), minimum: 0.1, air: Some(Refraction::new(101325.0, 290.0)) }, Measure::Culmination(station(-0.4, 2.0)),
            Measure::Night { station: station(0.7, 0.3), sun, dusk: -0.1, air: None },
            Measure::Eclipse { light: sun, radius: 6.957e8, by: Frame::Itrf, body: ellipsoid, umbra: true, margin: 0.0 }, Measure::Cylinder { sun, radius: RADIUS },
            Measure::Beta { sun, frame: Frame::Gcrf, limit: 0.3 }, Measure::Alignment { with: sun, angle: 0.5 },
            Measure::SeparationSeen { objects: [sun, Object::Body(Body::Moon)], angle: 1.0 }, Measure::Distance(Object::Other(0), 8e6), Measure::Approach(Object::Other(1)),
            Measure::DirectView(Object::Other(2), 1e5), Measure::InView { object: Object::Station(station(0.1, -1.0)), radius: 0.0, wholly: true, field: Field::Polygon { shape: square, margin: 0.0 } },
            Measure::Seen { from: Some(station(0.9, 0.0).station), field: Field::Circle { centre: Vector3::PLUS_K, half: 1.0, margin: 0.0 } },
            Measure::Slope { of: Box::new(Measure::Node(Frame::Gcrf)), increasing: true }, Measure::All(vec![Measure::Latitude(0.0), Measure::Not(Box::new(Measure::Altitude(8e5)))])];
        let detectors: Vec<Detector> = measures.into_iter().map(Detector::new).collect();
        let formula: Vec<Detector> = detectors.iter().cloned().chain([Measure::Angle(Turn { angle: Angle::Latitude, kind: Anomaly::True, value: 0.7, threshold: 1e-8, max_calls: 100 }),
            Measure::Shifted { of: Box::new(Measure::Apside), increasing: 100.0, decreasing: -50.0, keep_date: false }].map(Detector::new)).collect();
        let others = events::Fleet::Kepler { orbits: &orbits[40..43], mu: MU };
        let scene = |grids| Scene { earth, grids, ellipsoid, ephemeris: Some(&planets), others, attitude: Attitude::Nadir(ellipsoid), magnetic: [None; 2] };
        let mut h = Hash::new("event detectors");
        for (to, together) in [(1e5, false), (-5e4, true)] {
            let search = events::Search { fleet: events::Fleet::Kepler { orbits: &orbits[..20], mu: MU }, detectors: &formula, scene: scene(None), from: start, to: start.shifted(to), together };
            let (found, failed) = search.run(threads).unwrap();
            for f in &found { h.all(&[f.satellite as f64, f.detector as f64, f.date.since(start), f.change as i32 as f64]); }
            h.add(failed.len() as f64);
        }
        let mut h = Hash::new("event detectors in numerical propagation");
        let (exact, grids) = (scene(None), (NutationGrid::new(start.shifted(-1e5), start.shifted(1e5)), TemeGrid::new(start.shifted(-1e5), start.shifted(1e5))));
        let rough = scene(Some(&grids));
        for (i, (_, orbit)) in orbits[..6].iter().enumerate() {
            let (p, v) = orbit.position_velocity(MU);
            let forces = full();
            let steps = Steps { min: 1e-6, max: 1000.0, absolute: [1e-2, 1e-2, 1e-2, 1e-5, 1e-5, 1e-5, 1e-6], relative: [1e-14; 7] };
            let mut watching = Watching::new(&exact, (i % 2 == 0).then_some(&rough), &detectors).unwrap();
            let outcome = propagate_watching(&forces, Variables::Cartesian, start, &[p.x, p.y, p.z, v.x, v.y, v.z, 500.0], start.shifted(if i < 3 { 5e4 } else { -5e4 }), &steps, &[], |_, _| {}, Some(&mut watching));
            h.all(&outcome.map_or([f64::NAN; 7], |o| o.y));
            for (detector, date, change) in &watching.found { h.all(&[*detector as f64, date.since(start), *change as i32 as f64]); }
        }
    }
    {
        let mut h = Hash::new("CCSDS messages");
        let defaults = Defaults { mu: MU, mass: 1000.0 };
        let mut message = |read: Result<&dyn Message, &orekit_rs::errors::Error>| {
            let Ok(message) = read else { h.add(-1.0); return };
            let mut dump = Dump::default();
            message.dump(&mut dump);
            for b in dump.text.bytes().chain(message.write(&utc).unwrap_or_default().bytes()) { h.add(b as f64); }
            let mut i = 0;
            while let Some(table) = message.columns(i) { h.all(table.values); i += 1; }
        };
        for f in files(&input("ccsds/opm")) { message(Opm::parse(&f, &utc, defaults).as_ref().map(|m| m as &dyn Message)); }
        for f in files(&input("ccsds/omm")) { message(Omm::parse(&f, &utc, defaults).as_ref().map(|m| m as &dyn Message)); }
        for f in files(&input("ccsds/cdm")) { message(Cdm::parse(&f, &utc).as_ref().map(|m| m as &dyn Message)); }
        for f in files(&input("ccsds/tdm")) { message(Tdm::parse(&f, &utc).as_ref().map(|m| m as &dyn Message)); }
        for f in files(&input("ccsds/aem")) { message(Aem::parse(&f, &utc).as_ref().map(|m| m as &dyn Message)); }
        for f in files(&input("ccsds/apm")) { message(Apm::parse(&f, &utc).as_ref().map(|m| m as &dyn Message)); }
        for f in files(&input("ccsds/ocm")) { message(Ocm::parse(&f, &utc, MU).as_ref().map(|m| m as &dyn Message)); }
    }
}
