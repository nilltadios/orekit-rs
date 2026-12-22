//! Prints one hash per part of the library, over the exact bits of its results on fixed inputs, to compare machines:
//! `fingerprint <orekit-data folder> <folder with tles, orbits.sp3, navigation/ and oem/> [threads]`. Used by tools/check-machine.sh.
//! Times go to standard error.
use orekit_rs::analytical::{self, BrouwerLyddane, Circular, EcksteinHechler, Search as Mean, Zonal};
use orekit_rs::atmosphere::{Atmosphere, Drag, SpaceWeather};
use orekit_rs::bodies::{Body, Ephemeris, Moment};
use orekit_rs::attitude::Attitude;
use orekit_rs::ellipsoid::Ellipsoid;
use orekit_rs::ephemeris::Oem;
use orekit_rs::frames::{map_dates, teme_to_gcrf, Conventions, Earth, EarthFrame, Eop, NutationGrid, Spin};
use orekit_rs::gnss::{self, glonass, Messages};
use orekit_rs::ground::Station;
use orekit_rs::lambert::Lambert;
use orekit_rs::lof::{Axes, Lof};
use orekit_rs::math::{fast, Convention, Rotation, Vector3};
use orekit_rs::orbits::{propagate_kepler, Anomaly, Elements, Equinoctial, Keplerian};
use orekit_rs::passes::{Fleet, Plane, Search, Target, Watch};
use orekit_rs::propagation::{self, propagate, Burn, Cost, Forces, GravityFile, Impulse, Maneuvers, Steps, Sunlight, Trigger, Variables};
use orekit_rs::sp3::Sp3;
use orekit_rs::tides::{OceanTides, SolidTides, Tides, Waves};
use orekit_rs::time::{DateTime, Epoch, Scale, Utc};
use orekit_rs::tle::{propagate_grid, Sgp4, Tle};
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
            let Some(l) = Lambert::new(MU, r.bits() & 1 == 0, v(&s[0]), v(&s[1]), r.between(1e3, 2e5)) else { continue };
            let some = (0..=l.max_revolutions().min(3)).flat_map(|n| if n == 0 { [l.direct(), None] } else { l.with_revolutions(n) });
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
                let Some(s) = sp3.state(satellite, from.shifted(r.between(0.0, to.since(from))), 7) else { continue };
                h.all(&s.position); h.all(&s.velocity); h.all(&s.acceleration); h.all(&[s.clock, s.clock_rate]);
            }
        }
    }
    let ellipsoid = Ellipsoid::WGS84;
    for (name, fleet, from) in [("passes, two-line elements", Fleet::Tle(&models), models[0].tle().epoch), ("passes, Keplerian orbits", Fleet::Kepler { orbits: &orbits[..40], mu: MU }, start)] {
        let mut h = Hash::new(name);
        let watch = |target| Watch { target, max_check: 600.0, threshold: 1e-6, max_calls: 100 };
        let watches = [Target::Elevation(Station::new(&ellipsoid, 0.84, 0.2, 600.0), 0.09), Target::Elevation(Station::new(&ellipsoid, -1.36, 2.9, 10.0), 0.0),
            Target::Umbra(0.0), Target::Penumbra(0.0), Target::Node(Plane::Itrf), Target::Node(Plane::Gcrf)].map(watch);
        // the planets are only read around `start`
        let watches = if matches!(fleet, Fleet::Tle(_)) { &watches[..2] } else { &watches[..] };
        let (found, failed) = Search { fleet, watches, earth, grids: None, ellipsoid, ephemeris: Some(&planets), from, to: from.shifted(2e5), together: true }.run(threads);
        for f in &found { h.all(&[f.satellite as f64, f.watch as f64, f.date.since(from), f.increasing as i32 as f64]); }
        h.add(failed.len() as f64);
    }
    let bodies = [Body::Moon, Body::Sun].map(|b| (b, planets.gm(b)));
    let drag = |atmosphere| Some(Drag { atmosphere, earth, ellipsoid, area: 5.0, coefficient: 2.2 });
    let grid = NutationGrid::new(start.shifted(-1e5), start.shifted(1e5));
    let full = || Forces { mu: MU, gravity: Some((&gravity, earth)), bodies: Some((&planets, &bodies)), relativity: true,
        sunlight: Some((Sunlight { area: 10.0, reflection: 1.3, radius: ellipsoid.radius, flattening: ellipsoid.flattening }, &planets, earth)),
        drag: drag(Atmosphere::HarrisPriester { ephemeris: &planets, exponent: 4.0 }), tides: Some(Tides { earth, solid: Some((&solid, &planets)), ocean: Some(&ocean) }), ..Forces::default() };
    for (name, variables, forces) in [("numerical, all forces", Variables::Cartesian, full()),
        ("numerical, NRLMSISE-00", Variables::Cartesian, Forces { drag: drag(Atmosphere::Nrlmsise00(&weather)), ..full() }),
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
            let impulse = |trigger, attitude| Impulse { trigger, delta_v: push, isp: 300.0, cost: Cost::Norm, attitude };
            let maneuvers = Maneuvers { earth,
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
}
