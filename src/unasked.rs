//! Tests of what only programs in Rust call: the comparisons with Java do not ask for it, so no recorded answer shows a mistake there. Where Java has the function, the bits are those that
//! Orekit or Hipparchus 5.0 gives; the other functions are held against some that are compared.
use crate::bodies::poles::Series;
use crate::clocks::Offset;
use crate::ellipsoid::{Ellipsoid, Geodetic};
use crate::events::FieldOfView;
use crate::forces::Spans;
use crate::frames::prediction::{Fitter, MOON, SUN};
use crate::frames::{Conventions, Earth, EarthFrame, Eop, Tree};
use crate::lof::{Axes, Lof};
use crate::math::field_gradient::FieldGradient;
use crate::math::scalar::Scalar;
use crate::math::{Rotation, Vector3};
use crate::measurements::*;
use crate::orbits::{Anomaly, Elements};
use crate::propagation::Variables;
use crate::tessellation::Tile;
use crate::three_body::{Near, Orbit, Richardson, System, MOON_DISTANCE};
use crate::time::{Epoch, FieldEpoch, FieldSpans, TimeOffset, Utc};
use crate::tle::Tle;

fn utc() -> Utc { Utc::parse_tai_utc_dat(" 1972 JAN  1 =JD 2441317.5  TAI-UTC=  10.0       S + (MJD - 41317.) X 0.0      S\n").unwrap() }

fn bits<const N: usize>(v: [f64; N]) -> [u64; N] { v.map(f64::to_bits) }

#[test]
fn derivatives_of_numbers_with_derivatives() {
    type G = FieldGradient<f64, 2>;
    let of = |v, a, b| G { v, d: [a, b] };
    let (x, y, z) = (of(0.37, 1.3, -0.7), of(-2.45, 0.11, 2.9), of(7.3, -1.9, 0.23));
    use crate::frames::dual::Timed;
    use crate::math::gradient::Real;
    let all: [(&str, G, [u64; 3]); 29] = [
        ("atan2 x y", Timed::atan2(x, y), [0x4007ef02fab92fda, 0xbfe0d027e58374ed, 0x3fbac521844a6c22]),
        ("atan2 y z", Timed::atan2(y, z), [0xbfd4b93428b9c086, 0xbfb0a19d96e5aea5, 0x3fd7758265b7c339]),
        ("copysign x", Timed::copysign(x, -2.0), [0xbfd7ae147ae147ae, 0xbff4cccccccccccd, 0x3fe6666666666666]),
        ("copysign y", Timed::copysign(y, -2.0), [0xc00399999999999a, 0x3fbc28f5c28f5c29, 0x4007333333333333]),
        ("3.3 / z", Real::under(z, 3.3), [0x3fdcee773b9dcee7, 0x3fbe1ed74f99c5de, 0xbf8d2b573f9d004c]),
        ("atan y", Timed::atan(y), [0xbff2eeaf2ac0364c, 0x3f9015ef5dae4ac3, 0x3fda813bdd450100]),
        ("asin x", Real::asin(x), [0x3fd841af0d31cc53, 0x3ff6638f04ad7d89, 0xbfe81c72a293737f]),
        ("acos x", Real::acos(x), [0x3ff3118f90f7ba04, 0xbff6638f04ad7d89, 0x3fe81c72a293737f]),
        ("exp x", x.exp(), [0x3ff729ebc574421d, 0x3ffe1ce5b3e3ef8c, 0xbff036f1d70494ae]),
        ("log z", z.log(), [0x3fffce55551e156e, 0xbfd0a8542a150a85, 0x3fa021aa6ed1021b]),
        ("log1p x", x.log1p(), [0x3fd425dbf202b875, 0x3fee5d6e3f8868a5, 0xbfe059b184abe993]),
        ("log10 z", z.log10(), [0x3feba057434368c8, 0xbfbcefe5d6e5dcee, 0x3f8c05f6d58049d4]),
        ("sin y", y.sin(), [0xbfe468918546bf7c, 0xbfb5b090f91d2a60, 0xc001de8eb5f692e9]),
        ("cos y", y.cos(), [0xbfe8a5bc03cfb027, 0x3fb1f59ec73404ab, 0x3ffd979fce0cfc0d]),
        ("tan y", y.tan(), [0x3fea7f1ddc73a18d, 0x3fc7bbc19cae4dee, 0x40138d983cb85491]),
        ("sinh x", x.sinh(), [0x3fd83958a8de893a, 0x3ff63d75b0353626, 0xbfe7f36b0c8812ed]),
        ("cosh x", x.cosh(), [0x3ff11b959b3c9fce, 0x3fdf7dc00ebae599, 0xbfd0f4f143022cdb]),
        ("tanh x", x.tanh(), [0x3fd6a7ccdb093670, 0x3ff2318c7178eda5, 0xbfe397d252d0ffec]),
        ("asinh y", y.asinh(), [0xbffa0e55d395e152, 0x3fa5487d19f1e21e, 0x3ff188cfcb3175ed]),
        ("cbrt z", z.cbrt(), [0x3fff09bce65df1ed, 0xbfc58ad99c61ef39, 0x3f94dcb266f05b8b]),
        ("fifth root of z", z.nth_root(5), [0x3ff7cfb68f372b98, 0xbfb3d4fa3dc4be9b, 0x3f8334a6e2e44205]),
        ("z to the 2.6", z.pow(2.6), [0x4065f4afea8023ee, 0xc05db72d365d78df, 0x402cc6f331f41ed3]),
        ("y to the 5", y.powi(5), [0xc0561181465e8925, 0x4033d1065e892255, 0x4080537b10cb2960]),
        ("z to the -3", z.powi(-3), [0x3f650ee6914ee631, 0x3f60715558e9711c, 0xbf2fd8d06b88db14]),
        ("1.9 to the x", x.exponential(1.9), [0x3ff449f64f58e0e8, 0x3ff0ede4ec043890, 0xbfe23b454cf0da73]),
        ("z remainder x", z.remainder(x), [0xbfb99999999999c0, 0xc03be66666666666, 0x402c75c28f5c28f6]),
        ("y remainder x", y.remainder(x), [0x3fc1eb851eb851e0, 0x40226b851eb851eb, 0xbffffffffffffffe]),
        ("z remainder 1.7", z.remainder_of(1.7), [0x3fe0000000000000, 0xbffe666666666666, 0x3fcd70a3d70a3d71]),
        ("hypot x y", x.hypot(y), [0x4003d27efbf20cd2, 0x3fb5da10138c614a, 0xc007c6af259c38d7])];
    for (name, found, wanted) in all { assert_eq!(bits([found.v, found.d[0], found.d[1]]), wanted, "{name}"); }
    // the numbers in their order
    let mut w = x;
    for i in 0..G::COUNT { w.set_nth(i, 10.0 * z.nth(i)); }
    assert_eq!((w, G::COUNT), (z * 10.0, 3));
    assert_eq!(x.plus_product(y, z), x + y * z);
}

#[test]
fn the_same_orbit_in_other_axes() {
    let (p, v) = (Vector3::new(5e6, 4e6, 3e6), Vector3::new(-4e3, 1e3, 6e3));
    let lof = |axes| Lof { axes, inertial: false };
    for (from, to, wanted) in [(Axes::Tnw, Axes::LvlhCcsds, [0xbfe69f8679503cd6, 0x3fe69f8679503cd6, 0x3f8c23025d3ad088, 0xbf8c23025d3ad100]),
        (Axes::Qsw, Axes::Vnc, [0xbfe04ecf3fafb8e9, 0xbfe04ecf3fafb8ea, 0xbfdf5f49c0311644, 0xbfdf5f49c0311643])] {
        let q = lof(from).rotation_to(lof(to), p, v);
        assert_eq!(bits([q.q0, q.q1, q.q2, q.q3]), wanted);
        assert_eq!(lof(from).rotation_to(lof(from), p, v), Rotation::IDENTITY);
    }
}

#[test]
fn first_guesses_of_periodic_orbits() {
    let [mu, distance, speed, period] = [0x3f88e267d4dbe70e, 0x41b6e97a80000000, 0x408fd26d5e570526, 0x41421881cfc9e18e].map(f64::from_bits);
    assert_eq!(distance, MOON_DISTANCE);
    let mut system = System::new(speed * speed * distance, mu, distance).unwrap();
    (system.speed, system.period) = (speed, period);
    let row = |o: Orbit| bits([o.position.x, o.position.y, o.position.z, o.velocity.x, o.velocity.y, o.velocity.z, o.period]);
    for (near, x, z, v, t, flat) in [(Near::L1, 0x3fea5d3b47066a1a, 0x3f96d00141910b68, 0x3fc1081d9f39feb3, 0x4005f63932495b2e, [0x3feaa45b528719dc, 0x3fa2a0e72a5bab29, 0x4005f16ecc9cab3a]),
        (Near::L2, 0x3ff1e8b95064d3fc, 0x3f9293ebe8b28e03, 0x3fc70518a99be0eb, 0x400b3e32ed8cd391, [0x3ff267b9682b1492, 0x3f9dc2bf4973bab3, 0x400b1147542b1951])] {
        let series = Richardson::new(&system, near);
        let (north, south) = (row(Orbit::halo(&series, 8e6, true)), row(Orbit::halo(&series, 8e6, false)));
        assert_eq!((north[0], north[2], north[4], north[6]), (x, z, v, t));
        assert_eq!((south[0], south[2], south[4], south[6]), (x, z | 1 << 63, v, t));
        assert_eq!(row(Orbit::lyapunov(&series, 6e6)), [flat[0], 0, 0, 0, flat[1], 0, flat[2]]);
    }
    // one turn of the bodies is two pi
    assert_eq!(system.date(Epoch::J2000, 2.0 * std::f64::consts::PI), Epoch::J2000.shifted(period));
}

#[test]
fn the_middle_of_a_tile_and_the_size_of_an_orbit() {
    let corner = |latitude, longitude, altitude| Geodetic { latitude, longitude, altitude };
    let g = Tile { corners: [corner(0.1, 0.2, 10.0), corner(0.11, 0.31, 50.0), corner(0.24, 0.35, -20.0), corner(0.21, 0.19, 7.0)] }.center();
    assert_eq!(bits([g.latitude, g.longitude, g.altitude]), [0x3fc52ce1be11e957, 0x3fd0c916fb552b49, 0x4027800000000000]);
    let t = Tle::parse("1 27421U 02021A   02124.48976499 -.00021470  00000-0 -89879-2 0    20", "2 27421  98.7490 199.5121 0001333 133.9522 226.1918 14.26113993    62", &utc()).unwrap();
    assert_eq!(t.semi_major_axis().to_bits(), 0x415b668a3422f3a9);
}

#[test]
fn the_usual_fits_of_the_pole_are_orekits() {
    for (fitter, days) in [(Fitter::ut1_soon(), 6.0), (Fitter::pole_soon(), 12.0), (Fitter::later(), 60.0)] {
        assert_eq!((fitter.memory, fitter.rms, fitter.degree), (days * 86400.0, 1.0e-12, 3));
        assert_eq!(fitter.rates, [SUN, 2.0 * SUN, 3.0 * SUN, MOON, 2.0 * MOON, 3.0 * MOON]);
    }
}

#[test]
fn values_by_number() {
    let day = |d: f64| Epoch::J2000.shifted(86400.0 * d);
    let spans = Spans::new('a', vec![(day(1.0), 'b'), (day(2.0), 'c')]).unwrap();
    assert_eq!([0.0, 1.0, 1.5, 2.0, 9.0].map(|d| (spans.number(day(d)), *spans.at(day(d)))), [(0, 'a'), (1, 'b'), (1, 'b'), (2, 'c'), (2, 'c')]);
    let mut field = FieldSpans::<char, f64>::always('a');
    for (d, c) in [(1.0, 'b'), (2.0, 'c')] { field.change_after(FieldEpoch::from(day(d)), c, false); }
    assert_eq!([0, 1, 2, 3].map(|k| field.get(k).copied()), [Some('a'), Some('b'), Some('c'), None]);
}

#[test]
fn what_is_equal() {
    let offset = Offset { at: Epoch::J2000.into(), bias: 1.0, rate: 2.0, acceleration: 3.0 };
    assert_eq!(offset, offset);
    for other in [Offset { at: Epoch::J2000.shifted(1.0).into(), ..offset }, Offset { bias: 0.0, ..offset }, Offset { rate: 0.0, ..offset }, Offset { acceleration: 0.0, ..offset }] { assert_ne!(offset, other); }
    let view = |center, radius, margin| FieldOfView::regular(center, Vector3::PLUS_I, radius, 6, true, margin).unwrap();
    assert_eq!(view(Vector3::PLUS_K, 0.5, 0.01), view(Vector3::PLUS_K, 0.5, 0.01));
    for other in [view(Vector3::PLUS_K, 0.5, 0.02), view(Vector3::PLUS_K, 0.4, 0.01), view(Vector3::PLUS_J, 0.5, 0.01)] { assert_ne!(view(Vector3::PLUS_K, 0.5, 0.01), other); }
}

#[test]
fn numbers_in_text() {
    assert_eq!(TimeOffset::parse(" -3.25 "), Some(TimeOffset { seconds: -4, attos: 750_000_000_000_000_000 }));
    for wrong in ["NaN", "Infinity", "", "."] { assert_eq!(TimeOffset::parse(wrong), None, "{wrong}"); }
}

#[test]
fn a_constant_angle() {
    let angle = Series::constant(12.5);
    assert_eq!((angle.terms, angle.waves.len()), ([12.5, 0.0, 0.0], 0));
}

/// The derivative by a clock that is ahead is the speed of light, in the column of that clock and in no other.
#[test]
fn derivatives_by_chosen_parameters() {
    let satellite = |x: f64, clock| Satellite { date: Epoch::J2000, position: Vector3::new(x, 1e6, 0.0), velocity: Vector3::new(0.0, 5e3, 5.5e3), acceleration: Vector3::ZERO, mu: 3.986004415e14, clock, elements: None };
    let (near, far) = (satellite(7e6, Clock::PERFECT), satellite(9e6, Clock::PERFECT));
    let (kind, c) = (OneWay::Range, 299792458.0);
    let only = |row: &[f64], wanted: usize, size: f64| for (i, v) in row.iter().enumerate() { assert!(if i == wanted { (v.abs() / size - 1.0).abs() < 1e-3 } else { *v == 0.0 }, "{i}: {v}"); };
    for (k, size) in [(0, c), (3, c)] {
        let row = measure_link_with_parameters(Link::Range { two_way: false }, [&near, &far], Epoch::J2000, 1 << k).unwrap();
        assert_eq!(row[0], measure_link(Link::Range { two_way: false }, [&near, &far], Epoch::J2000).unwrap());
        only(&row[13..], k, size);
        let row = measure_from_with_derivatives(kind, &Clock::PERFECT, |d| Some(Satellite { date: d, position: far.position + far.velocity.scale(d.since(far.date)), ..far }), &near, Epoch::J2000, 1 << k).unwrap();
        only(&row[7..], k, size);
    }
}

#[test]
fn stations_and_antennas_by_name() {
    let line = |n: usize, name: &str, code: &str, unit: &str, value: &str| format!("{n:6} {name:6} {code}  A    1 19:353:43185 {unit:4} 1 {value:>21} .295860E-03\n");
    let sites: String = ["ABMF", "ABPO"].map(|code| format!(" {code}  A   ---     L Somewhere             14 47 08.1  49 54 49.3   592.6\n")).concat();
    let (mut estimates, mut n) = (String::new(), 0);
    for (code, x) in [("ABMF", 1.0), ("ABPO", 2.0)] {
        for (kind, unit, size) in [("STA", "m", 1e6), ("VEL", "m/y", 31_557_600.0)] { for (k, axis) in ["X", "Y", "Z"].iter().enumerate() { n += 1; estimates += &line(n, &format!("{kind}{axis}"), code, unit, &format!("{:.14E}", size * (x + k as f64))); } }
    }
    let text = format!("%=SNX 2.02 JCT 20:111:61200 JCT 68:041:00000 20:111:61200 L 00549 0 X\n+SITE/ID\n{sites}-SITE/ID\n+SOLUTION/ESTIMATE\n{estimates}-SOLUTION/ESTIMATE\n%ENDSNX\n");
    let file = crate::gnss::sinex::Sinex::parse(&text, &utc()).unwrap();
    for (code, x) in [("ABMF", 1.0), ("ABPO", 2.0)] {
        let station = file.station(code).unwrap();
        assert_eq!((station.code.as_str(), station.position().unwrap().1, station.velocity().unwrap()), (code, [x * 1e6, (x + 1.0) * 1e6, (x + 2.0) * 1e6], [x, x + 1.0, x + 2.0]));
    }
    assert!(file.station("NONE").is_none());
    // the last position and the last velocity need not be of one solution
    let mut station = file.stations[0].clone();
    station.solutions.push(crate::gnss::sinex::Solution { position: None, velocity: Some([7.0; 3]), ..station.solutions[0].clone() });
    station.last = [Some(0), Some(1)];
    assert_eq!((station.position().unwrap().1[0], station.velocity()), (1e6, Some([7.0; 3])));

    let header = |lines: &[&str]| lines.iter().map(|l| { let (contents, label) = l.split_once('|').unwrap(); format!("{contents:60}{label}\n") }).collect::<String>();
    let receiver = |serial: &str| header(&["|START OF ANTENNA", &format!("AERAT1675_120   SPKE{serial}|TYPE / SERIAL NO"), "     0.0|DAZI", "     0.0  10.0   5.0|ZEN1 / ZEN2 / DZEN", "     1|# OF FREQUENCIES", "   G01|START OF FREQUENCY",
        "    394.00      0.00   1600.00|NORTH / EAST / UP", "   NOAZI    1.00    3.00    2.00|", "   G01|END OF FREQUENCY", "|END OF ANTENNA"]);
    let text = header(&["     1.4            M|ANTEX VERSION / SYST", "A|PCV TYPE / REFANT", "|END OF HEADER"]) + &receiver("") + &receiver("5317");
    let file = crate::gnss::antenna::AntennaFile::parse(&text).unwrap();
    let found = |serial| file.receiver("AERAT1675_120   SPKE", serial).map(|a| std::ptr::from_ref(a));
    assert_eq!([found(""), found("5317"), found("1")], [Some(&raw const file.antennas[0]), Some(&raw const file.antennas[1]), None]);
}

#[test]
fn mistakes_are_told_with_their_place() {
    let table = "CAS;a.b;2101;name;op;0;DEU;50.12;8.69;c.d;2101;misc\r\nSTR;wrong\r\nENDSOURCETABLE\r\n";
    assert!(matches!(crate::gnss::ntrip::SourceTable::parse(table), Err(crate::gnss::ntrip::Failure::Table { line: 2, text }) if text == "STR;wrong"));
    let lines = ["1 27421U 02021A   02124.48976499 -.00021470  00000-0 -89879-2 0    20", "2 27421  98.7490 199.5121 0001333 133.9522 226.1918 14.26113993    62"];
    let sum = |l: &str| l[..68].bytes().map(|b| match b { b'0'..=b'9' => u32::from(b - b'0'), b'-' => 1, _ => 0 }).sum::<u32>() % 10;
    let wrong = lines[1].replace("98.7490", "9x.7490");
    let wrong = format!("{}{}", &wrong[..68], sum(&wrong));
    assert_eq!(Tle::parse(lines[0], &wrong, &utc()).unwrap_err(), "TLE line 2: bad field at column 9");
}

#[test]
fn every_derivative_of_a_measurement_by_its_own() {
    let earth = Earth { utc: utc(), eop: Eop::uncorrected(Conventions::Iers2010) };
    let observer = Observer::new(Ellipsoid::WGS84, 0.3, 0.2, 100.0).moved_by(&[]);
    let satellite = Satellite { date: Epoch::J2000, position: Vector3::new(7e6, 1e6, 2e6), velocity: Vector3::new(-1e3, 5e3, 5.5e3), acceleration: Vector3::new(-7.0, -1.0, -2.0), mu: 3.986004415e14, clock: Clock::PERFECT, elements: None };
    let rows = |chosen| measure_with_parameters(Kind::Range { two_way: true }, &earth, &observer, &satellite, Epoch::J2000, chosen).unwrap()[0];
    let (none, all) = (rows(0), rows((1 << PARAMETERS) - 1));
    assert!(none[..7] == all[..7] && none[7..].iter().all(|&d| d == 0.0));
    for k in 0..PARAMETERS {
        let row = &rows(1 << k)[7..];
        assert!(row[k] == all[7 + k] && row.iter().enumerate().all(|(i, &d)| d == 0.0 || i == k || i >= 16 && k >= 16 && i % 6 == k % 6), "{k}: {row:?}");
    }
    // those of the shift of the Earth are among them
    assert!(all[7 + 16..].iter().any(|&d| d != 0.0));
}

#[test]
fn usual_settings_are_orekits() {
    let zonal = crate::analytical::Zonal { radius: 6378137.0, mu: 3.986004415e14, c: [0.0; 5] };
    // FixedPointConverter.DEFAULT_THRESHOLD, DEFAULT_MAX_ITERATIONS and DEFAULT_DAMPING
    let mean = crate::control::Mean::new(crate::control::Theory::EcksteinHechler(zonal));
    assert_eq!((mean.search.tolerance, mean.search.limit, mean.damping), (1.0e-12, 100, 1.0));
    let earth = Earth { utc: utc(), eop: Eop::uncorrected(Conventions::Iers2010) };
    let mut tree = Tree::new(&earth.utc);
    let world = crate::propagator::World { ground: tree.earth(&earth, EarthFrame::Itrf), tree: &tree, earth: &earth, ephemeris: None };
    let message = crate::gnss::StateMessage { prn: 1, channel: 0, date: Epoch::J2000, time: 0.0, state: [[0.0; 3]; 3], clock: [0.0; 2], health: 0.0 };
    let almanac = crate::analytical::glonass::Almanac::new(crate::time::Date::new(2007, 9, 6).unwrap(), 33892.0, [0.0; 6], &earth.utc).unwrap();
    // Propagator.DEFAULT_MASS
    let masses = [crate::builders::SbasBuilder::new(world, Tree::GCRF, message).mass, crate::builders::GlonassBuilder::new(world, Tree::GCRF, almanac).mass,
        crate::builders::IntegratedGlonassBuilder::new(world, Tree::GCRF, world.ground, message, crate::gnss::glonass::Settings { step: 60.0, moon: 0.0, sun: 0.0 }, false).mass];
    assert_eq!(masses, [1000.0; 3]);
}

#[test]
fn small_questions() {
    use crate::analytical::Rejected;
    use crate::propagator::Error;
    assert!(matches!(Error::from(Rejected::Fixed), Error::Fixed));
    assert!(matches!(Error::from(Rejected::TooEccentric), Error::Rejected(Rejected::TooEccentric)));
    let matrix = |x: f64| crate::relative::field::FieldQr::new([[2.0, 0.0], [0.0, x]]).is_non_singular();
    assert!(matrix(0.5) && !matrix(0.0));
    let (mu, values) = (3.986004415e14, [7.0e6, 0.01, 1.7, 0.1, 0.2, 0.3]);
    let orbit = crate::orbits::Orbit::unseen(Variables::Keplerian(Anomaly::Mean), values, mu);
    assert_eq!(orbit.rates, [0.0, 0.0, 0.0, 0.0, 0.0, crate::orbits::mean_motion(values[0], mu)]);
    use crate::math::gradient::Real;
    assert_eq!(crate::math::plain::Plain(4.0).under(3.0).0, 0.75);
    let mut x = FieldGradient { v: 1.0, d: [2.0, 3.0] };
    for i in 0..3 { x.set_nth(i, 5.0 + i as f64); }
    assert_eq!((x.v, x.d), (5.0, [6.0, 7.0]));
}

#[test]
fn passes_rise_and_fall() {
    use crate::passes::{Plane, Search, Target, Watch};
    let earth = Earth { utc: utc(), eop: Eop::uncorrected(Conventions::Iers2010) };
    let (start, mu) = (Epoch::J2000, 3.986004415e14);
    let orbits = [(start, crate::orbits::Keplerian::new([7.0e6, 0.0, 1.0, 0.0, 0.0, -0.5], Anomaly::Mean))];
    let n = crate::orbits::mean_motion(7.0e6, mu);
    let watches = [Watch { target: Target::Node(Plane::Gcrf), max_check: 60.0, threshold: 1e-9, max_calls: 100 }];
    let search = Search { fleet: crate::events::Fleet::Kepler { orbits: &orbits, mu }, watches: &watches, earth: &earth, grids: None, ellipsoid: Ellipsoid::WGS84, ephemeris: None, from: start, to: start.shifted(8.0 / n), together: false };
    let (found, failed) = search.run(1);
    assert!(failed.is_empty() && found.len() == 3, "{found:?}");
    for (k, f) in found.iter().enumerate() {
        assert_eq!(f.increasing, k % 2 == 0);
        assert!((f.date.since(start) - (0.5 + k as f64 * std::f64::consts::PI) / n).abs() < 1e-6, "{k}");
    }
}
