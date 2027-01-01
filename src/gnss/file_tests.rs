//! Small files of each kind, whole and damaged.
use crate::reading::Reading;
use super::antenna::AntennaFile;
use super::clock::ClockFile;
use super::combination::Combination;
use super::observation::Observations;
use super::sinex::{BiasFile, Sinex};
use super::SatId;
use crate::math::Vector3;
use crate::time::{DateTime, Epoch, Scale, Utc};

fn utc() -> Utc { Utc::parse_tai_utc_dat(" 2017 JAN  1 =JD 2457754.5  TAI-UTC=  37.0       S + (MJD - 41317.) X 0.0      S").unwrap() }
fn gps(day: i32, hour: i32, minute: i32) -> Epoch { Scale::Gps.to_epoch(&DateTime::new(2019, 2, day, hour, minute, 0.0).unwrap()) }

/// Header lines given as contents and label, separated by `|`.
fn header(lines: &str) -> String { lines.lines().map(|l| { let (contents, label) = l.split_once('|').unwrap(); format!("{contents:60}{label}\n") }).collect() }

fn observations() -> String {
    header("     3.04           OBSERVATION DATA    G|RINEX VERSION / TYPE
program             agency              20190201 000000 UTC|PGM / RUN BY / DATE
MARK|MARKER NAME
GEODETIC|MARKER TYPE
someone             agency|OBSERVER / AGENCY
1                   RECEIVER            1|REC # / TYPE / VERS
1                   ANTENNA|ANT # / TYPE
  4000000.0000  1000000.0000  4800000.0000|APPROX POSITION XYZ
        0.0000        0.0000        0.0000|ANTENNA: DELTA H/E/N
G    2 C1C C2C|SYS / # / OBS TYPES
  2019     2     1     0     0    0.0000000     GPS|TIME OF FIRST OBS
|END OF HEADER")
}

fn compressed() -> String {
    header("3.0                 COMPACT RINEX FORMAT|CRINEX VERS   / TYPE\nprogram|CRINEX PROG / DATE") + &observations()
        + "> 2019 02 01 00 00  0.0000000  0  2      G01G02\n\n3&20000000123 3&20000001123 178\n3&21000000000\n                 1\n\n1000 1000\n-5\n                 2\n\n10 0\n\n"
}

const PLAIN: &str = "> 2019 02 01 00 00  0.0000000  0  2
G01  20000000.12317  20000001.1238
G02  21000000.000
> 2019 02 01 00 01  0.0000000  0  2
G01  20000001.12317  20000002.1238
G02  20999999.995
> 2019 02 01 00 02  0.0000000  0  2
G01  20000002.13317  20000003.1238
G02
";

fn clocks() -> String {
    header("     3.00           C                   G|RINEX VERSION / TYPE
program             agency              20190201 000000 UTC|PGM / RUN BY / DATE
   GPS|TIME SYSTEM ID
     1    AS|# / TYPES OF DATA
     0|# OF SOLN STA / TRF
     1|# OF SOLN SATS
G01|PRN LIST
|END OF HEADER") + "AS G01  2019 02 01 00 00  0.000000  1    1.000000000000e-04\nAS G01  2019 02 01 00 10  0.000000  1    3.000000000000E-04\n"
}

fn antennas() -> String {
    header("     1.4            M|ANTEX VERSION / SYST
A|PCV TYPE / REFANT
|END OF HEADER
|START OF ANTENNA
BLOCK IIF           G01                 G063      2011-036A|TYPE / SERIAL NO
     0.0|DAZI
     0.0  10.0   5.0|ZEN1 / ZEN2 / DZEN
     1|# OF FREQUENCIES
  2019     1     1     0     0    0.0000000|VALID FROM
   G01|START OF FREQUENCY
    394.00      0.00   1600.00|NORTH / EAST / UP
   NOAZI    1.00    3.00    2.00|
   G01|END OF FREQUENCY
|END OF ANTENNA").replace("2.00                              \n", "2.00\n")
}

const STATIONS: &str = "%=SNX 2.02 JCT 20:111:61200 JCT 68:041:00000 20:111:61200 L 00549 0 X
+SITE/ID
 1148  A   ---     L Ondrejov   OND. FIXED   14 47 08.1  49 54 49.3   592.6     11480901
-SITE/ID
+SITE/ECCENTRICITY
 1148  A    1 L 19:001:00000 19:010:86399 UNE   1.0000   2.0000   3.0000        11480901
 1148  A    1 L 19:032:00000 19:060:86399 UNE   4.0000   5.0000   6.0000        11480901
-SITE/ECCENTRICITY
%ENDSNX
";

const BIASES: &str = "%=BIA 1.00 COD 2019:100:32885 IGS 2019:001:00000 2019:100:00000 A 00000341
+BIAS/DESCRIPTION
 BIAS_MODE                               ABSOLUTE
 TIME_SYSTEM                             G
-BIAS/DESCRIPTION
+BIAS/SOLUTION
 OSB  G063 G01           C1C       2019:032:00000 2019:033:00000 ns                 10.0000      0.0178
-BIAS/SOLUTION
%=ENDBIA
";

#[test]
fn observations_plain_and_compressed() {
    let plain = Observations::parse(&(observations() + PLAIN), &utc()).unwrap();
    let small = Observations::parse(&compressed(), &utc()).unwrap();
    assert_eq!((plain.epochs.len(), plain.satellites.len(), plain.rows(1)), (3, 6, 2..4));
    assert_eq!(plain.epochs[1].date, gps(1, 0, 1));
    let first: Vec<_> = plain.row(0).map(|o| (o.kind.name().to_string(), o.value, o.loss_of_lock, o.strength)).collect();
    assert_eq!(first, [("C1C".into(), 20000000.123, 1, 7), ("C2C".into(), 20000001.123, 8, 0)]);
    assert!(plain.values[3].is_nan() && plain.values[10].is_nan());
    let bits = |o: &Observations| o.values.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
    assert!(Observations::parse(&compressed().replacen("DATE\n", "DATE\n\n", 1), &utc()).is_err());
    assert_eq!((bits(&small), &small.flags, &small.starts), (bits(&plain), &plain.flags, &plain.starts));
}

#[test]
fn combinations_of_ranges() {
    let file = Observations::parse(&(observations() + PLAIN), &utc()).unwrap();
    let mut found = Vec::new();
    file.combine(Combination::GeometryFree, 0..6, &mut found);
    assert_eq!(found.iter().map(|c| (c.row, c.value)).collect::<Vec<_>>(), [(0, 1.0), (2, 1.0), (4, 20000003.123 - 20000002.133)]);
    found.clear();
    file.combine(Combination::IonosphereFree, 0..1, &mut found);
    assert!((found[0].value - (20000000.123 - 1.5457277)).abs() < 1e-6 && found[0].used == [0, 1, 255, 255]);
}

#[test]
fn clocks_between_lines() {
    let file = ClockFile::parse(&clocks(), &utc()).unwrap();
    let [bias, rate, _] = file.offset(file.find("G01").unwrap(), 2, gps(1, 0, 5)).unwrap();
    assert!((bias - 2e-4).abs() < 1e-18 && (rate - 2e-4 / 600.0).abs() < 1e-18);
}

#[test]
fn antenna_in_a_direction() {
    let file = AntennaFile::parse(&antennas()).unwrap();
    let satellite = SatId { system: b'G', prn: 1 };
    assert!(file.satellite(satellite, gps(1, 0, 0)).is_some() && file.satellite(satellite, gps(1, 0, 0).shifted(-1e8)).is_none());
    let pattern = &file.antennas[0].patterns[0];
    assert_eq!((pattern.signal.as_str(), pattern.center), ("G01", [0.394, 0.0, 1.6]));
    let angle = 7.5f64.to_radians();
    assert!((pattern.variation(Vector3::new(angle.sin(), 0.0, angle.cos())).unwrap() - 0.0025).abs() < 1e-15);
    assert_eq!(pattern.variation(Vector3::ZERO), None);
}

#[test]
fn stations_and_biases_over_time() {
    let file = Sinex::parse(STATIONS, &utc()).unwrap();
    let at = |days: f64| file.stations[0].eccentricity(gps(1, 1, 0).shifted(86400.0 * days)).map(|e| e.offset);
    assert_eq!((at(0.0), at(-30.0), at(-10.0)), (Some([4.0, 5.0, 6.0]), Some([1.0, 2.0, 3.0]), None));
    let biases = BiasFile::parse(BIASES, &utc()).unwrap();
    let bias = |day| biases.series[0].at(gps(day, 12, 0));
    assert!((bias(1).unwrap() - 2.99792458).abs() < 1e-12 && bias(2).is_none());
}

#[test]
fn a_field_that_is_too_long() {
    let mut writer = super::writer::Writer::new(100, 60, &[]);
    writer.left("abc", 10);
    writer.left("defghij", 14);
    assert_eq!(writer.finish().unwrap_err(), "\"defghij\" does not fit in 4 characters of line 1");
}

/// Cuts a file and replaces its characters. Every result is fine, but there must be one.
fn damage(text: &str, mut read: impl FnMut(&str)) {
    for i in 0..text.len() {
        read(&text[..i]);
        for new in ["", " ", "9", "-", "D", "&", "\n", "\t", "\u{e9}", "\u{1f600}"] { read(&format!("{}{new}{}", &text[..i], &text[i + 1..])); }
    }
}

#[test]
fn damaged_files_do_not_panic() {
    let utc = &utc();
    // what is read strictly has no problems, and is the same when reading like Orekit
    fn both<T>(read: impl Fn(&mut Reading) -> Result<T, String>, describe: impl Fn(&T) -> String) {
        let (mut strict, mut lenient) = (Reading::strict(), Reading::like_orekit());
        let (first, second) = (read(&mut strict).map(|f| describe(&f)), read(&mut lenient).map(|f| describe(&f)));
        if let Ok(first) = first { assert_eq!((Ok(first), lenient.problems()), (second, &[][..])); } else { assert!(second.is_err() || !lenient.problems().is_empty()); }
    }
    for text in [observations() + PLAIN, compressed()] {
        damage(&text, |t| both(|how| Observations::read(t, utc, None, how), |file| {
            file.combine(Combination::MelbourneWubbena, 0..usize::MAX, &mut Vec::new());
            file.describe().0
        }));
    }
    damage(&clocks(), |t| both(|how| ClockFile::read(t, utc, None, how), |file| { for i in 0..file.clocks.len() { file.offset(i, 2, gps(1, 0, 5)); } file.describe().0 }));
    damage(&antennas(), |t| both(|how| AntennaFile::read(t, how), |file| { if let Some(p) = file.pattern(0) { p.variation(Vector3::new(1.0, 2.0, 3.0)); } file.describe().0 }));
    damage(STATIONS, |t| both(|how| Sinex::read([t], utc, how), |file| file.describe().0));
    damage(BIASES, |t| both(|how| BiasFile::read([t], utc, how), |file| file.describe().0));
}

#[test]
fn epochs_at_the_same_time_are_together() {
    let file = Observations::parse(&(observations() + &PLAIN.replace("01 00 01", "01 00 00")), &utc()).unwrap();
    assert_eq!(file.together(), [0..4, 4..6]);
}

#[test]
fn a_first_observation_without_seconds() {
    let all = observations() + PLAIN;
    let other = all.replace("    0.0000000     GPS", "             X    GPS");
    assert!(other != all && Observations::parse(&other, &utc()).is_err());
}

#[test]
fn an_antenna_without_a_center() {
    let text = antennas();
    let without: String = text.lines().filter(|l| !l.contains("NORTH / EAST / UP")).map(|l| format!("{l}\n")).collect();
    let file = AntennaFile::read(&without, &mut Reading::like_orekit()).unwrap();
    assert_eq!(file.antennas[0].patterns[0].center, [0.0; 3]);
}

#[test]
fn stations_with_wrong_lines() {
    let read = |text: String| Sinex::parse(&text, &utc());
    assert!(read(STATIONS.replace("19:001:00000 19:010:86399", "19:001:00000 19:001:00000")).is_err());
    let close = read(STATIONS.replace(" 1148  A    1 L 19:032", " 1148X A    1 L 19:032")).unwrap();
    assert_eq!(close.stations[0].eccentricities.len(), 2);
    let estimate = |types: &[&str]| {
        let lines: String = types.iter().map(|t| format!("     1 {t}   1148  A    1 10:001:00000 {}  2 0.100000000000000E+01 .10000E-03\n", if t.starts_with('S') { "m  " } else { "m/y" })).collect();
        read(STATIONS.replace("%ENDSNX", &format!("+SOLUTION/ESTIMATE\n{lines}-SOLUTION/ESTIMATE\n%ENDSNX")))
    };
    let whole = estimate(&["STAX", "STAY", "STAZ", "VELX", "VELY", "VELZ"]).unwrap();
    assert_eq!(whole.stations[0].position().unwrap().1, [1.0; 3]);
    assert!(estimate(&["STAX", "STAY", "STAZ", "VELX"]).is_err() && estimate(&["STAX", "STAY"]).is_err());
}
