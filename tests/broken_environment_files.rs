//! Files of the Earth environment and station displacement models that are cut short or damaged give an error: never a panic, nor only a part
//! of the data without a word.
use orekit_rs::atmosphere::{SolarIndices, SpaceWeather};
use orekit_rs::displacement::Loading;
use orekit_rs::ellipsoid::Geodetic;
use orekit_rs::ionosphere::{Ionex, Klobuchar};
use orekit_rs::magnetic::MagneticModels;
use orekit_rs::time::{Epoch, Utc};
use orekit_rs::troposphere::{Gpt, Mapping, Seasonal, ViennaGrid};
use std::ops::Range;

/// Reads a good file, then the file without its last lines, with other text in place of each word, and cut or damaged
/// at each byte. `data` gives the words that matter in a line, or None if it can be left out.
fn check(name: &str, text: &str, data: impl Fn(&str) -> Option<Range<usize>>, read: impl Fn(&str) -> bool) {
    assert!(read(text), "{name}");
    let lines: Vec<&str> = text.lines().collect();
    let last = lines.iter().rposition(|l| data(l).is_some()).unwrap();
    for n in 0..=last { assert!(!read(&lines[..n].join("\n")), "{name}: only {n} lines"); }
    for (i, line) in lines.iter().enumerate() {
        let mut from = 0;
        for (k, word) in line.split_whitespace().enumerate() {
            let start = from + line[from..].find(word).unwrap();
            from = start + word.len();
            for other in ["x", "", "-", "1e999", "nan", "-99999999999", "0", "é", "1 2 3"] {
                let changed = format!("{}{other}{}", &line[..start], &line[from..]);
                let mut all = lines.clone();
                all[i] = &changed;
                let good = read(&all.join("\n"));
                let matters = data(line).is_some_and(|words| words.contains(&k));
                assert!(!good || !(matters && ["x", "-", "nan", "1e999", "é"].contains(&other)), "{name}: {changed}");
            }
        }
    }
    for i in 0..text.len() {
        read(&String::from_utf8_lossy(&text.as_bytes()[..i]));
        for b in [b' ', b'9', b'\n', 0xff] {
            let mut bytes = text.as_bytes().to_vec();
            bytes[i] = b;
            read(&String::from_utf8_lossy(&bytes));
        }
    }
}

/// Some words of a line that starts with a number.
fn numbers(words: Range<usize>) -> impl Fn(&str) -> Option<Range<usize>> {
    move |line| line.split_whitespace().next().is_some_and(|w| w.parse::<f64>().is_ok()).then(|| words.clone())
}

fn utc() -> Utc { Utc::parse_tai_utc_dat(" 1972 JAN  1 =JD 2441317.5  TAI-UTC=  10.0       S + (MJD - 41317.) X 0.0      S").unwrap() }

#[test]
fn magnetic_models() {
    let mut igrf = String::new();
    for year in [2000, 2005] {
        igrf += &format!("     IGRF  {year}.00 2  1  0 {year}.00 {}.00   -1.0  600.0           IGRF   0\n", year + 5);
        for (n, m) in [(1, 0), (1, 1), (2, 0), (2, 1), (2, 2)] { igrf += &format!(" {n}  {m}  -2298.00   5922.00      1.00      0.50      IGRF   1\n"); }
    }
    // a file that ends after its first model is a good file
    let first = igrf.lines().count() / 2;
    let whole = |t: &str| MagneticModels::parse(t).is_some_and(|m| m.at(2007.5).is_some());
    check("IGRF", &igrf, |l| Some(if l.contains("600.0") { 1..4 } else { 0..6 }), whole);
    assert!(MagneticModels::parse(&igrf.lines().take(first).collect::<Vec<_>>().join("\n")).is_some());
    let mut wmm = String::from("    2015.0            WMM-2015        12/15/2014\n");
    for n in 1..=12 { for m in 0..=n { wmm += &format!(" {n:2} {m:2}  -29438.5       0.0       10.7        0.0\n"); } }
    check("WMM", &wmm, |l| Some(if l.contains("WMM") { 0..1 } else { 0..6 }), |t| MagneticModels::parse(t).is_some());
    let end = "9".repeat(48);
    assert!(MagneticModels::parse(&format!("{wmm}{end}\n{end}\n")).is_some());
}

#[test]
fn troposphere_grids() {
    let mut vienna = String::from("! Version:            1.0\n! Range/resolution:   -45 45 90 270 45 180\n");
    for lat in [45, 0, -45] { for lon in [90, 270] { vienna += &format!(" {lat}  {lon}  0.00115927  0.00074158  2.3281  0.0196\n"); } }
    for kind in [Mapping::ViennaOne, Mapping::ViennaThree] {
        check("VMF", &vienna, numbers(2..6), |t| ViennaGrid::parse(t, kind).is_ok());
    }
    let mut gpt = String::from("% lat lon p:a0 A1 B1 A2 B2 T:a0 A1 B1 A2 B2 Q:a0 A1 B1 A2 B2 dT:a0 A1 B1 A2 B2 undu Hs h:a0 A1 B1 A2 B2 w:a0 A1 B1 A2 B2\n");
    for lat in [45, 0, -45] { for lon in [90, 270] { gpt += &format!("{lat} {lon} 101421 21 409 -217 -122 {} 19.36 -0.00 {}\n", "1.5 7.1 3.0 -0.8 1.7 ".repeat(3), "0.5 0 0 0 0 ".repeat(2)); } }
    // a grid that ends further north is a good file too
    let (utc, south) = (utc(), Geodetic { latitude: -0.7, longitude: 2.0, altitude: 0.0 });
    check("GPT2", &gpt, numbers(0..34), |t| Gpt::parse(t, Seasonal::Gpt2).is_ok_and(|g| !g.at(&utc, Epoch::J2000, &south).weather.pressure.is_nan()));
    assert!(Gpt::parse(&gpt, Seasonal::Gpt3).is_err());
}

#[test]
fn ionosphere_files() {
    let navigation = "    1.2821D-08 -9.6222D-09 -3.5982D-07 -6.0901D-07          ION ALPHA\n    1.0840D+05 -1.3197D+05 -2.6331D+05  4.0570D+05          ION BETA\n";
    check("Klobuchar", navigation, |_| Some(0..4), |t| Klobuchar::parse(t).is_ok());

    let date = |hour| format!("  2019     1    15{hour:6}     0     0");
    let mut ionex: Vec<(String, &str)> = vec![(date(0), "EPOCH OF FIRST MAP"), (date(1), "EPOCH OF LAST MAP"), ("     2".into(), "# OF MAPS IN FILE"), ("  COSZ".into(), "MAPPING FUNCTION"),
        ("  6371.0".into(), "BASE RADIUS"), ("   350.0 350.0   0.0".into(), "HGT1 / HGT2 / DHGT"), ("    45.0 -45.0 -45.0".into(), "LAT1 / LAT2 / DLAT"),
        ("  -180.0 180.0 180.0".into(), "LON1 / LON2 / DLON"), ("    -1".into(), "EXPONENT"), (String::new(), "END OF HEADER")];
    for hour in 0..2 {
        ionex.push(("     1".into(), "START OF TEC MAP"));
        ionex.push((date(hour), "EPOCH OF CURRENT MAP"));
        for _ in 0..3 { ionex.extend([("    45.0-180.0 180.0 180.0 350.0".into(), "LAT/LON1/LON2/DLON/H"), ("   92   93   94".into(), "")]); }
        ionex.push(("     1".into(), "END OF TEC MAP"));
    }
    let text: String = ionex.iter().map(|(v, label)| if label.is_empty() { format!("{v}\n") } else { format!("{v:60}{label}\n") }).collect();
    let utc = utc();
    check("IONEX", &text, |l| if l.starts_with("   92") { Some(0..3) } else { l.ends_with("END OF TEC MAP").then_some(0..0) }, |t| Ionex::default().add(t, &utc).is_ok());
}

#[test]
fn activity_files() {
    let utc = utc();
    let fluxes: String = (0..9).map(|i| format!("  1997{:4}   {}.0  72.4  78.0  74.0  79.2  65.4  73.8  61.9  70.7  1B11\n", i + 1, 2450450 + i)).collect();
    let storms: String = (0..9).map(|i| format!("DTC 1997{:4}{}\n", i + 1, "   31".repeat(24))).collect();
    // the last days have to be there: files that end earlier are good files too
    let end = utc_date(&utc, 9, 11);
    check("SOLFSMY", &fluxes, |_| Some(2..11), |t| SolarIndices::parse(t, &storms, &utc).is_ok_and(|s| s.at(end).is_some()));
    check("DTCFILE", &storms, |_| Some(1..27), |t| SolarIndices::parse(&fluxes, t, &utc).is_ok_and(|s| s.at(end).is_some()));

    let day = |d: u32| format!("1997 01 {d:02} 2231  1 23 23 23 23 23 23 23 23 184   9   9   9   9   9   9   9   9   9 0.5 2  11  70.2 0  70.3  70.6  68.9  68.9  68.6\n");
    let weather: String = (1..=9).map(day).collect();
    assert_eq!(weather.lines().next().unwrap().len(), 130);
    for bad in [weather.replacen("23 23", "xx 23", 1), weather.replacen(" 184", "  x ", 1), weather.replacen("  68.9  68.6", "        68.6", 1), String::new()] {
        assert!(SpaceWeather::parse(&bad, &utc).is_err());
    }
    let w = SpaceWeather::parse(&weather, &utc).unwrap();
    assert_eq!(w.for_dtm2000(utc_date(&utc, 8, 11), &utc).unwrap().kp3, 0.1 * 23.0);
}

fn utc_date(utc: &Utc, day: i32, hour: i32) -> Epoch {
    orekit_rs::time::Scale::Utc(utc).to_epoch(&orekit_rs::time::DateTime::new(1997, 1, day, hour, 0, 0.0).unwrap())
}

#[test]
fn ocean_loading() {
    let mut site = String::from("$$ A model\n$$ Onsala,       RADI TANG  lon/lat:   11.9264   57.3958    0.00\n");
    for i in 0..6 { site += &if i < 3 { "  .00352".repeat(11) } else { "   -64.7  -152.0  -96.2".to_string() + &"  105.4".repeat(8) }; site += "\n"; }
    let two = format!("  ONSALA\n{site}  AGAIN\n{site}");
    let numbers = |l: &str| if l.contains("lon/lat") { Some(4..7) } else { l.contains('.').then_some(0..11) };
    // a file that ends after its first site is a good file
    check("BLQ", &two, numbers, |t| Loading::parse(t).is_ok_and(|s| s.len() == 2));
    // columns may touch, but a missing one is not made up from the digits of the others
    assert!(Loading::parse(&site.replace("  -96.2", "-96.2")).is_ok());
    assert!(Loading::parse(&site.replacen("  .00352", "", 1)).is_err());
    assert!(Loading::parse(&site.replace("11.9264", "11.92o4")).is_err());
}
