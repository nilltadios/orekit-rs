//! The names by which Orekit finds files with data: for each kind of file a function that says whether a name is one of them, without the folder and the endings of compressed files.
//!
//! In Orekit these are regular expressions, `DEFAULT_SUPPORTED_NAMES` of the loaders. Oddities are kept: a colon is needed in names like `:finals.daily.xml`, and [`vienna`] fits
//! no name that is in use.
use crate::frames::{Conventions, EopFormat};

/// `tai-utc.dat` of the USNO.
pub fn tai_utc(name: &str) -> bool { name == "tai-utc.dat" }
/// `UTC-TAI.history` of the IERS.
pub fn utc_tai_history(name: &str) -> bool { name == "UTC-TAI.history" }
/// `LeapSecond.dat` of AGI.
pub fn agi_leap_seconds(name: &str) -> bool { name == "LeapSecond.dat" }

/// The kind of a file with Earth orientation for some conventions.
pub fn orientation(name: &str, conventions: Conventions, format: EopFormat) -> bool {
    let old = conventions == Conventions::Iers1996;
    match format {
        EopFormat::Finals => name.strip_prefix(if old { "finals." } else { "finals2000A." }).is_some_and(|rest| !rest.contains('.')),
        EopFormat::Xml => name.strip_suffix(".xml").is_some_and(|rest| {
            let after = rest.strip_prefix(if old { ":finals" } else { ":finals2000A" }).or_else(|| cut(rest, if old { "eopc04_##" } else { "eopc04_##_IAU2000" }));
            after.and_then(|a| a.strip_prefix('.')).is_some_and(one_line)
        }),
        EopFormat::C04 => [if old { "eopc04_##" } else { "eopc04_##_IAU2000" }, "eopc04"].iter().any(|p| cut(name, p).is_some_and(|rest| fits(rest, ".##"))),
        EopFormat::BulletinB => name.strip_prefix("bulletinb").is_some_and(|rest| [rest.strip_prefix(if old { "_IAU1980" } else { "_IAU2000" }), Some(rest)].iter().flatten().any(|rest| fits(rest, "-###.txt") || fits(rest, ".###"))),
        EopFormat::BulletinA => name.strip_prefix("bulletina-").and_then(|rest| rest.split_once('-')).is_some_and(|(volume, week)| !volume.is_empty() && volume.bytes().all(|b| b"ivxlcdm".contains(&b)) && fits(week, "###.txt")),
        EopFormat::Csv => ["eopc04", "bulletina", "bulletinb"].iter().any(|p| name.strip_prefix(p).and_then(|rest| rest.strip_suffix(".csv")).is_some_and(one_line)),
    }
}

/// Which realization of the ITRF the Earth orientation is for.
pub fn itrf_versions(name: &str) -> bool { fits(name, "itrf-versions?conf") }

/// Gravity fields of the ICGEM.
pub fn icgem(name: &str) -> bool {
    let middle = || name.strip_prefix('g').and_then(numbers).and_then(|rest| rest.strip_prefix("_eigen")).and_then(|rest| rest.strip_prefix(['-', '_'])).and_then(|rest| rest.strip_suffix("_coef"));
    ends(name, ".gfc") || middle().is_some_and(word)
}
/// Gravity fields in the SHM format, such as `eigen_cg03c_coef`.
pub fn shm(name: &str) -> bool { name.strip_prefix("eigen").and_then(|rest| rest.strip_prefix(['-', '_'])).and_then(|rest| rest.strip_suffix("_coef")).is_some_and(word) }
/// Gravity fields such as `egm96_to360.ascii`.
pub fn egm(name: &str) -> bool {
    let Some((year, rest)) = name.split_once("_to") else { return false };
    let year = year.get(..3).filter(|start| start.eq_ignore_ascii_case("egm")).map(|_| &year[3..]);
    year.is_some_and(|y| (2..=4).contains(&y.len()) && digits(y)) && rest.starts_with(|c: char| c.is_ascii_digit()) && one_line(rest)
}
/// Gravity fields such as `grim5_C1.dat`.
pub fn grgs(name: &str) -> bool { cut(name, "grim#_").is_some_and(one_line) }
/// Gravity fields of the GRACE teams, such as `sha.grgm1200b_sigma`.
pub fn sha(name: &str) -> bool { name.strip_prefix("sha.").is_some_and(one_line) }

/// Ocean tides as coefficients, such as `fes2004_Cnm-Snm.dat`.
pub fn tide_coefficients(name: &str) -> bool { name.strip_prefix("fes").and_then(numbers).is_some_and(|rest| fits(rest, "_Cnm-Snm?dat")) }
/// Ocean tides as heights of the water, such as `fes2004.dat`.
pub fn tide_heights(name: &str) -> bool { name.strip_prefix("fes").is_some_and(before_dat) }
/// The amplitudes that belong to these heights, such as `hf-fes2004.dat`.
pub fn tide_amplitudes(name: &str) -> bool { name.strip_prefix("hf-fes").is_some_and(before_dat) }

/// Ephemerides of the JPL such as `lnxp1990.440`.
pub fn jpl(name: &str) -> bool { ["lnx", "unx"].iter().find_map(|p| name.strip_prefix(p)).is_some_and(spans) }
/// Ephemerides of the JPL such as `linux_p1550p2650.440`.
pub fn jpl_2021(name: &str) -> bool { name.strip_prefix("linux_").is_some_and(spans) }
/// Ephemerides of the IMCCE.
pub fn inpop(name: &str) -> bool { name.strip_prefix("inpop").and_then(|rest| rest.strip_suffix(".dat")).is_some_and(one_line) }

/// The magnetic field `IGRF.COF`.
pub fn igrf(name: &str) -> bool { name == "IGRF.COF" }
/// The magnetic field `WMM.COF`.
pub fn wmm(name: &str) -> bool { name == "WMM.COF" }

/// Space weather of CSSI, such as `SpaceWeather-All-v1.2.txt`.
pub fn cssi(name: &str) -> bool {
    let after = ["SpaceWeather-", "SpaceW-", "SWeather-", "SW-"].iter().find_map(|p| name.strip_prefix(p));
    after.and_then(|rest| rest.strip_suffix(".txt")).is_some_and(one_line)
}
/// Solar indices for the atmosphere of 2008, such as `SOLFSMY.TXT`.
pub fn solfsmy(name: &str) -> bool { name.strip_prefix("SOLFSMY").and_then(|rest| rest.strip_suffix(".txt").or_else(|| rest.strip_suffix(".TXT"))).is_some_and(one_line) }
/// The changes of temperature that belong to them, `DTCFILE.TXT`.
pub fn dtc(name: &str) -> bool { fits(name, "DTCFILE?TXT") }
/// Forecasts of the solar activity of the Marshall Space Flight Center, such as `Jul2021F10.txt`.
pub fn marshall(name: &str) -> bool {
    let start = |s: &str| matches!(s.as_bytes(), [a, b, c, year @ ..] if a.is_ascii_alphabetic() && b.is_ascii_lowercase() && c.is_ascii_lowercase() && year.len() == 4 && year.iter().all(u8::is_ascii_digit));
    let rest = name.get(..7).filter(|s| start(s)).and(name.get(7..)).and_then(|r| r.strip_prefix(['f', 'F'])).and_then(|r| r.strip_prefix("10"));
    let end = |r: &str| matches!(r, ".txt" | ".TXT");
    rest.is_some_and(|r| end(r) || r.strip_prefix(['-', '_']).and_then(|r| r.strip_prefix("prd")).is_some_and(end))
}

/// GPS almanacs in the SEM format.
pub fn sem(name: &str) -> bool { ends(name, ".al3") }
/// GPS almanacs in the YUMA format.
pub fn yuma(name: &str) -> bool { ends(name, ".alm") }
/// Antennas, such as `igs14.atx` or `igs14_2000.atx`.
pub fn antex(name: &str) -> bool { fits(name, "~~~~~.atx") || fits(name, "~~~~~_####.atx") }
/// Ocean loading of stations in the BLQ format.
pub fn blq(name: &str) -> bool { name.strip_suffix(".blq").is_some_and(|n| !n.is_empty() && one_line(n)) }
/// RINEX observations of version 2, such as `jnu10110.17o`.
pub fn rinex_2(name: &str) -> bool { ["~~~~###@.##%", "~~~~###@##.##%"].iter().any(|p| fits(name, p)) }
/// RINEX observations from version 3 on.
pub fn rinex_3(name: &str) -> bool { fits(name, "~~~~~~~~~_~_###########_##~_##~_~~.rnx") }
/// Laser ranging, such as `lageos1_201802.frd`.
pub fn crd(name: &str) -> bool {
    let end: Vec<(usize, char)> = name.char_indices().rev().take(4).collect();
    let [(_, a), (_, b), (_, c), (at, any)] = end[..] else { return false };
    let body = &name[..at];
    let date = |n: usize| body.len() > n && body.is_char_boundary(body.len() - n) && {
        let (start, date) = body.split_at(body.len() - n);
        digits(date) && start.strip_suffix('_').is_some_and(|s| word(s) && s.len() <= 12)
    };
    [a, b, c].iter().all(|&c| is_word(c)) && !is_end(any) && (6..=8).any(date)
}
/// Coefficients of the Klobuchar model. As in Orekit this does not fit names like `CGIM0150.18N`, but only those like `CGIM0.N`.
pub fn klobuchar(name: &str) -> bool { name.strip_prefix("CGI").and_then(|rest| rest.trim_start_matches('M').strip_prefix('0')).is_some_and(|rest| rest.trim_start_matches('.') == "N") }
/// Coefficients of the Vienna models. What the pattern in Orekit fits has a star in it.
pub fn vienna(name: &str) -> bool {
    let rest = name.strip_prefix("VM").and_then(|rest| rest.trim_start_matches('F').strip_prefix('_')).and_then(|rest| rest.trim_start_matches('\\').strip_prefix('*'));
    rest.is_some_and(|rest| rest.trim_start_matches('.') == "H")
}

/// Whether `.` in a Java pattern fits all of it.
fn one_line(s: &str) -> bool { !s.contains(is_end) }
fn is_end(c: char) -> bool { matches!(c, '\n' | '\r' | '\u{85}' | '\u{2028}' | '\u{2029}') }
fn is_word(c: char) -> bool { c.is_ascii_alphanumeric() || c == '_' }
fn word(s: &str) -> bool { !s.is_empty() && s.chars().all(is_word) }
fn digits(s: &str) -> bool { s.bytes().all(|b| b.is_ascii_digit()) }
fn ends(name: &str, end: &str) -> bool { name.strip_suffix(end).is_some_and(one_line) }
/// What comes after one or more digits.
fn numbers(s: &str) -> Option<&str> { Some(s.trim_start_matches(|c: char| c.is_ascii_digit())).filter(|rest| rest.len() < s.len()) }
/// One or more digits, something and `dat`; that something may be a digit too.
fn before_dat(s: &str) -> bool { numbers(s).is_some_and(|rest| fits(rest, "?dat") || rest == "dat" && s.len() > 4) }

/// Years after `m` or `p`, once or more, and the number of the ephemeris: `p1550p2650.440`.
fn spans(s: &str) -> bool {
    let Some((years, number)) = s.split_once('.') else { return false };
    let year = |y: &str| digits(y) && matches!(y.len(), 4 | 5);
    years.strip_prefix(['m', 'p']).is_some_and(|years| years.split(['m', 'p']).all(year)) && fits(number, "4##")
}

/// Compares with a pattern: `#` is a digit, `~` a letter, a digit or `_`, `@` one of `a` to `x` and `0`, `%` a small or large o, and `?` anything.
fn fits(s: &str, pattern: &str) -> bool { cut(s, pattern).is_some_and(str::is_empty) }

/// What comes after the pattern.
fn cut<'s>(s: &'s str, pattern: &str) -> Option<&'s str> {
    let mut chars = s.chars();
    let fit = pattern.chars().all(|p| chars.next().is_some_and(|c| match p {
        '#' => c.is_ascii_digit(),
        '~' => is_word(c),
        '@' => matches!(c, '0' | 'a'..='x'),
        '%' => matches!(c, 'o' | 'O'),
        '?' => !is_end(c),
        _ => c == p,
    }));
    fit.then_some(chars.as_str())
}
