use crate::math::fast::to_radians;
use crate::time::{Date, DateTime, Epoch, Scale, TimeOffset, Utc};
use std::f64::consts::PI;

/// Mean elements of a two-line element set, in SI units and radians.
#[derive(Clone, Debug, PartialEq)]
pub struct Tle {
    pub satellite: u32,
    pub epoch: Epoch,
    /// Epoch as a UTC calendar date, needed by the deep-space model.
    pub epoch_utc: DateTime,
    pub mean_motion: f64,
    pub mean_motion_dot: f64,
    pub mean_motion_ddot: f64,
    pub e: f64,
    pub i: f64,
    pub pa: f64,
    pub raan: f64,
    pub mean_anomaly: f64,
    pub bstar: f64,
    pub element_number: u32,
    pub revolution: i32,
}

/// Fixed-column reader; blanks inside a field stand for zeros.
struct Line<'a>(&'a str, u32);

impl Line<'_> {
    fn raw(&self, start: usize, len: usize) -> String { self.0[start..start + len].trim().replace(' ', "0") }
    fn err(&self, start: usize) -> String { format!("TLE line {}: bad field at column {}", self.1, start + 1) }
    fn int(&self, start: usize, len: usize) -> Result<u32, String> {
        let s = self.raw(start, len);
        if s.is_empty() { Ok(0) } else { s.parse().map_err(|_| self.err(start)) }
    }
    fn float(&self, start: usize, len: usize) -> Result<f64, String> {
        let s = self.raw(start, len);
        if s.is_empty() { Ok(0.0) } else { s.parse().map_err(|_| self.err(start)) }
    }
    /// Sign, five digits with an implied leading point, then a signed exponent.
    fn implied(&self, start: usize) -> Result<f64, String> {
        let s = self.0;
        let text = format!("{}.{}e{}", &s[start..start + 1], &s[start + 1..start + 6], &s[start + 6..start + 8]);
        text.replace(' ', "0").parse().map_err(|_| self.err(start))
    }
    fn year(&self, start: usize) -> Result<i32, String> {
        let y = 2000 + self.int(start, 2)? as i32;
        Ok(if y > 2056 { y - 100 } else { y })
    }
    /// Satellite number, with the "alpha-5" extension for numbers above 99999.
    fn satellite(&self) -> Result<u32, String> {
        let c = self.0.as_bytes()[2];
        match b"ABCDEFGHJKLMNPQRSTUVWXYZ".iter().position(|&l| l == c) {
            Some(k) => Ok((k as u32 + 10) * 10000 + self.0[3..7].parse::<u32>().map_err(|_| self.err(2))?),
            None => self.int(2, 5),
        }
    }
    fn check(&self) -> Result<(), String> {
        let s = self.0;
        if !s.is_ascii() || s.len() != 69 || s.as_bytes()[0] != b'0' + self.1 as u8 {
            return Err(format!("TLE line {}: wrong length or line number", self.1));
        }
        let sum = checksum(s);
        if s.as_bytes()[68] != b'0' + sum as u8 { return Err(format!("TLE line {}: checksum should be {sum}", self.1)); }
        Ok(())
    }
}

/// Of the first 68 characters.
pub(super) fn checksum(line: &str) -> u32 { line.bytes().take(68).map(|c| match c { b'0'..=b'9' => (c - b'0') as u32, b'-' => 1, _ => 0 }).sum::<u32>() % 10 }

/// Which characters may stand where in both lines: `9` for a digit, `#` for the first digit of a satellite's number or a letter without I and O, `A` for a letter, all but this also blank as `a` is, then `+` for a sign
/// or a blank, `-` for a sign and `0` for a sign, a blank or a zero.
const FORMS: [&[&str]; 2] = [&["1 #9999A 99999aaa 99999.99999999 0.99999999 +99999-9 +99999-9 9 99999", "1 #9999A 99999aaa 99999.99999999  +.9999999 +99999-9 +99999-9 9 99999"],
    &["2 #9999 999.9999 999.9999 9999999 999.9999 999.9999 99.99999999999999"]];

fn fits(form: &str, line: &str) -> bool {
    form.len() == line.len() && form.bytes().zip(line.bytes()).all(|(f, c)| match f {
        b'9' => c == b' ' || c.is_ascii_digit(),
        b'#' => c == b' ' || c.is_ascii_digit() || c.is_ascii_uppercase() && c != b'I' && c != b'O',
        b'A' => c.is_ascii_uppercase(),
        b'a' => c == b' ' || c.is_ascii_uppercase(),
        b'+' => matches!(c, b' ' | b'+' | b'-'),
        b'-' => matches!(c, b'+' | b'-'),
        b'0' => matches!(c, b' ' | b'0' | b'+' | b'-'),
        _ => c == f,
    })
}

impl Tle {
    /// Whether both lines have the form of two-line elements (`TLE.isFormatOK`). An error if they have, but a sum of digits at the end is wrong.
    pub fn is_format_ok(line1: &str, line2: &str) -> Result<bool, String> {
        let lines = [line1, line2];
        if !lines.iter().zip(FORMS).all(|(line, forms)| forms.iter().any(|form| fits(form, line))) { return Ok(false); }
        for (line, i) in lines.into_iter().zip(1..) { Line(line, i).check()?; }
        Ok(true)
    }

    /// The revolutions per day in the second line.
    pub(super) fn turns(line2: &str) -> Result<f64, String> { Line(line2, 2).float(52, 11) }

    pub fn parse(line1: &str, line2: &str, utc: &Utc) -> Result<Self, String> {
        let (l1, l2) = (Line(line1, 1), Line(line2, 2));
        l1.check()?;
        l2.check()?;
        let satellite = l1.satellite()?;
        if satellite != l2.satellite()? { return Err("TLE lines refer to different satellites".into()); }
        let new_year = Date { year: l1.year(18)? - 1, month: 12, day: 31 };
        let date = Date::from_j2000_day(new_year.j2000_day() + l1.int(20, 3)? as i32);
        // 1e-8 day is exactly 864 microseconds
        let micros = l1.int(24, 8)? as i64 * 864;
        let s = micros / 1_000_000;
        let epoch_utc = DateTime { date, hour: (s / 3600) as i32, minute: (s % 3600 / 60) as i32,
            second: TimeOffset { seconds: s % 60, attos: micros % 1_000_000 * 1_000_000_000_000 } };
        Ok(Self {
            satellite,
            epoch: Scale::Utc(utc).to_epoch(&epoch_utc),
            epoch_utc,
            mean_motion: Self::turns(line2)? * PI / 43200.0,
            mean_motion_dot: l1.float(33, 10)? * PI / 1.86624e9,
            mean_motion_ddot: l1.implied(44)? * PI / 5.3747712e13,
            e: format!(".{}", line2[26..33].replace(' ', "0")).parse().map_err(|_| l2.err(26))?,
            i: to_radians(l2.float(8, 8)?),
            pa: to_radians(l2.float(34, 8)?),
            raan: to_radians(l2.float(17, 8)?),
            mean_anomaly: to_radians(l2.float(43, 8)?),
            bstar: l1.implied(53)?,
            element_number: l1.int(64, 4)?,
            revolution: l2.int(63, 5)? as i32,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn empty_fields_and_lines_of_another_number() {
        let line = "1 25544U 98067A   08264.51782528 -.00002182  00000-0 -11606-4 0  2927";
        assert_eq!((Line(line, 1).check(), Line(line, 2).check().is_err(), Line(&line[1..], 1).check().is_err()), (Ok(()), true, true));
        assert_eq!((Line("     ", 1).float(0, 5), Line("  1 5", 1).float(0, 5), Line("  x", 1).float(0, 3).unwrap_err()), (Ok(0.0), Ok(105.0), "TLE line 1: bad field at column 1".into()));
    }
}
