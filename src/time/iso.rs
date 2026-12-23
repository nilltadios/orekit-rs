//! ISO 8601 dates and times, in the forms Orekit accepts.
use super::{Date, DateTime, TimeOffset};

/// Years beyond this do not fit the day count.
const MAX_YEAR: i32 = 5_800_000;

impl DateTime {
    /// Reads a date alone or with a time after `T`: calendar dates, days of the year or weeks, with or without
    /// separators. The second value is the written offset from UTC in minutes.
    pub fn parse(text: &str) -> Option<(Self, i32)> {
        let (date, time) = match text.find('T') { Some(i) if i > 0 => (&text[..i], Some(&text[i + 1..])), _ => (text, None) };
        let date = parse_date(date)?;
        let Some(time) = time else { return Some((Self { date, hour: 0, minute: 0, second: TimeOffset::ZERO }, 0)) };
        let (hour, minute, second, from_utc) = parse_time(time.as_bytes())?;
        (hour < 24 && minute < 60 && second.seconds < 62).then_some((Self { date, hour, minute, second }, from_utc))
    }
}

/// A number made only of digits, `n` of them.
fn digits(text: &[u8], n: usize) -> Option<i32> {
    if text.len() != n { return None; }
    text.iter().try_fold(0, |v: i32, c| if c.is_ascii_digit() { v.checked_mul(10)?.checked_add((c - b'0') as i32) } else { None })
}

fn parse_date(text: &str) -> Option<Date> {
    let (sign, body) = text.strip_prefix('-').map_or((1, text), |b| (-1, b));
    let b = body.as_bytes();
    let year = |t: &[u8]| digits(t, t.len()).filter(|&y| !t.is_empty() && y <= MAX_YEAR).map(|y| sign * y);
    let Some(dash) = b.iter().position(|&c| c == b'-') else {
        let (y, rest) = b.split_at_checked(4)?;
        return match rest {
            [b'W', w @ .., d] => week_date(year(y)?, digits(w, 2)?, digits(&[*d], 1)?),
            _ if rest.len() == 4 => Date::new(year(y)?, digits(&rest[..2], 2)?, digits(&rest[2..], 2)?),
            _ => day_of_year(year(y)?, digits(rest, 3)?),
        };
    };
    let year = year(&b[..dash])?;
    match &b[dash + 1..] {
        [b'W', w @ .., b'-', d] => week_date(year, digits(w, 2)?, digits(&[*d], 1)?),
        [m1, m2, b'-', d @ ..] => Date::new(year, digits(&[*m1, *m2], 2)?, digits(d, 2)?),
        day => day_of_year(year, digits(day, 3)?),
    }
}

fn day_of_year(year: i32, day: i32) -> Option<Date> {
    let date = Date::from_j2000_day(Date { year: year - 1, month: 12, day: 31 }.j2000_day() + day);
    (day > 0 && date.year == year).then_some(date)
}

/// Monday of the first week of a year, which is the week with its first Thursday.
fn first_monday(year: i32) -> i32 {
    let first = Date { year, month: 1, day: 1 }.j2000_day();
    let offset = 4 - (first + 2) % 7;
    first + offset - if offset > 3 { 7 } else { 0 }
}

fn week_date(year: i32, week: i32, day: i32) -> Option<Date> {
    let date = Date::from_j2000_day(first_monday(year) + 7 * week + day - 8);
    let n = date.j2000_day();
    let mut days = n - first_monday(date.year);
    if days < 0 {
        days = n - first_monday(date.year - 1);
    } else if days > 363 {
        let length = first_monday(date.year + 1) - first_monday(date.year);
        if days >= length { days -= length; }
    }
    let day_of_week = match (n + 6) % 7 { d if d < 1 => d + 7, d => d };
    (week == 1 + days / 7 && day == day_of_week).then_some(date)
}

/// Hour, minute, second and offset from UTC in minutes.
fn parse_time(text: &[u8]) -> Option<(i32, i32, TimeOffset, i32)> {
    let skip_colon = |t: &mut &[u8]| if let [b':', rest @ ..] = *t { *t = rest; };
    let two = |t: &mut &[u8]| { let (n, rest) = t.split_at_checked(2)?; *t = rest; digits(n, 2) };
    let mut t = text;
    let hour = two(&mut t)?;
    skip_colon(&mut t);
    let minute = two(&mut t)?;
    skip_colon(&mut t);
    let mut second = TimeOffset::ZERO;
    if t.first().is_some_and(u8::is_ascii_digit) {
        second.seconds = two(&mut t)? as i64;
        if let [b'.' | b',', rest @ ..] = t {
            let n = rest.iter().take_while(|c| c.is_ascii_digit()).count();
            if n == 0 { return None; }
            // digits beyond the attoseconds are dropped
            let used = &rest[..n.min(18)];
            second.attos = used.iter().fold(0, |v, c| 10 * v + (c - b'0') as i64) * 10_i64.pow(18 - used.len() as u32);
            t = &rest[n..];
        }
    }
    let from_utc = match t {
        [] | [b'Z'] => 0,
        [sign @ (b'+' | b'-'), rest @ ..] => {
            let mut t = rest;
            let hours = two(&mut t)?;
            let minutes = if t.is_empty() { 0 } else { skip_colon(&mut t); digits(t, 2)? };
            (60 * hours + minutes) * if *sign == b'-' { -1 } else { 1 }
        }
        _ => return None,
    };
    Some((hour, minute, second, from_utc))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn forms_of_a_date() {
        let want = Date { year: 2003, month: 1, day: 1 };
        for text in ["2003-01-01", "20030101", "2003-001", "2003001", "2003-W01-3", "2003W013"] {
            assert_eq!(DateTime::parse(text).map(|t| t.0.date), Some(want), "{text}");
        }
        for text in ["", "T", "2003-02-29", "2003-1-01", "2003-366", "2003-000", "2003-W53-1", "2003-W01-8", "W", "-", "é", "2003é01", "99999999999-01-01"] {
            assert_eq!(DateTime::parse(text), None, "{text}");
        }
    }

    #[test]
    fn forms_of_a_time() {
        let time = |t: &str| DateTime::parse(&format!("2003-01-01T{t}")).map(|(d, z)| (d.hour, d.minute, d.second.seconds, d.second.attos, z));
        assert_eq!(time("12:30:05.25"), Some((12, 30, 5, 250_000_000_000_000_000, 0)));
        assert_eq!(time("123005,25Z"), time("12:30:05.25"));
        assert_eq!(time("12:30-01:30"), Some((12, 30, 0, 0, -90)));
        assert_eq!(time("1230+02"), Some((12, 30, 0, 0, 120)));
        for t in ["", "12", "24:00", "12:60", "12:30:62", "12:30:5", "12:30:05.", "12:30:05+1", "12:30 ", "é"] { assert_eq!(time(t), None, "{t}"); }
    }
}
