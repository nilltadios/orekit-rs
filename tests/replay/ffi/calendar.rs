//! Calendars, texts of dates and what else is done with them.
use super::ccsds::Text;
use super::crd::Lines;
use super::{scale, Context};
use crate::gnss::{Calendar, GnssDate};
use crate::math::sexagesimal::Sexagesimal;
use crate::time::{duration_text, month_name, parse_month, zone_text, Date, DateTime, Epoch, FieldEpoch, Interpolation, Interval, Moving, TimeOffset, Unit};
use super::slice;

const UNITS: [Unit; 7] = [Unit::Nanoseconds, Unit::Microseconds, Unit::Milliseconds, Unit::Seconds, Unit::Minutes, Unit::Hours, Unit::Days];

/// Answers questions, one in each line: a name and its values between bars, numbers by their bits and dates as seconds and attoseconds. Each answer is a line as well, with nothing after its
/// name if there is none. To be read with `orekit_rs_ccsds_text_length` and `orekit_rs_ccsds_text_take`; the text is an error if a question is not understood.
/// # Safety
/// `text` must point to `len` bytes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_calendar(ctx: &Context, text: *const u8, len: usize) -> *mut Text {
    let text = String::from_utf8_lossy(unsafe { slice::from_raw_parts(text, len) });
    let mut out = Lines::default();
    let answered = text.lines().try_for_each(|line| {
        let mut words = line.split('|');
        let name = words.next()?;
        out.line(name);
        answer(ctx, name, &words.collect::<Vec<_>>(), &mut out)
    });
    Box::into_raw(Box::new(answered.map(|_| out.0).ok_or_else(|| "a question that is not understood".into())))
}

fn answer(ctx: &Context, name: &str, q: &[&str], out: &mut Lines) -> Option<()> {
    let whole = |i: usize| q.get(i)?.parse::<i32>().ok();
    let long = |i: usize| q.get(i)?.parse::<i64>().ok();
    let real = |i: usize| if *q.get(i)? == "NaN" { Some(f64::NAN) } else { u64::from_str_radix(q[i], 16).ok().map(f64::from_bits) };
    let offset = |i: usize| Some(TimeOffset { seconds: long(i)?, attos: long(i + 1)? });
    let reading = |i: usize| Some(DateTime { date: Date::from_j2000_day(whole(i)?), hour: whole(i + 1)?, minute: whole(i + 2)?, second: offset(i + 3)? });
    let clock = |i: usize| scale(ctx, whole(i)?, &|_| 0.0);
    match name {
        "day" => {
            let d = Date::from_j2000_day(whole(0)?);
            out.whole(&[d.year, d.month, d.day, d.j2000_day(), d.mjd(), d.day_of_week()]).text(d);
            for n in [d.day_of_year(), d.week()] { out.text(n.map_or_else(|| "none".into(), |n| n.to_string())); }
        }
        "order" => {
            let (a, b) = (offset(0)?, offset(2)?);
            let order = a.compare_to(b);
            out.whole(&[order as i32]).text(order.is_lt()).text(order.is_gt()).text(a == b);
            // `Ord` has to be the same seen from both sides, and so differs for an infinite time against the last or first second that there is
            if a.cmp(&b) != order && (a.is_finite() || b.seconds != a.seconds) { out.text("another order"); }
        }
        "product" => if let Some(t) = offset(0)?.times(long(2)?) { out.date(Epoch(t)); },
        "sum" => {
            let all: Option<Vec<_>> = (0..q.len() / 2).map(|i| offset(2 * i)).collect();
            out.date(Epoch(all?.into_iter().fold(TimeOffset::ZERO, |sum, t| sum + t)));
        }
        "products" => {
            let all: Option<Vec<_>> = (0..q.len() / 3).map(|i| Some((long(3 * i)?, offset(3 * i + 1)?))).collect();
            if let Some(t) = TimeOffset::sum_of(&all?) { out.date(Epoch(t)); }
        }
        "calendar" | "week" | "day of year" => {
            let (year, a) = (whole(0)?, whole(1)?);
            let date = match name { "calendar" => Date::new(year, a, whole(2)?), "week" => Date::from_week(year, a, whole(2)?), _ => Date::from_day_of_year(year, a) };
            if let Some(d) = date { out.text(d.j2000_day()); }
        }
        "month" => if let Some(m) = parse_month(q.first()?) { out.text(m).text(month_name(m)?); },
        "date" => {
            let (clock, date, zone, decimals) = (clock(0)?, Epoch(offset(1)?), whole(3)?, whole(4)? as u32);
            let (t, minute) = (date.reading(clock), clock.minute_duration(date));
            out.text(t.text()).text(t.rounded_text(minute, decimals)).text(t.rfc3339(0)).text(date.unix_milliseconds(clock)).number(&[date.julian_date(clock)]);
            if date.is_finite() {
                let ahead = date.reading_ahead(clock, zone);
                out.text(ahead.text() + &zone_text(zone)).text(ahead.rounded_text(minute, 3) + &zone_text(zone)).text(ahead.rfc3339(zone));
                if let Some((s, n)) = date.unix_nanoseconds(clock) { out.text(s).text(n); }
            }
        }
        "unix" => if let Some(date) = Epoch::from_unix(offset(1)?, clock(0)?) { out.date(date); },
        "julian date" => { out.date(Epoch::from_julian_date_by(whole(2)?, real(3)?, clock(0)?, clock(1)?)); }
        "year" => { let year = real(0)?; out.date(FieldEpoch::<f64>::from_julian_epoch(year).date).date(Epoch::from_besselian_epoch(year)); }
        "gnss date" => {
            let system = *[Calendar::Gps, Calendar::Galileo, Calendar::Beidou, Calendar::Navic].get(whole(0)? as usize)?;
            if let Some(d) = GnssDate::new(whole(1)?, real(2)?, system, Some(whole(3)?)) { out.text(d.week).number(&[d.seconds]).date(d.date); }
        }
        "decimal" => if let Some(t) = TimeOffset::parse_any(q.first()?) { out.date(Epoch(t)); },
        "apparent" => if let Some(d) = FieldEpoch::<f64>::from_apparent(&Epoch(offset(1)?).into(), real(3)?, clock(0)?) { out.date(d.date); },
        "clocks" => { let date = Epoch(offset(2)?); out.number(&[(clock(0)?.offset_from_tai(date) - clock(1)?.offset_from_tai(date)).to_f64()]); }
        "later" => { let t = reading(0)?.later_by(long(5)?, *UNITS.get(whole(6)? as usize)?); out.whole(&[t.date.j2000_day(), t.hour, t.minute]).date(Epoch(t.second)); }
        "shifted" => if let Some(t) = reading(0)?.later(TimeOffset::from_f64(real(5)?)) { out.whole(&[t.date.j2000_day(), t.hour, t.minute]).date(Epoch(t.second)); },
        "since" => {
            let (a, from, b, other, unit) = (reading(0)?, whole(5)?, reading(6)?, whole(11)?, *UNITS.get(whole(12)? as usize)?);
            out.number(&[a.since(from, &b, other)]).text(a.since_in(from, &b, other, unit));
        }
        "duration" => if let Some(t) = duration_text(real(0)?) { out.text(t); },
        "interval" => {
            let [a, b, c, d] = [0, 2, 4, 6].map(|i| offset(i).map(Epoch));
            let (one, other) = (Interval::new(a?, b?), Interval::new(c?, d?));
            out.date(one.start).date(one.end).number(&[one.duration()]).text(one.contains(c?)).text(one.covers(&other)).text(one.meets(&other)).text(Interval::ALWAYS.contains(a?));
        }
        "sexagesimal" => { let s = Sexagesimal::new(real(0)?); out.whole(&[s.sign, s.degrees, s.minutes]).number(&[s.seconds, s.angle()]); }
        "moving" => {
            let samples: Vec<_> = (4..q.len()).step_by(4).map(|i| Some(Moving { at: Epoch(offset(i)?).into(), value: real(i + 2)?, rate: real(i + 3)? })).collect::<Option<_>>()?;
            let rules = Interpolation { points: whole(0)? as usize, threshold: real(1)? };
            if let Some(m) = Moving::<f64>::interpolate(&samples, &Epoch(offset(2)?).into(), &rules) { out.number(&[m.value, m.rate]); }
        }
        _ => return None,
    }
    Some(())
}
