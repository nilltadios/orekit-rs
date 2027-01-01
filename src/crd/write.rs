//! Writes the records of laser ranging data with the bytes that Orekit gives for each of them.
use super::*;
use crate::ephemeris::push_fixed;
use crate::math::fast::to_degrees;
use std::fmt::Write;

/// Decimals and factors of the numbers in C0 to C7 records.
const NUMBERS: [&[(usize, f64)]; 8] = [
    &[(3, 1.0e9)],
    &[(2, 1.0e9), (2, 1.0), (2, 1.0), (1, 1.0), (2, 1.0)],
    &[(3, 1.0e9), (2, 1.0), (1, 1.0), (1, 1.0e-3), (1, 1.0), (2, 1.0e9), (1, 1.0), (1, 1.0), (1, 1.0), (1, 1.0e-3)],
    &[(1, 1.0e6)],
    &[(3, 1.0e9), (2, 1.0), (3, 1.0e9), (2, 1.0), (12, 1.0)],
    &[],
    &[],
    &[(5, 1.0), (2, 1.0e3), (4, 1.0), (2, 1.0)],
];
const PICO_PER_UNIT: f64 = 1.0e12;

impl Crd {
    /// The file again, with the records of each pass sorted by their kinds: Orekit has no such order, as it writes only single records.
    pub fn write(&self, utc: &Utc) -> Result<String, Error> {
        let mut text = String::new();
        for c in &self.comments { let _ = writeln!(text, "00 {c}"); }
        for pass in &self.passes {
            for line in pass.records(utc)? { let _ = writeln!(text, "{line}"); }
            text.push_str("H8\n");
        }
        text.push_str("H9\n");
        Ok(text)
    }
}

impl Pass {
    /// All records but H8.
    pub fn records(&self, utc: &Utc) -> Result<Vec<String>, Error> {
        let mut lines = self.header(utc)?;
        let mut configurations = self.configurations();
        // readers do not take C0 after C1
        configurations.sort_by_key(|c| c.kind);
        lines.extend(configurations.iter().map(|c| c.record()));
        lines.extend(self.ranges.iter().map(|r| r.record(utc)));
        lines.extend(self.supplements.iter().map(|s| s.record(utc)));
        lines.extend(self.weather.iter().map(|w| w.record(utc)));
        lines.extend(self.angles.iter().map(|a| a.record(utc)));
        lines.extend(self.calibrations.iter().map(|c| c.record("40", utc)));
        lines.extend(self.calibration_details.iter().map(|c| c.record("41", utc)));
        lines.extend(self.statistics.iter().map(Statistics::record));
        Ok(lines)
    }

    /// H1 to H5 records.
    pub fn header(&self, utc: &Utc) -> Result<Vec<String>, Error> {
        let (h, t, s) = (&self.station, &self.target, &self.session);
        let [year, month, day, hour] = h.production;
        let [id, number, occupancy, scale] = h.codes;
        let mut lines = vec![
            format!("H1 {} {:2} {year:04} {month:02} {day:02} {hour:02}", h.format, h.version),
            format!("H2 {} {id:4} {number:02} {occupancy:02} {scale:2} {}", h.name, h.network),
            format!("H3 {} {:>7} {:>4} {:>5} {} {} {:>2}", t.name, t.ilrs_id, t.sic, t.norad_id, t.time_scale, t.class, known(t.location)),
        ];
        let mut line = format!("H4 {:2}", s.data);
        for date in [s.start, s.end] {
            let date = date.ok_or_else(|| Error::unchecked("a pass without start or end"))?;
            let t = Scale::Utc(utc).to_date_time(date).rounded_up(utc.minute_duration(date), 0);
            let second = t.second.seconds + (t.second.attos >= 500_000_000_000_000_000) as i64;
            let _ = write!(line, " {:04} {:02} {:02} {:02} {:02} {second:02}", t.date.year, t.date.month, t.date.day, t.hour, t.minute);
        }
        let _ = write!(line, " {}", s.release);
        for c in s.corrected { let _ = write!(line, " {}", c as i32); }
        let _ = write!(line, " {} {}", s.range, s.quality);
        lines.push(line);
        if let Some(p) = &self.prediction { lines.push(format!("H5 {:2} {:02} {} {:>3} {:5}", p.kind, p.year, p.date, p.provider, p.sequence)); }
        Ok(lines)
    }
}

impl Configuration {
    /// The record. As in Orekit, a comma within a name becomes a point, and "na" becomes "NaN" in records of kind C5 and C6.
    pub fn record(&self) -> String {
        let mut line = format!("C{} 0", self.kind);
        let mut numbers = NUMBERS[self.kind as usize].iter();
        for (i, value) in self.values.iter().enumerate() {
            if i == (self.kind == 0) as usize { let _ = write!(line, " {}", self.id); }
            line.push(' ');
            match value {
                Value::Text(t) => line.push_str(t),
                Value::List(l) if self.kind == 0 => { line.push_str(&l.join(" ")); if l.is_empty() { line.pop(); } }
                Value::List(l) => line.push_str(&l.join(",")),
                Value::Whole(n) => { let _ = write!(line, "{n}"); }
                Value::Number(x) => if let Some(&(places, factor)) = numbers.next() { push_fixed(&mut line, x * factor, if self.kind == 0 { 10 } else { 0 }, places) },
            }
        }
        match self.kind { 5 | 6 => line, 0 => line.replace(',', "."), _ => line.replace("NaN", "na").replace(',', ".") }
    }
}

fn known(n: i32) -> String { if n == -1 { "na".into() } else { n.to_string() } }

impl Range {
    pub fn record(&self, utc: &Utc) -> String {
        let line = |kind| Line::new(kind).time(self.date, 12, utc).number(self.time_of_flight, 18, 12).text(&self.system, 4).whole(&[self.event]);
        match self.detail {
            Detail::Full { filter, channel, stop, amplitudes: [received, sent] } => line("10").whole(&[filter, channel, stop]).text(&known(received), 5).text(&known(sent), 5).end(),
            Detail::Normal { window, count, rms, skew, kurtosis, peak, rate, channel, signal_to_noise } => {
                let line = line("11").number(window, 6, 1).text(&count.to_string(), 6).number(rms * PICO_PER_UNIT, 9, 1).number(skew, 7, 3).number(kurtosis, 7, 3);
                line.number(peak * PICO_PER_UNIT, 9, 1).number(rate, 5, 2).whole(&[channel]).number(signal_to_noise, 5, 1).end()
            }
        }
    }
}

impl Supplement {
    pub fn record(&self, utc: &Utc) -> String {
        let [refraction, center, filter, bias, rate] = self.values;
        let line = Line::new("12").time(self.date, 12, utc).text(&self.system, 4).number(refraction * PICO_PER_UNIT, 6, 1).number(center, 6, 4);
        line.number(filter, 5, 2).number(bias, 8, 4).number(rate, 0, 6).end()
    }
}

impl Weather {
    pub fn record(&self, utc: &Utc) -> String {
        Line::new("20").time(self.date, 3, utc).number(self.pressure * 1.0e3, 7, 2).number(self.temperature, 6, 2).number(self.humidity, 4, 0).whole(&[self.origin]).end()
    }
}

impl Angles {
    pub fn record(&self, utc: &Utc) -> String {
        let line = Line::new("30").time(self.date, 3, utc).number(to_degrees(self.azimuth), 8, 4).number(to_degrees(self.elevation), 8, 4);
        let line = line.whole(&[self.direction, self.origin, self.refraction_corrected as i32]);
        line.number(to_degrees(self.rates[0]), 10, 7).number(to_degrees(self.rates[1]), 10, 7).end()
    }
}

impl Calibration {
    /// `kind` is 40 or 41.
    pub fn record(&self, kind: &str, utc: &Utc) -> String {
        let [distance, delay, shift, rms, skew, kurtosis, peak] = self.values;
        let line = Line::new(kind).time(self.date, 12, utc).whole(&[self.data]).text(&self.system, 4).text(&known(self.points[0]), 8).text(&known(self.points[1]), 8);
        let line = line.number(distance, 8, 4).number(delay * PICO_PER_UNIT, 10, 1).number(shift * PICO_PER_UNIT, 8, 1).number(rms * PICO_PER_UNIT, 6, 1);
        let line = line.number(skew, 7, 3).number(kurtosis, 7, 3).number(peak * PICO_PER_UNIT, 6, 1);
        line.whole(&self.kinds).whole(&[self.span]).number(self.rate, 5, 1).end()
    }
}

impl Statistics {
    pub fn record(&self) -> String {
        let [rms, skew, kurtosis, peak] = self.values;
        let line = Line::new("50").text(&self.system, 4).number(rms * PICO_PER_UNIT, 6, 1).number(skew, 7, 3).number(kurtosis, 7, 3);
        line.number(peak * PICO_PER_UNIT, 6, 1).whole(&[self.quality]).end()
    }
}

/// A record with blanks between its values.
struct Line(String);

impl Line {
    fn new(kind: &str) -> Self { Self(kind.into()) }

    fn text(mut self, text: &str, width: usize) -> Self { let _ = write!(self.0, " {text:>width$}"); self }

    fn whole(mut self, all: &[i32]) -> Self { for n in all { let _ = write!(self.0, " {n}"); } self }

    fn number(mut self, x: f64, width: usize, places: usize) -> Self { self.0.push(' '); push_fixed(&mut self.0, x, width, places); self }

    /// Seconds of the day in UTC. As in Orekit, a time in a leap second becomes the next midnight.
    fn time(self, date: Epoch, places: usize, utc: &Utc) -> Self {
        let seconds = Scale::Utc(utc).to_date_time(date).rounded_up(60, places as u32).seconds_in_day();
        self.number(seconds, places + 6, places)
    }

    fn end(self) -> String { self.0.replace("NaN", "na").replace(',', ".") }
}
