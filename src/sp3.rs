//! Precise GNSS orbits and clocks from SP3 files (versions a to d).
use crate::math::hermite::Hermite;
use crate::time::{Date, DateTime, Epoch, Scale, TimeOffset, Utc};
use std::ops::Range;

/// Values that stand for a missing clock.
const NO_CLOCK: f64 = 999999.999999;
/// Most samples used for one interpolation.
const MAX_SAMPLES: usize = 16;

pub struct Sp3 {
    /// Frame named in the file, such as IGS20.
    pub frame: String,
    pub satellites: Vec<Satellite>,
    /// Seconds between epochs.
    pub interval: f64,
    has_velocity: bool,
}

pub struct Satellite {
    pub id: String,
    samples: Vec<Sample>,
    /// Stretches without a gap longer than the interval.
    segments: Vec<Range<usize>>,
}

/// Position (m) and clock offset (s), then their rates.
struct Sample { date: Epoch, value: [f64; 4], rate: [f64; 4] }

/// Interpolated Earth-fixed position (m) and clock offset (s, NaN if unknown), then their first derivatives and the
/// acceleration.
#[repr(C)]
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Sp3State { pub position: [f64; 3], pub clock: f64, pub velocity: [f64; 3], pub clock_rate: f64, pub acceleration: [f64; 3] }

impl Sp3 {
    /// Reads a file. Truncated files are rejected; other header errors are checked less strictly than in
    /// Orekit, and accuracies and event flags are not kept.
    pub fn parse(text: &str, utc: &Utc) -> Result<Self, String> {
        let mut file = Self { frame: String::new(), satellites: Vec::new(), interval: 0.0, has_velocity: false };
        let mut clock = Clock { utc, name: None, first: None };
        let (mut date, mut expected, mut count) = (None, None, 0);
        let (mut epochs, mut announced) = (0, 0);
        // satellites come in the same order at every epoch, so look at the one after the last first
        let (mut next, mut pending) = (0, None);
        for (i, line) in text.lines().enumerate() {
            let read = (|| {
                match line.as_bytes() {
                    [b'#', b'#', ..] => file.interval = line[2..].split_whitespace().nth(2)?.parse().ok()?,
                    [b'#', ..] => {
                        file.has_velocity = line.get(2..3)? == "V";
                        clock.first = Some(calendar(line.get(3..)?)?);
                        announced = line[3..].split_whitespace().nth(6)?.parse().ok()?;
                        file.frame = line[3..].split_whitespace().nth(8)?.to_string();
                    }
                    [b'+', b' ', ..] => {
                        if count == 0 { count = line.get(3..6)?.trim().parse().ok()?; }
                        for id in (9..line.len().saturating_sub(2)).step_by(3).map(|k| &line[k..k + 3]).take(count - file.satellites.len()) {
                            if !id.trim().is_empty() { file.satellites.push(Satellite { id: id.trim().into(), samples: Vec::new(), segments: Vec::new() }); }
                        }
                    }
                    [b'%', b'c', ..] => if clock.name.is_none() {
                        clock.name = Some(line.get(9..12)?.trim().to_string());
                        expected = Some(clock.epoch(clock.first?)?);
                    },
                    [b'*', ..] => {
                        let d = clock.nearest(calendar(&line[1..])?, expected?, 0.01 * file.interval)?;
                        (date, expected, pending) = (Some(d), Some(d.shifted(file.interval)), None);
                        next = 0;
                        epochs += 1;
                    }
                    [b'P', ..] => {
                        pending = None;
                        let Some(k) = file.find(line.get(1..4)?, next) else { return Some(()) };
                        next = k + 1;
                        let value = row(line, 1000.0, 1.0e-6)?;
                        if value[..3].iter().map(|x| x * x).sum::<f64>() > 0.0 {
                            let sample = Sample { date: date?, value, rate: [0.0; 4] };
                            if file.has_velocity { pending = Some((k, sample)); } else { file.satellites[k].add(sample, file.interval); }
                        }
                    }
                    [b'V', ..] => if let Some((k, mut sample)) = pending.take() && file.satellites[k].id == line.get(1..4)?.trim() {
                        sample.rate = row(line, 0.1, 1.0e-10)?;
                        file.satellites[k].add(sample, file.interval);
                    },
                    _ => {}
                }
                Some(())
            })();
            if read.is_none() { return Err(format!("cannot read SP3 line {}: {line}", i + 1)); }
            if line.get(..3).is_some_and(|s| s.eq_ignore_ascii_case("eof")) { break; }
        }
        if epochs == 0 || epochs != announced { return Err(format!("{epochs} epochs in the SP3 file instead of {announced}")); }
        Ok(file)
    }

    fn find(&self, id: &str, guess: usize) -> Option<usize> {
        let id = id.trim();
        if self.satellites.get(guess).is_some_and(|s| s.id == id) { return Some(guess); }
        self.satellites.iter().position(|s| s.id == id)
    }

    /// Interpolates with the `samples` nearest points (Orekit uses 7 by default). None outside the data, in a gap, or
    /// where a stretch has too few points.
    pub fn state(&self, satellite: usize, date: Epoch, samples: usize) -> Option<Sp3State> {
        let s = self.satellites.get(satellite)?;
        if samples == 0 || samples > MAX_SAMPLES { return None; }
        let points = s.segments.iter().rev().map(|r| &s.samples[r.clone()]).find(|p| p[0].date <= date)?;
        let (last, n) = (points.last()?.date, points.len());
        if date > last || n < samples { return None; }
        // the points are nearly evenly spaced: guess, then step to the last one not after the date
        let part = date.since(points[0].date) / last.since(points[0].date);
        let mut i = ((part * (n - 1) as f64) as usize).min(n - 1);
        while points[i].date > date { i -= 1; }
        while i + 1 < n && points[i + 1].date <= date { i += 1; }
        let end = (i.saturating_sub((samples - 1) / 2) + samples).min(n);
        let points = &points[end - samples..end];
        #[cfg(target_arch = "x86_64")]
        if crate::math::lanes::has_avx2() {
            #[target_feature(enable = "avx2")]
            fn avx2(points: &[Sample], date: Epoch, rates: bool) -> Sp3State { interpolate(points, date, rates) }
            // SAFETY: AVX2 was detected
            return Some(unsafe { avx2(points, date, self.has_velocity) });
        }
        Some(interpolate(points, date, self.has_velocity))
    }
}

#[inline(always)]
fn interpolate(points: &[Sample], date: Epoch, rates: bool) -> Sp3State {
    let mut h = Hermite::<{ 2 * MAX_SAMPLES }, 4>::new();
    for p in points { h.add(p.date.since(date), &[p.value, p.rate][..1 + rates as usize]); }
    let [[x, y, z, clock], [vx, vy, vz, clock_rate], [ax, ay, az, _]] = h.at_zero::<3>();
    Sp3State { position: [x, y, z], clock, velocity: [vx, vy, vz], clock_rate, acceleration: [ax, ay, az] }
}

impl Satellite {
    /// First and last date.
    pub fn span(&self) -> Option<(Epoch, Epoch)> { Some((self.samples.first()?.date, self.samples.last()?.date)) }

    fn add(&mut self, sample: Sample, interval: f64) {
        let n = self.samples.len();
        match (self.samples.last(), self.segments.last_mut()) {
            (Some(last), Some(segment)) if sample.date.since(last.date) <= interval => segment.end = n + 1,
            _ => self.segments.push(n..n + 1),
        }
        self.samples.push(sample);
    }
}

/// Three coordinates and a clock value from fixed columns.
fn row(line: &str, unit: f64, clock_unit: f64) -> Option<[f64; 4]> {
    let number = |a: usize, b: usize| line.get(a..b)?.trim().parse::<f64>().ok();
    let clock = if line.trim_end().len() <= 46 { NO_CLOCK } else { number(46, 60)? };
    let clock = if (clock - NO_CLOCK).abs() < 1.0e-6 { f64::NAN } else { clock * clock_unit };
    Some([number(4, 18)? * unit, number(18, 32)? * unit, number(32, 46)? * unit, clock])
}

/// Year, month, day, hour, minute as written, and seconds.
type Calendar = ([i32; 5], f64);

fn calendar(text: &str) -> Option<Calendar> {
    let mut words = text.split_whitespace();
    let mut fields = [0; 5];
    for f in &mut fields { *f = words.next()?.parse().ok()?; }
    Some((fields, words.next()?.parse().ok()?))
}

/// The file's time system.
struct Clock<'a> { utc: &'a Utc, name: Option<String>, first: Option<Calendar> }

impl Clock<'_> {
    fn epoch(&self, ([year, month, day, hour, minute], second): Calendar) -> Option<Epoch> {
        let (scale, offset) = match self.name.as_deref()? {
            "GPS" | "GAL" | "QZS" | "IRN" | "LCL" | "ccc" | "CCC" => (Scale::Gps, 0),
            "BDT" => (Scale::Beidou, 0),
            "TAI" => (Scale::Tai, 0),
            "UTC" | "GMT" => (Scale::Utc(self.utc), 0),
            // Moscow time
            "GLO" => (Scale::Utc(self.utc), -10800),
            _ => return None,
        };
        if !(0..24).contains(&hour) || !(0..60).contains(&minute) || !(0.0..61.0).contains(&second) { return None; }
        let date = if day == 0 { Date::from_j2000_day(Date::new(year, month, 1)?.j2000_day() - 1) } else { Date::new(year, month, day)? };
        let epoch = scale.to_epoch(&DateTime { date, hour, minute, second: TimeOffset::from_f64(second) });
        Some(epoch.shifted_exact(TimeOffset::new(offset, 0)))
    }

    /// Some files write 60 seconds, 60 minutes or 24 hours: takes the reading that fits the expected date, else the
    /// one written.
    fn nearest(&self, written: Calendar, expected: Epoch, tolerance: f64) -> Option<Epoch> {
        let ([year, month, day, mut hour, mut minute], mut second) = written;
        let mut found = None;
        let mut try_date = |c: Calendar| if let Some(d) = self.epoch(c) && d.since(expected).abs() < tolerance { found = Some(d) };
        let mut date = [year, month, day];
        if second >= 60.0 { second -= 60.0; try_date(([year, month, day, hour, minute], second)); minute += 1; }
        if minute > 59 { minute = 0; try_date(([year, month, day, hour, minute], second)); hour += 1; }
        if hour > 23 {
            hour = 0;
            try_date(([year, month, day, hour, minute], second));
            let next = Date::from_j2000_day(Date::new(year, month, day.max(1))?.j2000_day() + (day > 0) as i32);
            date = [next.year, next.month, next.day];
        }
        try_date(([date[0], date[1], date[2], hour, minute], second));
        found.or_else(|| self.epoch(written))
    }
}
