//! Solar and geomagnetic activity of the coming years, as NASA's Marshall Space Flight Center predicts it month by month.
use super::dtm2000;
use super::weather::Activity;
use crate::gnss::Lines;
use crate::math::fast::asinh;
use crate::time::{Date, DateTime, Epoch, Scale, TimeOffset, Utc, JULIAN_DAY};

const MONTHS: [&str; 12] = ["JAN", "FEB", "MAR", "APR", "MAY", "JUN", "JUL", "AUG", "SEP", "OCT", "NOV", "DEC"];

/// How strong the activity is assumed to be: exceeded with a probability of 5, 50 or 95 percent.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Strength { Strong, Average, Weak }

/// The predictions of one or more files.
pub struct Forecast {
    strength: Strength, months: Vec<Month>,
    /// The first and last month when the last good file had been read. What came before the error of a bad one is in between at most.
    span: Option<[Epoch; 2]>,
    /// F10.7 averaged over the 81 days around each midnight, from that of a day after J2000.0 on.
    means: Vec<Option<f64>>, first_day: i32,
}

#[derive(Clone, Copy, Debug)]
struct Month { start: Epoch, file: Date, flux: f64, ap: f64 }

fn midnight(utc: &Utc, date: Date) -> Epoch { Scale::Utc(utc).to_epoch(&DateTime { date, hour: 0, minute: 0, second: TimeOffset::ZERO }) }

/// Year and month of a line, and its numbers: flux for the three strengths, then magnetic index.
fn read(line: &str) -> Option<(i32, i32, [f64; 6])> {
    let digits = |s: &str| !s.is_empty() && s.bytes().all(|b| b.is_ascii_digit());
    let mut fields = line.split([' ', '\t']).filter(|f| !f.is_empty());
    let (year, part) = fields.next()?.split_once('.')?;
    if year.len() != 4 || !digits(year) || !digits(part) { return None; }
    let name = fields.next()?;
    let month = MONTHS.iter().position(|m| *m == name)? as i32 + 1;
    let mut values = [0.0; 6];
    for v in &mut values {
        let field = fields.next()?;
        let (a, b) = field.strip_prefix(['-', '+']).unwrap_or(field).split_once('.')?;
        if !digits(a) || !digits(b) { return None; }
        *v = field.parse().ok()?;
    }
    fields.next().is_none().then_some((year.parse().ok()?, month, values))
}

impl Forecast {
    pub fn new(strength: Strength) -> Self { Self { strength, months: Vec::new(), span: None, means: Vec::new(), first_day: 0 } }

    /// Adds a file. Where files overlap, the later one counts. The error is the number of a line that does not belong among the
    /// others, or 0 if there are no predictions at all.
    ///
    /// As in Orekit, the lines before the wrong one are kept: they fill gaps between the months of the good files.
    pub fn add(&mut self, text: &str, utc: &Utc) -> Result<(), usize> {
        let read = self.collect(text, true, utc);
        self.finish(utc);
        read
    }

    /// The same without the averages, which [`Self::finish`] then makes once for many files. The dates of a file that is not `whole` do not count, although its months do.
    pub(crate) fn collect(&mut self, text: &str, whole: bool, utc: &Utc) -> Result<(), usize> {
        let read = self.read(text, utc);
        if read.is_ok() && whole { self.span = self.all(); }
        read
    }

    pub(crate) fn has_one_month(&self) -> bool { self.months.len() == 1 }

    pub(crate) fn finish(&mut self, utc: &Utc) {
        let Some([first, last]) = self.all().map(|d| d.map(|d| Scale::Utc(utc).to_date_time(d).date.j2000_day())) else { return };
        self.first_day = first;
        self.means = (first..=last).map(|day| self.centred(midnight(utc, Date::from_j2000_day(day)))).collect();
    }

    fn read(&mut self, text: &str, utc: &Utc) -> Result<(), usize> {
        let k = self.strength as usize;
        let mut file = None;
        for (i, line) in Lines(text).enumerate() {
            let line = line.trim_matches(|c| c <= ' ');
            if line.is_empty() { continue; }
            let Some((year, month, values)) = read(line) else {
                if file.is_some() { return Err(i + 1); }
                continue;
            };
            // files start half a year before they are made
            let made = *file.get_or_insert(if month > 6 { Date { year: year + 1, month: month - 6, day: 1 } } else { Date { year, month: month + 6, day: 1 } });
            let new = Month { start: midnight(utc, Date { year, month, day: 1 }), file: made, flux: values[k], ap: values[3 + k] };
            match self.months.binary_search_by_key(&new.start, |m| m.start) {
                Ok(i) => { let old = &mut self.months[i]; if (old.file.year, old.file.month) < (made.year, made.month) { *old = new; } }
                Err(i) => self.months.insert(i, new),
            }
        }
        if self.months.is_empty() { Err(0) } else { Ok(()) }
    }

    /// First and last month, also those before the error of a bad file, from which Orekit takes averages.
    fn all(&self) -> Option<[Epoch; 2]> { self.months.first().zip(self.months.last()).map(|(a, b)| [a.start, b.start]) }

    /// First and last month.
    pub fn dates(&self) -> Option<[Epoch; 2]> { self.span }

    /// The months around a date; none outside those of the files.
    fn around(&self, date: Epoch) -> Option<[&Month; 2]> {
        let [first, last] = self.dates()?;
        if first == last || date < first || date > last { return None; }
        let i = (self.months.partition_point(|m| m.start <= date) - 1).min(self.months.len() - 2);
        Some([&self.months[i], &self.months[i + 1]])
    }

    fn interpolated(&self, date: Epoch, pick: impl Fn(&Month) -> f64) -> Option<f64> {
        let [a, b] = self.around(date)?;
        let dt = b.start.since(a.start);
        Some(pick(a) * (b.start.since(date) / dt) + pick(b) * (date.since(a.start) / dt))
    }

    /// F10.7 (solar flux units).
    pub fn flux(&self, date: Epoch) -> Option<f64> { self.interpolated(date, |m| m.flux) }
    pub fn ap(&self, date: Epoch) -> Option<f64> { self.interpolated(date, |m| m.ap) }

    /// When the prediction for the closest month was made.
    pub fn file_date(&self, date: Epoch) -> Option<Date> {
        let [a, b] = self.around(date)?;
        Some(if date.since(a.start) < b.start.since(date) { a.file } else { b.file })
    }

    /// F10.7 averaged over the 81 days around a date, interpolated between the midnights next to it.
    pub fn mean_flux(&self, utc: &Utc, date: Epoch) -> Option<f64> {
        let today = Scale::Utc(utc).to_date_time(date).date;
        let [start, end] = [today, Date::from_j2000_day(today.j2000_day() + 1)].map(|d| midnight(utc, d));
        let i = usize::try_from(today.j2000_day() - self.first_day).ok()?;
        let [Some(a), Some(b)] = *self.means.get(i..i + 2)? else { return None };
        Some((date.since(start) / end.since(start)) * (b - a) + a)
    }

    fn centred(&self, midnight: Epoch) -> Option<f64> {
        let day = |i: i32| midnight.shifted(i as f64 * JULIAN_DAY);
        let [start, end] = [day(-40), day(40)];
        let [first, last] = self.all()?;
        if start < first || end > last || first == last { return None; }
        let mut next = self.months.partition_point(|m| m.start <= start);
        let mut sum = 0.0;
        for i in -40..41 {
            let date = day(i);
            // a month that starts on the last day is not begun
            while self.months[next].start <= date && self.months[next].start < end { next += 1; }
            let (a, b) = (&self.months[next - 1], &self.months[next]);
            let x = |d: Epoch| d.since(start);
            sum += (x(date) - x(a.start)) * ((b.flux - a.flux) / (x(b.start) - x(a.start))) + a.flux;
        }
        Some(sum / 81.0)
    }

    /// Activity as NRLMSISE-00 needs it.
    pub fn at(&self, utc: &Utc, date: Epoch) -> Option<Activity> {
        Some(Activity { flux: self.flux(date.shifted(-JULIAN_DAY))?, mean_flux: self.mean_flux(utc, date)?, ap: self.ap(date)? })
    }

    /// Activity as DTM2000 needs it: Orekit takes the interpolated flux also for its mean.
    pub fn for_dtm2000(&self, date: Epoch) -> Option<dtm2000::Indices> {
        let (flux, kp) = (self.flux(date)?, 1.89 * asinh(0.154 * self.ap(date)?));
        Some(dtm2000::Indices { flux, mean_flux: flux, kp3: kp, kp24: kp })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn months_around_a_date() {
        let utc = Utc::parse_tai_utc_dat(" 1972 JAN  1 =JD 2441317.5  TAI-UTC=  10.0       S + (MJD - 41317.) X 0.0      S").unwrap();
        let day = |month| midnight(&utc, Date { year: 2020, month, day: 1 });
        let month = |month| Month { start: day(month), file: Date { year: 2020, month, day: 1 }, flux: 0.0, ap: 0.0 };
        let mut all = Forecast::new(Strength::Average);
        all.months.push(month(1));
        assert!(all.has_one_month());
        all.months.push(month(2));
        assert!(!all.has_one_month());
        all.months.push(month(3));
        all.span = all.all();
        // from its first moment on a month is the first of the two, except for the last one
        assert_eq!([day(1), day(2).shifted(-1.0), day(2), day(3)].map(|d| all.around(d).unwrap().map(|m| m.file.month)), [[1, 2], [1, 2], [2, 3], [2, 3]]);
    }

    #[test]
    fn a_line_of_a_forecast() {
        assert_eq!(read("2019.0417  FEB  1.5 -2.5 3.0 4.0 5.0 6.0"), Some((2019, 2, [1.5, -2.5, 3.0, 4.0, 5.0, 6.0])));
        assert_eq!(read("2019.0417  FEB  1.5 -2.5 3.0 4.0 5.0"), None);
    }
}
