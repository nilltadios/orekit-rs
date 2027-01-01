//! Solar and geomagnetic activity of the coming years, as NASA's Marshall Space Flight Center predicts it month by month.
use super::{dtm2000, outside};
use super::weather::Activity;
use crate::errors::{Error, Orekit, Part};
use crate::gnss::Lines;
use crate::math::fast::asinh;
use crate::reading::Reading;
use crate::time::{beyond, too_few, Date, DateTime, Epoch, Scale, TimeOffset, Utc, JULIAN_DAY};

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

    /// Adds a file. Where files overlap, the later one counts. An error if a line does not belong among the others, or if there are no predictions at all.
    ///
    /// As in Orekit, the lines before the wrong one are kept: they fill gaps between the months of the good files.
    pub fn add(&mut self, text: &str, utc: &Utc) -> Result<(), Error> {
        let read = self.collect(text, true, utc, &mut Reading::strict());
        self.finish(utc);
        read
    }

    /// The same without the averages, which [`Self::finish`] then makes once for many files. The dates of a file that is not `whole` do not count, although its months do.
    pub(crate) fn collect(&mut self, text: &str, whole: bool, utc: &Utc, how: &mut Reading) -> Result<(), Error> {
        let read = self.read(text, utc, how);
        if read.is_ok() && whole { self.span = self.all(); }
        read
    }

    /// Orekit does not take less than two months.
    pub(crate) fn check(&self) -> Result<(), Error> { if self.span.is_some() && self.months.len() > 1 { Ok(()) } else { Err(too_few(self.months.len(), 2)) } }

    pub(crate) fn finish(&mut self, utc: &Utc) {
        let Some([first, last]) = self.all().map(|d| d.map(|d| Scale::Utc(utc).to_date_time(d).date.j2000_day())) else { return };
        self.first_day = first;
        self.means = (first..=last).map(|day| self.centred(midnight(utc, Date::from_j2000_day(day)))).collect();
    }

    fn read(&mut self, text: &str, utc: &Utc, how: &mut Reading) -> Result<(), Error> {
        let other = || Error::new(Orekit::NotAMarshallSolarActivityFutureEstimationFile, [Part::File]);
        let k = self.strength as usize;
        let mut file = None;
        for line in Lines(text) {
            let line = line.trim_matches(|c| c <= ' ');
            if line.is_empty() { continue; }
            let Some((year, month, values)) = read(line) else {
                if file.is_some() { return Err(how.wrong(other())); }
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
        if self.months.is_empty() { Err(other()) } else { Ok(()) }
    }

    /// First and last month, also those before the error of a bad file, from which Orekit takes averages.
    fn all(&self) -> Option<[Epoch; 2]> { self.months.first().zip(self.months.last()).map(|(a, b)| [a.start, b.start]) }

    /// First and last month.
    pub fn dates(&self) -> Option<[Epoch; 2]> { self.span }

    /// The months around a date; an error outside those of the files.
    fn around(&self, date: Epoch) -> Result<[&Month; 2], Error> {
        let [first, last] = self.dates().ok_or_else(|| too_few(0, 2))?;
        if self.months.len() < 2 { return Err(too_few(self.months.len(), 2)); }
        if date < first || date > last { return Err(outside(date, [first, last])); }
        let i = (self.months.partition_point(|m| m.start <= date) - 1).min(self.months.len() - 2);
        Ok([&self.months[i], &self.months[i + 1]])
    }

    fn interpolated(&self, date: Epoch, pick: impl Fn(&Month) -> f64) -> Result<f64, Error> {
        let [a, b] = self.around(date)?;
        let dt = b.start.since(a.start);
        Ok(pick(a) * (b.start.since(date) / dt) + pick(b) * (date.since(a.start) / dt))
    }

    /// F10.7 (solar flux units).
    pub fn flux(&self, date: Epoch) -> Result<f64, Error> { self.interpolated(date, |m| m.flux) }
    pub fn ap(&self, date: Epoch) -> Result<f64, Error> { self.interpolated(date, |m| m.ap) }

    /// When the prediction for the closest month was made.
    pub fn file_date(&self, date: Epoch) -> Result<Date, Error> {
        let [a, b] = self.around(date)?;
        Ok(if date.since(a.start) < b.start.since(date) { a.file } else { b.file })
    }

    /// F10.7 averaged over the 81 days around a date, interpolated between the midnights next to it.
    pub fn mean_flux(&self, utc: &Utc, date: Epoch) -> Result<f64, Error> {
        let today = Scale::Utc(utc).to_date_time(date).date;
        let [start, end] = [today, Date::from_j2000_day(today.j2000_day() + 1)].map(|d| midnight(utc, d));
        let known = |day: Epoch, i: i32| usize::try_from(today.j2000_day() - self.first_day + i).ok().and_then(|i| *self.means.get(i)?).ok_or_else(|| self.not_centred(day));
        let (a, b) = (known(start, 0)?, known(end, 1)?);
        Ok((date.since(start) / end.since(start)) * (b - a) + a)
    }

    /// Why there is no average around a midnight: Orekit looks for the months a second after the first of its days, and then after each month until the last day.
    #[cold]
    fn not_centred(&self, midnight: Epoch) -> Error {
        let Some([first, last]) = self.all().filter(|d| d[0] != d[1]) else { return too_few(self.months.len(), 2) };
        let start = midnight.shifted(-40.0 * JULIAN_DAY).shifted(1.0);
        beyond(if start < first || start > last { start } else { last.shifted(1.0) }, first, last)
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
    pub fn at(&self, utc: &Utc, date: Epoch) -> Result<Activity, Error> {
        Ok(Activity { flux: self.flux(date.shifted(-JULIAN_DAY))?, mean_flux: self.mean_flux(utc, date)?, ap: self.ap(date)? })
    }

    /// Activity as DTM2000 needs it: Orekit takes the interpolated flux also for its mean.
    pub fn for_dtm2000(&self, date: Epoch) -> Result<dtm2000::Indices, Error> {
        let (flux, kp) = (self.flux(date)?, 1.89 * asinh(0.154 * self.ap(date)?));
        Ok(dtm2000::Indices { flux, mean_flux: flux, kp3: kp, kp24: kp })
    }
}
