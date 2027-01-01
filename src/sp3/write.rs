//! Writes SP3 files with the bytes of Orekit's `SP3Writer`.
use super::*;
use crate::ephemeris::push_fixed;
use crate::math::fast;
use std::fmt::Write;

const PARAMETERS: &str = "%i    0    0    0    0      0      0      0      0         0\n";
const NO_SYSTEM: &str = "%c cc cc ccc ccc cccc cccc cccc cccc ccccc ccccc ccccc ccccc\n";
const NO_ACCURACY: &str = "%f  0.0000000  0.000000000  0.00000000000  0.000000000000000\n";

impl Sp3 {
    /// The file again, but for its correlations and additional parameters. Orekit writes "NaN" for a clock that is not known. As
    /// it finds accuracies again with logarithms, some become one step worse. A time in a leap second of UTC becomes that of the next minute.
    pub fn write(&self, utc: &Utc) -> Result<String, String> {
        self.check()?;
        let clock = Clock { utc, name: Some(self.header.time_system.clone()), first: None };
        let rows = self.satellites.iter().map(|s| s.samples.len()).max().unwrap_or(0) * self.satellites.len();
        let mut out = String::with_capacity(4000 + 160 * rows);
        self.write_header(&mut out, &clock)?;
        let mut next = vec![0; self.satellites.len()];
        while let Some(date) = self.satellites.iter().zip(&next).filter_map(|(s, &i)| Some(s.samples.get(i)?.date)).min() {
            out.push_str("*  ");
            push_calendar(&mut out, clock.calendar(date)?);
            out.push('\n');
            for (satellite, next) in self.satellites.iter().zip(&mut next) {
                let i = Some(*next).filter(|&i| satellite.samples.get(i).is_some_and(|s| s.date.since(date).abs() <= 0.001 * self.interval));
                *next += i.is_some() as usize;
                self.write_row(&mut out, 'P', satellite, i)?;
                if self.has_velocity { self.write_row(&mut out, 'V', satellite, i)?; }
            }
        }
        out.push_str("EOF\n");
        Ok(out)
    }

    /// What Orekit asks of a file before it writes it.
    fn check(&self) -> Result<(), String> {
        let h = &self.header;
        let mut dates = Vec::new();
        let mut accurate = false;
        for s in &self.satellites {
            let mut last = h.first;
            for sample in &s.samples {
                let steps = sample.date.since(last) / self.interval;
                if (steps - fast::rint(steps)).abs() > 0.001 { return Err(format!("dates of satellite {} do not fit the interval", s.id)); }
                last = sample.date;
                dates.push(last);
            }
            accurate |= s.quality.iter().any(|q| q.accuracies.iter().any(|a| *a != UNKNOWN));
        }
        dates.sort();
        dates.dedup();
        if dates.len() != h.epochs { return Err(format!("{} dates with data instead of {}", dates.len(), h.epochs)); }
        let ([position, clock], new) = (h.bases, h.version == 'd');
        if h.version == 'a' && (position != 0.0 || clock != 0.0) || h.version != 'a' && accurate && (position <= 0.0 || clock <= 0.0) { return Err("wrong bases of accuracies".into()); }
        if self.satellites.len() > if new { 999 } else { 85 } { return Err("too many satellites for this version".into()); }
        if h.comments.iter().any(|c| c.encode_utf16().count() > if new { 77 } else { 57 }) || !new && h.comments.len() != 4 { return Err("wrong comments".into()); }
        Ok(())
    }

    fn write_header(&self, out: &mut String, clock: &Clock) -> Result<(), String> {
        let h = &self.header;
        let _ = write!(out, "#{}{}", h.version, if self.has_velocity { 'V' } else { 'P' });
        push_calendar(out, clock.calendar(h.first)?);
        let used = if h.data_used.len() > 5 { "mixed" } else { &h.data_used };
        let _ = write!(out, " {:7} {used:>5} {:>5} {:>3} {:>4}\n## {:4} ", h.epochs, self.frame, h.orbit_type, h.agency, h.week);
        push_fixed(out, h.seconds_of_week, 15, 8);
        out.push(' ');
        push_fixed(out, self.interval, 14, 8);
        let _ = write!(out, " {:5} ", h.mjd);
        push_fixed(out, h.day_fraction, 15, 13);
        let _ = write!(out, "\n+  {:3}   ", self.satellites.len());
        push_columns(out, "+        ", self.satellites.iter().map(|s| s.id.as_str()));
        let accuracies: Vec<_> = (0..self.satellites.len()).map(|i| index(step(2.0, h.accuracies.get(i).copied().unwrap_or(UNKNOWN), 1.0e-3), 2.0, 1.0e-3).to_string()).collect();
        out.push_str("++       ");
        push_columns(out, "++       ", accuracies.iter().map(String::as_str));
        if h.version == 'a' { out.push_str(NO_SYSTEM); } else { let _ = writeln!(out, "%c {}  cc {:>3} ccc cccc cccc cccc cccc ccccc ccccc ccccc ccccc", h.kind, h.time_system); }
        out.push_str(NO_SYSTEM);
        out.push_str("%f ");
        push_fixed(out, h.bases[0], 10, 7);
        out.push(' ');
        push_fixed(out, h.bases[1], 12, 9);
        out.push_str(&NO_ACCURACY[26..]);
        for line in [NO_ACCURACY, PARAMETERS, PARAMETERS] { out.push_str(line); }
        for i in 0..h.comments.len().max(4) { let _ = writeln!(out, "/* {}", h.comments.get(i).map_or("", |c| c)); }
        Ok(())
    }

    /// The position or the velocity of a satellite, if it has any. An accuracy that does not fit its column is an error.
    fn write_row(&self, out: &mut String, kind: char, satellite: &Satellite, i: Option<usize>) -> Result<(), String> {
        let first = (kind == 'V') as usize;
        let (unit, clock_unit) = [(1000.0, 1.0e-6), (0.1, CLOCK_RATE)][first];
        let (units, clock_accuracy) = (UNITS[first], [1.0e-12, 1.0e-4 * 1.0e-12][first]);
        let empty = [0.0, 0.0, 0.0, NO_CLOCK * clock_unit];
        let values = i.map_or(empty, |i| if first == 0 { satellite.samples[i].value } else { satellite.samples[i].rate });
        let quality = i.map_or(Quality::default(), |i| satellite.quality[i]);
        let _ = write!(out, "{kind}{:>3}", satellite.id);
        for v in &values[..3] { push_fixed(out, v / unit, 14, 6); }
        push_clock(out, values[3] / clock_unit);
        let accuracies = &quality.accuracies[4 * first..4 * first + 4];
        let bases = self.header.bases_of(quality);
        let place = i.map_or([0.0; 3], |i| self.header.accuracies_of(satellite, i)[first]);
        let known = accuracies[..3].iter().all(|a| *a != UNKNOWN);
        let fit = |n: i32, width: usize| Some(format!(" {n:width$}")).filter(|t| t.len() == width + 1).ok_or_else(|| format!("the accuracy {n} is too wide"));
        for a in place { if known { out.push_str(&fit(index(a, self.header.bases[0], units), 2)?); } else { out.push_str("   "); } }
        let base = self.header.bases[1];
        if accuracies[3] == UNKNOWN { out.push_str("    "); } else { out.push_str(&fit(index(step(bases[1], accuracies[3], clock_accuracy), base, clock_accuracy), 3)?); }
        if first == 0 {
            let flag = |bit: u8, c: char| if quality.flags & bit != 0 { c } else { ' ' };
            let _ = write!(out, " {}{}  {}{}", flag(1, 'E'), flag(2, 'P'), flag(4, 'M'), flag(8, 'P'));
        }
        out.truncate(out.trim_end_matches(' ').len());
        out.push('\n');
        Ok(())
    }
}

/// Of the accuracies of positions and velocities.
const UNITS: [f64; 2] = [1.0e-3, 1.0e-4 * 1.0e-3];

impl Header {
    fn bases_of(&self, quality: Quality) -> [f64; 2] { match quality.bases { 0 => self.bases, i => self.more_bases[i as usize - 1] } }

    /// Accuracies of the position and the velocity of a sample in SI units; of what is not known they mean nothing.
    pub(super) fn accuracies_of(&self, satellite: &Satellite, i: usize) -> [[f64; 3]; 2] {
        if let Some(turned) = satellite.turned.get(i) { return *turned; }
        let quality = satellite.quality[i];
        let [base, _] = self.bases_of(quality);
        std::array::from_fn(|k| std::array::from_fn(|j| step(base, quality.accuracies[4 * k + j], UNITS[k])))
    }
}

/// Accuracy as Orekit keeps it, in SI units.
pub(super) fn step(base: f64, exponent: i16, unit: f64) -> f64 {
    match exponent { UNKNOWN => 0.0, NO_SATELLITE => f64::NAN, _ => fast::powi(base, exponent as i64) * unit }
}

fn index(accuracy: f64, base: f64, unit: f64) -> i32 { (fast::log(accuracy / unit) / fast::log(base)).ceil() as i32 }

/// Seventeen columns in each of at least five lines, filled up with zeros. The first line was started.
fn push_columns<'a>(out: &mut String, start: &str, all: impl ExactSizeIterator<Item = &'a str>) {
    let lines = all.len().div_ceil(17).max(5);
    let mut all = all;
    for line in 0..lines {
        if line > 0 { out.push_str(start); }
        for _ in 0..17 { let _ = write!(out, "{:>3}", all.next().unwrap_or("0")); }
        out.push('\n');
    }
}

fn push_calendar(out: &mut String, ([year, month, day, hour, minute], second): Calendar) {
    let _ = write!(out, "{year:4} {month:2} {day:2} {hour:2} {minute:2} ");
    push_fixed(out, second, 11, 8);
}

/// Orekit has another way to write clocks: the decimals are rounded on their own.
fn push_clock(out: &mut String, x: f64) {
    if !x.is_finite() { return push_fixed(out, x, 14, 6); }
    let mut before = x.abs().floor();
    let fraction = (x.abs() - before) * 1.0e6;
    let mut after = fraction.floor();
    if fraction - after >= 0.5 { after += 1.0; }
    if after >= 1.0e6 { (before, after) = (before + 1.0, 0.0); }
    let sign = if x.is_sign_negative() { "-" } else { "" };
    let _ = write!(out, "{:>7}.{after:06}", format!("{sign}{before}"));
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_written_file_is_read_again() {
        let utc = Utc::parse_tai_utc_dat(" 1972 JAN  1 =JD 2441317.5  TAI-UTC=  10.0       S + (MJD - 41317.) X 0.0      S").unwrap();
        let rows = "/* made up\n/* b\n/* c\n/* d\n*  2024  3  1  0  0  0.00000000\nPG01   7000.000000  -1234.567891      0.000001    -12.000000  5  6  7  80 E   M\n*  2024  3  1  0 15  0.00000000\nPG01   7001.000000  -1234.567891      0.000001 999999.999999\nEOF\n";
        let text = format!("#cP2024  3  1  0  0  0.00000000       2 ORBIT IGS20 FIT  TST\n## 2303 432000.00000000   900.00000000 60370 0.0000000000000\n+    1   G01\n++         5\n\
            %c G  cc GPS ccc cccc cccc cccc cccc ccccc ccccc ccccc ccccc\n%f  1.2500000  1.025000000  0.00000000000  0.000000000000000\n{rows}");
        let file = Sp3::parse(&text, &utc).unwrap();
        let written = file.write(&utc).unwrap();
        assert!(written.contains("\nPG01   7000.000000  -1234.567891      0.000001    -12.000000  5  6  7  80 E   M\n"), "{written}");
        // known to nobody, as in Orekit
        assert!(written.contains("0.000001           NaN\nEOF\n"), "{written}");
        assert_eq!(Sp3::parse(&written, &utc).unwrap().satellites[0].samples[1].value[..3], file.satellites[0].samples[1].value[..3]);
    }

    #[test]
    fn bases_by_their_number() {
        let header = Header { bases: [1.25, 1.025], more_bases: vec![[2.0, 3.0], [4.0, 5.0], [6.0, 7.0], [8.0, 9.0]], ..Header::new() };
        assert_eq!([0, 1, 2].map(|bases| header.bases_of(Quality { bases, ..Quality::default() })), [[1.25, 1.025], [2.0, 3.0], [4.0, 5.0]]);
        assert_eq!(header.day_fraction, 0.0);
    }
}
