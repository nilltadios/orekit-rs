//! Writes RINEX observation files with the bytes of Orekit's writer.
//!
//! As from Orekit, the observations have the dates given here, which are corrected by the offset of the receiver clock; the clock
//! itself is only in the file if [`Observations::write`] is given one.
use super::custom::ScaleOf;
use super::header::FileScale;
use super::observation::{Applied, Observations, ScaleFactor};
use super::writer::{rounded, ReceiverClock, Writer};
use super::{ObsType, SatId};
use crate::errors::Error;
use crate::math::fast::{rint, to_degrees};
use crate::time::{DateTime, Epoch, TimeOffset, Utc};

/// Rows at dates closer than this (s) belong to one epoch.
const SAME: f64 = 1.0e-8;

/// How dates are written.
struct Dates<'a> { scale: FileScale<'a>, clock: Option<ReceiverClock<'a>> }

impl Dates<'_> {
    fn reading(&self, date: Epoch) -> DateTime {
        let t = match self.clock { Some(clock) => self.scale.reading_of(clock, date), None => self.scale.reading(date) };
        rounded(t, TimeOffset::new(59, 999_999_950_000_000_000))
    }
}

impl Observations {
    /// The file as text, in the format of [`Header::version`](super::observation::Header::version), without Hatanaka compression.
    /// `clock` is used unless the header says that its offset is applied. Fails if something does not fit its columns, or if the date
    /// when the file was made is not known.
    pub fn write(&self, utc: &Utc, clock: Option<ReceiverClock>) -> Result<String, Error> {
        self.write_with(utc, clock, &|system| Some((if system == b'G' { "GPS".into() } else { String::new() }, ScaleOf::known(system)?)))
    }

    /// The same with the name and time scale of the dates of a system as a program defines them. If there is none for the system of the file, that of GPS is used, and named.
    pub fn write_with(&self, utc: &Utc, clock: Option<ReceiverClock>, scales: &dyn Fn(u8) -> Option<(String, ScaleOf)>) -> Result<String, Error> {
        let h = &self.header;
        let (name, scale) = match scales(h.system) { Some((_, scale)) => ("   ".to_string(), scale), None => scales(b'G').ok_or_else(|| Error::unchecked("no time scale for GPS"))? };
        let scale = scale.file(utc);
        let dates = Dates { scale, clock: clock.filter(|_| !h.clock_applied) };
        let mut w = Writer::new(4000 + 17 * self.values.len() + 60 * self.epochs.len(), 60, &self.comments);
        self.write_header(&mut w, &dates, &name);

        let mut epoch = 0;
        while epoch < self.epochs.len() {
            let first = self.epochs[epoch].date;
            let next = epoch + 1 + self.epochs[epoch + 1..].iter().take_while(|e| e.date.since(first) <= SAME).count();
            self.write_epoch(&mut w, &dates, epoch, self.rows(epoch).start..self.rows(next - 1).end);
            epoch = next;
        }
        w.finish()
    }

    fn write_header(&self, w: &mut Writer, dates: &Dates, scale_name: &str) {
        let h = &self.header;
        let old = h.version < 3.0;
        w.decimal(h.version, 9, 2, 9);
        w.skip(20);
        w.left("OBSERVATION DATA", 40);
        w.letter(h.system, 41);
        w.label("RINEX VERSION / TYPE");
        w.program(h.program.as_ref(), h.version);
        let text = |s: &'_ Option<String>| s.clone().unwrap_or_default();
        w.left(&text(&h.marker_name), 60);
        w.label("MARKER NAME");
        if let Some(number) = &h.marker_number { w.left(number, 20); w.label("MARKER NUMBER"); }
        if h.version >= 2.20 { w.left(&text(&h.marker_type), 20); w.label("MARKER TYPE"); }
        let [observer, agency] = h.observer.clone().unwrap_or_default();
        w.left(&observer, 20);
        w.left(&agency, 60);
        w.label("OBSERVER / AGENCY");
        for (i, part) in h.receiver.iter().flatten().enumerate() { w.left(part, 20 * (i + 1)); }
        w.label("REC # / TYPE / VERS");
        for (i, part) in h.antenna.iter().flatten().enumerate() { w.left(part, 20 * (i + 1)); }
        w.label("ANT # / TYPE");
        vector(w, h.position, "APPROX POSITION XYZ");
        vector(w, (!h.antenna_height.is_nan()).then_some([h.antenna_height, h.eccentricity[0], h.eccentricity[1]]), "ANTENNA: DELTA H/E/N");
        vector(w, h.reference_point, "ANTENNA: DELTA X/Y/Z");
        if let Some((system, code, place)) = &h.phase_center {
            w.letter(*system, 1);
            w.skip(2);
            w.left(code, 5);
            vector(w, Some(*place), "ANTENNA: PHASECENTER");
        }
        vector(w, h.bore_sight, "ANTENNA: B.SIGHT XYZ");
        if !h.zero_azimuth.is_nan() { w.decimal(to_degrees(h.zero_azimuth), 14, 4, 14); w.label("ANTENNA: ZERODIR AZI"); }
        vector(w, h.zero_direction, "ANTENNA: ZERODIR XYZ");
        // factors go by the letter of the system, and those of one system stay in order
        let mut factors: Vec<&ScaleFactor> = h.scale_factors.iter().collect();
        factors.sort_by_key(|s| s.system);
        if (h.version - 2.20).abs() < 0.001 {
            for s in &factors {
                w.integer(s.factor as i64, 6, 6);
                w.integer(s.types.len() as i64, 6, 12);
                for (i, t) in s.types.iter().enumerate() { w.right(t.name(), 18 + 6 * i); }
                w.label("OBS SCALE FACTOR");
            }
        }
        vector(w, h.center_of_mass, "CENTER OF MASS: XYZ");
        w.labelled(h.doi.as_deref(), "DOI");
        w.labelled(h.license.as_deref(), "LICENSE OF USE");
        w.labelled(h.station_information.as_deref(), "STATION INFORMATION");

        let (width, label) = if old { (6, "# / TYPES OF OBSERV") } else { (4, "SYS / # / OBS TYPES") };
        for (system, types) in &h.types {
            if !old { w.letter(*system, 1); }
            w.integer(types.len() as i64, if old { 6 } else { 3 }, 6);
            for t in types {
                if w.too_far(w.column() + width) { w.label(label); w.skip(6); }
                w.right(t.name(), w.column() + width);
            }
            w.label(label);
        }
        w.labelled(h.strength_unit.as_deref(), "SIGNAL STRENGTH UNIT");
        if !h.interval.is_nan() { w.decimal(h.interval, 10, 3, 10); w.label("INTERVAL"); }
        for (date, label) in [(h.first, "TIME OF FIRST OBS"), (h.last, "TIME OF LAST OBS")] {
            let Some(date) = date else { continue };
            let t = dates.reading(date);
            for (i, part) in [t.date.year, t.date.month, t.date.day, t.hour, t.minute].into_iter().enumerate() { w.integer(part as i64, 6, 6 * (i + 1)); }
            w.decimal(t.second.to_f64(), 13, 7, 43);
            w.right(scale_name, 51);
            w.label(label);
        }
        w.integer(h.clock_applied as i64, 6, 6);
        w.label("RCV CLOCK OFFS APPL");
        for (list, label) in [(&h.code_biases, "SYS / DCBS APPLIED"), (&h.phase_variations, "SYS / PCVS APPLIED")] {
            for Applied { system, program, source } in list {
                w.letter(*system, 1);
                w.skip(2);
                w.left(program, 20);
                w.left(source, 60);
                w.label(label);
            }
        }
        if !old { for s in factors { self.scale_factor(w, s); } }
        for s in &h.phase_shifts {
            const LABEL: &str = "SYS / PHASE SHIFT";
            let Some(kind) = s.observation else { return w.fail(Error::unchecked("a phase shift for no type of observation")) };
            w.letter(s.system, 1);
            w.right(kind.name(), 5);
            w.decimal(s.correction, 8, 5, 14);
            if !s.satellites.is_empty() { w.integer(s.satellites.len() as i64, 2, 18); }
            for satellite in &s.satellites {
                if w.too_far(w.column() + 4) { w.label(LABEL); w.skip(18); }
                w.right(&satellite.to_string(), w.column() + 4);
            }
            w.label(LABEL);
        }
        if h.version >= 3.01 {
            const LABEL: &str = "GLONASS SLOT / FRQ #";
            if !h.channels.is_empty() { w.integer(h.channels.len() as i64, 3, 3); w.skip(4); }
            for (SatId { system, prn }, k) in &h.channels {
                if w.too_far(w.column() + 7) { w.label(LABEL); w.skip(4); }
                let next = w.column() + 7;
                w.letter(*system, next - 6);
                w.zeros(*prn as i64, 2, next - 4);
                w.integer(*k as i64, 2, next - 1);
                w.skip(next);
            }
            w.label(LABEL);
        }
        if !old {
            for (i, (bias, name)) in h.glonass_biases.into_iter().zip(["C1C", "C1P", "C2C", "C2P"]).enumerate() {
                let start = 13 * i;
                if !bias.is_nan() { w.right(name, start + 4); w.skip(start + 5); }
                w.decimal(bias, 8, 3, start + 13);
            }
            w.label("GLONASS COD/PHS/BIS");
        }
        if h.leap_seconds[0] > 0 {
            for (i, n) in h.leap_seconds.into_iter().enumerate().take(if h.version > 3.0 { 4 } else { 1 }) { w.integer(n as i64, 6, 6 * (i + 1)); }
            w.label("LEAP SECONDS");
        }
        if let Some(n) = h.satellites.filter(|&n| n >= 0) { w.integer(n as i64, 6, 6); w.label("# OF SATELLITES"); }
        for of_one in h.counts.chunk_by(|a, b| a.0 == b.0) {
            const LABEL: &str = "PRN / # OF OBS";
            let satellite = of_one[0].0;
            w.right(&satellite.to_string(), 6);
            for t in self.listed(satellite.system).unwrap_or_default() {
                if w.too_far(w.column() + 6) { w.label(LABEL); w.skip(6); }
                w.integer(of_one.iter().find(|c| c.1 == *t).map_or(0, |c| c.2 as i64), 6, w.column() + 6);
            }
            w.label(LABEL);
        }
        w.label("END OF HEADER");
    }

    /// The types in the header for just this system.
    fn listed(&self, system: u8) -> Option<&[ObsType]> { self.header.types.iter().find(|t| t.0 == system).map(|t| &t.1[..]) }

    fn scale_factor(&self, w: &mut Writer, s: &ScaleFactor) {
        const LABEL: &str = "SYS / SCALE FACTOR";
        let Some(all) = self.listed(s.system) else { return w.fail(Error::unchecked("a scale factor for a system without observations")) };
        w.letter(s.system, 1);
        w.integer(rint(s.factor) as i64, 4, 6);
        if s.types.len() < all.len() {
            w.integer(s.types.len() as i64, 2, 10);
            for t in &s.types {
                if w.too_far(w.column() + 4) { w.label(LABEL); w.skip(10); }
                w.skip(w.column() + 1);
                w.left(t.name(), w.column() + 3);
            }
        }
        w.label(LABEL);
    }

    fn write_epoch(&self, w: &mut Writer, dates: &Dates, epoch: usize, rows: std::ops::Range<usize>) {
        let first = &self.epochs[epoch];
        let t = dates.reading(first.date);
        let old = self.header.version < 3.0;
        if old {
            w.skip(1);
            w.zeros(t.date.year as i64 % 100, 2, 3);
            for (i, part) in [t.date.month, t.date.day, t.hour, t.minute].into_iter().enumerate() { w.integer(part as i64, 2, 6 + 3 * i); }
        } else {
            w.left(">", 2);
            w.minute(&t);
        }
        w.decimal(t.second.to_f64(), 11, 7, w.column() + 11);
        w.integer(first.flag as i64, 1, w.column() + 3);
        w.integer(rows.len() as i64, 3, w.column() + 3);
        if old {
            let lines = rows.len().div_ceil(12);
            for (i, satellites) in self.satellites[rows.clone()].chunks(12).enumerate() {
                w.skip(32);
                for s in satellites { w.right(&s.to_string(), w.column() + 3); }
                // Orekit repeats the clock in all lines but the last
                if first.clock != 0.0 && (i == 0 || i + 1 < lines) { w.skip(68); w.decimal(first.clock, 12, 9, 80); }
                w.end_line();
            }
        } else {
            if first.clock != 0.0 { w.skip(41); w.decimal(first.clock, 15, 12, 56); }
            w.end_line();
        }

        for row in rows {
            let satellite = self.satellites[row];
            if !old { w.right(&satellite.to_string(), 3); }
            for o in self.row(row) {
                if old && w.column() == 80 { w.end_line(); }
                let next = w.column() + 16;
                w.decimal(self.factor(satellite.system, o.kind) * o.value, 14, 3, next - 2);
                for (flag, column) in [(o.loss_of_lock, next - 1), (o.strength, next)] {
                    if flag == 0 { w.skip(column); } else { w.integer(flag as i64, 1, column); }
                }
            }
            w.end_line();
        }
    }

    /// What Orekit multiplies the values of a type by. In version 2 files of several systems it finds no factor, although it divided by it.
    fn factor(&self, system: u8, kind: ObsType) -> f64 {
        self.header.scale_factors.iter().find(|s| s.system == system && s.types.contains(&kind)).map_or(1.0, |s| s.factor)
    }
}

fn vector(w: &mut Writer, vector: Option<[f64; 3]>, label: &str) {
    let Some(v) = vector else { return };
    for (i, x) in v.into_iter().enumerate() { let end = 14 * (i + 1); w.decimal(x, end - w.column(), 4, end); }
    w.label(label);
}
