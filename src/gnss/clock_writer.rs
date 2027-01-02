//! Writes RINEX clock files with the bytes of Orekit's writer.
use super::clock::{ClockFile, ClockLine};
use super::header::FileScale;
use super::observation::Applied;
use super::writer::Writer;
use crate::errors::{Error, Orekit};
use crate::math::fast::round;
use crate::time::{Epoch, TimeOffset, Utc};

/// Dates closer than this (s) go together.
const SAME: f64 = 1.0e-9;
/// The last year that Java counts days to, in which Orekit has dates that never come.
const LAST_YEAR: &str = "5881610";

impl ClockFile {
    /// The file as text, in the format of [`Header::version`](super::clock::Header::version). Clocks are sorted by name, and lines by
    /// date as long as those of each clock are. Fails if something does not fit its columns.
    pub fn write(&self, utc: &Utc) -> Result<String, Error> {
        let h = &self.header;
        let scale = if let Some(scale) = h.own_scale { scale.file(utc) } else if h.time_system.is_empty() { FileScale::Utc(utc) } else { FileScale::any(&h.time_system, utc)? };
        let new = h.version >= 3.04;
        let mut w = Writer::new(4000 + 100 * self.lines.len(), if new { 65 } else { 60 }, &self.comments);
        self.write_header(&mut w, scale, new);

        // the lines of each clock in the order of the file
        let mut order: Vec<u32> = (0..self.lines.len() as u32).collect();
        order.sort_by_key(|&i| self.lines[i as usize].clock);
        let mut clocks: Vec<_> = order.chunk_by(|&a, &b| self.lines[a as usize].clock == self.lines[b as usize].clock).collect();
        clocks.sort_by_cached_key(|lines| self.name(&self.lines[lines[0] as usize]).encode_utf16().collect::<Vec<u16>>());
        let date = |lines: &[u32]| lines.first().map(|&i| self.lines[i as usize].date);
        while let Some(earliest) = clocks.iter().filter_map(|lines| date(lines)).min() {
            for lines in &mut clocks {
                if date(lines).is_some_and(|d| earliest.since(d).abs() <= SAME) {
                    self.write_line(&mut w, scale, new, &self.lines[lines[0] as usize]);
                    *lines = &lines[1..];
                }
            }
        }
        w.finish()
    }

    fn name(&self, line: &ClockLine) -> &str { &self.clocks[line.clock as usize].name }

    fn write_header(&self, w: &mut Writer, scale: FileScale, new: bool) {
        let h = &self.header;
        // the first columns are wider since version 3.04
        let (end, name) = if new { (65, 9) } else { (60, 4) };
        if new { w.decimal(h.version, 4, 2, 4); w.skip(21); } else { w.decimal(h.version, 9, 2, 9); w.skip(20); }
        w.left("C", w.column() + if new { 21 } else { 20 });
        w.letter(h.system.unwrap_or(b' '), w.column() + 1);
        w.label("RINEX VERSION / TYPE");

        let part = if new { 21 } else { 20 };
        let program = h.program.as_ref();
        w.left(program.map_or("", |p| &p.name), part);
        w.left(program.map_or("", |p| &p.run_by), 2 * part);
        if let Some((p, t)) = program.and_then(|p| Some((p, p.calendar?))) {
            w.compact(&t, if new { 2 } else { 1 });
            w.left(&p.zone, if new { 63 } else { 59 });
        }
        w.label("PGM / RUN BY / DATE");

        const TYPES: &str = "SYS / # / OBS TYPES";
        for (system, types) in &h.types {
            let start = if new { 8 } else { 6 };
            w.letter(*system, 1);
            w.integer(types.len() as i64, 3, 6);
            w.skip(start);
            for t in types {
                if w.too_far(w.column() + 4) { w.label(TYPES); w.skip(start); }
                let next = w.column() + 4;
                w.right(t.name(), if new { next - 1 } else { next });
                w.skip(next);
            }
            w.label(TYPES);
        }
        if h.version > 2.0 { w.right(&h.time_system, 6); w.label("TIME SYSTEM ID"); }
        for (seconds, label) in h.leap_seconds.into_iter().zip(["LEAP SECONDS", "LEAP SECONDS GNSS"]).take(if new { 2 } else { 1 }) {
            if seconds > 0 { w.integer(seconds as i64, 6, 6); w.label(label); }
        }
        for (list, label) in [(&h.code_biases, "SYS / DCBS APPLIED"), (&h.phase_variations, "SYS / PCVS APPLIED")] {
            for Applied { system, program, source } in list {
                if *system == b' ' { w.fail(Error::unchecked("corrections without a satellite system")); }
                w.letter(*system, 1);
                w.skip(if new { 3 } else { 2 });
                w.left(program, if new { 20 } else { 19 });
                w.skip(if new { 22 } else { 20 });
                w.left(source, end);
                w.label(label);
            }
        }
        w.integer(h.kinds.len() as i64, 6, 6);
        for k in &h.kinds { w.right(k.name(), w.column() + 6); }
        w.label("# / TYPES OF DATA");

        // a short name and a longer one
        let named = |w: &mut Writer, short: &str, long: &str| { w.left(short, name); w.skip(name + 1); w.left(long, name + 21); };
        if !h.station[0].is_empty() { named(w, &h.station[0], &h.station[1]); w.label("STATION NAME / NUM"); }
        if !h.external_reference.is_empty() { w.left(&h.external_reference, end); w.label("STATION CLK REF"); }
        if !h.center[1].is_empty() {
            w.left(&h.center[0], 3);
            w.skip(5);
            w.left(&h.center[1], end);
            w.label("ANALYSIS CENTER");
        }
        for (i, (start, list)) in h.references.iter().enumerate().filter(|r| !r.1.1.is_empty()) {
            w.integer(list.len() as i64, 6, 6);
            if start.0 != TimeOffset::NEG_INFINITY {
                let stop = h.references.get(i + 1).map_or(Epoch(TimeOffset::POS_INFINITY), |r| r.0);
                w.skip(7);
                self.write_date(w, scale, *start, new);
                w.skip(w.column() + if new { 2 } else { 1 });
                self.write_date(w, scale, stop, new);
            }
            w.label("# OF CLK REF");
            for r in list {
                named(w, &r.name, &r.id);
                w.skip(name + 36);
                if r.constraint != 0.0 { w.scientific(r.constraint, name + 55); }
                w.label("ANALYSIS CLK REF");
            }
        }
        if !h.stations.is_empty() {
            w.integer(h.stations.len() as i64, 6, 6);
            w.skip(10);
            w.left(&h.frame, end);
            w.label("# OF SOLN STA / TRF");
        }
        for s in &h.stations {
            named(w, &s.name, &s.id);
            for (i, x) in s.position.into_iter().enumerate() {
                w.integer(round(x / 0.001), 11, name + 32 + 12 * i);
                if i < 2 { w.skip(w.column() + 1); }
            }
            w.label("SOLN STA NAME / NUM");
        }
        if !h.satellites.is_empty() { w.integer(h.satellites.len() as i64, 6, 6); w.label("# OF SOLN SATS"); }
        for satellites in h.satellites.chunks(end / 4) {
            for s in satellites { w.left(&s.to_string(), w.column() + 4); }
            w.label("PRN LIST");
        }
        w.label("END OF HEADER");
    }

    /// A date of the reference clocks.
    fn write_date(&self, w: &mut Writer, scale: FileScale, date: Epoch, new: bool) {
        // an end that never comes
        if !date.0.is_finite() { return w.fail(Error::new(Orekit::WidthExceeded, [LAST_YEAR.into(), 4.into()])); }
        let t = scale.reading(date);
        w.minute(&t);
        w.decimal(t.second.to_f64(), 10, 6, w.column() + if new { 11 } else { 10 });
    }

    fn write_line(&self, w: &mut Writer, scale: FileScale, new: bool, line: &ClockLine) {
        w.left(line.kind.name(), 3);
        w.left(self.name(line), if new { 12 } else { 7 });
        w.skip(w.column() + 1);
        let t = scale.reading(line.date);
        w.minute(&t);
        w.decimal(t.second.to_f64(), 10, 6, w.column() + 10);
        w.integer(line.values as i64, if new { 2 } else { 3 }, w.column() + 3);
        w.skip(w.column() + 3);
        let gap = if new { 2 } else { 1 };
        for (i, x) in self.values[line.start as usize..][..line.values as usize].iter().enumerate() {
            if i == 2 { w.end_line(); w.skip(if new { 3 } else { 0 }); } else if i > 0 { w.skip(w.column() + gap); }
            w.scientific(*x, w.column() + 19);
        }
        w.end_line();
    }
}
