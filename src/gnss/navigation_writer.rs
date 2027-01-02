//! Writes RINEX navigation files with the same bytes as Orekit: messages in the order of their dates, and of their satellites for the same date.
use super::header::FileScale;
use super::navigation::{Details, GlonassDetails, NavigationFile, NavigationHeader, Notice, SbasDetails, Subject};
use super::rinex::NAVIC_ACCURACY;
use super::writer::{rounded, Writer};
use super::{Broadcast, Calendar, GnssDate, Message, StateMessage, System};
use crate::math::fast::{rint, round};
use crate::time::{DateTime, Epoch, Scale, TimeOffset, Utc};
use std::collections::BTreeMap;

const BLANK: f64 = f64::NAN;

enum Item<'a> { Kepler(&'a Broadcast, &'a Details), Glonass(&'a StateMessage, &'a GlonassDetails), Sbas(&'a StateMessage, &'a SbasDetails), Notice(&'a Notice) }

impl Item<'_> {
    fn date(&self) -> Epoch { match self { Self::Kepler(b, _) => b.toe.date, Self::Glonass(m, _) | Self::Sbas(m, _) => m.date, Self::Notice(n) => n.date } }
}

impl NavigationFile {
    /// Writes the file in the version of its header. What that version cannot hold is left out if Orekit does so too, else it is an error. `rollover` as for reading.
    pub fn write(&self, utc: &Utc, rollover: Option<i32>) -> Result<String, String> {
        let messages = &self.messages;
        let count = messages.broadcasts.len() + messages.glonass.len() + messages.sbas.len() + self.notices.len();
        // only in a file that ends before the first line of a message
        if messages.glonass.iter().chain(&messages.sbas).map(|m| m.date).chain(self.notices.iter().map(|n| n.date)).any(|d| d.0.is_nan()) { return Err("a message without a date".into()); }
        let mut out = Navigation { w: Writer::new(3000 + 700 * count, 60, &self.comments), h: &self.header, utc };
        out.header(rollover);
        // satellites with civil messages after the same with others
        let mut queues: BTreeMap<(String, bool), Vec<Item>> = BTreeMap::new();
        let mut add = |name: String, civil, item| queues.entry((name, civil)).or_default().push(item);
        for (b, d) in messages.broadcasts.iter().zip(&self.details) {
            add(satellite(b.system.letter(), b.prn), matches!(b.message, Message::Cnav | Message::Cnv1 | Message::Cnv2 | Message::Cnv3 | Message::L1nv), Item::Kepler(b, d));
        }
        for (m, d) in messages.glonass.iter().zip(&self.glonass) { add(satellite('R', m.prn), false, Item::Glonass(m, d)); }
        for (m, d) in messages.sbas.iter().zip(&self.sbas) { add(satellite('S', m.prn), false, Item::Sbas(m, d)); }
        for n in &self.notices { add(format!("00 {}", n.subject.name()), false, Item::Notice(n)); }
        let mut queues: Vec<_> = queues.into_iter().map(|((name, _), items)| (name, items.into_iter().peekable())).collect();
        // of each list the first message is considered, even if a later one has an earlier date
        while let Some(date) = queues.iter_mut().filter_map(|(_, items)| Some(items.peek()?.date())).min_by_key(|d| d.0) {
            for (name, items) in &mut queues {
                if let Some(item) = items.next_if(|i| date.since(i.date()).abs() <= 1.0e-9) { out.item(name, &item); }
            }
        }
        out.w.finish()
    }
}

fn satellite(system: char, prn: i32) -> String { format!("{system}{}{prn}", if prn < 10 { "0" } else { "" }) }

struct Navigation<'a> { w: Writer<'a>, h: &'a NavigationHeader, utc: &'a Utc }

impl Navigation<'_> {
    fn header(&mut self, rollover: Option<i32>) {
        let (w, h) = (&mut self.w, self.h);
        w.decimal(h.version, 9, 2, 9);
        w.skip(20);
        w.left(if h.version < 3.0 && h.system == b'R' { "GLONASS NAV DATA" } else { "NAVIGATION DATA" }, 40);
        w.letter(h.system, 41);
        w.label("RINEX VERSION / TYPE");
        w.program(h.program.as_ref(), h.version);
        let coefficients = |w: &mut Writer, values: &[f64]| for &x in values { w.exponent(x, 12, w.column() + 12); };
        if h.version < 3.0 {
            for c in h.ionosphere.iter().filter(|c| c.system != "GAL") {
                for (values, label) in c.coefficients.iter().zip(["ION ALPHA", "ION BETA"]) {
                    w.skip(2);
                    coefficients(w, values);
                    w.label(label);
                }
            }
            for c in &h.time {
                let Some(date) = c.date else { return w.fail("a time correction without a date") };
                if c.kind == "GPUT" {
                    let date = GnssDate::from_epoch(date, Calendar::Gps);
                    w.skip(3);
                    w.scientific(c.offset[0], 22);
                    w.scientific(c.offset[1], 41);
                    w.integer(rint(date.seconds) as i64, 9, 50);
                    w.integer(date.week, 9, 59);
                    w.label("DELTA-UTC: A0,A1,T,W");
                } else {
                    let day = FileScale::Glonass(self.utc).reading(date).date;
                    for (i, part) in [day.year, day.month, day.day].into_iter().enumerate() { w.integer(part as i64, 6, 6 * i + 6); }
                    w.skip(21);
                    w.scientific(c.offset[0], 40);
                    w.label("CORR TO SYSTEM TIME");
                }
            }
        } else if h.version < 4.0 {
            for c in &h.ionosphere {
                let galileo = c.system == "GAL";
                for (values, name) in c.coefficients.iter().zip(["A ", "B "]).take(if galileo { 1 } else { 2 }) {
                    w.left(c.system, 3);
                    w.left(if galileo { "" } else { name }, 5);
                    coefficients(w, &values[..if galileo { 3 } else { 4 }]);
                    w.skip(53);
                    w.left(c.time_mark.encode_utf8(&mut [0; 4]), 54);
                    w.label("IONOSPHERIC CORR");
                }
            }
            for c in &h.time {
                let calendar = if h.system == b'C' { Calendar::Beidou } else { Calendar::Gps };
                let date = c.date.map_or_else(|| GnssDate::new(0, 0.0, calendar, rollover), |date| Some(GnssDate::from_epoch(date, calendar)));
                let Some(date) = date else { return w.fail("the cycle of week numbers is not known") };
                w.left(&c.kind, 5);
                w.exponent(c.offset[0], 17, 22);
                w.exponent(c.offset[1], 16, 38);
                w.skip(39);
                w.integer(rint(date.seconds) as i64, 6, 45);
                w.skip(46);
                w.integer(date.week, 4, 50);
                w.skip(51);
                w.right(&c.satellite, 56);
                w.skip(57);
                w.integer(c.utc as i64, 2, 59);
                w.label("TIME SYSTEM CORR");
            }
        } else {
            if let Some(receiver) = &h.receiver {
                for (i, text) in receiver.iter().enumerate() { w.left(text, 20 * (i + 1)); }
                w.label("REC # / TYPE / VERS");
            }
            if h.merged > 0 { w.integer(h.merged as i64, 9, 9); w.label("MERGED FILE"); }
            for (text, label) in [(&h.doi, "DOI"), (&h.license, "LICENSE OF USE"), (&h.station, "STATION INFORMATION")] { w.labelled(text.as_deref(), label); }
        }
        if h.leap_seconds[0] > 0 {
            for (i, &n) in h.leap_seconds[..if h.version > 3.0 { 4 } else { 1 }].iter().enumerate() { w.integer(n as i64, 6, 6 * i + 6); }
            w.label("LEAP SECONDS");
        }
        w.label("END OF HEADER");
    }

    fn item(&mut self, name: &str, item: &Item) {
        match *item {
            Item::Kepler(b, d) => self.kepler(name, b, d),
            Item::Glonass(m, d) => {
                self.kind("> EPH", name, Some("FDMA"));
                let time = Scale::Utc(self.utc).to_date_time(m.date);
                if self.h.version < 3.0 { self.old_clock(m.prn, &time, [m.clock[0], m.clock[1], 0.0]); }
                else { self.first(name, 4, time, &[m.clock[0], m.clock[1], m.time]); }
                self.coordinates(m, &[m.health, m.channel as f64]);
                if self.h.version > 3.045 { self.line(&[d.status as f64, d.group_delay, d.accuracy, d.health as f64]); }
            }
            Item::Sbas(m, d) => {
                self.kind("> EPH", name, Some("SBAS"));
                let scale = if rint(self.h.version * 100.0) == 301.0 { Scale::Utc(self.utc) } else { Scale::Gps };
                self.first(name, 4, scale.to_date_time(m.date), &[m.clock[0], m.clock[1], m.time]);
                self.coordinates(m, &[m.health, d.accuracy, d.issue as f64]);
            }
            Item::Notice(n) => self.notice(n),
        }
    }

    /// The line before a message; messages of satellites about themselves have it from version 4 on.
    fn kind(&mut self, record: &str, name: &str, message: Option<&str>) {
        if self.h.version >= 4.0 { self.kind_with(record, name, message, None); }
    }

    fn kind_with(&mut self, record: &str, name: &str, message: Option<&str>, variant: Option<&str>) {
        self.w.left(record, 6);
        self.w.left(name, 10);
        // Galileo and BeiDou messages of files before version 4 have no type
        self.w.left(message.unwrap_or(""), 15);
        if let Some(variant) = variant.filter(|_| self.h.version > 4.015) { self.w.left(variant, 19); }
        self.w.end_line();
    }

    /// The numbers after what is already on the line; NaN leaves a field empty.
    fn numbers(&mut self, values: &[f64]) {
        for &x in values { self.w.scientific(x, self.w.column() + 19); }
        self.w.end_line();
    }

    fn indent(&mut self) { self.w.skip(if self.h.version < 3.0 { 3 } else { 4 }); }

    fn line(&mut self, values: &[f64]) { self.indent(); self.numbers(values); }

    fn time(&mut self, time: DateTime) {
        let time = rounded(time, TimeOffset::from_f64(59.5));
        self.w.minute(&time);
        self.w.skip(self.w.column() + 1);
        self.w.zeros(round(time.second.to_f64()), 2, self.w.column() + 2);
    }

    /// Satellite, date of the clock, and numbers.
    fn first(&mut self, name: &str, width: usize, time: DateTime, values: &[f64]) {
        self.w.left(name, width);
        self.w.skip(4);
        self.time(time);
        self.numbers(values);
    }

    /// The same for version 2.
    fn old_clock(&mut self, prn: i32, t: &DateTime, clock: [f64; 3]) {
        self.w.integer(prn as i64, 2, 2);
        for (i, part) in [t.date.year % 100, t.date.month, t.date.day, t.hour, t.minute].into_iter().enumerate() { self.w.integer(part as i64, 3, 3 * i + 5); }
        self.w.decimal(t.second.to_f64(), 5, 1, 22);
        self.numbers(&clock);
    }

    fn coordinates(&mut self, m: &StateMessage, others: &[f64]) {
        for k in 0..3 {
            let mut values = vec![m.state[0][k] / 1000.0, m.state[1][k] / 1000.0, m.state[2][k] / 1000.0];
            values.extend(others.get(k));
            self.line(&values);
        }
    }

    fn kepler(&mut self, name: &str, b: &Broadcast, d: &Details) {
        use Message::*;
        // only of a file that ends within a message
        if b.sent.week == GnssDate::NONE.week { return self.w.fail("a message without its time of transmission"); }
        self.kind("> EPH", name, match b.message { Unnamed => None, Lnav => Some("LNAV"), Cnav => Some("CNAV"), Cnv1 => Some("CNV1"), Cnv2 => Some("CNV2"), Cnv3 => Some("CNV3"),
            Inav => Some("INAV"), Fnav => Some("FNAV"), D1 => Some("D1"), D2 => Some("D2"), L1nv => Some("L1NV") });
        let beidou = b.system == System::Beidou;
        let civil = matches!(b.message, Cnav | Cnv1 | Cnv2 | Cnv3 | L1nv);
        if self.h.version < 3.0 { self.old_clock(b.prn, &Scale::Gps.to_date_time(b.toc.date), b.clock); }
        else { self.first(name, 3, if beidou { Scale::Beidou } else { Scale::Gps }.to_date_time(b.toc.date), &b.clock); }
        let ([a, e, i, perigee, node, anomaly], [cu, cr, ci]) = (b.elements, b.harmonics);
        self.line(&[if civil { b.rates[0] } else { b.issue as f64 }, cr[1], b.motion[0], anomaly]);
        self.line(&[cu[0], e, cu[1], a.sqrt()]);
        self.line(&[b.toe.seconds, ci[0], node, ci[1]]);
        self.line(&[i, cr[0], perigee, b.rates[2]]);
        let calendar = if beidou { Calendar::Beidou } else { Calendar::Gps };
        let (toe, sent) = (GnssDate::from_epoch(b.toe.date, calendar), b.sent);
        let (rate, motion, health, issue, flags) = (b.rates[1], b.motion[1], b.health, d.clock_issue as f64, d.flags as f64);
        let n = d.accuracy.map(f64::from);
        let c = d.corrections;
        let monitoring = [d.monitoring as f64, health, flags, issue];
        match b.system {
            System::Beidou if civil => {
                if d.orbit < 0 { self.w.fail("the kind of a BeiDou orbit is not known"); }
                self.line(&[rate, motion, d.orbit as f64, toe.seconds]);
                self.line(&n);
                if b.message == Cnv3 {
                    self.line(&monitoring);
                    return self.line(&[sent.seconds]);
                }
                self.line(&if b.message == Cnv1 { [c[0], BLANK, b.delays[0], b.delays[1]] } else { [BLANK, c[0], b.delays[0], b.delays[1]] });
                self.line(&monitoring);
                self.line(&[sent.seconds, BLANK, BLANK, b.issue as f64]);
            }
            System::Galileo | System::Beidou => {
                self.line(&[rate, if beidou { BLANK } else { flags }, toe.week as f64, BLANK][..if beidou { 4 } else { 3 }]);
                self.line(&[b.accuracy, health, b.delays[0], b.delays[1]]);
                self.line(&[sent.seconds, issue][..if beidou { 2 } else { 1 }]);
            }
            _ if b.message == L1nv => {
                self.line(&[rate, motion, BLANK, flags]);
                self.line(&[n[0], health, b.tgd, c[4]]);
                self.line(&c[..4]);
                self.line(&[sent.seconds, sent.week as f64]);
            }
            _ if civil => {
                self.line(&[rate, motion, n[1], n[2]]);
                self.line(&[n[0], health, b.tgd, n[3]]);
                self.line(&c[..4]);
                if b.message == Cnv2 { self.line(&c[4..]); }
                self.line(&[sent.seconds, sent.week as f64, flags]);
            }
            system => {
                let accuracy = if system == System::Navic { NAVIC_ACCURACY[..15].iter().take_while(|&&x| x < b.accuracy).count() as f64 } else { b.accuracy };
                self.line(&[rate, d.codes[0] as f64, b.toe.week as f64, d.codes[1] as f64]);
                self.line(&[accuracy, health, b.tgd, issue]);
                self.line(&[sent.seconds, d.fit_interval as f64]);
            }
        }
    }

    fn notice(&mut self, n: &Notice) {
        let version = self.h.version;
        let record = match n.subject { Subject::TimeOffset { .. } => "> STO", Subject::EarthOrientation => "> EOP", _ => "> ION" };
        if n.subject != Subject::GlonassCdms || version >= 4.0 {
            let variant = match n.subject { Subject::Klobuchar { area } if n.system == b'C' && version >= 4.02 => Some(area), _ => n.variant.as_deref() };
            self.kind_with(record, &format!("{}{:02}", n.system as char, n.prn), n.message.as_deref(), variant);
        }
        let mut values = n.values.iter();
        for (k, units) in n.subject.units().iter().enumerate() {
            self.indent();
            if k == 0 {
                let Some(scale) = FileScale::of(n.system).and_then(|name| FileScale::named(name, self.utc)) else { return self.w.fail("a satellite system without a time scale") };
                self.time(scale.reading(n.date));
            }
            for &unit in units.iter().filter(|u| **u != 0.0) {
                if k == 1 && n.subject == Subject::EarthOrientation { self.w.skip(self.w.column().max(23)); }
                if let Some(x) = values.next() { self.w.scientific(x / unit, self.w.column() + 19); }
            }
            match n.subject {
                Subject::TimeOffset { of, from, sbas, utc } if k == 0 => {
                    self.w.skip(24);
                    for (text, to) in [(of, 26), (from, 43), (sbas, 62), (utc, 80)] { self.w.left(text, to); }
                }
                Subject::Klobuchar { area } if k == 2 && version < 4.015 => match area {
                    "WIDE" | "JAPN" => self.w.scientific((area == "JAPN") as i32 as f64, self.w.column() + 19),
                    _ => self.w.fail("the area of a Klobuchar model is not known"),
                },
                _ => {}
            }
            self.w.end_line();
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn names_of_satellites() { assert_eq!([1, 9, 10, 33].map(|prn| satellite('G', prn)), ["G01", "G09", "G10", "G33"]); }
}
