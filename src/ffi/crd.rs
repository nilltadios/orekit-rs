//! Laser ranging data.
use super::ccsds::Text;
use super::Context;
use crate::crd::{Calibration, Crd, Detail, Value};
use crate::time::Epoch;
use std::slice;

/// Lines of values between bars, numbers and dates by their bits.
#[derive(Default)]
struct Lines(String);

impl Lines {
    fn line(&mut self, name: &str) -> &mut Self { self.0.push('\n'); self.0.push_str(name); self }
    fn text(&mut self, t: impl std::fmt::Display) -> &mut Self { self.0.push_str(&format!("|{t}")); self }
    fn whole(&mut self, all: &[i32]) -> &mut Self { for n in all { self.text(n); } self }
    fn number(&mut self, all: &[f64]) -> &mut Self { for x in all { self.text(if x.is_nan() { "NaN".into() } else { format!("{:x}", x.to_bits()) }); } self }
    fn date(&mut self, d: Epoch) -> &mut Self { self.text(d.0.seconds).text(d.0.attos) }
    fn calibration(&mut self, name: &str, c: &Calibration) { self.line(name).date(c.date).whole(&[c.data]).text(&c.system).whole(&c.points).number(&c.values).whole(&c.kinds).whole(&[c.span]).number(&[c.rate]); }
}

/// Reads a file of laser ranging data and gives all its values as text, or an error, to be read with `orekit_rs_ccsds_text_length` and `orekit_rs_ccsds_text_take`. The weather is also given at
/// `n` dates for each pass.
/// # Safety
/// `text` must point to `len` bytes and `dates` to `n` dates.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_crd(ctx: &Context, text: *const u8, len: usize, n: usize, dates: *const Epoch) -> *mut Text {
    let (bytes, dates) = unsafe { (slice::from_raw_parts(text, len), slice::from_raw_parts(dates, n)) };
    Box::into_raw(Box::new(Crd::parse(&String::from_utf8_lossy(bytes), &ctx.earth.utc).map(|crd| write(&crd, dates))))
}

fn write(crd: &Crd, dates: &[Epoch]) -> String {
    let mut out = Lines::default();
    for c in &crd.comments { out.line("comment").text(c); }
    for p in &crd.passes {
        let (h, t, s) = (&p.station, &p.target, &p.session);
        out.line("station").whole(&[h.version]).whole(&h.production).text(&h.name).whole(&h.codes).text(&h.network);
        out.line("target").text(&t.name).text(&t.ilrs_id).text(&t.sic).text(&t.norad_id).whole(&[t.time_scale, t.class, t.location]);
        out.line("session").whole(&[s.data]);
        for d in [s.start, s.end].into_iter().flatten() { out.date(d); }
        out.whole(&[s.release]);
        for c in s.corrected { out.text(c); }
        out.whole(&[s.range, s.quality]);
        if let Some(p) = &p.prediction { out.line("prediction").whole(&[p.kind, p.year]).text(&p.date).text(&p.provider).whole(&[p.sequence]); }
        let mut records: Vec<_> = p.configuration.iter().filter(|c| p.configuration(&c.id).is_some_and(|last| std::ptr::eq(last, *c))).collect();
        records.sort_by(|a, b| a.id.cmp(&b.id));
        for c in records {
            out.line("configuration").whole(&[c.kind as i32]).text(&c.id);
            for v in &c.values { match v { Value::Text(t) => out.text(t), Value::List(l) => out.text(l.join(",")), Value::Number(x) => out.number(&[*x]), Value::Whole(n) => out.whole(&[*n]) }; }
        }
        for r in &p.ranges {
            out.line("range").date(r.date).number(&[r.time_of_flight]).whole(&[r.event]).text(&r.system).number(&[p.wavelength(r).unwrap_or(f64::NAN)]);
            match r.detail {
                Detail::Full { filter, channel, stop, amplitudes } => out.whole(&[filter, channel, stop]).whole(&amplitudes),
                Detail::Normal { window, count, rms, skew, kurtosis, peak, rate, channel, signal_to_noise } => out.number(&[window]).whole(&[count]).number(&[rms, skew, kurtosis, peak, rate]).whole(&[channel]).number(&[signal_to_noise]),
            };
        }
        for s in &p.supplements { out.line("supplement").date(s.date).text(&s.system).number(&s.values); }
        for w in p.weather.iter().copied().chain(dates.iter().filter_map(|&d| p.weather_at(d))) { out.line("weather").date(w.date).number(&[w.pressure, w.temperature, w.humidity]).whole(&[w.origin]); }
        for a in &p.angles { out.line("angles").date(a.date).number(&[a.azimuth, a.elevation]).whole(&[a.direction, a.origin]).text(a.refraction_corrected).number(&a.rates); }
        for c in &p.calibrations { out.calibration("calibration", c); }
        for c in &p.calibration_details { out.calibration("detail", c); }
        for s in &p.statistics { out.line("statistics").text(&s.system).number(&s.values).whole(&[s.quality]); }
    }
    out.0
}
