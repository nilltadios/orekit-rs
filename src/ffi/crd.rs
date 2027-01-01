//! Laser ranging data and ORBEX files.
use super::ccsds::Text;
use super::Context;
use crate::errors::Error;
use crate::orbex::Orbex;
use crate::reading::Reading;
use crate::crd::{Calibration, Crd, Detail, Value};
use crate::time::{Epoch, Utc};
use super::slice;

/// Lines of values between bars, numbers and dates by their bits.
#[derive(Default)]
pub(super) struct Lines(pub(super) String);

impl Lines {
    pub(super) fn line(&mut self, name: &str) -> &mut Self { self.0.push('\n'); self.0.push_str(name); self }
    pub(super) fn text(&mut self, t: impl std::fmt::Display) -> &mut Self { self.0.push_str(&format!("|{t}")); self }
    pub(super) fn whole(&mut self, all: &[impl std::fmt::Display]) -> &mut Self { for n in all { self.text(n); } self }
    pub(super) fn number(&mut self, all: &[f64]) -> &mut Self { for x in all { self.text(if x.is_nan() { "NaN".into() } else { format!("{:x}", x.to_bits()) }); } self }
    pub(super) fn date(&mut self, d: Epoch) -> &mut Self { self.text(d.0.seconds).text(d.0.attos) }
    fn calibration(&mut self, name: &str, c: &Calibration) { self.line(name).date(c.date).whole(&[c.data]).text(&c.system).whole(&c.points).number(&c.values).whole(&c.kinds).whole(&[c.span]).number(&[c.rate]); }
}

/// Reads a file of laser ranging data and gives all its values, and its records written again, as text, or an error, to be read with `orekit_rs_ccsds_text_length` and `orekit_rs_ccsds_text_take`. The weather is also given at
/// `n` dates for each pass.
/// # Safety
/// `text` must point to `len` bytes and `dates` to `n` dates.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_crd(ctx: &Context, text: *const u8, len: usize, n: usize, dates: *const Epoch) -> *mut Text {
    unsafe { orekit_rs_crd_weather(ctx, text, len, n, dates, false) }
}

/// As in [`orekit_rs_crd`], optionally keeping a weather reader for each pass.
/// # Safety
/// The same pointers and lengths as in [`orekit_rs_crd`].
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_crd_weather(ctx: &Context, text: *const u8, len: usize, n: usize, dates: *const Epoch, reuse: bool) -> *mut Text {
    let (bytes, dates) = unsafe { (slice::from_raw_parts(text, len), slice::from_raw_parts(dates, n)) };
    Box::into_raw(Box::new(Crd::parse(&String::from_utf8_lossy(bytes), &ctx.earth.utc).and_then(|crd| write(&crd, dates, &ctx.earth.utc, reuse)).map_err(super::errors::said)))
}

fn write(crd: &Crd, dates: &[Epoch], utc: &Utc, reuse: bool) -> Result<String, Error> {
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
        for c in p.configurations() {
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
        let mut reader = p.meteo();
        let requests = dates.iter().filter_map(|&d| if reuse { reader.at(d) } else { p.weather_at(d) });
        for w in p.weather.iter().copied().chain(requests) { out.line("weather").date(w.date).number(&[w.pressure, w.temperature, w.humidity]).whole(&[w.origin]); }
        for a in &p.angles { out.line("angles").date(a.date).number(&[a.azimuth, a.elevation]).whole(&[a.direction, a.origin]).text(a.refraction_corrected).number(&a.rates); }
        for c in &p.calibrations { out.calibration("calibration", c); }
        for c in &p.calibration_details { out.calibration("detail", c); }
        for s in &p.statistics { out.line("statistics").text(&s.system).number(&s.values).whole(&[s.quality]); }
        let systems = p.configurations().into_iter().filter(|c| c.kind == 0).map(|c| Some(c.id.as_str()));
        for (id, system) in std::iter::once(None).chain(systems).filter_map(|id| Some((id, p.system(id)?))) {
            out.line("system").text(&system.id);
            for kind in 1..8 { out.text(p.component(system, kind).map_or("", |c| &c.id)); }
            if let Some(s) = p.statistics_of(id.map(str::to_uppercase).as_deref()) { out.number(&s.values); }
            for details in [false, true] { for c in p.calibrations_of(id, details).unwrap_or_default() { out.date(c.date); } out.text(""); }
        }
        for line in p.records(utc)? { out.line("record").text(line); }
    }
    Ok(out.0)
}

/// Reads an ORBEX file and gives all its values as text, or an error, as `orekit_rs_crd` does. The satellites are sorted by their names.
/// # Safety
/// `text` must point to `len` bytes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_orbex(ctx: &Context, text: *const u8, len: usize, how: Option<&mut Reading>) -> *mut Text {
    let mut strict = Reading::strict();
    let text = String::from_utf8_lossy(unsafe { slice::from_raw_parts(text, len) });
    Box::into_raw(Box::new(Orbex::read(&text, &ctx.earth.utc, how.unwrap_or(&mut strict)).map(|f| write_orbex(&f)).map_err(super::errors::said)))
}

fn write_orbex(file: &Orbex) -> String {
    let mut out = Lines::default();
    out.line("version").number(&[file.version, file.interval]);
    let mut description: Vec<_> = file.description.iter().filter(|d| !d.0.contains("DATE") && !d.0.ends_with("_TIME") && !d.0.ends_with("UNITS") && d.0 != "EPOCH_INTERVAL").collect();
    description.sort();
    for (name, value) in description { out.line(name).text(value.split_whitespace().collect::<Vec<_>>().join(" ")); }
    for (name, date) in [("created", file.created), ("start", file.start), ("end", file.end)] { if let Some(date) = date { out.line(name).date(date); } }
    let mut satellites: Vec<_> = file.satellites.iter().collect();
    satellites.sort_by_key(|s| s.id.to_string());
    for s in satellites {
        out.line("satellite").text(s.id).text(&s.description);
        for p in &s.orbit { out.line("state").date(p.date).number(&p.position).number(&p.velocity.unwrap_or_default()); }
        for c in &s.clock { out.line("clock").date(c.date).number(&[c.offset, c.rate.unwrap_or(0.0)]); }
        for (date, q) in &s.attitude { out.line("attitude").date(*date).number(&[q.q0, q.q1, q.q2, q.q3]); }
    }
    out.0
}
