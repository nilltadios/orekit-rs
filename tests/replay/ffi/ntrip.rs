//! Streams of casters.
use super::ccsds::Text;
use super::crd::Lines;
use super::gnss_messages::values;
use super::Context;
use crate::gnss::ntrip::{fix, Client, Failure, Message, Proxy, Server, Service, SourceTable};
use crate::gnss::rtcm::{self, Content};
use std::collections::BTreeMap;
use super::slice;
use std::sync::{Arc, Mutex};
use std::time::Duration;

fn words<T>(x: &T) -> &[u64] { unsafe { slice::from_raw_parts((x as *const T).cast(), size_of::<T>() / 8) } }

fn message(m: &Message) -> String {
    let mut out = Lines::default();
    out.whole(&[m.number]).number(&values(m.number, &m.content)).text("orbit");
    match &m.content { Content::Ephemeris(e) => { out.whole(words(&e.broadcast)); } Content::Glonass(g) => { out.whole(words(&g.state)); } _ => {} }
    out.0
}

fn failure(f: &Failure) -> String {
    match f {
        Failure::Network(_) => "network".into(),
        Failure::Authentication => "authentication".into(),
        Failure::Refused(why) => format!("refused {}", why.as_deref().unwrap_or("null")),
        Failure::ContentType(t) => format!("type {}", t.as_deref().unwrap_or("null")),
        Failure::NoFlags => "no flags".into(),
        Failure::Table { line, text } => format!("table {line} {text}"),
        Failure::NoStreams => "no streams".into(),
        Failure::Started(mount) => format!("started {mount}"),
        Failure::NoFix => "no fix".into(),
        Failure::Message(rtcm::Failure::End) => "end".into(),
        Failure::Message(rtcm::Failure::Unknown(_)) => "unknown".into(),
        Failure::Message(f) => format!("{f:?}"),
        Failure::Thread(_) => "thread".into(),
    }
}

fn table(t: &SourceTable, out: &mut Lines) {
    out.line("table").text(&t.flags);
    for c in &t.casters {
        out.line("caster").text(&c.host).whole(&[c.port]).text(&c.identifier).text(&c.operator).text(c.takes_fix).text(&c.country).number(&[c.latitude, c.longitude]).text(&c.fallback.0).text(c.fallback.1).text(&c.misc);
    }
    for n in &t.networks {
        out.line("network").text(&n.identifier).text(&n.operator).text(n.authentication as i32).text(n.fees).text(&n.network_address).text(&n.stream_address).text(&n.registration_address).text(&n.misc);
    }
    for s in &t.streams {
        out.line("stream").text(&s.mount).text(&s.identifier).text(s.format as i32);
        for (name, interval) in &s.messages { out.text(name).text(interval.unwrap_or(-1)); }
        out.text(s.carrier as i32);
        for x in &s.systems { out.text(*x as i32); }
        out.text(&s.network).text(&s.country).number(&[s.latitude, s.longitude]).text(s.needs_fix).text(s.networked).text(&s.generator).text(&s.compression).text(s.authentication as i32).text(s.fees).whole(&[s.rate]).text(&s.misc);
    }
}

/// Does what the lines of `text` say, whose words are separated by tabs, and gives what comes of it as text, as `orekit_rs_crd` does: `server` with host, port, timeout (ms), `proxy` with kind (1 HTTP, 2 SOCKS),
/// host and port, `secret` with name and password, `retries` with delay (s), factor and their number, `empty` to skip empty frames, `fix` with seven numbers, `observe` with the name of the observer, the
/// number of the messages and the mount point if it is only one, `table`, `start` with mount point, service (1 for the IGS), whether a fix is needed and whether unknown messages are skipped, `wait` for the end
/// of all streams, `stop` with the time that it may take (ms), and `check`. What observers hear is given after the rest, by their names and the mount points.
/// # Safety
/// `text` must point to `len` bytes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_ntrip(ctx: &Context, text: *const u8, len: usize) -> *mut Text {
    let text = String::from_utf8_lossy(unsafe { slice::from_raw_parts(text, len) });
    Box::into_raw(Box::new(session(ctx, &text).ok_or_else(|| "wrong line".into())))
}

fn session(ctx: &Context, text: &str) -> Option<String> {
    let rollover = ctx.earth.eop.entries().last().map(|e| crate::time::Scale::Utc(&ctx.earth.utc).to_date_time(e.date).date.j2000_day());
    let mut client = Client::new(Server::new(""), ctx.earth.utc.clone(), rollover);
    let heard = Arc::new(Mutex::new(BTreeMap::<String, String>::new()));
    let mut out = Lines::default();
    for line in text.lines() {
        let words: Vec<&str> = line.split('\t').collect();
        let word = |i: usize| words.get(i).copied();
        let mut end = |name: &str, r: Result<(), Failure>| { out.line(name).text(r.map_or_else(|f| failure(&f), |()| "good".into())); };
        match words[0] {
            "server" => { client.server.host = word(1)?.into(); client.server.port = word(2)?.parse().ok()?; client.server.timeout = Duration::from_millis(word(3)?.parse().ok()?); }
            "proxy" => { let place = (word(2)?.to_string(), word(3)?.parse().ok()?); client.server.proxy = if word(1)? == "1" { Proxy::Http(place.0, place.1) } else { Proxy::Socks(place.0, place.1) }; }
            "secret" => client.server.credentials = Some((word(1)?.into(), word(2)?.into())),
            "retries" => (client.retries.delay, client.retries.factor, client.retries.most) = (word(1)?.parse().ok()?, word(2)?.parse().ok()?, word(3)?.parse().ok()?),
            "empty" => client.skip_empty = true,
            "fix" => {
                let x = |i| word(i).and_then(|w| w.parse::<f64>().ok());
                let (hour, minute, second, place, height) = (word(1)?.parse().ok()?, word(2)?.parse().ok()?, x(3)?, [x(4)?, x(5)?, x(6)?], x(7)?);
                client.set_fix(hour, minute, second, place, height);
                out.line("fix").text(fix(hour, minute, second, place, height));
            }
            "observe" => {
                let (heard, name) = (heard.clone(), word(1)?.to_string());
                client.observe(word(2)?.parse().ok()?, word(3), move |mount, m| heard.lock().unwrap().entry(format!("{name} {mount}")).or_default().push_str(&message(m)));
            }
            "table" => match client.source_table() { Ok(t) => table(t, &mut out), Err(f) => { out.line("table").text(failure(&f)); } },
            "start" => { let r = client.start(word(1)?, if word(2)? == "1" { Service::Igs } else { Service::Rtcm }, word(3)? == "1", word(4)? == "1"); end("start", r); }
            "wait" => while client.is_running() { std::thread::sleep(Duration::from_millis(1)); },
            "stop" => { let r = client.stop(Duration::from_millis(word(1)?.parse().ok()?)); end("stop", r); }
            "check" => { let r = client.check(); end("check", r); }
            _ => return None,
        }
    }
    for (name, all) in heard.lock().unwrap().iter() { out.line("heard").text(name).text(all); }
    Some(out.0)
}
