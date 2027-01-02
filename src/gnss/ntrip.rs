//! Messages from casters on the network (NTRIP), as Orekit's `NtripClient` and `StreamMonitor` get them: the source table of a caster, and any number of its streams at the same time,
//! whose messages go to observers.
//!
//! ```no_run
//! use orekit_rs::gnss::ntrip::{Client, Server, Service};
//! # fn run(utc: orekit_rs::time::Utc) -> Result<(), orekit_rs::gnss::ntrip::Failure> {
//! let mut client = Client::new(Server::new("caster.example"), utc, None);
//! for stream in &client.source_table()?.streams { println!("{}", stream.mount); }
//! client.observe(1019, None, |mount, message| println!("{mount}: {}", message.number));
//! client.start("RTCM3EPH", Service::Rtcm, false, true)?;
//! std::thread::sleep(std::time::Duration::from_secs(60));
//! client.stop(std::time::Duration::from_secs(1))
//! # }
//! ```
//!
//! Connections are not encrypted, as in Orekit.
use super::frames::Frames;
use super::rtcm::{self, Content};
use crate::ephemeris::push_fixed;
use crate::math::fast::{rint, to_degrees};
use crate::time::Utc;
use std::collections::BTreeMap;
use std::io::{BufRead, BufReader, Read};
use std::sync::{Arc, Condvar, Mutex, MutexGuard, PoisonError};
use std::time::{Duration, Instant};

mod http;
pub mod table;
use http::Trouble;
pub use table::SourceTable;

/// Why there is no source table, or no stream any more.
#[derive(Clone, Debug, PartialEq)]
pub enum Failure {
    /// The caster cannot be reached, or stops in the middle of an answer; what the system says.
    Network(String),
    /// It wants another name or password, or one at all.
    Authentication,
    /// It answers something else than the data, for instance that there is no such mount point.
    Refused(Option<String>),
    /// It sends another type of data; which one.
    ContentType(Option<String>),
    /// The source table does not say what the caster can do.
    NoFlags,
    /// This line of the source table cannot be read.
    Table { line: usize, text: String },
    /// The caster has no streams at all.
    NoStreams,
    /// This mount point has been started before.
    Started(String),
    /// The stream needs a position, see [`Client::set_fix`].
    NoFix,
    /// A message cannot be read.
    Message(rtcm::Failure),
    /// No thread can be started for it; what the system says.
    Thread(String),
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Proxy { None, /** Name and port. */ Http(String, u16), /** Version 5, without a password. */ Socks(String, u16) }

/// Where the caster is, and how to talk to it.
#[derive(Clone, Debug)]
pub struct Server {
    pub host: String,
    pub port: u16,
    /// For connecting and for each piece of an answer; zero for no limit.
    pub timeout: Duration,
    pub proxy: Proxy,
    /// Name and password, which are sent unencrypted if the caster asks for them (basic authentication). Java programs give them to `Authenticator.setDefault`.
    pub credentials: Option<(String, String)>,
}

impl Server {
    /// Orekit's usual port 2101 and ten seconds.
    pub fn new(host: &str) -> Self { Self { host: host.into(), port: 2101, timeout: Duration::from_secs(10), proxy: Proxy::None, credentials: None } }

    pub fn source_table(&self) -> Result<SourceTable, Failure> {
        let answer = self.get("", &[]).map_err(Trouble::failure)?.of_type("gnss/sourcetable")?;
        let mut table = SourceTable { flags: answer.header("Ntrip-Flags").ok_or(Failure::NoFlags)?.to_string(), ..SourceTable::default() };
        let (mut lines, mut bytes, mut n) = (BufReader::new(answer.body), Vec::new(), 0);
        while lines.read_until(b'\n', &mut bytes).map_err(|e| Trouble::from(e).failure())? > 0 {
            for line in super::Lines(&String::from_utf8_lossy(&bytes)) {
                n += 1;
                if table.add(n, line)? { return Ok(table); }
            }
            bytes.clear();
        }
        Ok(table)
    }
}

/// When a stream that ended or was silent for too long is asked for again.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Retries {
    /// Seconds before the first time.
    pub delay: f64,
    /// Each further time comes later by this factor.
    pub factor: f64,
    /// How often one stream is asked for without getting any bytes.
    pub most: u32,
}

impl Default for Retries { fn default() -> Self { Self { delay: 1.0, factor: 1.5, most: 20 } } }

/// Whose messages a stream has.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Service { Rtcm, /** The state space representation of the IGS. */ Igs }

impl Service {
    /// The number of a message without its frame, if it is one of those that can be read.
    pub fn number(self, data: &[u8]) -> Result<i32, rtcm::Failure> { if self == Self::Igs { rtcm::igs_number(data) } else { rtcm::rtcm_number(data) } }

    /// Reads a message without its frame; `rollover` as in [`Content::rtcm`].
    pub fn read(self, data: &[u8], utc: &Utc, rollover: Option<i32>) -> Result<Message, rtcm::Failure> {
        let (number, content) = if self == Self::Igs { Content::igs(data)? } else { Content::rtcm(data, utc, rollover)? };
        Ok(Message { number, content })
    }
}

#[derive(Clone, Debug)]
pub struct Message { pub number: i32, pub content: Content }

/// Gets the mount point and the message, in the thread of the stream.
type Observer = Arc<dyn Fn(&str, &Message) + Send + Sync>;

/// Who looks at the messages of a stream, by their numbers, with 0 for all; and the last message for each number.
#[derive(Default)]
struct Board { observers: BTreeMap<i32, Vec<Observer>>, last: BTreeMap<i32, Arc<Message>> }

#[derive(Default)]
struct Condition { stop: bool, done: bool, failure: Option<Failure> }

/// What the thread of a stream shares with the client.
struct Monitor { mount: String, board: Mutex<Board>, condition: Mutex<Condition>, change: Condvar }

/// What a panic of an observer leaves behind is as good as before.
fn locked<T>(m: &Mutex<T>) -> MutexGuard<'_, T> { m.lock().unwrap_or_else(PoisonError::into_inner) }

impl Monitor {
    fn observe(&self, number: i32, observer: Observer) {
        let mut board = locked(&self.board);
        if let Some(last) = board.last.get(&number) { observer(&self.mount, last); }
        board.observers.entry(number).or_default().push(observer);
    }

    fn tell(&self, message: Message) {
        let mut board = locked(&self.board);
        let message = Arc::new(message);
        for number in [0, message.number] {
            board.last.insert(number, message.clone());
            for observer in board.observers.get(&number).into_iter().flatten() { observer(&self.mount, &message); }
        }
    }

    fn is_stopped(&self) -> bool { locked(&self.condition).stop }

    /// Waits for some time, or until it is stopped or done.
    fn wait(&self, time: Duration, end: impl Fn(&Condition) -> bool) {
        drop(self.change.wait_timeout_while(locked(&self.condition), time, |c| !end(c)));
    }

    fn change(&self, how: impl FnOnce(&mut Condition)) {
        how(&mut locked(&self.condition));
        self.change.notify_all();
    }
}

/// What the thread of a stream has for itself.
struct Reader {
    server: Server, retries: Retries, service: Service, utc: Arc<Utc>, rollover: Option<i32>,
    fix: Option<Arc<Mutex<Option<String>>>>,
    skip_unknown: bool, skip_empty: bool,
    monitor: Arc<Monitor>,
}

impl Reader {
    fn run(&self) -> Result<(), Failure> {
        // as in Orekit, messages for which nobody asked before the start are not read later either
        let wanted: Vec<i32> = locked(&self.monitor.board).observers.keys().copied().collect();
        let (mut tries, mut delay) = (0, self.retries.delay);
        while tries < self.retries.most {
            let ended = self.connected(&wanted, || (tries, delay) = (0, self.retries.delay));
            match ended { Ok(true) => return Ok(()), Err(e) if !e.is_timeout() => return Err(e.failure()), _ => {} }
            self.monitor.wait(Duration::from_millis(rint(delay * 1000.0) as u64), |c| c.stop);
            if self.monitor.is_stopped() { return Ok(()); }
            tries += 1;
            delay *= self.retries.factor;
        }
        Ok(())
    }

    /// Reads until the caster ends the stream, or, which gives true, somebody stops it.
    fn connected(&self, wanted: &[i32], mut alive: impl FnMut()) -> Result<bool, Trouble> {
        let fix = self.fix.as_ref().map(|fix| locked(fix).clone().ok_or(Failure::NoFix)).transpose()?;
        let extra: Vec<_> = fix.iter().map(|fix| ("Ntrip-GGA", fix.as_str())).collect();
        let mut body = self.server.get(&self.monitor.mount, &extra)?.of_type("gnss/data")?.body;
        let (mut bytes, mut piece) = (Vec::new(), [0; 4096]);
        loop {
            let n = body.read(&mut piece)?;
            if n == 0 { return Ok(false); }
            alive();
            if self.monitor.is_stopped() { return Ok(true); }
            bytes.extend_from_slice(&piece[..n]);
            let mut frames = Frames::new(&bytes);
            for data in frames.by_ref() { self.take(data, wanted).map_err(Failure::Message)?; }
            let used = frames.used();
            bytes.drain(..used);
        }
    }

    fn take(&self, data: &[u8], wanted: &[i32]) -> Result<(), rtcm::Failure> {
        if data.is_empty() && self.skip_empty { return Ok(()); }
        let number = match self.service.number(data) { Err(rtcm::Failure::Unknown(_)) if self.skip_unknown => return Ok(()), number => number? };
        if wanted.contains(&0) || wanted.contains(&number) { self.monitor.tell(self.service.read(data, &self.utc, self.rollover)?); }
        Ok(())
    }
}

/// Gets messages from a caster. Each stream has its own thread, in which the observers are called.
pub struct Client {
    pub server: Server,
    /// For the streams that are started from now on.
    pub retries: Retries,
    /// Casters send frames without a message to keep a connection open. Each of them ends a stream in Orekit (F304) and, unless this is set, here.
    pub skip_empty: bool,
    utc: Arc<Utc>,
    rollover: Option<i32>,
    fix: Arc<Mutex<Option<String>>>,
    table: Option<SourceTable>,
    observers: Vec<(i32, Option<String>, Observer)>,
    monitors: Vec<Arc<Monitor>>,
}

impl Client {
    /// `rollover` tells cycles of week numbers, see [`GnssDate::new`](super::GnssDate::new).
    pub fn new(server: Server, utc: Utc, rollover: Option<i32>) -> Self {
        Self { server, retries: Retries::default(), skip_empty: false, utc: utc.into(), rollover, fix: Arc::default(), table: None, observers: Vec::new(), monitors: Vec::new() }
    }

    /// The source table, which is asked for only once.
    pub fn source_table(&mut self) -> Result<&SourceTable, Failure> {
        let table = match self.table.take() { Some(table) => table, None => self.server.source_table()? };
        Ok(self.table.insert(table))
    }

    /// The position of the receiver (radians, m) at a time of the day, for streams that need it. Streams send it whenever they connect.
    pub fn set_fix(&self, hour: i32, minute: i32, second: f64, [latitude, longitude, altitude]: [f64; 3], undulation: f64) {
        *locked(&self.fix) = Some(fix(hour, minute, second, [latitude, longitude, altitude], undulation));
    }

    /// Has a function called for all messages with a number, or for all if it is 0, of one mount point or of all. It hears at once of the last such message of streams that run, but of a number that nobody
    /// had asked for when a stream was started it does not hear, as in Orekit.
    pub fn observe(&mut self, number: i32, mount: Option<&str>, observer: impl Fn(&str, &Message) + Send + Sync + 'static) {
        let observer: Observer = Arc::new(observer);
        for m in self.monitors.iter().filter(|m| mount.is_none_or(|mount| mount == m.mount)) { m.observe(number, observer.clone()); }
        self.observers.push((number, mount.map(str::to_string), observer));
    }

    /// Starts to read the stream of a mount point. If it is not to skip messages that are unknown here, the first of them ends it.
    pub fn start(&mut self, mount: &str, service: Service, needs_fix: bool, skip_unknown: bool) -> Result<(), Failure> {
        // Orekit has one thread for each stream of the table, and none is an error
        if self.monitors.is_empty() && self.source_table()?.streams.is_empty() { return Err(Failure::NoStreams); }
        if self.monitors.iter().any(|m| m.mount == mount) { return Err(Failure::Started(mount.to_string())); }
        let monitor = Arc::new(Monitor { mount: mount.to_string(), board: Mutex::default(), condition: Mutex::default(), change: Condvar::new() });
        for (number, of, observer) in &self.observers { if of.as_deref().is_none_or(|of| of == mount) { monitor.observe(*number, observer.clone()); } }
        let reader = Reader { server: self.server.clone(), retries: self.retries, service, utc: self.utc.clone(), rollover: self.rollover, fix: needs_fix.then(|| self.fix.clone()), skip_unknown,
            skip_empty: self.skip_empty, monitor: monitor.clone() };
        self.monitors.push(monitor);
        std::thread::Builder::new().name(format!("ntrip {mount}")).spawn(move || {
            let failure = reader.run().err();
            reader.monitor.change(|c| (c.done, c.failure) = (true, failure));
        }).map(drop).map_err(|e| Failure::Thread(e.to_string()))
    }

    /// The failure of a stream that ended with one, if there is any.
    pub fn check(&self) -> Result<(), Failure> { self.monitors.iter().find_map(|m| locked(&m.condition).failure.clone()).map_or(Ok(()), Err) }

    /// Whether a stream still runs.
    pub fn is_running(&self) -> bool { self.monitors.iter().any(|m| !locked(&m.condition).done) }

    /// Ends all streams and waits for them, at most so long: one that waits for its caster ends when something comes. Gives the failure of a stream, if there is any.
    pub fn stop(&mut self, time: Duration) -> Result<(), Failure> {
        for m in &self.monitors { m.change(|c| c.stop = true); }
        let end = Instant::now() + time;
        for m in &self.monitors { m.wait(end.saturating_duration_since(Instant::now()), |c| c.done); }
        self.check()
    }
}

impl Drop for Client { fn drop(&mut self) { for m in &self.monitors { m.change(|c| c.stop = true); } } }

/// The sentence GPGGA of NMEA 0183 for a position, with a fix by four satellites.
pub fn fix(hour: i32, minute: i32, second: f64, [latitude, longitude, altitude]: [f64; 3], undulation: f64) -> String {
    let fixed = |x: f64, width: usize, places: usize| {
        let mut out = String::new();
        push_fixed(&mut out, x, 0, places);
        // zeros go after the sign, and only before digits
        let (sign, digits) = out.strip_prefix('-').map_or(("", out.as_str()), |d| ("-", d));
        if x.is_finite() { format!("{sign}{digits:0>rest$}", rest = width.saturating_sub(sign.len())) } else { format!("{out:>width$}") }
    };
    let angle = |angle: f64, width: usize, [plus, minus]: [char; 2]| {
        let degrees = to_degrees(angle).abs();
        let whole = degrees.floor() as i32;
        format!("{whole:0width$}{},{}", fixed(60.0 * (degrees - whole as f64), 7, 4), if angle >= 0.0 { plus } else { minus })
    };
    let text = format!("GPGGA,{hour:02}{minute:02}{},{},{},1,04,1.0,{},M,{},M,,", fixed(second, 6, 3), angle(latitude, 2, ['N', 'S']), angle(longitude, 2, ['E', 'W']), fixed(altitude, 0, 1), fixed(undulation, 0, 1));
    let sum = text.bytes().fold(0, |sum, b| sum ^ b);
    format!("${text}*{sum:02X}")
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A stream that ends with a failure soon after it was told to is waited for.
    #[test]
    fn the_end_of_a_stream_is_waited_for() {
        let utc = Utc::parse_tai_utc_dat(" 1972 JAN  1 =JD 2441317.5  TAI-UTC=  10.0       S + (MJD - 41317.) X 0.0      S").unwrap();
        let mut client = Client::new(Server::new("nowhere"), utc, None);
        let monitor = Arc::new(Monitor { mount: "one".into(), board: Mutex::default(), condition: Mutex::default(), change: Condvar::new() });
        client.monitors.push(monitor.clone());
        let thread = std::thread::spawn(move || {
            monitor.wait(Duration::from_secs(60), |c| c.stop);
            std::thread::sleep(Duration::from_millis(50));
            monitor.change(|c| (c.done, c.failure) = (true, Some(Failure::NoStreams)));
        });
        assert!(matches!(client.stop(Duration::from_secs(60)), Err(Failure::NoStreams)));
        thread.join().unwrap();
    }

    #[test]
    fn what_is_usual() {
        let usual = Retries::default();
        assert_eq!((usual.delay, usual.factor, usual.most), (1.0, 1.5, 20));
        assert_eq!(Server::new("caster").port, 2101);
    }
}
