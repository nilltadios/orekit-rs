//! The little of HTTP that casters need: one GET for each connection, with the answers understood as Java's `HttpURLConnection` does.
use super::{Proxy, Server};
use crate::errors::{Error, Orekit};
use std::io::{self, BufRead, BufReader, Read, Write};
use std::net::{SocketAddr, TcpStream, ToSocketAddrs};

/// The network gives up, or the caster says something that ends the request.
pub(super) enum Trouble { Network(io::Error), Failure(Error) }

impl From<io::Error> for Trouble { fn from(e: io::Error) -> Self { Self::Network(e) } }
impl From<Error> for Trouble { fn from(f: Error) -> Self { Self::Failure(f) } }

impl Trouble {
    pub fn is_timeout(&self) -> bool { matches!(self, Self::Network(e) if matches!(e.kind(), io::ErrorKind::WouldBlock | io::ErrorKind::TimedOut)) }
    /// The error for what was asked for: `CANNOT_PARSE_SOURCETABLE` or `CANNOT_PARSE_GNSS_DATA`. What the system says about the network is a part that the message does not show.
    pub fn failure(self, message: Orekit, host: &str) -> Error { match self { Self::Network(e) => Error::new(message, [host.into(), e.to_string().into()]), Self::Failure(f) => f } }
}

fn cut_off() -> io::Error { io::Error::new(io::ErrorKind::UnexpectedEof, "the answer ends too early") }

/// What is left of an answer.
enum Left { UntilClosed, Bytes(u64), /** So many bytes of a chunk, and whether it is the first one. */ Chunk(u64, bool), Nothing }

pub(super) struct Body { stream: BufReader<TcpStream>, left: Left }

impl Body {
    /// The length of the next chunk.
    fn chunk(&mut self, first: bool) -> io::Result<u64> {
        if !first && !line(&mut self.stream)?.ok_or_else(cut_off)?.is_empty() { return Err(io::Error::new(io::ErrorKind::InvalidData, "a chunk is longer than it says")); }
        let size = line(&mut self.stream)?.ok_or_else(cut_off)?;
        let size = u64::from_str_radix(size.split(';').next().unwrap_or("").trim(), 16).map_err(|_| io::Error::new(io::ErrorKind::InvalidData, "wrong size of a chunk"))?;
        if size == 0 { while !line(&mut self.stream)?.ok_or_else(cut_off)?.is_empty() {} }
        Ok(size)
    }
}

impl Read for Body {
    fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
        if let Left::Chunk(0, first) = self.left { self.left = match self.chunk(first)? { 0 => Left::Nothing, n => Left::Chunk(n, false) }; }
        let (Left::Bytes(left) | Left::Chunk(left, _)) = &mut self.left else { return if matches!(self.left, Left::Nothing) { Ok(0) } else { self.stream.read(out) } };
        if *left == 0 || out.is_empty() { return Ok(0); }
        let most = out.len().min(usize::try_from(*left).unwrap_or(usize::MAX));
        let n = self.stream.read(&mut out[..most])?;
        if n == 0 { return Err(cut_off()); }
        *left -= n as u64;
        Ok(n)
    }
}

/// A line of a header without its end; `None` where there are no more bytes.
fn line(stream: &mut impl BufRead) -> io::Result<Option<String>> {
    let mut bytes = Vec::new();
    // nobody sends longer lines
    if stream.take(1 << 16).read_until(b'\n', &mut bytes)? == 0 { return Ok(None); }
    let text = bytes.strip_suffix(b"\n").unwrap_or(&bytes);
    Ok(Some(String::from_utf8_lossy(text.strip_suffix(b"\r").unwrap_or(text)).into_owned()))
}

pub(super) struct Answer {
    /// `None` if it does not begin like HTTP 1.
    code: Option<u32>,
    reason: Option<String>,
    headers: Vec<(String, String)>,
    pub body: Body,
}

impl Answer {
    /// The last one counts.
    pub fn header(&self, name: &str) -> Option<&str> { self.headers.iter().rev().find(|h| h.0.eq_ignore_ascii_case(name)).map(|h| h.1.as_str()) }

    /// Refuses all but the wanted kind of data. `asked` is who may want a password, and `host` the caster.
    pub fn of_type(self, wanted: &str, asked: &str, host: &str) -> Result<Self, Error> {
        let text = |s: Option<&str>| s.unwrap_or("null").into();
        match self.code {
            Some(200) => {}
            Some(401) => return Err(Error::new(Orekit::FailedAuthentication, [asked.into()])),
            _ => return Err(Error::new(Orekit::ConnectionError, [host.into(), text(self.reason.as_deref())])),
        }
        match self.header("Content-Type") { Some(t) if t == wanted => Ok(self), other => Err(Error::new(Orekit::UnexpectedContentType, [text(other)])) }
    }
}

impl Server {
    /// Asks for what is at a mount point, or for the source table if its name is empty.
    pub(super) fn get(&self, mount: &str, extra: &[(&str, &str)]) -> Result<Answer, Trouble> {
        let answer = self.ask(mount, extra)?;
        let Some((user, password)) = self.credentials.as_ref().filter(|_| answer.code == Some(401)) else { return Ok(answer) };
        if !answer.headers.iter().any(|(name, value)| name.eq_ignore_ascii_case("WWW-Authenticate") && value.get(..5).is_some_and(|s| s.eq_ignore_ascii_case("Basic"))) { return Ok(answer); }
        let secret = format!("Basic {}", base64(&latin(&format!("{user}:{password}"))));
        self.ask(mount, &[extra, &[("Authorization", secret.as_str())]].concat())
    }

    /// The host as it is in addresses of the web.
    pub(super) fn address(&self) -> String { if self.host.contains(':') { format!("[{}]", self.host) } else { self.host.clone() } }

    fn ask(&self, mount: &str, extra: &[(&str, &str)]) -> Result<Answer, Trouble> {
        let (place, path) = (format!("{}:{}", self.address(), self.port), format!("/{}", quoted(mount)));
        let target = if matches!(self.proxy, Proxy::Http(..)) { format!("http://{place}{path}") } else { path };
        let mut request = format!("GET {target} HTTP/1.1\r\n");
        let usual = [("Ntrip-Version", "Ntrip/2.0"), ("User-Agent", "NTRIP orekit/11.0"), ("Connection", "close"), ("Host", place.as_str()), ("Accept", "*/*")];
        for (name, value) in usual.iter().chain(extra) { request.extend([*name, ": ", *value, "\r\n"]); }
        request.push_str("\r\n");
        // as Java, asks once more if there is no answer at all
        self.send(&request).or_else(|e| if matches!(&e, Trouble::Network(e) if e.kind() == io::ErrorKind::UnexpectedEof) { self.send(&request) } else { Err(e) })
    }

    fn send(&self, request: &str) -> Result<Answer, Trouble> {
        let mut stream = self.connect()?;
        stream.write_all(request.as_bytes())?;
        let mut stream = BufReader::new(stream);
        loop {
            let status = line(&mut stream)?.ok_or_else(cut_off)?;
            if status.len() < 7 { return Err(cut_off().into()); }
            if !status.starts_with("HTTP/1.") {
                return Ok(Answer { code: None, reason: None, headers: Vec::new(), body: Body { stream, left: Left::UntilClosed } });
            }
            let mut parts = status.splitn(3, ' ');
            let (code, reason) = (parts.nth(1).and_then(|c| c.parse().ok()), parts.next().map(|r| r.trim_end().to_string()));
            let mut headers: Vec<(String, String)> = Vec::new();
            while let Some(text) = line(&mut stream)?.filter(|l| !l.is_empty()) {
                if text.starts_with([' ', '\t']) && let Some(last) = headers.last_mut() { last.1 += &text; }
                // Java does not cut blanks off a name
                else if let Some((name, value)) = text.split_once(':') { headers.push((name.to_string(), value.trim().to_string())); }
            }
            if code == Some(100) { continue; }
            let mut answer = Answer { code, reason, headers, body: Body { stream, left: Left::UntilClosed } };
            if answer.header("Transfer-Encoding").is_some_and(|t| t.eq_ignore_ascii_case("chunked")) { answer.body.left = Left::Chunk(0, true); }
            else if let Some(n) = answer.header("Content-Length").and_then(|n| n.parse().ok()) { answer.body.left = Left::Bytes(n); }
            return Ok(answer);
        }
    }

    fn connect(&self) -> Result<TcpStream, Trouble> {
        let (Proxy::Http(host, port) | Proxy::Socks(host, port)) = &self.proxy else { return Ok(self.open((self.host.as_str(), self.port).to_socket_addrs()?, &self.host)?) };
        let places = (host.as_str(), *port).to_socket_addrs().map_err(|_| Error::new(Orekit::UnknownHost, [host.as_str().into()]))?;
        let mut stream = self.open(places, host)?;
        if let Proxy::Socks(..) = self.proxy {
            // version 5 without a password, the name is resolved by the proxy
            stream.write_all(&[5, 1, 0])?;
            let mut said = [0; 2];
            stream.read_exact(&mut said)?;
            let name = self.host.as_bytes();
            let refused = || io::Error::new(io::ErrorKind::ConnectionRefused, "refused by the proxy");
            if said != [5, 0] { return Err(refused().into()); }
            stream.write_all(&[&[5, 1, 0, 3, u8::try_from(name.len()).map_err(|_| refused())?], name, &self.port.to_be_bytes()].concat())?;
            let mut said = [0; 5];
            stream.read_exact(&mut said)?;
            if said[1] != 0 { return Err(refused().into()); }
            // the address at which the proxy speaks, whose first byte has been read, and its port
            let rest = match said[3] { 1 => 3, 4 => 15, _ => said[4] as usize } + 2;
            stream.read_exact(&mut vec![0; rest])?;
        }
        Ok(stream)
    }

    fn open(&self, places: impl Iterator<Item = SocketAddr>, host: &str) -> io::Result<TcpStream> {
        let limit = Some(self.timeout).filter(|t| !t.is_zero());
        let mut last = io::Error::new(io::ErrorKind::NotFound, format!("unknown host {host}"));
        for address in places {
            match limit.map_or_else(|| TcpStream::connect(address), |t| TcpStream::connect_timeout(&address, t)) {
                Ok(stream) => { stream.set_read_timeout(limit)?; return Ok(stream); }
                Err(e) => last = e,
            }
        }
        Err(last)
    }
}

/// A path as `java.net.URI` writes it.
fn quoted(path: &str) -> String {
    let mut out = String::new();
    for b in path.bytes() { if b.is_ascii_alphanumeric() || b"-_.!~*'():@&=+$,;/".contains(&b) { out.push(b as char); } else { out += &format!("%{b:02X}"); } }
    out
}

/// In ISO 8859-1, which Java uses for names and passwords.
fn latin(text: &str) -> Vec<u8> { text.chars().map(|c| u8::try_from(c).unwrap_or(b'?')).collect() }

fn base64(bytes: &[u8]) -> String {
    const LETTERS: &[u8; 64] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    let mut out = String::new();
    for three in bytes.chunks(3) {
        let n = (0..3).fold(0, |n, i| n << 8 | three.get(i).copied().unwrap_or(0) as usize);
        for i in 0..4 { out.push(if i <= three.len() { LETTERS[n >> (18 - 6 * i) & 63] as char } else { '=' }); }
    }
    out
}

#[cfg(test)]
mod tests {
    #[test]
    fn secrets_and_paths() {
        assert_eq!(["", "f", "fo", "foo", "user:p\u{e4}ss"].map(|s| super::base64(s.as_bytes())), ["", "Zg==", "Zm8=", "Zm9v", "dXNlcjpww6Rzcw=="]);
        assert_eq!(super::quoted("RTCM 3%/a?b"), "RTCM%203%25/a%3Fb");
    }
}
