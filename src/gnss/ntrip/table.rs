//! What a caster offers: its source table.
use super::super::Lines;
use super::Failure;
use crate::ephemeris::number;
use crate::math::fast::to_radians;

/// The records of a caster, in their order.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct SourceTable {
    /// What the caster can do.
    pub flags: String,
    pub casters: Vec<Caster>,
    pub networks: Vec<Network>,
    pub streams: Vec<DataStream>,
}

/// Another caster.
#[derive(Clone, Debug, PartialEq)]
pub struct Caster {
    pub host: String, pub port: i32, pub identifier: String, pub operator: String,
    /// Whether it takes positions of receivers.
    pub takes_fix: bool,
    pub country: String,
    /// Radians.
    pub latitude: f64, pub longitude: f64,
    pub fallback: (String, i32),
    pub misc: String,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Network {
    pub identifier: String, pub operator: String, pub authentication: Authentication, pub fees: bool,
    pub network_address: String, pub stream_address: String, pub registration_address: String, pub misc: String,
}

/// A mount point.
#[derive(Clone, Debug, PartialEq)]
pub struct DataStream {
    pub mount: String, pub identifier: String, pub format: Format,
    /// Names or numbers of messages, and their intervals (s) if they are given.
    pub messages: Vec<(String, Option<i32>)>,
    pub carrier: Carrier,
    pub systems: Vec<Constellation>,
    pub network: String, pub country: String,
    /// Radians.
    pub latitude: f64, pub longitude: f64,
    /// Whether it needs the position of the receiver, see [`Client::set_fix`](super::Client::set_fix).
    pub needs_fix: bool,
    /// Whether it is made from several stations.
    pub networked: bool,
    pub generator: String, pub compression: String, pub authentication: Authentication, pub fees: bool,
    /// Bits per second.
    pub rate: i32,
    pub misc: String,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Authentication { None, Basic, Digest }

/// Whether there are phases of the carrier, on L1 or on both frequencies.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Carrier { No, L1, L1L2 }

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Constellation { Gps, Glonass, Galileo, Beidou, Qzss, Sbas, Irnss, /** Not given. */ None }

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Format { Rtcm2, Rtcm3, RtcmSapos, Cmr, CmrPlus, SaposAdv, Rtca, Raw, Rinex, Sp3, Binex }

impl Authentication { fn of(s: &str) -> Option<Self> { Some(match s { "N" => Self::None, "B" => Self::Basic, "D" => Self::Digest, _ => return None }) } }
impl Carrier { fn of(s: &str) -> Option<Self> { Some(match s.parse::<i32>().ok()? { 0 => Self::No, 1 => Self::L1, 2 => Self::L1L2, _ => return None }) } }
impl Constellation {
    fn of(s: &str) -> Option<Self> {
        Some(match s { "GPS" => Self::Gps, "GLO" => Self::Glonass, "GAL" => Self::Galileo, "BDS" => Self::Beidou, "QZS" => Self::Qzss, "SBAS" => Self::Sbas, "IRS" => Self::Irnss, "" => Self::None, _ => return None })
    }
}
impl Format {
    fn of(s: &str) -> Option<Self> {
        let version = |v: &str| s.strip_prefix(v).is_some_and(|rest| rest.bytes().all(|b| b == b'.' || b.is_ascii_digit()));
        Some(match s {
            _ if version("RTCM 2") => Self::Rtcm2, _ if version("RTCM 3") => Self::Rtcm3, "RTCM SAPOS" => Self::RtcmSapos, "CMR" => Self::Cmr,
            // Orekit takes the plus sign for "one or more of these blanks", and so refuses tables with "CMR +" (finding NEW-1)
            _ if s.strip_prefix("CMR").is_some_and(|rest| rest.bytes().all(|b| b == b' ')) => Self::CmrPlus, "SAPOS-AdV" => Self::SaposAdv,
            "RTCA" => Self::Rtca, "RAW" => Self::Raw, "RINEX" => Self::Rinex, "SP3" => Self::Sp3, "BINEX" => Self::Binex, _ => return None,
        })
    }
}

/// The parts between separators, without empty ones at the end, as Java's `split`.
fn split(text: &str, separator: char) -> Vec<&str> {
    let mut parts: Vec<_> = text.split(separator).collect();
    if parts.len() > 1 { while parts.last().is_some_and(|p| p.is_empty()) { parts.pop(); } }
    parts
}

/// The fields of a record. A semicolon between quotation marks does not separate, but the marks beside it are lost.
struct Fields(Vec<String>);

impl Fields {
    fn new(line: &str) -> Self {
        let chunks = split(line, ';');
        let mut fields: Vec<String> = Vec::with_capacity(chunks.len());
        for (i, chunk) in chunks.iter().enumerate() {
            if i > 0 && chunks[i - 1].ends_with('"') && let Some(rest) = chunk.strip_prefix('"') && let Some(before) = fields.last_mut() {
                before.pop();
                before.push(';');
                before.push_str(rest);
            } else { fields.push(chunk.to_string()); }
        }
        Self(fields)
    }
    fn text(&self, i: usize) -> Option<String> { self.0.get(i).cloned() }
    fn int(&self, i: usize) -> Option<i32> { self.0.get(i)?.parse().ok() }
    fn flag(&self, i: usize) -> Option<bool> { Some(self.int(i)? != 0) }
    fn angle(&self, i: usize) -> Option<f64> { number(self.0.get(i)?).map(to_radians) }
    fn misc(&self) -> Option<String> { self.0.last().cloned() }
}

impl Caster {
    pub fn parse(line: &str) -> Option<Self> {
        let f = Fields::new(line);
        Some(Self { host: f.text(1)?, port: f.int(2)?, identifier: f.text(3)?, operator: f.text(4)?, takes_fix: f.flag(5)?, country: f.text(6)?, latitude: f.angle(7)?, longitude: f.angle(8)?,
            fallback: (f.text(9)?, f.int(10)?), misc: f.misc()? })
    }
}

impl Network {
    /// Fields that are missing at the end are empty.
    pub fn parse(line: &str) -> Option<Self> {
        let f = Fields::new(line);
        let last = |i| f.text(i).unwrap_or_default();
        Some(Self { identifier: f.text(1)?, operator: f.text(2)?, authentication: Authentication::of(f.0.get(3)?)?, fees: f.0.get(4)? == "Y", network_address: last(5), stream_address: last(6),
            registration_address: last(7), misc: f.misc()? })
    }
}

impl DataStream {
    pub fn parse(line: &str) -> Option<Self> {
        let f = Fields::new(line);
        let messages = split(f.0.get(4)?, ',').into_iter().filter(|m| !m.is_empty()).map(|m| {
            let interval = m.strip_suffix(')').and_then(|m| m.split_once('('))
                .filter(|(name, n)| !name.is_empty() && !name.contains(')') && !n.is_empty() && n.bytes().all(|b| b.is_ascii_digit()));
            Some(match interval { Some((name, n)) => (name.to_string(), Some(n.parse().ok()?)), None => (m.to_string(), None) })
        }).collect::<Option<_>>()?;
        Some(Self { mount: f.text(1)?, identifier: f.text(2)?, format: Format::of(f.0.get(3)?)?, messages, carrier: Carrier::of(f.0.get(5)?)?,
            systems: split(f.0.get(6)?, '+').into_iter().map(Constellation::of).collect::<Option<_>>()?, network: f.text(7)?, country: f.text(8)?, latitude: f.angle(9)?, longitude: f.angle(10)?,
            needs_fix: f.flag(11)?, networked: f.flag(12)?, generator: f.text(13)?, compression: f.text(14)?, authentication: Authentication::of(f.0.get(15)?)?, fees: f.0.get(16)? == "Y", rate: f.int(17)?,
            misc: f.misc()? })
    }
}

impl SourceTable {
    /// Reads the text of a table; the flags are not part of it.
    pub fn parse(text: &str) -> Result<Self, Failure> {
        let mut table = Self::default();
        for (n, line) in Lines(text).enumerate() { if table.add(n + 1, line)? { break; } }
        Ok(table)
    }

    /// Takes a line; true at the end of the table.
    pub(super) fn add(&mut self, n: usize, line: &str) -> Result<bool, Failure> {
        let line = line.trim_matches(|c| c <= ' ');
        if line.is_empty() { return Ok(false); }
        let added = match line.get(..3) {
            Some("CAS") => Caster::parse(line).map(|r| self.casters.push(r)),
            Some("NET") => Network::parse(line).map(|r| self.networks.push(r)),
            Some("STR") => DataStream::parse(line).map(|r| self.streams.push(r)),
            _ if line.starts_with("ENDSOURCETABLE") => return Ok(true),
            _ => None,
        };
        added.map(|()| false).ok_or_else(|| Failure::Table { line: n, text: line.to_string() })
    }
}
