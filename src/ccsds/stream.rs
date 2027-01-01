//! Writes ephemerides as messages: piece by piece while they are computed, like Orekit's `StreamingOemWriter`, `StreamingOcmWriter` and `StreamingAemWriter`,
//! or from files, like `EphemerisOemWriter`, `EphemerisOcmWriter` and `AttitudeWriter`. Header and metadata are those of another message, the template,
//! in which the dates and frames of the data replace its own; what Orekit loses of them, or writes that is no valid XML, is the same here.
use super::aem::{Aem, Attitudes};
use super::block::{Block, Value};
use super::frames::{invalid, Names};
use super::names::FrameKind::{Celestial, Spacecraft};
use super::names::{celestial_frame, FrameName};
use super::ndm::File;
use super::ocm::{self, Ocm};
use super::times::Times;
use super::token::Outcome;
use super::turn::Motion;
use super::write::{Style, Writer};
use super::Header;
use crate::ellipsoid::Ellipsoid;
use crate::errors::{Error, Hipparchus, Orekit};
use crate::ephemeris::{oem_writer, EphemerisFile, Frame, Metadata, Oem, Point};
use crate::frames::{Earth, Tree};
use crate::math::{fast, Vector3};
use crate::orbits::{Anomaly, Elements, Equinoctial, Keplerian};
use crate::time::Epoch;
use crate::units::Unit;
use std::f64::consts::FRAC_PI_2;

pub struct Stream<'u> { out: Writer<'u>, header: Header, kind: Kind, whole: bool, started: bool, open: bool }

enum Kind {
    Orbits(Box<Metadata>),
    Trajectories(Box<Trajectories>),
    /// Without data of its own.
    Attitudes(Box<Attitudes>),
}

struct Trajectories {
    metadata: Block,
    trajectory: Block,
    body: Option<Ellipsoid>,
    units: Vec<Unit>,
    mu: f64,
    /// Coordinate that tells when a revolution starts, of the last state, and how often one did since the start of the segment.
    z: f64,
    crossings: i32,
}

/// What is known of a segment before its data.
#[derive(Clone, Copy, Debug)]
pub struct Span<'a> {
    /// Name in messages of the frame of the data; `None` for that of the template, which must be given for attitudes.
    pub frame: Option<&'a str>,
    pub start: Epoch,
    pub stop: Epoch,
    /// Points for one interpolation, for segments of files only.
    pub samples: Option<i64>,
    /// Interpolation of the attitudes of files.
    pub method: Option<&'a str>,
    /// Gravitational parameter (m³/s²) for a trajectory given by orbital elements.
    pub mu: f64,
}

/// Where the data of a whole message come from.
#[derive(Clone, Copy)]
pub enum Source<'a> { Orbits(&'a EphemerisFile), Oem(&'a Oem), Attitudes(&'a Aem) }

/// Name that Orekit gives to a frame in a message, for which several names can stand.
pub fn mapped_frame(name: &str) -> Option<String> {
    let known = celestial_frame(name)?;
    Some(match known.as_str() { "J2000" => "EME2000", "TDR" => "GTOD", "TOD_EARTH" => "TOD", "ITRF" | "WGS84" | "FIXED_EARTH" => "ITRF2020", _ => return Some(known) }.into())
}

/// Identifier of the trajectory that follows; one without a number at its end gets a 1, while Orekit fails.
fn next_id(id: &str) -> Outcome<String> {
    let start = id.trim_end_matches(|c: char| c.is_ascii_digit()).len();
    let number: i32 = if start < id.len() { id[start..].parse().map_err(|_| Error::unchecked(format!("the number in {id} is too large")))? } else { 0 };
    Ok(format!("{}{:0width$}", &id[..start], number.wrapping_add(1), width = id.len() - start))
}

impl<'u> Stream<'u> {
    /// A message to be written piece by piece. The template is an OEM or AEM, of which the first segment is used, or an OCM, of which the metadata
    /// and those of the first trajectory are used, if there is one; `body` is needed for geodetic coordinates only.
    pub fn new(template: &File, style: Style, times: impl Into<Times<'u>>, body: Option<Ellipsoid>) -> Outcome<Self> {
        let (header, kind) = match template {
            File::Oem(m) => {
                let mut metadata = m.metadata.first().ok_or_else(|| Error::refused("the template has no segment"))?.clone();
                metadata.useable = [None; 2];
                (&m.header, Kind::Orbits(Box::new(metadata)))
            }
            File::Ocm(m) => (&m.header, Kind::Trajectories(Box::new(Trajectories::new(m, body)?))),
            File::Aem(m) => {
                let mut a = m.segments.first().ok_or_else(|| Error::refused("the template has no segment"))?.emptied();
                for key in ["USEABLE_START_TIME", "USEABLE_STOP_TIME"] { a.metadata.clear(key); }
                (&m.header, Kind::Attitudes(Box::new(a)))
            }
            _ => return Err(Error::refused("the template must be an OEM, OCM or AEM")),
        };
        Ok(Self { out: Writer::new(style, times), header: header.clone(), kind, whole: false, started: false, open: false })
    }

    /// A message for data from a file, which begin and end at these dates.
    pub fn of_file(template: &File, style: Style, times: impl Into<Times<'u>>, body: Option<Ellipsoid>, dates: [Epoch; 2]) -> Outcome<Self> {
        let mut stream = Self::new(template, style, times, body)?;
        stream.whole = true;
        stream.out.schema = false;
        if let Kind::Trajectories(t) = &mut stream.kind {
            // Orekit forgets these when it copies the template
            for key in ["OBJECT_NAME", "PREVIOUS_MESSAGE_ID", "NEXT_MESSAGE_ID", "PREVIOUS_MESSAGE_EPOCH", "NEXT_MESSAGE_EPOCH", "TIME_SPAN"] { t.metadata.clear(key); }
            for (key, value) in [("TIME_SYSTEM", Value::Choice("UTC")), ("START_TIME", Value::Date(dates[0])), ("STOP_TIME", Value::Date(dates[1]))] { t.metadata.set(key, value); }
        }
        Ok(stream)
    }

    /// Starts a segment, or a trajectory in an OCM.
    pub fn start(&mut self, span: &Span) -> Outcome {
        if self.open { return Err(Error::refused("the last segment has no end")); }
        if span.samples.is_none() && span.stop < span.start { return Err(Error::new(Orekit::NonChronologicallySortedEntries, [span.start.into(), span.stop.into(), span.start.since(span.stop).into()])); }
        let out = &mut self.out;
        let first = !std::mem::replace(&mut self.started, true);
        self.open = true;
        let degree = span.samples.map(|n| n as i32 - 1);
        match &mut self.kind {
            Kind::Orbits(m) => {
                if first { out.start(&oem_writer::FORMAT, oem_writer::WIDTH, 0, &self.header)?; }
                m.span = [span.start, span.stop];
                if let Some(frame) = span.frame { m.frame = frame.into(); }
                if let Some(degree) = degree { m.degree = degree; }
                out.mission_time(m.time_system)?;
                oem_writer::write_metadata(out, m);
                out.enter("data", "");
            }
            Kind::Trajectories(t) => {
                if first {
                    out.start(&ocm::FORMAT, ocm::WIDTH, 0, &self.header)?;
                    // whatever the time system of the message is, Orekit writes all dates in UTC
                    out.enter("segment", "");
                    out.enter("metadata", "META");
                    ocm::write_metadata(out, &t.metadata)?;
                    out.exit();
                    out.enter("data", "");
                }
                t.start(span, degree)?;
                out.enter("traj", "TRAJ");
                ocm::write_trajectory_metadata(out, &t.trajectory, None);
            }
            Kind::Attitudes(a) => {
                if first { out.start(&super::aem::FORMAT, super::aem::WIDTH, 0, &self.header)?; }
                let m = &mut a.metadata;
                let outer = if m.frame("REF_FRAME_A").is_some_and(|f| f.kind == Spacecraft) { "REF_FRAME_B" } else { "REF_FRAME_A" };
                m.set(outer, Value::Frame(FrameName { name: span.frame.ok_or_else(|| Error::refused("the frame of the attitudes is not given"))?.into(), kind: Celestial }));
                for (key, date) in [("START_TIME", span.start), ("STOP_TIME", span.stop)] { m.set(key, Value::Date(date)); }
                if let Some(degree) = degree {
                    if let Some(method) = span.method { m.set("INTERPOLATION_METHOD", Value::Text(method.into())); } else { m.clear("INTERPOLATION_METHOD"); }
                    m.set("INTERPOLATION_DEGREE", Value::Integer(degree));
                }
                a.write_metadata(out, self.header.version)?;
                out.enter("data", "DATA");
            }
        }
        Ok(())
    }

    fn check_open(&self) -> Outcome { if self.open { Ok(()) } else { Err(Error::refused("no segment is open")) } }

    /// Adds states to the open segment of an OEM, with or without accelerations, or to the trajectory of an OCM, which has the elements that the template asks for.
    pub fn points(&mut self, points: &[Point], accelerations: bool) -> Outcome {
        self.check_open()?;
        match &mut self.kind {
            Kind::Orbits(_) => oem_writer::write_points(&mut self.out, points, if accelerations { 2 } else { 1 })?,
            Kind::Trajectories(t) => for p in points {
                let elements = t.elements(p, self.out.times.earth)?;
                ocm::write_line(&mut self.out, p.date, &elements[..t.units.len()], &t.units);
            },
            Kind::Attitudes(_) => return Err(Error::refused("the message has attitudes and no orbits")),
        }
        Ok(())
    }

    /// Adds attitudes to the open segment of an AEM: motions from the frame of the segment to the axes of the satellite.
    pub fn attitudes(&mut self, data: impl IntoIterator<Item = (Epoch, Motion)>) -> Outcome {
        self.check_open()?;
        let Kind::Attitudes(a) = &self.kind else { return Err(Error::refused("the message has orbits and no attitudes")) };
        data.into_iter().try_for_each(|(epoch, motion)| a.write_line(&mut self.out, self.header.version < 2.0, epoch, motion))
    }

    /// Ends the segment.
    pub fn end(&mut self) -> Outcome {
        self.check_open()?;
        self.open = false;
        self.out.exit();
        if let Kind::Trajectories(t) = &mut self.kind { t.end(); }
        Ok(())
    }

    /// The text that was added since the last call, for instance to write it to a file.
    pub fn take(&mut self) -> Outcome<String> { self.out.take() }

    /// Ends the message and returns the rest of its text. Without any segment there is no message: its text is empty, and XML is refused.
    pub fn close(mut self) -> Outcome<String> {
        if self.open { return Err(Error::refused("the last segment has no end")); }
        if !self.started { return if self.out.xml() { Err(Error::refused("message without data")) } else { Ok(String::new()) }; }
        if matches!(self.kind, Kind::Trajectories(_)) {
            if self.whole { self.out.exit(); self.out.exit(); } else { self.out.end_too_early(); return self.out.finish(); }
        }
        self.out.end();
        self.out.finish()
    }

    /// All segments of the satellite of the template, by its OBJECT_ID, or in an OCM by its designators, from a file, as a message; `mu` (m³/s²) is needed for
    /// orbital elements only. In a file that does not name its satellite, it is that of the template. Empty if the satellite has no data, an error if the file does not have it.
    pub fn whole(template: &File, source: Source, style: Style, times: impl Into<Times<'u>>, body: Option<Ellipsoid>, mu: f64) -> Outcome<String> {
        let times = times.into();
        let name = match template {
            File::Oem(m) => m.metadata.first().map(|m| m.object_id.as_str()),
            File::Aem(m) => m.segments.first().and_then(|s| s.metadata.text("OBJECT_ID")),
            // Orekit has forgotten OBJECT_NAME when it looks for it
            File::Ocm(m) => Some(m.metadata.text("INTERNATIONAL_DESIGNATOR").or(m.metadata.text("OBJECT_DESIGNATOR")).unwrap_or("UNKNOWN")),
            _ => None,
        }.ok_or_else(|| Error::refused("the template must be an OEM, OCM or AEM"))?;
        let unknown = || Error::new(Orekit::ValueNotFound, [name.into(), "ephemerisFile".into()]);
        if let Source::Attitudes(file) = source {
            let segments: Vec<&Attitudes> = file.segments.iter().filter(|s| s.satellite() == name).collect();
            let (Some(first), Some(last)) = (segments.first(), segments.last()) else { return Err(unknown()) };
            let date = |d: Option<Epoch>| d.ok_or_else(|| Error::unchecked("a segment has no dates"));
            let mut stream = Self::of_file(template, style, times, body, [date(first.span()[0])?, date(last.span()[1])?])?;
            for s in segments {
                let [start, stop] = s.span();
                let frame = s.outer().filter(|f| f.kind == Celestial).and_then(|f| mapped_frame(&f.name)).ok_or_else(|| invalid(s.outer().map_or("", |f| &f.name)))?;
                stream.start(&Span { frame: Some(&frame), start: date(start)?, stop: date(stop)?, samples: Some(s.samples()), method: s.metadata.text("INTERPOLATION_METHOD"), mu })?;
                stream.out.comments(&s.comments);
                stream.attitudes(s.series.epochs.iter().enumerate().map(|(i, &epoch)| (epoch, s.series.motion(i))))?;
                stream.end()?;
            }
            return stream.close();
        }
        let (file, oem) = match source { Source::Oem(oem) => (&oem.file, Some(oem)), Source::Orbits(file) => (file, None), Source::Attitudes(_) => return Err(unknown()) };
        let numbers = &file.satellites.iter().find(|s| s.id == name || s.id.is_empty()).ok_or_else(unknown)?.segments;
        let (Some(&first), Some(&last)) = (numbers.first(), numbers.last()) else { return Ok(String::new()) };
        let mut stream = Self::of_file(template, style, times, body, [file.segments[first].start, file.segments[last].stop])?;
        for &i in numbers {
            let s = &file.segments[i];
            let described = oem.map(|o| &o.metadata[i]);
            let orbits = matches!(stream.kind, Kind::Orbits(_));
            // a trajectory stays in the frame of the template, whatever that of the data is
            let frame = if !orbits { None } else if let Some(m) = described { Some(m.frame.clone()) } else { Some(name_of(&s.frame)?) };
            if orbits && s.derivatives == 0 { return Err(Orekit::MissingVelocity.into()); }
            stream.start(&Span { frame: frame.as_deref(), start: s.start, stop: s.stop, samples: Some(s.samples), method: None, mu })?;
            if let Some(m) = described && orbits { stream.out.comments(&m.data_comments); }
            stream.points(&s.points, s.derivatives == 2)?;
            if let Some(m) = described && orbits { oem_writer::write_covariances(&mut stream.out, &m.covariances)?; }
            stream.end()?;
        }
        stream.close()
    }
}

fn name_of(frame: &Frame) -> Outcome<String> {
    let name = if *frame == Frame::Sun { "Sun/inertial".into() } else { frame.to_string() };
    mapped_frame(&name).ok_or_else(|| invalid(&name))
}

/// For a frame that turns where orbital elements need one that does not. Without data of the Earth it has the name of the message and not that of Orekit.
#[cold]
fn turning(name: &FrameName, earth: Option<&Earth>) -> Error {
    let known = earth.and_then(|earth| {
        let mut tree = Tree::new(&earth.utc);
        let frame = Names::new(Some(earth), None).frame(&mut tree, Some(name)).ok()?;
        Some(tree.turning(frame))
    });
    known.unwrap_or_else(|| Error::new(Orekit::NonPseudoInertialFrame, [name.name.as_str().into()]))
}

impl Trajectories {
    fn new(template: &Ocm, body: Option<Ellipsoid>) -> Outcome<Self> {
        let zero = template.metadata.date("EPOCH_TZERO").ok_or_else(|| Error::unchecked("a template without EPOCH_TZERO"))?;
        let mut trajectory = template.trajectories.first().map_or_else(|| ocm::usual_trajectory(zero), |t| t.metadata.clone());
        for key in ["USEABLE_START_TIME", "USEABLE_STOP_TIME"] { trajectory.clear(key); }
        let units = ocm::units(trajectory.text("TRAJ_TYPE"))?;
        Ok(Self { metadata: template.metadata.clone(), trajectory, body, units, mu: f64::NAN, z: f64::NAN, crossings: 0 })
    }

    fn start(&mut self, span: &Span, degree: Option<i32>) -> Outcome {
        let t = &mut self.trajectory;
        if let Some(id) = t.text("TRAJ_ID") { let next = next_id(id)?; t.set("TRAJ_NEXT_ID", Value::Text(next)); } else { t.clear("TRAJ_NEXT_ID"); }
        for (key, date) in [("USEABLE_START_TIME", span.start), ("USEABLE_STOP_TIME", span.stop)] { t.set(key, Value::Date(date)); }
        if let Some(name) = span.frame { t.set("TRAJ_REF_FRAME", Value::Frame(FrameName { name: name.into(), kind: Celestial })); }
        if let Some(degree) = degree { t.set("INTERPOLATION_DEGREE", Value::Integer(degree)); }
        (self.mu, self.crossings) = (span.mu, 0);
        Ok(())
    }

    fn end(&mut self) {
        let t = &mut self.trajectory;
        for (key, from) in [("TRAJ_PREV_ID", "TRAJ_ID"), ("TRAJ_ID", "TRAJ_NEXT_ID")] {
            match t.get(from).cloned() { Some(id) => t.set(key, id), None => t.clear(key) }
        }
        if let Some(n) = t.integer("ORB_REVNUM") { t.set("ORB_REVNUM", Value::Integer(n.wrapping_add(self.crossings))); }
    }

    /// Whether orbital elements make sense in the frame.
    fn inertial(&self, earth: Option<&Earth>) -> Outcome {
        let frame = self.trajectory.frame("TRAJ_REF_FRAME").filter(|f| f.kind == Celestial).ok_or_else(|| Error::refused("the frame of the trajectory is not known"))?;
        let turns = ["GRC", "GTOD", "TDR", "WGS84", "FIXED_EARTH"].contains(&frame.name.as_str()) || frame.name.starts_with("ITRF");
        if turns { Err(turning(frame, earth)) } else { Ok(()) }
    }

    /// A state in the elements of the trajectory.
    fn elements(&mut self, point: &Point, earth: Option<&Earth>) -> Outcome<[f64; 9]> {
        let [[x, y, z], [vx, vy, vz], [ax, ay, az]] = point.state;
        if self.z < 0.0 && z >= 0.0 { self.crossings += 1; }
        self.z = z;
        let kind = self.trajectory.text("TRAJ_TYPE").unwrap_or_default();
        let (p, v) = (Vector3::new(x, y, z), Vector3::new(vx, vy, vz));
        let mut out = [0.0; 9];
        if kind.starts_with("KEPLERIAN") || kind.starts_with("EQUINOCTIAL") {
            self.inertial(earth)?;
        }
        match kind {
            "CARTP" | "CARTPV" | "CARTPVA" => out = [x, y, z, vx, vy, vz, ax, ay, az],
            "KEPLERIAN" | "KEPLERIANMEAN" => {
                let k = Keplerian::from_state(p, v, self.mu, Anomaly::Eccentric)?;
                out[..6].copy_from_slice(&[k.a, k.e, k.i, k.node, k.perigee, k.angle(if kind == "KEPLERIAN" { Anomaly::True } else { Anomaly::Mean })]);
            }
            "EQUINOCTIAL" | "EQUINOCTIALMOD" => {
                let k = Equinoctial::from_state(p, v, self.mu, Anomaly::True)?;
                let (size, longitude) = if kind == "EQUINOCTIAL" { (k.a, k.angle(Anomaly::Mean)) } else { (k.a * (1.0 - (k.ex * k.ex + k.ey * k.ey)), k.longitude) };
                out[..7].copy_from_slice(&[size, k.ex, k.ey, longitude, k.hy, k.hx, 1.0]);
            }
            "GEODETIC" => {
                let body = self.body.ok_or_else(|| Error::unchecked("geodetic coordinates need an ellipsoid"))?;
                if v.norm() == 0.0 { return Err(Hipparchus::ZeroNorm.into()); }
                let g = body.geodetic(p);
                out[..6].copy_from_slice(&[g.longitude, g.latitude, FRAC_PI_2 - v.angle(g.zenith()), fast::atan2(v.dot(g.east()), v.dot(g.north())), g.altitude, v.norm()]);
            }
            _ => return Err(ocm::no_elements(kind)),
        }
        Ok(out)
    }
}
