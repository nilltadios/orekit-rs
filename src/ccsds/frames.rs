//! The frames that messages name, as frames of a [`Tree`], and what is given in them.
use super::block::Block;
use super::names::FrameKind::{self, Celestial};
use super::names::{celestial_frame, Center, FrameName};
use super::odm::Segment;
use super::turn::Motion;
use crate::bodies::{self, BodyAxes, BodyFrame, Ephemeris};
use crate::covariance::Reference;
use crate::frames::{Chain, Conventions, Earth, EarthFrame, Frame, FullTransform, ItrfVersion, Tree};
use crate::lof::Lof;
use crate::math::Vector3;
use crate::orbits::{Anomaly, Orbit};
use crate::propagation::Variables;
use crate::time::Epoch;
use std::fmt;

/// Makes frames from their names, those of the same name only once, and gives names to frames.
#[derive(Default)]
pub struct Names<'a> {
    earth: Option<&'a Earth>,
    ephemeris: Option<&'a Ephemeris>,
    /// Frames with the axes of one frame and the origin of another.
    moved: Vec<Moved>,
}

struct Moved { frame: Frame, twin: Frame, center: String, axes: String }

/// What cannot be done with the frame of a message, in the words of Orekit where it has some.
#[derive(Clone, Debug, PartialEq)]
pub enum NameError {
    /// Name of something that is no frame by itself.
    Invalid(String),
    /// Name of a center that is not known.
    NoCenter(String),
    /// There are no Earth orientation data, which say what conventions to use.
    NoConventions,
    NoEphemeris,
    /// Names of a frame and of an inertial one, between which there is no change.
    NoChange(String, String),
    /// Name of an orbital frame that Orekit has no axes for.
    NoAxes(String),
    Tree(crate::errors::Error),
}

impl fmt::Display for NameError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Invalid(name) => write!(f, "frame {name} is not valid in this CCSDS file context"),
            Self::NoCenter(name) => write!(f, "no data loaded for celestial body {name}"),
            Self::NoConventions => write!(f, "no IERS conventions have been set before parsing"),
            Self::NoEphemeris => write!(f, "no ephemeris of the celestial bodies"),
            Self::NoChange(from, to) => write!(f, "transform from {from} to {to} is not implemented"),
            Self::NoAxes(name) => write!(f, "unsupported local orbital frame {name}"),
            Self::Tree(e) => e.fmt(f),
        }
    }
}

impl std::error::Error for NameError {}

impl From<crate::errors::Error> for NameError { fn from(e: crate::errors::Error) -> Self { Self::Tree(e) } }

type Outcome<T> = Result<T, NameError>;

/// The nearest inertial frame, which can be the frame itself.
pub(crate) fn inertial_above(tree: &Tree<'_>, frame: Frame) -> Frame {
    if tree.is_inertial(frame) { return frame; }
    tree.parent(frame).map_or(Tree::GCRF, |above| inertial_above(tree, above))
}

impl FrameName {
    /// Local orbital frame of a name relative to an orbit; `None` for the others and where Orekit has no axes for it.
    pub fn orbital(&self) -> Option<Lof> {
        if self.kind != FrameKind::Orbit { return None; }
        Lof::from_name(match self.name.as_str() {
            "EQW_INERTIAL" => "EQW",
            "LVLH_ROTATING" => "LVLH_CCSDS",
            "LVLH_INERTIAL" | "LVLH" => "LVLH_CCSDS_INERTIAL",
            "NTW_ROTATING" => "NTW",
            "RSW_ROTATING" => "QSW",
            "RSW_INERTIAL" | "RSW" | "RIC" | "RTN" | "QSW" => "QSW_INERTIAL",
            "TNW_ROTATING" => "TNW",
            "TNW_INERTIAL" | "TNW" => "TNW_INERTIAL",
            "VNC_ROTATING" => "VNC",
            same @ ("NTW_INERTIAL" | "VNC_INERTIAL") => same,
            _ => return None,
        })
    }
}

impl Center {
    /// The body or barycenter, if it is a known one.
    pub fn body(&self) -> Option<bodies::Center> {
        use bodies::Center::*;
        Some(match self.name.as_str() {
            "SUN" => Sun, "MERCURY" => Mercury, "VENUS" => Venus, "EARTH" => Earth, "MOON" => Moon, "MARS" => Mars, "JUPITER" => Jupiter, "SATURN" => Saturn,
            "URANUS" => Uranus, "NEPTUNE" => Neptune, "PLUTO" => Pluto,
            "SOLAR SYSTEM BARYCENTER" | "SSB" | "SOLAR_SYSTEM_BARYCENTER" => SolarSystem,
            "EARTH MOON BARYCENTER" | "EARTH-MOON BARYCENTER" | "EARTH BARYCENTER" | "EMB" | "EARTH_MOON" => EarthMoon,
            _ => return None,
        })
    }
}

impl<'a> Names<'a> {
    /// `earth` gives the conventions and the corrections of frames that depend on them, `ephemeris` serves ICRF, MCI and centers other than the Earth.
    pub fn new(earth: Option<&'a Earth>, ephemeris: Option<&'a Ephemeris>) -> Self { Self { earth, ephemeris, moved: Vec::new() } }

    fn moved(&self, frame: Frame) -> Option<&Moved> { self.moved.iter().find(|m| m.frame == frame || m.twin == frame) }

    /// The nearest inertial frame above one from here. If that is the frame itself around a center to which it does not belong, this is another one just like
    /// it, because Orekit makes them again each time, and a change between the two rounds.
    pub fn inertial(&self, tree: &Tree<'_>, frame: Frame) -> Frame {
        let above = inertial_above(tree, frame);
        self.moved(frame).filter(|m| m.frame == above).map_or(above, |m| m.twin)
    }

    fn body(&self, tree: &mut Tree<'a>, center: bodies::Center, axes: BodyAxes) -> Outcome<Frame> {
        let frame = BodyFrame::new(center, axes);
        if frame == BodyFrame::GCRF { return Ok(Tree::GCRF); }
        Ok(tree.body(self.ephemeris.ok_or(NameError::NoEphemeris)?, frame))
    }

    /// The frame of a name alone, around the center that belongs to it.
    pub fn frame(&self, tree: &mut Tree<'a>, name: Option<&FrameName>) -> Outcome<Frame> {
        let name = name.ok_or_else(|| NameError::Invalid("No reference frame".into()))?;
        let frame = match name.name.as_str() {
            _ if name.kind != Celestial => return Err(NameError::Invalid(name.name.clone())),
            "GCRF" => return Ok(Tree::GCRF),
            "EME2000" | "J2000" => return Ok(tree.uncorrected(Conventions::Iers2010, EarthFrame::Eme2000)),
            "TEME" => return Ok(tree.teme()),
            "ICRF" => return self.body(tree, bodies::Center::SolarSystem, BodyAxes::Equator),
            "MCI" => return self.body(tree, bodies::Center::Mars, BodyAxes::Equator),
            "TOD" | "TOD_EARTH" => EarthFrame::Tod,
            "GTOD" | "TDR" => EarthFrame::Gtod,
            "GRC" => EarthFrame::ItrfEquinox,
            "ITRF" | "FIXED_EARTH" | "WGS84" => EarthFrame::Realization(ItrfVersion::I2020),
            name => {
                let version = name.strip_prefix("ITRF").and_then(|year| ItrfVersion::from_year(year.parse().ok()?));
                EarthFrame::Realization(version.ok_or_else(|| NameError::Invalid(name.into()))?)
            }
        };
        Ok(tree.earth(self.earth.ok_or(NameError::NoConventions)?, frame))
    }

    /// The frame of a name around a center. Orekit makes a new one each time if they do not belong together.
    pub fn centered(&mut self, tree: &mut Tree<'a>, center: Option<&Center>, name: Option<&FrameName>) -> Outcome<Frame> {
        use bodies::Center::{Earth, Mars};
        let center = center.ok_or_else(|| NameError::NoCenter("No Orbit center name".into()))?;
        let body = center.body().ok_or_else(|| NameError::NoCenter(center.name.clone()))?;
        let Some(name) = name.filter(|n| n.name != "ICRF" || n.kind != Celestial) else {
            return if name.is_some() { self.body(tree, body, BodyAxes::Icrf) } else { self.frame(tree, None) };
        };
        let axes = self.frame(tree, Some(name))?;
        if body == if name.name == "MCI" { Mars } else { Earth } { return Ok(axes); }
        if let Some(known) = self.moved.iter().find(|m| m.center == center.name && m.axes == name.name) { return Ok(known.frame); }
        let origin = self.body(tree, body, BodyAxes::Icrf)?;
        let title = format!("{}/{}", body.name(), tree.name(axes));
        let inertial = tree.is_inertial(axes);
        let [frame, twin] = [title.clone(), title].map(|title| tree.turned(origin, axes, title, inertial));
        self.moved.push(Moved { frame, twin, center: center.name.clone(), axes: name.name.clone() });
        Ok(frame)
    }

    /// The frame of the states that metadata describe: those of a segment of an OPM or OMM, of a trajectory of an OCM or of an object of a CDM.
    pub fn states(&mut self, tree: &mut Tree<'a>, metadata: &Block) -> Outcome<Frame> {
        let center = metadata.center("CENTER_NAME").or(metadata.center("ORBIT_CENTER"));
        self.centered(tree, center, metadata.frame("REF_FRAME").or(metadata.frame("TRAJ_REF_FRAME")))
    }

    /// The name for messages of a frame of the tree; `None` where Orekit finds none.
    pub fn name_of(&self, tree: &Tree<'_>, frame: Frame) -> Option<String> {
        let name = tree.name(frame);
        if celestial_frame(name).as_deref() == Some(name) { return Some(name.into()); }
        if let Some(moved) = self.moved(frame) { return Some(moved.axes.clone()); }
        let itrf = name.contains("ITRF");
        Some(match name {
            "Mars/inertial" => "MCI",
            _ if name.contains("GTOD") => "GTOD",
            _ if name.contains("TOD") => "TOD",
            _ if itrf && name.contains("Equinox") => "GRC",
            _ => match tree.realization(frame) {
                Some(version) => return Some(format!("ITRF{}", version.year())),
                None if itrf && name.contains("CIO") => "ITRF2014",
                None if name.ends_with("/ICRF") => "ICRF",
                None => return None,
            },
        }.into())
    }

    /// The name for messages of what a frame of the tree is centered on. For ITRF of a given year this is part of the name of the frame, as in Orekit.
    pub fn center_of(&self, tree: &Tree<'_>, frame: Frame) -> String {
        if let Some(moved) = self.moved(frame) { return moved.center.clone(); }
        match tree.name(frame) {
            "ICRF" => "SOLAR SYSTEM BARYCENTER".into(),
            _ if tree.is_predefined(frame) => "EARTH".into(),
            name => name.split_once('/').map(|n| n.0).filter(|n| !n.is_empty()).map_or_else(|| "UNKNOWN".into(), str::to_uppercase),
        }
    }

    /// The change between two frames of a message over an inertial one. `state` gives the motion of the satellite in that frame, for names relative to an orbit.
    pub fn transform(&self, tree: &mut Tree<'a>, [from, to]: [&FrameName; 2], pivot: Frame, date: Epoch, state: impl Fn() -> [Vector3; 3]) -> Outcome<FullTransform> {
        if !tree.is_inertial(pivot) { return Err(tree.turning(pivot).into()); }
        let mut outward = |name: &FrameName| -> Outcome<[FullTransform; 2]> {
            if name.kind == Celestial {
                let frame = self.frame(tree, Some(name))?;
                let change = tree.transform::<FullTransform>(frame, pivot, date);
                return Ok([change, if frame == pivot { change } else { change.inverse() }]);
            }
            let change = name.orbital().ok_or_else(|| NameError::NoChange(name.name.clone(), tree.name(pivot).into()))?.full(state());
            Ok([change.inverse(), change.inverse().inverse()])
        };
        let ([first, _], [_, second]) = (outward(from)?, outward(to)?);
        Ok(first.then(&second))
    }

    /// The attitude of a satellite in a frame of the tree, given that from the `outer` frame of a message. `state` gives the motion of the satellite in
    /// the wanted frame at the date of the attitude, for names relative to an orbit.
    pub fn attitude(&self, tree: &mut Tree<'a>, outer: &FrameName, attitude: Motion, to: Frame, date: Epoch, state: impl FnOnce() -> [Vector3; 3]) -> Outcome<Motion> {
        if outer.kind == FrameKind::Orbit {
            let axes = outer.orbital().ok_or_else(|| NameError::NoAxes(outer.name.clone()))?;
            let [p, v, a] = state();
            return Ok(attitude.after(axes.motion(p, v, a)));
        }
        let outer = self.frame(tree, Some(outer))?;
        Ok(tree.attitude(attitude, outer, to, date))
    }

    /// What a covariance of position and velocity refers to, given the frame that a message names for it.
    pub fn reference(&self, tree: &mut Tree<'a>, name: &FrameName) -> Outcome<Reference> {
        if name.kind != FrameKind::Orbit { return Ok(Reference::Frame(self.frame(tree, Some(name))?, Variables::Cartesian)); }
        name.orbital().map(Reference::Local).ok_or_else(|| NameError::NoAxes(name.name.clone()))
    }
}

impl Segment {
    /// The orbit of an OPM or OMM at its date, with its frame: from the elements or else from position and velocity, or from these only if the orbit is
    /// wanted in Cartesian coordinates. `mu` is that of the message.
    pub fn orbit<'a>(&self, names: &mut Names<'a>, tree: &mut Tree<'a>, cartesian: bool, mu: f64) -> Outcome<(Orbit, Frame)> {
        let frame = names.states(tree, &self.metadata)?;
        if !tree.is_inertial(frame) { return Err(tree.turning(frame).into()); }
        let orbit = match (self.keplerian(), self.state()) {
            (Some(k), _) if !cartesian => Orbit::new(Variables::Keplerian(k.kind), [k.a, k.e, k.i, k.perigee, k.node, k.anomaly], self.own_mu().unwrap_or(mu))?,
            (_, Some((_, state))) => {
                let [p, v, a] = state.map(|[x, y, z]| Vector3::new(x, y, z));
                Orbit::from_motion(if cartesian { Variables::Cartesian } else { Variables::Keplerian(Anomaly::True) }, p, v, a, mu)?
            }
            _ => return Err(crate::errors::Error::from(crate::errors::Orekit::UndefinedOrbit).into()),
        };
        Ok((orbit, frame))
    }

    fn own_mu(&self) -> Option<f64> { self.elements.as_ref()?.number("GM") }

    /// The frame to which the covariance refers.
    pub fn covariance_frame(&self) -> Option<&FrameName> { self.covariance.as_ref()?.frame("COV_REF_FRAME").or(self.metadata.frame("REF_FRAME")) }
}
