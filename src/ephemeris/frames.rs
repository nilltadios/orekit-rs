//! States of files in the frames of a tree.
use super::{enough, EphemerisFile, State, Track};
use crate::bodies::{self, BodyAxes, BodyFrame, Ephemeris};
use crate::ccsds::{inertial_above, Center, FrameKind, FrameName, Names};
use crate::errors::{Error, Orekit};
use crate::frames::{Conventions, Earth, EarthFrame, Frame, ItrfVersion, StaticTransform, Transform, Tree};
use crate::sp3::{Sp3, MAX_SAMPLES};
use crate::math::Vector3;
use crate::orbits::Orbit;
use crate::propagation::Variables;
use crate::time::Epoch;

/// A satellite whose segments are given in frames of a tree: the counterpart of the propagators that Orekit makes from files, one for the whole
/// satellite or one for a single segment, which round some results in different ways.
pub struct Placed<P> {
    points: P,
    /// The frame of each segment, and the inertial one of its orbits.
    frames: Vec<[Frame; 2]>,
    mu: f64,
    /// Whether it is one segment on its own.
    alone: bool,
}

/// What gives states between its points.
pub trait Points {
    /// Number of the segment in use at a date, and the state in its frame; an error in gaps and outside of the data.
    fn at(&self, date: Epoch) -> Result<(usize, State), Error>;
}

impl Points for Track<'_> {
    fn at(&self, date: Epoch) -> Result<(usize, State), Error> {
        let span = self.span(date);
        Ok((span, self.segments[self.spans[span].1].state(date)?))
    }
}

/// A satellite of an SP3 file, interpolated through some samples; its segments all have the same frame.
pub struct Sp3Track<'f> { file: &'f Sp3, satellite: usize, samples: usize }

impl Points for Sp3Track<'_> {
    fn at(&self, date: Epoch) -> Result<(usize, State), Error> { self.file.state(self.satellite, date, self.samples).map(|s| (0, [s.position, s.velocity, s.acceleration])) }
}

/// Data for the frames that files name: Earth orientations of different conventions, of which the first fitting one is used, and an ephemeris for that of the Sun.
#[derive(Clone, Copy)]
pub struct Sources<'s, 'a> { pub earths: &'s [&'a Earth], pub ephemeris: Option<&'a Ephemeris> }

impl<'a> Sources<'_, 'a> {
    fn earth(&self, tree: &mut Tree<'a>, frame: EarthFrame, conventions: Conventions) -> Result<Frame, Error> {
        let earth = self.earths.iter().find(|e| e.eop.conventions == conventions).ok_or_else(|| Error::refused(format!("no Earth orientation with the conventions of {}", conventions.year())))?;
        Ok(tree.earth(earth, frame))
    }
}

impl super::Frame {
    /// This frame in a tree. The conventions are those of Orekit's readers of CPF and IIRV files, which take 1996 for true of date and 2010 for all others. The Earth orientation
    /// is to have tides for a CPF, and none for an IIRV; for an STK file that is up to the user.
    pub fn place<'a>(&self, tree: &mut Tree<'a>, from: Sources<'_, 'a>) -> Result<Frame, Error> {
        Ok(match self {
            Self::Gcrf => Tree::GCRF,
            Self::Eme2000 => tree.uncorrected(Conventions::Iers2010, EarthFrame::Eme2000),
            Self::Teme => tree.teme(),
            Self::Itrf => from.earth(tree, EarthFrame::Itrf, Conventions::Iers2010)?,
            Self::Mod => tree.uncorrected(Conventions::Iers2010, EarthFrame::Mod),
            Self::Tod => from.earth(tree, EarthFrame::Tod, Conventions::Iers1996)?,
            Self::Gtod => from.earth(tree, EarthFrame::Gtod, Conventions::Iers2010)?,
            Self::Sun => tree.body(from.ephemeris.ok_or_else(|| Error::refused("no ephemeris of the celestial bodies"))?, BodyFrame::new(bodies::Center::Sun, BodyAxes::Equator)),
            Self::Unmapped(number, name) => return Err(Error::new(Orekit::IirvUnmappedCoordinateSystem, [number.to_string().into(), (*name).into()])),
            Self::Other(name) => return Err(Error::refused(format!("no frame for {name}"))),
        })
    }
}

impl EphemerisFile {
    /// The frame of a segment in a tree, see [`super::Frame::place`], and the inertial one of its orbits.
    pub fn frames<'a>(&self, tree: &mut Tree<'a>, from: Sources<'_, 'a>, segment: usize) -> Result<[Frame; 2], Error> {
        let frame = self.segments[segment].frame.place(tree, from)?;
        Ok([frame, inertial_above(tree, frame)])
    }

    /// A satellite, or with `alone` a single segment, put into frames as by [`Track::placed`]. If several things are missing, the error is that which Orekit finds first: it asks for the first
    /// frame, and then looks at the data and the frame of one segment after the other.
    pub fn placed<'t>(&self, tree: &mut Tree<'t>, alone: bool, number: usize, mut frames: impl FnMut(&mut Tree<'t>, usize) -> Result<[Frame; 2], Error>, mu: f64) -> Result<Placed<Track<'_>>, Error> {
        let own = [number];
        let all = if alone { self.segments.get(number).map(|_| &own[..]) } else { self.satellites.get(number).map(|s| &s.segments[..]) };
        if let Some(&first) = all.and_then(|all| all.first()) { frames(tree, first)?; }
        for &i in all.unwrap_or_default() {
            self.segments[i].check()?;
            frames(tree, i)?;
        }
        if alone { self.only(number)? } else { self.track(number)? }.placed(tree, frames, mu)
    }
}

impl Sp3 {
    /// The frame that the file names, in a tree. The Earth orientation is to have tides. A name that is not known stands for ITRF.
    pub fn place<'a>(&self, tree: &mut Tree<'a>, from: Sources<'_, 'a>) -> Result<Frame, Error> {
        let upper = self.frame.to_uppercase();
        let year = ["IER", "ITR", "ITRF", "IGS", "IGB", "IGC", "SLR"].iter().find_map(|p| upper.strip_prefix(p).filter(|y| y.len() == 2 && y.bytes().all(|c| c.is_ascii_digit())));
        if let Some(year) = year {
            let year = year.parse().unwrap_or(0);
            let version = ItrfVersion::from_year(year)?;
            let conventions = match version.year() { ..2003 => Conventions::Iers1996, ..2010 => Conventions::Iers2003, _ => Conventions::Iers2010 };
            return from.earth(tree, EarthFrame::Realization(version), conventions);
        }
        match self.frame.as_str() { "GCRF" => super::Frame::Gcrf, "EME00" | "EME2K" => super::Frame::Eme2000, _ => super::Frame::Itrf }.place(tree, from)
    }

    /// A satellite in a frame of a tree, interpolated through the `samples` nearest points. Fails where Orekit cannot build its propagator.
    pub fn placed(&self, tree: &Tree<'_>, frame: Frame, satellite: usize, samples: usize, mu: f64) -> Result<Placed<Sp3Track<'_>>, Error> {
        let found = self.satellites.get(satellite).ok_or_else(|| Error::unchecked("no such satellite"))?;
        if found.segments.is_empty() { return Err(Orekit::NotEnoughPropagators.into()); }
        for s in &found.segments { enough(s.len(), samples as i64)?; }
        if samples > MAX_SAMPLES { return Err(Error::refused(format!("interpolation through {samples} points is not supported"))); }
        Ok(Placed { points: Sp3Track { file: self, satellite, samples }, frames: vec![[frame, inertial_above(tree, frame)]], mu, alone: false })
    }
}

impl super::Oem {
    /// The frame of a segment, and the inertial one of its orbits.
    pub fn frames<'a>(&self, names: &mut Names<'a>, tree: &mut Tree<'a>, segment: usize) -> Result<[Frame; 2], Error> {
        let frame = self.frame(names, tree, segment)?;
        Ok([frame, names.inertial(tree, frame)])
    }

    /// The frame of a segment.
    pub fn frame<'a>(&self, names: &mut Names<'a>, tree: &mut Tree<'a>, segment: usize) -> Result<Frame, Error> {
        let m = &self.metadata[segment];
        names.centered(tree, Some(&Center::new(&m.center)), Some(&FrameName::read(m.frame.clone(), &[FrameKind::Celestial])))
    }
}

impl super::Metadata {
    /// The frame to which a covariance of this segment refers.
    pub fn covariance_frame(&self, number: usize) -> Option<FrameName> {
        let own = &self.covariances.get(number)?.frame;
        let allowed: &[_] = if own.is_some() { &[FrameKind::Celestial, FrameKind::Orbit, FrameKind::Spacecraft] } else { &[FrameKind::Celestial] };
        Some(FrameName::read(own.as_ref().unwrap_or(&self.frame).clone(), allowed))
    }
}

impl<'f> Track<'f> {
    /// Puts the segments into frames of the tree. `frames` gives the own frame of each one, by its number in the file, and the inertial one for its orbits.
    /// The gravitational parameter (m³/s²) is needed for orbits only.
    pub fn placed<'t, E>(self, tree: &mut Tree<'t>, mut frames: impl FnMut(&mut Tree<'t>, usize) -> Result<[Frame; 2], E>, mu: f64) -> Result<Placed<Self>, E> {
        for &unused in &self.hidden { frames(tree, unused)?; }
        let frames = self.spans.iter().map(|s| frames(tree, s.1)).collect::<Result<_, E>>()?;
        Ok(Placed { alone: self.alone, points: self, frames, mu })
    }
}

/// All of these are errors in gaps and outside the data.
impl<P: Points> Placed<P> {
    fn at(&self, date: Epoch) -> Result<([Frame; 2], [Vector3; 3]), Error> {
        let (span, state) = self.points.at(date)?;
        Ok((self.frames[span], state.map(|[x, y, z]| Vector3::new(x, y, z))))
    }

    /// Position, velocity and acceleration.
    pub fn state(&self, tree: &Tree<'_>, to: Frame, date: Epoch) -> Result<State, Error> {
        let ([frame, _], state) = self.at(date)?;
        Ok(tree.state(frame, to, date, state).map(|v| [v.x, v.y, v.z]))
    }

    /// The position alone, which can differ from that of [`Placed::state`] in the last digits. For a whole satellite it comes from its orbit.
    pub fn position(&self, tree: &Tree<'_>, to: Frame, date: Epoch) -> Result<Vector3, Error> {
        let ([frame, inertial], state) = self.at(date)?;
        let (from, p) = if self.alone { (frame, state[0]) } else { (inertial, tree.state(frame, inertial, date, state)[0]) };
        Ok(tree.transform::<StaticTransform>(from, to, date).position(p))
    }

    /// The velocity alone. For a whole satellite Orekit takes the inertial frame of the first segment for that of all, which gives wrong results if they differ.
    pub fn velocity(&self, tree: &Tree<'_>, to: Frame, date: Epoch) -> Result<Vector3, Error> {
        let ([frame, inertial], state) = self.at(date)?;
        let (from, [p, v, _]) = if self.alone { (frame, state) } else { (self.frames[0][1], tree.state(frame, inertial, date, state)) };
        Ok(tree.transform::<Transform>(from, to, date).position_velocity(p, v).1)
    }

    /// The orbit and its frame, which is an inertial one.
    pub fn orbit(&self, tree: &Tree<'_>, date: Epoch) -> Result<(Orbit, Frame), Error> {
        let ([frame, inertial], state) = self.at(date)?;
        let [p, v, a] = tree.state(frame, inertial, date, state);
        Ok((Orbit::from_motion(Variables::Cartesian, p, v, a, self.mu)?, inertial))
    }
}
