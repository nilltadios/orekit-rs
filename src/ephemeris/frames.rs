//! States of files in the frames of a tree.
use super::{State, Track};
use crate::ccsds::{Center, FrameKind, FrameName, NameError, Names};
use crate::frames::{Frame, StaticTransform, Transform, Tree};
use crate::math::Vector3;
use crate::orbits::Orbit;
use crate::propagation::Variables;
use crate::time::Epoch;

/// A satellite whose segments are given in frames of a tree: the counterpart of the propagators that Orekit makes from files, one for the whole
/// satellite or one for a single segment, which round some results in different ways.
pub struct Placed<'f> {
    track: Track<'f>,
    /// The frame of each segment of the track, and the inertial one of its orbits.
    frames: Vec<[Frame; 2]>,
    mu: f64,
}

impl super::Oem {
    /// The frame of a segment, and the inertial one of its orbits.
    pub fn frames<'a>(&self, names: &mut Names<'a>, tree: &mut Tree<'a>, segment: usize) -> Result<[Frame; 2], NameError> {
        let frame = self.frame(names, tree, segment)?;
        Ok([frame, names.inertial(tree, frame)])
    }

    /// The frame of a segment.
    pub fn frame<'a>(&self, names: &mut Names<'a>, tree: &mut Tree<'a>, segment: usize) -> Result<Frame, NameError> {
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
    pub fn placed<'t, E>(self, tree: &mut Tree<'t>, mut frames: impl FnMut(&mut Tree<'t>, usize) -> Result<[Frame; 2], E>, mu: f64) -> Result<Placed<'f>, E> {
        for &unused in &self.hidden { frames(tree, unused)?; }
        let frames = self.spans.iter().map(|s| frames(tree, s.1)).collect::<Result<_, E>>()?;
        Ok(Placed { track: self, frames, mu })
    }
}

/// All of these are `None` in gaps and outside the data.
impl Placed<'_> {
    fn at(&self, date: Epoch) -> Option<([Frame; 2], [Vector3; 3])> {
        let span = self.track.span(date);
        let state = self.track.segments[self.track.spans[span].1].state(date)?;
        Some((self.frames[span], state.map(|[x, y, z]| Vector3::new(x, y, z))))
    }

    /// Position, velocity and acceleration.
    pub fn state(&self, tree: &Tree<'_>, to: Frame, date: Epoch) -> Option<State> {
        let ([frame, _], state) = self.at(date)?;
        Some(tree.state(frame, to, date, state).map(|v| [v.x, v.y, v.z]))
    }

    /// The position alone, which can differ from that of [`Placed::state`] in the last digits. For a whole satellite it comes from its orbit.
    pub fn position(&self, tree: &Tree<'_>, to: Frame, date: Epoch) -> Option<Vector3> {
        let ([frame, inertial], state) = self.at(date)?;
        let (from, p) = if self.track.alone { (frame, state[0]) } else { (inertial, tree.state(frame, inertial, date, state)[0]) };
        Some(tree.transform::<StaticTransform>(from, to, date).position(p))
    }

    /// The velocity alone. For a whole satellite Orekit takes the inertial frame of the first segment for that of all, which gives wrong results if they differ.
    pub fn velocity(&self, tree: &Tree<'_>, to: Frame, date: Epoch) -> Option<Vector3> {
        let ([frame, inertial], state) = self.at(date)?;
        let (from, [p, v, _]) = if self.track.alone { (frame, state) } else { (self.frames[0][1], tree.state(frame, inertial, date, state)) };
        Some(tree.transform::<Transform>(from, to, date).position_velocity(p, v).1)
    }

    /// The orbit and its frame, which is an inertial one.
    pub fn orbit(&self, tree: &Tree<'_>, date: Epoch) -> Option<(Orbit, Frame)> {
        let ([frame, inertial], state) = self.at(date)?;
        let [p, v, a] = tree.state(frame, inertial, date, state);
        Some((Orbit::from_motion(Variables::Cartesian, p, v, a, self.mu)?, inertial))
    }
}
