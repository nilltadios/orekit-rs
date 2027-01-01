//! Orbits between the lines of an OCM.
use super::ocm::{History, Ocm};
use crate::ellipsoid::{Ellipsoid, Geodetic};
use crate::ephemeris::{EphemerisFile, Frame, Point, Satellite, Segment};
use crate::frames::{self, Tree};
use crate::math::{fast, Vector3};
use super::frames::Names;
use super::token::Outcome;
use crate::errors::Error;

impl Ocm {
    /// The trajectories as an ephemeris file with one satellite, or one of them alone. As in Orekit, all are interpolated by Hermite polynomials through one point more than INTERPOLATION_DEGREE, whatever INTERPOLATION says.
    /// The gravitational parameter is that which was given to the reader, not the one in the message. `body` is the ellipsoid of geodetic coordinates, whose center is that of the frame. The frames are those of
    /// [`Ocm::frames`]: if several things are missing, the error is that which Orekit finds first, which asks for the first frame, and then looks at the elements and the frame of one trajectory after the other.
    pub fn orbits<'a>(&self, names: &mut Names<'a>, tree: &mut Tree<'a>, body: Option<Ellipsoid>, only: Option<usize>) -> Outcome<EphemerisFile> {
        let all = only.map_or(0..self.trajectories.len(), |i| i..i + 1);
        if all.end > self.trajectories.len() { return Err(Error::unchecked("no such trajectory")); }
        if !all.is_empty() { self.frames(names, tree, all.start)?; }
        let mut segments = Vec::with_capacity(all.len());
        for i in all {
            let segment = self.segment(&self.trajectories[i], body)?;
            segment.check()?;
            self.frames(names, tree, i)?;
            segments.push(segment);
        }
        Ok(EphemerisFile { satellites: vec![Satellite { id: self.satellite().into(), segments: (0..segments.len()).collect() }], segments })
    }

    /// Name of the object, or else one of its designators.
    pub fn satellite(&self) -> &str { ["OBJECT_NAME", "INTERNATIONAL_DESIGNATOR", "OBJECT_DESIGNATOR"].iter().find_map(|k| self.metadata.text(k)).unwrap_or("UNKNOWN") }

    fn segment(&self, t: &History, body: Option<Ellipsoid>) -> Outcome<Segment> {
        let (Some(&start), Some(&stop)) = (t.epochs.first(), t.epochs.last()) else { return Err(Error::unchecked("a trajectory without states")) };
        let triple = |s: &[f64; 9], k: usize| [s[k], s[k + 1], s[k + 2]];
        let points = t.epochs.iter().enumerate().map(|(i, &date)| self.state(t, i, body).map(|s| Point { date, state: [triple(&s, 0), triple(&s, 3), triple(&s, 6)] })).collect::<Result<_, _>>()?;
        let derivatives = match t.metadata.text("TRAJ_TYPE") { Some("CARTP") => 0, Some("CARTPVA") => 2, _ => 1 };
        let frame = Frame::Other(t.metadata.frame("TRAJ_REF_FRAME").map_or_else(String::new, |f| f.name.clone()));
        Ok(Segment::new(frame, [start, stop], t.metadata.integer("INTERPOLATION_DEGREE").unwrap_or(3) as i64 + 1, derivatives, points))
    }

    /// The frame of a trajectory in a tree, and the inertial one of its orbits.
    pub fn frames<'a>(&self, names: &mut Names<'a>, tree: &mut Tree<'a>, trajectory: usize) -> Outcome<[frames::Frame; 2]> {
        let frame = names.states(tree, &self.trajectories[trajectory].metadata)?;
        Ok([frame, names.inertial(tree, frame)])
    }
}

/// Position and velocity for longitude, latitude, the angle of the velocity above the horizon and its azimuth from north, altitude and speed.
pub(super) fn geodetic([longitude, latitude, above, azimuth, altitude, speed]: [f64; 6], body: Ellipsoid) -> [f64; 9] {
    let g = Geodetic::normalized(latitude, longitude, altitude);
    let ((sb, cb), (sa, ca)) = (fast::sin_cos(above), fast::sin_cos(azimuth));
    let (p, v) = (body.position(&g), Vector3::combine([speed * cb * sa, speed * cb * ca, speed * sb], [g.east(), g.north(), g.zenith()]));
    [p.x, p.y, p.z, v.x, v.y, v.z, 0.0, 0.0, 0.0]
}
