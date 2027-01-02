//! Orbits between the lines of an OCM.
use super::block::Block;
use super::ocm::{History, Ocm};
use crate::ellipsoid::{Ellipsoid, Geodetic};
use crate::ephemeris::{EphemerisFile, Frame, Point, Satellite, Segment};
use crate::frames::{self, Tree};
use crate::math::{fast, Vector3};
use super::frames::{NameError, Names};

/// The name of the object of an OCM or ACM, or else one of its designators.
pub(super) fn satellite(metadata: &Block) -> &str { ["OBJECT_NAME", "INTERNATIONAL_DESIGNATOR", "OBJECT_DESIGNATOR"].iter().find_map(|k| metadata.text(k)).unwrap_or("UNKNOWN") }

impl Ocm {
    /// The trajectories as an ephemeris file with one satellite, or one of them alone. As in Orekit, all are interpolated by Hermite polynomials through one point more than INTERPOLATION_DEGREE, whatever INTERPOLATION says.
    /// The gravitational parameter is that which was given to the reader, not the one in the message. `body` is the ellipsoid of geodetic coordinates, whose center is that of the frame.
    pub fn orbits(&self, body: Option<Ellipsoid>, only: Option<usize>) -> Result<EphemerisFile, String> {
        let all = match only { Some(i) => self.trajectories.get(i..=i).ok_or("no such trajectory")?, None => &self.trajectories };
        let segments = all.iter().map(|t| self.segment(t, body)).collect::<Result<Vec<_>, _>>()?;
        Ok(EphemerisFile { satellites: vec![Satellite { id: self.satellite().into(), segments: (0..segments.len()).collect() }], segments })
    }

    /// Name of the object, or else one of its designators.
    pub fn satellite(&self) -> &str { satellite(&self.metadata) }

    fn segment(&self, t: &History, body: Option<Ellipsoid>) -> Result<Segment, String> {
        let (Some(&start), Some(&stop)) = (t.epochs.first(), t.epochs.last()) else { return Err("a trajectory without states".into()) };
        let triple = |s: &[f64; 9], k: usize| [s[k], s[k + 1], s[k + 2]];
        let points = t.epochs.iter().enumerate().map(|(i, &date)| self.state(t, i, body).map(|s| Point { date, state: [triple(&s, 0), triple(&s, 3), triple(&s, 6)] })).collect::<Result<_, _>>()?;
        let derivatives = match t.metadata.text("TRAJ_TYPE") { Some("CARTP") => 0, Some("CARTPVA") => 2, _ => 1 };
        let frame = Frame::Other(t.metadata.frame("TRAJ_REF_FRAME").map_or_else(String::new, |f| f.name.clone()));
        Ok(Segment::new(frame, [start, stop], t.metadata.integer("INTERPOLATION_DEGREE").unwrap_or(3) as i64 + 1, derivatives, points))
    }

    /// The frame of a trajectory in a tree, and the inertial one of its orbits.
    pub fn frames<'a>(&self, names: &mut Names<'a>, tree: &mut Tree<'a>, trajectory: usize) -> Result<[frames::Frame; 2], NameError> {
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
