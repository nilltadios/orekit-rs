//! Names and places of the frames that Orekit knows.
use super::{Data, Earth, EarthFrame, Frame, Tree, Way};
use crate::bodies::{BodyFrame, Ephemeris};
use crate::frames::{Conventions, ItrfVersion};

impl<'a> Tree<'a> {
    /// A frame of the Earth, with those above it. Asking again gives the same one. Those that Orekit has only once, with or without corrections,
    /// are shared: the mean equator of the date, the ecliptic, and Veis 1950, which belongs to the 1996 conventions without corrections.
    pub fn earth(&mut self, earth: &'a Earth, frame: EarthFrame) -> Frame {
        self.place(if earth.eop.corrected { Data::Given(earth) } else { Data::Bare(earth.eop.conventions) }, frame)
    }

    /// A frame of the Earth without any corrections.
    pub fn uncorrected(&mut self, conventions: Conventions, frame: EarthFrame) -> Frame { self.place(Data::Bare(conventions), frame) }

    /// True equator and mean equinox of the date, the frame of two-line elements.
    pub fn teme(&mut self) -> Frame {
        let parent = self.uncorrected(Conventions::Iers1996, EarthFrame::Tod);
        self.known(parent, Way::Teme, || "TEME".into(), true)
    }

    /// A frame of the Sun, the Moon, a planet or a barycenter, with those above it. Asking again gives the same one, but only for the same
    /// ephemeris: a copy of it has frames of its own, and the way between both changes the last digits. Frames at Lagrange points stand still
    /// here, see [`Tree::lagrange`].
    pub fn body(&mut self, ephemeris: &'a Ephemeris, frame: BodyFrame) -> Frame {
        let Some(parent) = frame.parent() else { return Self::GCRF };
        let parent = self.body(ephemeris, parent);
        self.known(parent, Way::Body(ephemeris, frame), || frame.name(), frame.is_inertial())
    }

    /// A frame of [`Tree::body`] if it is there already.
    pub(crate) fn find_body(&self, frame: BodyFrame) -> Option<Frame> {
        if frame.parent().is_none() { return Some(Self::GCRF); }
        self.nodes.iter().position(|n| matches!(n.way, Way::Body(_, f) if f == frame)).map(|i| Frame(i as u32))
    }

    /// Whether it is GCRF or a frame of the Earth from above, other than an ITRF brought to one realization.
    pub(crate) fn is_predefined(&self, frame: Frame) -> bool {
        frame == Self::GCRF || matches!(self.node(frame).way, Way::Teme | Way::Earth(..)) && self.realization(frame).is_none()
    }

    /// The same frame as detectors of events know it, if satellites can be watched there.
    pub(crate) fn for_events(&self, frame: Frame) -> Option<crate::events::Frame> {
        use crate::events::Frame::{Gcrf, Of, Teme};
        match self.node(frame).way { _ if frame == Self::GCRF => Some(Gcrf), Way::Teme => Some(Teme), Way::Body(_, f) => Some(Of(f)), _ => None }
    }

    /// The realization to which an ITRF was brought.
    pub(crate) fn realization(&self, frame: Frame) -> Option<ItrfVersion> {
        if let Way::Earth(_, EarthFrame::Realization(version)) = self.node(frame).way { Some(version) } else { None }
    }

    fn place(&mut self, data: Data<'a>, frame: EarthFrame) -> Frame {
        use EarthFrame::*;
        let (conventions, corrected) = match data { Data::Bare(c) => (c, false), Data::Given(e) => (e.eop.conventions, true) };
        let year = conventions.year();
        let bare = Data::Bare(conventions);
        let (above, data) = match frame {
            Gcrf => return Self::GCRF,
            Eme2000 => (Self::GCRF, Data::Bare(Conventions::Iers2010)),
            // the corrections of 1996 include the frame bias
            Mod if corrected && conventions == Conventions::Iers1996 => (Self::GCRF, bare),
            Mod => (self.place(bare, Eme2000), bare),
            // its mean equator is always the one for corrections
            Ecliptic if conventions == Conventions::Iers1996 => (self.known(Self::GCRF, Way::Earth(bare, Mod), || format!("MOD/{year}"), true), bare),
            Ecliptic => (self.place(bare, Mod), bare),
            Veis1950 => { let bare = Data::Bare(Conventions::Iers1996); (self.place(bare, Gtod), bare) }
            Cirf => (Self::GCRF, data),
            _ => (self.place(data, frame.above()), data),
        };
        let corrections = match data { Data::Given(e) if e.eop.tides => "accurate EOP", Data::Given(_) => "simple EOP", Data::Bare(_) => "without EOP" };
        let inertial = matches!(frame, Eme2000 | Mod | Tod | Ecliptic | Cirf | Veis1950);
        self.known(above, Way::Earth(data, frame), || match frame {
            Gcrf | Eme2000 => "EME2000".into(),
            Mod if conventions == Conventions::Iers1996 && !corrected => format!("MOD/{year} without EOP"),
            Mod => format!("MOD/{year}"),
            Ecliptic => format!("Ecliptic/{year}"),
            Tod => format!("TOD/{year} {corrections}"),
            Gtod => format!("GTOD/{year} {corrections}"),
            Cirf => format!("CIRF/{year} {corrections}"),
            Tirf => format!("TIRF/{year} {corrections}"),
            ItrfEquinox => format!("Equinox/{year}-based ITRF {corrections}"),
            Itrf => format!("CIO/{year}-based ITRF {corrections}"),
            Realization(version) => format!("ITRF-{}/CIO/{year}-based ITRF {corrections}", version.year()),
            Pz9011 => "PZ90.11".into(),
            Veis1950 => "VEIS1950".into(),
        }, inertial)
    }

    /// The frame that hangs in this way already, or else a new one.
    fn known(&mut self, parent: Frame, way: Way<'a>, name: impl FnOnce() -> String, inertial: bool) -> Frame {
        let known = self.nodes.iter().position(|n| n.parent == Some(parent) && n.way.is(&way));
        known.map_or_else(|| self.add(parent, way, name(), inertial), |i| Frame(i as u32))
    }
}

impl EarthFrame {
    /// The frame above, for those whose place does not depend on the conventions.
    fn above(self) -> Self {
        match self {
            Self::Tod => Self::Mod,
            Self::Gtod => Self::Tod,
            Self::ItrfEquinox => Self::Gtod,
            Self::Tirf => Self::Cirf,
            Self::Itrf | Self::Realization(_) => Self::Tirf,
            Self::Pz9011 => Self::Realization(ItrfVersion::I2008),
            _ => Self::Gcrf,
        }
    }
}

impl Way<'_> {
    /// Whether both are the same frame of Orekit.
    fn is(&self, other: &Self) -> bool {
        match (self, other) {
            (Self::Teme, Self::Teme) => true,
            (Self::Earth(a, f), Self::Earth(b, g)) => f == g && match (a, b) {
                (Data::Bare(a), Data::Bare(b)) => a == b,
                (Data::Given(a), Data::Given(b)) => std::ptr::eq(*a, *b),
                _ => false,
            },
            (Self::Body(a, f), Self::Body(b, g)) => f == g && std::ptr::eq(*a, *b),
            _ => false,
        }
    }
}
