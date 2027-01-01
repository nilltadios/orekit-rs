//! The tree of Earth frames, with the transform between any two of them.
mod field;
pub use field::FieldDetail;
pub(super) use field::FieldInstant;
use super::conventions::{Conventions, Nutation};
use super::dual::{Dual, DualRotation};
use super::equinox::{centuries, eme2000_to_teme, gcrf_to_eme2000, gcrf_to_teme, nutation, precession, teme_to_gcrf_static};
use super::realizations::ItrfVersion;
use super::tables::PZ90_11;
use super::{Earth, EopValues, Spin, Transform};
use crate::math::fast::TWO_PI;
use crate::math::{Convention, Rotation, Vector3};
use crate::time::{Epoch, TimeOffset, JULIAN_DAY};
use std::cell::OnceCell;

/// A frame of the conventions and corrections held by [`Earth::eop`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum EarthFrame {
    Gcrf, Eme2000,
    /// Mean of date, true of date, and Greenwich true of date.
    Mod, Tod, Gtod,
    /// ITRF reached through the equinox-based frames.
    ItrfEquinox,
    Cirf, Tirf, Itrf,
    /// ITRF brought to one realization, whatever the Earth orientation data refer to.
    Realization(ItrfVersion),
    /// The frame of GLONASS.
    Pz9011,
    /// Mean ecliptic and equinox of date.
    Ecliptic,
    /// Veis 1950; Orekit has it for the 1996 conventions without corrections.
    Veis1950,
}

impl EarthFrame {
    /// By number, for other languages; a realization is its year.
    pub fn from_id(id: i32) -> Option<Self> {
        use EarthFrame::*;
        let named = [Gcrf, Eme2000, Mod, Tod, Gtod, ItrfEquinox, Cirf, Tirf, Itrf, Pz9011, Ecliptic, Veis1950];
        named.get(usize::try_from(id).ok()?).copied().or_else(|| if id > 1900 { ItrfVersion::from_year(id).ok().map(Realization) } else { None })
    }

    /// Whether it is reached through the sidereal time.
    fn turning(self) -> bool { matches!(self, Self::Gtod | Self::ItrfEquinox | Self::Veis1950) }

    pub(super) fn parent(self, earth: &Earth) -> Option<Self> {
        Some(match self {
            Self::Gcrf => return None,
            // the corrections of 1996 include the frame bias
            Self::Mod if earth.eop.conventions == Conventions::Iers1996 && earth.eop.corrected => Self::Gcrf,
            Self::Eme2000 | Self::Cirf => Self::Gcrf,
            Self::Mod => Self::Eme2000,
            Self::Tod | Self::Ecliptic => Self::Mod,
            Self::Gtod => Self::Tod,
            Self::ItrfEquinox | Self::Veis1950 => Self::Gtod,
            Self::Tirf => Self::Cirf,
            Self::Itrf | Self::Realization(_) => Self::Tirf,
            Self::Pz9011 => Self::Realization(ItrfVersion::I2008),
        })
    }

    fn depth(self, earth: &Earth) -> usize { self.parent(earth).map_or(0, |p| 1 + p.depth(earth)) }
}

/// What several frames need at one date, computed at most once.
pub struct Instant<'a> {
    pub(super) earth: &'a Earth,
    pub(super) date: Epoch,
    /// Julian centuries since J2000.0, rounded as for differentiated numbers.
    tc: Dual,
    /// Whether sidereal time is needed.
    sidereal: bool,
    eop: OnceCell<EopValues>,
    nutation: OnceCell<(Nutation, [Dual; 2])>,
}

impl Instant<'_> {
    fn eop(&self) -> &EopValues { self.eop.get_or_init(|| self.earth.eop.at(self.date)) }
    pub(super) fn nutation(&self) -> &(Nutation, [Dual; 2]) {
        self.nutation.get_or_init(|| (self.earth.eop.conventions.nutation(self.date, self.tc, self.sidereal), self.earth.eop.nutation_offsets(self.date)))
    }

    /// From the parent of `frame` to `frame`.
    pub(super) fn step(&self, frame: EarthFrame) -> Transform {
        let (earth, date) = (self.earth, self.date);
        let conventions = earth.eop.conventions;
        let still = |rotation| Spin { rotation, rate: Vector3::ZERO };
        let spin = match frame {
            EarthFrame::Gcrf => Spin::IDENTITY,
            EarthFrame::Eme2000 => still(gcrf_to_eme2000()),
            EarthFrame::Mod => precession(conventions, self.tc).spin(),
            EarthFrame::Tod => {
                let (n, [dd_psi, dd_epsilon]) = self.nutation();
                nutation(conventions, self.tc, n.psi + *dd_psi, n.epsilon + *dd_epsilon).spin()
            }
            EarthFrame::Gtod => {
                let (n, [dd_psi, _]) = self.nutation();
                let angle = conventions.apparent_sidereal_time(date, earth.ut1_tai(date, self.eop()), n, dd_psi.v);
                earth.turning(angle, self.eop())
            }
            EarthFrame::Cirf => still(earth.gcrf_to_cirf(date, self.eop(), None)),
            EarthFrame::Tirf => earth.cirf_to_tirf(date, self.eop()),
            EarthFrame::Itrf | EarthFrame::ItrfEquinox => still(earth.tirf_to_itrf(date, self.eop())),
            EarthFrame::Realization(version) => {
                let raw = Transform::from(still(earth.tirf_to_itrf(date, self.eop())));
                let of_data = earth.eop.itrf_version(date);
                return if of_data == version { raw } else { raw.then(&of_data.to(version, date)) };
            }
            EarthFrame::Pz9011 => return PZ90_11.at(date),
            EarthFrame::Ecliptic => DualRotation::about(1, Dual::polynomial(conventions.precession()[3], self.tc)).spin(),
            EarthFrame::Veis1950 => veis(earth, date),
        };
        spin.into()
    }

    fn down(&self, from: EarthFrame, to: EarthFrame) -> Transform {
        let (mut t, mut f) = (Transform::IDENTITY, to);
        while f != from {
            t = self.step(f).then(&t);
            f = f.parent(self.earth).unwrap_or(from);
        }
        t
    }
}

/// 1950-01-01T00:00:00 TAI, from which the angle of Veis is counted.
const VEIS_START: Epoch = Epoch(TimeOffset { seconds: (33282 - 51544) * 86400 - 43200, attos: 0 });

fn veis(earth: &Earth, date: Epoch) -> Spin {
    let days = (date.since(VEIS_START) + earth.utc.offset_from_tai(date).to_f64() + 0.0) / JULIAN_DAY;
    let part = days - days as i32 as f64;
    let angle = (1.746647708617871 + 0.17202179573714597e-1 * days + TWO_PI * part) % TWO_PI;
    Spin { rotation: Rotation::from_axis_angle(Vector3::PLUS_K, angle, Convention::VectorOperator), rate: Vector3::new(0.0, 0.0, -7.292115146705209e-5) }
}

impl Earth {
    /// Exact change of frame, as from `FramesFactory.getNonInterpolatingTransform`.
    pub fn transform(&self, from: EarthFrame, to: EarthFrame, date: Epoch) -> Transform {
        let at = self.instant(date, true, from.turning() != to.turning());
        // nearest frame above both
        let (mut a, mut b) = (from, to);
        while a != b {
            let (da, db) = (a.depth(self), b.depth(self));
            if da >= db { a = a.parent(self).unwrap_or(EarthFrame::Gcrf); }
            if db >= da { b = b.parent(self).unwrap_or(EarthFrame::Gcrf); }
        }
        let down = at.down(a, to);
        if from == a { down } else { at.down(a, from).inverse().then(&down) }
    }

    /// Change of frame from GCRF or TEME, rounded as Orekit does for positions only, which leaves the rates undefined,
    /// or else for positions and velocities.
    pub(crate) fn seen_from(&self, teme: bool, to: EarthFrame, date: Epoch, moving: bool) -> Transform {
        let at = self.instant(date, moving, to.turning());
        let mut top = to;
        while !matches!(top, EarthFrame::Gcrf | EarthFrame::Eme2000) { top = top.parent(self).unwrap_or(EarthFrame::Gcrf); }
        if !teme { return at.down(EarthFrame::Gcrf, to); }
        // TEME hangs below EME2000
        let to_top = if top == EarthFrame::Eme2000 { eme2000_to_teme(date, at.tc).inverse() }
            else if moving { gcrf_to_teme(date).inverse() } else { Spin { rotation: teme_to_gcrf_static(date), rate: Vector3::ZERO } };
        Transform::from(to_top).then(&at.down(top, to))
    }

    pub(super) fn instant(&self, date: Epoch, moving: bool, sidereal: bool) -> Instant<'_> {
        Instant { earth: self, date, sidereal, tc: centuries(date, moving), eop: OnceCell::new(), nutation: OnceCell::new() }
    }
}
