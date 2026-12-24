use super::*;
use crate::math::Vector3;

fn utc() -> Utc { Utc::parse_tai_utc_dat(" 1972 JAN  1 =JD 2441317.5  TAI-UTC=  10.0       S + (MJD - 41317.) X 0.0      S\n").unwrap() }

#[test]
fn frames_have_their_places() {
    let mut tree = Tree::new(&utc());
    let teme = tree.teme();
    let up: Vec<_> = (0..=tree.depth(teme)).map(|i| tree.name(tree.ancestor(teme, i).unwrap()).to_string()).collect();
    assert_eq!(up, ["TEME", "TOD/1996 without EOP", "MOD/1996 without EOP", "EME2000", "GCRF"]);
    assert_eq!(tree.teme(), teme);
    assert_eq!(tree.ancestor(teme, 5).unwrap_err().to_string(), "frame TEME has depth 4, it cannot have an ancestor 5 levels above");
    let itrf = tree.uncorrected(Conventions::Iers2010, EarthFrame::Itrf);
    assert_eq!(tree.common(teme, itrf), Tree::GCRF);
    assert!(tree.is_below(teme, Tree::GCRF) && !tree.is_below(teme, itrf) && !tree.is_below(teme, teme));
}

#[test]
fn a_transform_and_the_one_back_cancel() {
    let mut tree = Tree::new(&utc());
    let teme = tree.teme();
    let shift = FullTransform { translation: Vector3::new(1.0, 2.0, 3.0), ..FullTransform::IDENTITY };
    let ship = tree.moving(teme, move |date: Epoch| shift.shifted(date.since(Epoch::J2000)), "ship", false);
    let camera = tree.fixed(ship, shift, "camera", false);
    let itrf = tree.uncorrected(Conventions::Iers2003, EarthFrame::Itrf);
    let there: StaticTransform = tree.transform(camera, itrf, Epoch::J2000);
    let back: StaticTransform = tree.transform(itrf, camera, Epoch::J2000);
    let p = Vector3::new(7e6, -1e6, 2e6);
    assert!((back.position(there.position(p)) - p).norm() < 1e-8);
    assert_eq!(tree.transform::<Transform>(camera, camera, Epoch::J2000), Transform::IDENTITY);
}
