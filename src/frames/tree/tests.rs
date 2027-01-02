use super::*;
use crate::ellipsoid::Ellipsoid;
use crate::frames::{Conditions, Grid, Interpolating};
use crate::ground::Station;
use crate::lof::Lof;
use crate::math::Vector3;
use crate::orbits::Orbit;
use crate::propagation::Variables;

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

#[test]
fn what_hangs_on_moving_things() {
    let mut tree = Tree::new(&utc());
    let itrf = tree.uncorrected(Conventions::Iers2010, EarthFrame::Itrf);
    let station = tree.station(itrf, &Station::new(&Ellipsoid::WGS84, 0.7, 0.3, 100.0), "station");
    let orbit = Orbit::from_motion(Variables::Cartesian, Vector3::new(7e6, 0.0, 0.0), Vector3::new(0.0, 5300.0, 5300.0), Vector3::ZERO, 3.986004415e14).unwrap();
    let ship = tree.orbital(Tree::GCRF, Lof::from_name("LVLH_CCSDS").unwrap(), on_orbit(Tree::GCRF, orbit, Epoch::J2000), "ship");
    let date = Epoch::J2000.shifted(1000.0);
    // the center of the Earth is straight below both
    let seen = tree.tracking(station, itrf, date, Vector3::ZERO);
    assert!(seen.elevation < -1.56 && (seen.range - 6.37e6).abs() < 1e4);
    let center = tree.position(Tree::GCRF, ship, date, Vector3::ZERO);
    assert!((center - Vector3::new(0.0, 0.0, orbit.shifted(1000.0).unwrap().position.norm())).norm() < 1e-6);
    assert_eq!(tree.orbit(&orbit, itrf, Tree::GCRF, date).unwrap_err().to_string(), tree.orbit(&orbit, Tree::GCRF, itrf, date).unwrap_err().to_string());
    let teme = tree.teme();
    let back = tree.orbit(&tree.orbit(&orbit, Tree::GCRF, teme, date).unwrap(), teme, Tree::GCRF, date).unwrap();
    assert!((back.position - orbit.position).norm() < 1e-7);
}

#[test]
fn a_frame_that_does_not_move_can_be_interpolated() {
    let mut tree = Tree::new(&utc());
    let shift = FullTransform { translation: Vector3::new(1.0, 2.0, 3.0), ..FullTransform::IDENTITY };
    let fixed = tree.fixed(Tree::GCRF, shift, "fixed", true);
    let grid = Grid { step: 60.0, series: 1, span: 1e5, gap: 1e4 };
    let between = tree.hang(Tree::GCRF, Hanging::interpolated(fixed, Interpolating::new(4, Conditions::VALUES, grid).unwrap()), "between", true);
    let p = tree.position(Tree::GCRF, between, Epoch::J2000.shifted(1234.5), Vector3::ZERO);
    assert!((p - shift.translation).norm() < 1e-12);
}

#[test]
fn frames_after_one_that_is_not_defined_are_not_asked() {
    use std::sync::atomic::{AtomicU32, Ordering::Relaxed};
    let asked = AtomicU32::new(0);
    let mut tree = Tree::new(&utc());
    let above = tree.moving(Tree::GCRF, |_: Epoch| { asked.fetch_add(1, Relaxed); FullTransform::IDENTITY }, "above", false);
    let nowhere = Vector3::new(f64::NAN, f64::NAN, f64::NAN);
    let lost = tree.moving(above, move |_: Epoch| FullTransform { translation: nowhere, ..FullTransform::IDENTITY }, "lost", false);
    // no finite axes either, which would be those of some frame on the way
    let t: StaticTransform = tree.transform(Tree::GCRF, lost, Epoch::J2000);
    assert!(t.translation.x.is_nan() && t.rotation.q0.is_nan() && asked.load(Relaxed) == 0);
    let back: FullTransform = tree.transform(lost, Tree::GCRF, Epoch::J2000);
    assert!(back.translation.x.is_nan() && back.turn.rotation.q0.is_nan() && asked.load(Relaxed) == 0);
    tree.transform::<StaticTransform>(Tree::GCRF, above, Epoch::J2000);
    assert_eq!(asked.load(Relaxed), 1);
}

/// How frames hang on each other.
#[derive(Clone, Copy, Debug)]
enum Chained { Orbit, Origin, Turned, Interpolated, Shifted }

/// How much stack one more frame of a chain needs, each of which is found by going through the one before it.
fn stack_of_a_level<T: crate::math::scalar::Scalar, L: field::FieldLevel<T>>(how: Chained, shift: T) -> usize {
    use crate::frames::{FieldTransform, FieldTree, Shifting};
    let used = |levels: usize| {
        let utc = utc();
        let mut tree = Tree::new(&utc);
        let mut top = tree.moving(Tree::GCRF, |_: Epoch| FullTransform::IDENTITY, "deepest", true);
        let deepest = top;
        let grid = Grid { step: 60.0, series: 1, span: 1e5, gap: 1e4 };
        let orbit = Orbit::from_motion(Variables::Cartesian, Vector3::new(7e6, 0.0, 0.0), Vector3::new(0.0, 5300.0, 5300.0), Vector3::ZERO, 3.986004415e14).unwrap();
        for k in 0..levels {
            let name = format!("level {k}");
            let between = || Interpolating::new(4, Conditions::VALUES, grid).unwrap();
            top = match how {
                Chained::Orbit => tree.orbital(Tree::GCRF, Lof::from_name("LVLH_CCSDS").unwrap(), on_orbit(top, orbit, Epoch::J2000), name),
                Chained::Origin => tree.centered(Tree::GCRF, Mover::origin(top), name, true),
                Chained::Turned => tree.turned(Tree::GCRF, top, name, true),
                Chained::Interpolated => tree.hang(Tree::GCRF, Hanging::interpolated(top, between()), name, true),
                Chained::Shifted => tree.hang(Tree::GCRF, Hanging::shifted(top, Shifting::new(between())), name, true),
            };
        }
        let lowest = std::cell::Cell::new(0);
        let mut tree = FieldTree::new(&tree);
        tree.give(deepest, |_: &crate::time::FieldEpoch<T>| { let here = 0_u8; lowest.set(std::ptr::from_ref(&here).addr()); <FieldTransform<T> as crate::frames::Chain>::IDENTITY });
        let here = 0_u8;
        let date = crate::time::FieldEpoch::from(Epoch::J2000.shifted(100.0)).shifted_by(shift);
        assert!(tree.transform::<L>(Tree::GCRF, top, &date).is_ok());
        std::ptr::from_ref(&here).addr() - lowest.get()
    };
    // the first two differ from those after them
    (used(6) - used(3)) / 3
}

#[test]
fn a_chain_of_frames_needs_little_stack() {
    use crate::frames::{FieldStaticTransform, FieldTransform};
    use crate::math::gradient::Gradient;
    use crate::math::scalar::Derivative2;
    type Many = Derivative2<Gradient<20>>;
    let many = Many { v: Gradient::variable(0, 1.0), d: Gradient::variable(1, 1.0), dd: Gradient::variable(2, 0.0) };
    let one = Gradient::<1>::variable(0, 1.0);
    let work = move || for how in [Chained::Orbit, Chained::Origin, Chained::Turned, Chained::Interpolated, Chained::Shifted] {
        let levels = [stack_of_a_level::<Many, FieldTransform<Many>>(how, many), stack_of_a_level::<Many, FieldStaticTransform<Many>>(how, many), stack_of_a_level::<_, FieldTransform<_>>(how, one)];
        println!("{how:?}: {levels:?} bytes");
        // without optimization; it was up to 442,048 with changes of frame on the stack
        assert!(levels.iter().all(|&level| level < 16_384), "{how:?}: {levels:?}");
    };
    std::thread::Builder::new().stack_size(1 << 29).spawn(work).unwrap().join().unwrap();
}

/// A tree with so many frames that each follow an orbit in the one before, and the last of them.
fn following(utc: &Utc, levels: usize) -> (Tree<'_>, Frame) {
    let (mut tree, mut top) = (Tree::new(utc), Tree::GCRF);
    let orbit = Orbit::from_motion(Variables::Cartesian, Vector3::new(7e6, 0.0, 0.0), Vector3::new(0.0, 5300.0, 5300.0), Vector3::ZERO, 3.986004415e14).unwrap();
    for k in 0..levels { top = tree.orbital(Tree::GCRF, Lof::from_name("LVLH_CCSDS").unwrap(), on_orbit(top, orbit, Epoch::J2000), format!("level {k}")); }
    (tree, top)
}

#[test]
fn long_chains_of_frames_do_not_fill_the_stack() {
    use crate::frames::{FieldStaticTransform, FieldTree};
    use crate::math::gradient::Gradient;
    let (utc, date) = (utc(), Epoch::J2000.shifted(100.0));
    let (tree, top) = following(&utc, 5000);
    // a thread with little stack gets what one with much has
    let little = || std::thread::scope(|s| std::thread::Builder::new().stack_size(1 << 20).spawn_scoped(s, || tree.transform::<FullTransform>(Tree::GCRF, top, date)).unwrap().join().unwrap());
    let change = little();
    assert!(change.translation.x.is_finite() && change.turn.rate.y.is_finite());
    assert_eq!(change, tree.transform::<FullTransform>(Tree::GCRF, top, date));
    let (tree, top) = following(&utc, 51);
    let mut tree = FieldTree::new(&tree);
    let at = crate::time::FieldEpoch::from(date).shifted_by(Gradient::<1>::variable(0, 1.0));
    assert!(matches!(tree.transform::<FieldStaticTransform<_>>(Tree::GCRF, top, &at), Err(FrameError::LongChain { frames: 51, most: 50, .. })));
    tree.allow_chains(51);
    assert!(tree.transform::<FieldStaticTransform<_>>(Tree::GCRF, top, &at).is_ok());
}
