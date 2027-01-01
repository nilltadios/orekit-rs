//! Sets of arcs of one circle, each from a phase to a larger one, in order (`ArcsSet`).
use super::Arcs;
use std::f64::consts::PI;
use crate::math::fast::{normalize_angle, TWO_PI};

fn whole(arcs: &[[f64; 2]]) -> bool { matches!(arcs, [[from, to]] if to - from >= TWO_PI) }
/// The phase of an end from 0 to 2 pi, which itself counts as 0. The number before it gives one just below 0, as in Hipparchus.
fn on_circle(phase: f64) -> f64 { normalize_angle(phase, PI) }

/// What is in one of two sets. Ends of the second that are close to one of the first are taken for the same.
pub(super) fn unite(a: &Arcs, b: &Arcs, tolerance: f64) -> Arcs {
    if whole(a) || whole(b) { return vec![[0.0, TWO_PI]]; }
    let ends = |arcs: &Arcs| arcs.iter().map(|a| a.map(on_circle)).collect::<Vec<_>>();
    let a = ends(a);
    let first = a.as_flattened();
    let snapped = |x: f64| first.iter().copied().find(|y| (x - y).abs() <= tolerance).unwrap_or(x);
    let b: Vec<[f64; 2]> = ends(b).into_iter().map(|b| b.map(snapped)).collect();
    let mut limits = [first, b.as_flattened()].concat();
    limits.sort_by(f64::total_cmp);
    limits.dedup();
    if limits.is_empty() { return Vec::new(); }
    // whether the part of the circle after each limit is inside
    let inside: Vec<bool> = limits.iter().map(|&x| a.iter().chain(&b).any(|&[from, to]| if from < to { from <= x && x < to } else { from <= x || x < to })).collect();
    let n = limits.len();
    let before = |i: usize| inside[(i + n - 1) % n];
    if inside.iter().all(|&i| i) { return vec![[0.0, TWO_PI]]; }
    (0..n).filter(|&i| inside[i] && !before(i)).filter_map(|i| {
        let end = (i + 1..i + n).find(|&j| !inside[j % n])?;
        Some([limits[i], if end < n { limits[end] } else { limits[end - n] + TWO_PI }])
    }).collect()
}

/// Whether a phase from 0 to 2 pi is in a set or close to an end.
pub(crate) fn holds(arcs: &[[f64; 2]], phase: f64, tolerance: f64) -> bool {
    whole(arcs) || arcs.iter().any(|&[from, to]| {
        [from, to].iter().any(|&end| (phase - on_circle(end)).abs() < tolerance) || if to <= TWO_PI { phase >= from && phase <= to } else { phase >= from || phase <= to - TWO_PI }
    })
}

/// The closest end to a phase outside of a set (`ArcsSet.projectToBoundary`).
pub(crate) fn closest_end(arcs: &[[f64; 2]], phase: f64) -> Option<f64> {
    let (first, last) = (arcs.first()?[0], arcs.last()?[1]);
    let closer = |before: f64, to_before: f64, after: f64, to_after: f64| if to_before < to_after { before } else { after };
    if phase < first { return Some(closer(last, phase - (last - TWO_PI), first, first - phase)); }
    let mut previous = last;
    for &[from, to] in arcs {
        if phase < from { return Some(closer(previous, phase - previous, from, from - phase)); }
        if phase <= to { return Some(closer(to, from - phase, from, phase - to)); }
        previous = to;
    }
    Some(closer(last, phase - last, first, first + TWO_PI - phase))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn arcs_that_touch_become_one() {
        let set = |a: &[[f64; 2]]| a.to_vec();
        assert_eq!(unite(&set(&[[1.0, 2.0]]), &set(&[[2.0 + 1e-13, 3.0], [4.0, 5.0]]), 1e-12), set(&[[1.0, 3.0], [4.0, 5.0]]));
        assert_eq!(unite(&set(&[[5.0, TWO_PI]]), &set(&[[0.0, 1.0]]), 1e-12), set(&[[5.0, 1.0 + TWO_PI]]));
        assert_eq!(unite(&set(&[[5.0, 2.0 + TWO_PI]]), &set(&[[2.0, 5.0]]), 1e-12), set(&[[0.0, TWO_PI]]));
        assert_eq!(closest_end(&set(&[[1.0, 2.0], [5.0, 6.0]]), 0.1), Some(6.0));
        assert!(holds(&set(&[[5.0, 1.0 + TWO_PI]]), 0.5, 1e-12) && !holds(&set(&[[5.0, 6.0]]), 0.5, 1e-12));
        // for Hipparchus a phase just after 0 is on the boundary of a set that ends at 2 pi
        assert!(holds(&set(&[[5.0, TWO_PI]]), 1e-13, 1e-12) && !holds(&set(&[[5.0, TWO_PI]]), 1e-11, 1e-12));
        // as is one that rounding brings below 0, also if the set ends there
        assert!(holds(&set(&[[5.0, TWO_PI.next_down()]]), on_circle(TWO_PI.next_down()), 1e-12));
    }

    #[test]
    fn a_whole_turn_is_no_arc_and_the_end_next_to_a_phase_is_found() {
        assert!(whole(&[[0.5, 0.5 + TWO_PI]]) && !whole(&[[0.5, 6.0]]));
        assert_eq!([2.1, 3.9].map(|phase| closest_end(&[[1.0, 2.0], [4.0, 5.0]], phase)), [Some(2.0), Some(4.0)]);
    }
}
