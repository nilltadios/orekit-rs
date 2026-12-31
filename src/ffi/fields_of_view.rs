//! Fields of view of any shape bounded by great circles, made by one of the first functions and freed by the last one.
use super::tessellation::{keep, Numbers};
use crate::ellipsoid::Ellipsoid;
use crate::events::{Beyond, FieldOfView};
use crate::frames::StaticTransform;
use crate::math::sphere::{Region, Unresolved};
use crate::math::{Rotation, Vector3};
use super::slice;

fn give(field: Result<FieldOfView, Unresolved>) -> *mut FieldOfView { field.map_or(std::ptr::null_mut(), |z| Box::into_raw(Box::new(z))) }

/// From a region with a tolerance. Null if it makes no sense.
/// # Safety
/// `region` must point to `n` doubles.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_field_of_view_new(tolerance: f64, n: usize, region: *const f64, margin: f64) -> *mut FieldOfView {
    give(Region::from_numbers(unsafe { slice::from_raw_parts(region, n) }, tolerance).ok_or(Unresolved).and_then(|r| FieldOfView::new(&r, margin)))
}

/// A regular polygon with `n` sides around `axes[0]`, with a vertex, or the middle of a side if the cone with this radius touches the sides, towards `axes[1]`. Null if there is none.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_field_of_view_regular(axes: &[Vector3; 2], radius: f64, n: usize, inside: i32, margin: f64) -> *mut FieldOfView { give(FieldOfView::regular(axes[0], axes[1], radius, n, inside != 0, margin)) }

/// Around `axes[0]`, by the angles from the planes through it and the other two axes. Null if there is none.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_field_of_view_dihedra(axes: &[Vector3; 3], halves: &[f64; 2], margin: f64) -> *mut FieldOfView { give(FieldOfView::double_dihedra(axes[0], [axes[1], axes[2]], *halves, margin)) }

/// The region without its margin, and its tolerance.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_field_of_view_region(field: &FieldOfView, tolerance: &mut f64, length: &mut i64) -> *mut Numbers {
    *tolerance = field.region().tolerance();
    keep(Some(field.region().numbers()), length)
}

/// For `m` directions and the angular radii of what is there, positive if all of it has to be in the field of view and negative if a part is enough: the angle from the boundary, and the closest
/// point of the boundary, not numbers if there is none.
/// # Safety
/// `sights` and `closest` must point to `3m` doubles, `radii` and `offsets` to `m`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_field_of_view_look(field: &FieldOfView, m: usize, sights: *const Vector3, radii: *const f64, offsets: *mut f64, closest: *mut Vector3) {
    let (sights, radii) = unsafe { (slice::from_raw_parts(sights, m), slice::from_raw_parts(radii, m)) };
    let (offsets, closest) = unsafe { (slice::from_raw_parts_mut(offsets, m), slice::from_raw_parts_mut(closest, m)) };
    for (i, &sight) in sights.iter().enumerate() {
        offsets[i] = field.offset(sight, radii[i]);
        closest[i] = field.project(sight).unwrap_or(Vector3::new(f64::NAN, f64::NAN, f64::NAN));
    }
}

/// Lines on a body around what is seen of it, with the arguments of `orekit_rs_footprint`: how many there are, the number of points of each, and latitude, longitude and altitude of all points.
/// Null from inside the body, with a length of 0, or if the boundary cannot be resolved, with -1.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_field_of_view_footprint(field: &FieldOfView, translation: &Vector3, rotation: &[f64; 4], body: &Ellipsoid, step: f64, distance: f64, length: &mut i64) -> *mut Numbers {
    let [q0, q1, q2, q3] = *rotation;
    let to_body = StaticTransform { translation: *translation, rotation: Rotation { q0, q1, q2, q3 } };
    let lines = field.footprint(&to_body, body, step, if distance.is_nan() { Beyond::Limb } else { Beyond::Space(distance) });
    let failed = lines.is_err();
    let result = keep(lines.ok().flatten().map(|lines| {
        let lengths = lines.iter().map(|l| l.len() as f64);
        std::iter::once(lines.len() as f64).chain(lengths).chain(lines.iter().flatten().flat_map(|g| [g.latitude, g.longitude, g.altitude])).collect()
    }), length);
    if failed { *length = -1; }
    result
}

/// # Safety
/// `field` must come from one of the functions above and not be used afterwards.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_field_of_view_free(field: *mut FieldOfView) { if !field.is_null() { drop(unsafe { Box::from_raw(field) }); } }
