//! What light and air push on, with derivatives.
use super::super::{Celestial, Error, FieldState, Whereabouts};
use super::gravity::position;
use crate::bodies::Body;
use crate::coordinates::Triple;
use crate::forces::{Craft, Facing, Hull, Panel, Panels, Surface};
use crate::frames::{FieldTree, Frame};
use crate::math::scalar::Scalar;
use crate::time::Dated;

/// The frames in which the ephemeris gives the bodies at which panels look, see [`Celestial::above`].
pub type Looks = Vec<(Body, Frame)>;

fn normal<T: Scalar>(facing: &Facing<'_>, looks: &Looks, tree: &FieldTree<'_, T>, s: &FieldState<T>) -> Result<Triple<T>, Error> {
    Ok(match facing {
        Facing::Fixed(normal) => Triple::fixed(*normal),
        Facing::At { axis, body, ephemeris } => {
            let frame = looks.iter().find(|l| l.0 == *body).ok_or_else(|| Error::Told(format!("no frame for {body:?}")))?.1;
            let sight = Celestial { ephemeris, center: (*body).into(), frame }.position_at(tree, &s.at(), s.frame())? - position(s)?;
            let target = s.attitude.stamped.turn.rotation.apply(sight.unit().ok_or(Error::Path)?);
            let d = target.dot_fixed(*axis);
            let f = -(d * d - 1.0);
            // the body is along the axis: any direction does
            if f.value() < f64::EPSILON / 2.0 { return Ok(Triple::fixed(axis.orthogonal())); }
            let k = f.sqrt().inverse();
            Triple::sum([k, -(k * d)], [target, Triple::fixed(*axis)])
        }
        Facing::Turning { rate, date, x, y } => {
            let (sine, cosine) = (s.at().since_epoch(*date) * *rate).sin_cos();
            Triple::sum_fixed([cosine, sine], [*x, *y])
        }
    })
}

/// The panels with their normals against a direction, and its component along those: of panels with one side only what comes from the front counts.
fn each<T: Scalar>(panels: &Panels<'_>, looks: &Looks, tree: &FieldTree<'_, T>, s: &FieldState<T>, flow: Triple<T>, mut add: impl FnMut(&Panel<'_>, Triple<T>, T)) -> Result<(), Error> {
    for panel in &panels.panels {
        let (mut normal, mut along) = { let n = normal(&panel.facing, looks, tree, s)?; (n, n.dot(flow)) };
        if panel.two_sided && along.value() > 0.0 { (normal, along) = (-normal, -along); }
        if panel.two_sided || along.value() < 0.0 { add(panel, normal, along); }
    }
    Ok(())
}

/// Acceleration by a flux (N/m²).
pub(super) fn lit<T: Scalar>(craft: &Craft<'_>, looks: &Looks, tree: &FieldTree<'_, T>, s: &FieldState<T>, flux: Triple<T>) -> Result<Triple<T>, Error> {
    let ones = |c: f64| T::from(c);
    let (factor, panels) = match craft {
        Craft::Sphere { factor, area, surface } => {
            let push = |k: T| s.mass.inverse() * (k * ones(*factor) * *area);
            return Ok(flux.by(match surface {
                Surface::Single { reflection } => s.mass.inverse() * ones(*factor) * *area * ones(*reflection),
                Surface::Classical { absorption, specular } => push((-(ones(*absorption) + ones(*specular)) + 1.0) * (4.0 / 9.0) + 1.0),
                Surface::Cnes95 { absorption, specular } => push((-ones(*absorption) + 1.0) * (-ones(*specular) + 1.0) * (4.0 / 9.0) + 1.0),
            }));
        }
        Craft::Panels { factor, panels } => (*factor, panels),
    };
    if flux.norm_sq().value() < f64::MIN_POSITIVE { return Ok(Triple::ZERO); }
    let rotation = s.attitude.stamped.turn.rotation;
    let flux = rotation.apply(flux).scale(ones(factor));
    let mut force = Triple::ZERO;
    each(panels, looks, tree, s, flux, |panel, normal, along| {
        if along.value() >= 0.0 || along.value().is_nan() { return; }
        let diffuse = 1.0 - (panel.absorption + panel.reflection);
        let pressure = flux.norm();
        let across = along * (-2.0 * panel.area) * (along * panel.reflection / pressure - diffuse / 3.0);
        let with = along * panel.area * (panel.reflection - 1.0) / pressure;
        force = Triple::sum([T::ONE, across, with], [force, normal, flux]);
    })?;
    Ok(rotation.apply_inverse(force.by(s.mass.inverse())))
}

/// Acceleration by air of a density (kg/m³) that moves past at a velocity, given a factor for the whole effect and the drag coefficient of a sphere.
pub(super) fn blown<T: Scalar>(hull: &Hull<'_>, [factor, coefficient]: [f64; 2], looks: &Looks, tree: &FieldTree<'_, T>, s: &FieldState<T>, density: T, wind: Triple<T>) -> Result<Triple<T>, Error> {
    let factor = T::from(factor);
    let panels = match hull {
        Hull::Sphere { area } => return Ok(wind.by(wind.norm() * (density * (factor * T::from(coefficient)) * (area / 2.0)) / s.mass)),
        Hull::Panels(panels) => panels,
    };
    let v2 = wind.norm_sq();
    let rotation = s.attitude.stamped.turn.rotation;
    let flow = rotation.apply(wind.scale(v2.sqrt().inverse()));
    let k = density * factor * v2 / (s.mass * 2.0);
    let mut sum = Triple::ZERO;
    each(panels, looks, tree, s, flow, |panel, normal, along| {
        let f = k * (panel.drag * panel.area) * along;
        sum = Triple::sum([T::ONE, T::abs(f) * (1.0 - panel.lift), f * (2.0 * panel.lift)], [sum, flow, normal]);
    })?;
    Ok(rotation.apply_inverse(sum))
}
