//! Derivatives of what light and air do to a satellite.
use super::super::craft::{Craft, Facing, Hull, Panels, Surface};
use super::{plus, Varied};
use crate::bodies::Moment;
use crate::lof::Number;
use crate::math::gradient::{Gradient, Real, Triple};
use crate::propagation::Parameter::{self, Absorption, DragCoefficient, DragFactor, LightFactor, ReflectionCoefficient};

impl Facing<'_> {
    fn varied<const N: usize>(&self, x: &Varied<N>) -> Triple<Gradient<N>> {
        let Self::At { axis, body, ephemeris } = self else { return self.normal(x.at).into() };
        let to_body = Triple::from(ephemeris.position(*body, Moment::new(x.at.date))) - x.p;
        let target = to_body.normalize().rotate(x.attitude);
        let d = target.dot((*axis).into());
        let f = -plus(d * d, -1.0);
        if f.v < f64::EPSILON / 2.0 { return axis.orthogonal().into(); }
        let k = f.sqrt().inverse();
        Triple::combine([k, -(k * d)], [target, (*axis).into()])
    }
}

impl Panels<'_> {
    fn lit_varied<const N: usize>(&self, x: &Varied<N>, flux: Triple<Gradient<N>>) -> Triple<Gradient<N>> {
        let mut force = Triple::from(crate::math::Vector3::ZERO);
        if flux.norm_sq().v < f64::MIN_POSITIVE { return force; }
        let flux = flux.rotate(x.attitude).scale(x.parameter(LightFactor, self.factor));
        for panel in &self.panels {
            let normal = panel.facing.varied(x);
            let dot = normal.dot(flux);
            let (normal, dot) = if panel.two_sided && dot.v > 0.0 { (-normal, -dot) } else { (normal, dot) };
            if dot.v.is_nan() || dot.v >= 0.0 { continue; }
            let diffuse = 1.0 - (panel.absorption + panel.reflection);
            let pressure = flux.norm();
            let across = dot * (-2.0 * panel.area) * plus(dot * panel.reflection / pressure, -(diffuse / 3.0));
            let with = dot * panel.area * (panel.reflection - 1.0) / pressure;
            force = Triple::combine3([Gradient::ONE, across, with], [force, normal, flux]);
        }
        force.scale(x.mass().inverse()).rotate_back(x.attitude)
    }

    fn blown_varied<const N: usize>(&self, x: &Varied<N>, factor: Gradient<N>, density: Gradient<N>, wind: Triple<Gradient<N>>) -> Triple<Gradient<N>> {
        let v2 = wind.norm_sq();
        let flow = wind.scale(v2.sqrt().inverse()).rotate(x.attitude);
        let k = density * factor * v2 / (x.mass() * 2.0);
        let mut sum = Triple::from(crate::math::Vector3::ZERO);
        for panel in &self.panels {
            let normal = panel.facing.varied(x);
            let dot = normal.dot(flow);
            let (normal, dot) = if panel.two_sided && dot.v > 0.0 { (-normal, -dot) } else { (normal, dot) };
            if !(panel.two_sided || dot.v < 0.0) { continue; }
            let f = k * (panel.drag * panel.area) * dot;
            sum = Triple::combine3([Gradient::ONE, f.abs() * (1.0 - panel.lift), f * (2.0 * panel.lift)], [sum, flow, normal]);
        }
        sum.rotate_back(x.attitude)
    }
}

impl Craft<'_> {
    pub(super) fn varied<const N: usize>(&self, x: &Varied<N>, flux: Triple<Gradient<N>>) -> Triple<Gradient<N>> {
        let (factor, area, surface) = match self { Self::Sphere { factor, area, surface } => (factor, area, surface), Self::Panels(p) => return p.lit_varied(x, flux) };
        let (factor, per_mass) = (x.parameter(LightFactor, *factor), x.mass().inverse());
        let part = |parameter: Parameter, value| x.parameter(parameter, value);
        flux.scale(match *surface {
            Surface::Single { reflection } => factor * per_mass * *area * part(ReflectionCoefficient, reflection),
            Surface::Classical { absorption, specular } => {
                let rest = plus(-(part(Absorption, absorption) + part(ReflectionCoefficient, specular)), 1.0);
                plus(rest * (4.0 / 9.0), 1.0) * factor * *area * per_mass
            }
            Surface::Cnes95 { absorption, specular } => {
                let rest = plus(-part(Absorption, absorption), 1.0) * plus(-part(ReflectionCoefficient, specular), 1.0);
                plus(rest * (4.0 / 9.0), 1.0) * factor * *area * per_mass
            }
        })
    }
}

impl Hull<'_> {
    /// `span` is the number of this hull among those that follow each other. Only the first has parameters by the usual names.
    pub(super) fn varied<const N: usize>(&self, x: &Varied<N>, span: usize, density: Gradient<N>, wind: Triple<Gradient<N>>) -> Triple<Gradient<N>> {
        let part = |k: usize, value: f64| x.parameter(Self::parameters(x.force, span)[k], value);
        match self {
            Self::Sphere { factor, area, coefficient } => {
                let k = part(0, *factor) * part(1, *coefficient);
                wind.scale(wind.norm() * (density * k * (area / 2.0)) / x.mass())
            }
            Self::Panels(p) => p.blown_varied(x, part(0, p.factor), density, wind),
        }
    }

    /// How many of its parameters derivatives are wanted for. Panels have no common drag coefficient.
    pub(super) fn chosen<const N: usize>(&self, x: &Varied<N>, span: usize) -> usize {
        let count = if matches!(self, Self::Sphere { .. }) { 2 } else { 1 };
        Self::parameters(x.force, span)[..count].iter().filter(|p| x.parameters.contains(p)).count()
    }

    /// The factor and the drag coefficient of hull number `span` of force `force`.
    pub(super) fn parameters(force: usize, span: usize) -> [Parameter; 2] {
        if span == 0 { [DragFactor, DragCoefficient] } else { [0, 1].map(|i| Parameter::Own { force, k: 2 * span + i }) }
    }
}
