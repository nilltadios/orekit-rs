//! What light and air push on: a sphere, or panels that turn with the satellite.
use super::Satellite;
use crate::bodies::{Body, Ephemeris};
use crate::math::fast::{asin, sin_cos};
use crate::math::Vector3;
use crate::time::Epoch;
use std::f64::consts::PI;

/// The shape of a satellite, for light.
#[derive(Clone)]
pub enum Craft<'a> {
    /// A sphere: a factor for the whole effect, its cross section (m^2) and what light does there.
    Sphere { factor: f64, area: f64, surface: Surface },
    Panels { factor: f64, panels: Panels<'a> },
}

#[derive(Clone, Copy, Debug)]
pub enum Surface {
    /// `IsotropicRadiationSingleCoefficient`.
    Single { reflection: f64 },
    /// `IsotropicRadiationClassicalConvention`: coefficients of absorption and of specular reflection.
    Classical { absorption: f64, specular: f64 },
    /// `IsotropicRadiationCNES95Convention`: the specular part is a share of what is not absorbed.
    Cnes95 { absorption: f64, specular: f64 },
}

/// The shape of a satellite, for air. Its parameters are elsewhere: see [`Hulls`](super::Hulls).
#[derive(Clone)]
pub enum Hull<'a> {
    /// With this cross section (m^2) (`IsotropicDrag`).
    Sphere { area: f64 },
    Panels(Panels<'a>),
}

/// `BoxAndSolarArraySpacecraft`: panels that do not shade each other.
#[derive(Clone)]
pub struct Panels<'a> { pub(crate) panels: Vec<Panel<'a>> }

#[derive(Clone, Copy)]
pub struct Panel<'a> {
    pub facing: Facing<'a>,
    /// Both sides count, as for a solar array.
    pub two_sided: bool,
    /// In m^2.
    pub area: f64,
    /// Drag coefficient, and the share of the air that bounces off as from a mirror.
    pub drag: f64, pub lift: f64,
    /// Shares of the light that are absorbed, and reflected as by a mirror.
    pub absorption: f64, pub reflection: f64,
}

/// The direction of a panel in the axes of the satellite.
#[derive(Clone, Copy)]
pub enum Facing<'a> {
    Fixed(Vector3),
    /// Turns about an axis to look at a body as well as it can.
    At { axis: Vector3, body: Body, ephemeris: &'a Ephemeris },
    /// Turns from `x` to `y` at a rate (rad/s), and is at `x` at the date.
    Turning { rate: f64, date: Epoch, x: Vector3, y: Vector3 },
}

impl<'a> Facing<'a> {
    pub fn fixed(normal: Vector3) -> Self { Self::Fixed(normal.normalize()) }
    pub fn at(axis: Vector3, body: Body, ephemeris: &'a Ephemeris) -> Self { Self::At { axis: axis.normalize(), body, ephemeris } }
    pub fn turning(axis: Vector3, rate: f64, date: Epoch, normal: Vector3) -> Self {
        let y = axis.cross(normal).normalize();
        Self::Turning { rate, date, x: y.cross(axis).normalize(), y }
    }

    pub(super) fn normal(&self, s: &Satellite) -> Vector3 {
        match self {
            Self::Fixed(normal) => *normal,
            Self::At { axis, body, ephemeris } => {
                let target = s.attitude.apply((s.body(ephemeris, *body) - s.p).normalize());
                let d = target.dot(*axis);
                let f = 1.0 - d * d;
                // the body is along the axis: any direction does
                if f < f64::EPSILON / 2.0 { return axis.orthogonal(); }
                let k = 1.0 / f.sqrt();
                Vector3::combine([k, -k * d], [target, *axis])
            }
            Self::Turning { rate, date, x, y } => {
                let (sine, cosine) = sin_cos(s.date.since(*date) * rate);
                Vector3::combine([cosine, sine], [*x, *y])
            }
        }
    }
}

impl<'a> Panels<'a> {
    /// Panels without an area do not count.
    pub fn new(panels: Vec<Panel<'a>>) -> Self { Self { panels: panels.into_iter().filter(|p| p.area > 0.0).collect() } }

    /// A box along the axes of the satellite, given its sides (m), and a solar array of an area (m^2) that turns about `axis` to the
    /// Sun. All have the coefficients of `like`.
    pub fn around(sides: Vector3, array: f64, axis: Vector3, ephemeris: &'a Ephemeris, like: Panel<'a>) -> Self {
        let Vector3 { x, y, z } = sides;
        let mut panels = Vec::with_capacity(7);
        for (normal, area) in [(Vector3::PLUS_I, y * z), (Vector3::PLUS_J, x * z), (Vector3::PLUS_K, x * y)] {
            for normal in [-normal, normal] { panels.push(Panel { facing: Facing::fixed(normal), two_sided: false, area, ..like }); }
        }
        panels.push(Panel { facing: Facing::at(axis, Body::Sun, ephemeris), two_sided: true, area: array, ..like });
        Self::new(panels)
    }

    /// A sphere of a diameter (m) out of `n` panels, an odd number, with the coefficients of `like`.
    pub fn ball(n: i32, diameter: f64, like: Panel<'a>) -> Option<Self> {
        if n <= 0 || n % 2 == 0 { return None; }
        let golden = (1.0 + 5.0_f64.sqrt()) * 0.5 - 1.0;
        let step = 2.0 / n as f64;
        let area = PI * diameter * diameter / n as f64;
        let half = (n - 1) / 2;
        Some(Self::new((-half..=half).map(|i| {
            let (sine, cosine) = sin_cos(PI / 2.0 - asin(i as f64 * step));
            let (s, c) = sin_cos(2.0 * PI * i as f64 * golden);
            Panel { facing: Facing::fixed(Vector3::new(c * sine, s * sine, cosine)), two_sided: false, area, ..like }
        }).collect()))
    }

    /// Those that `flow`, a direction in the axes of the satellite, hits: with their normals against it, and its component along those.
    fn hit(&self, s: &Satellite, flow: Vector3) -> impl Iterator<Item = (&Panel<'a>, Vector3, f64)> {
        self.panels.iter().filter_map(move |panel| {
            let normal = panel.facing.normal(s);
            let along = normal.dot(flow);
            if along < 0.0 { Some((panel, normal, along)) } else if panel.two_sided && along > 0.0 { Some((panel, -normal, -along)) } else { None }
        })
    }

    fn lit(&self, s: &Satellite, factor: f64, flux: Vector3) -> Vector3 {
        if flux.norm_sq() < f64::MIN_POSITIVE { return Vector3::ZERO; }
        let flux = s.attitude.apply(flux).scale(factor);
        let mut force = Vector3::ZERO;
        for (panel, normal, along) in self.hit(s, flux) {
            let diffuse = 1.0 - (panel.absorption + panel.reflection);
            let pressure = flux.norm();
            let across = 2.0 * panel.area * along * (diffuse / 3.0 - panel.reflection * along / pressure);
            let with = (panel.area * along / pressure) * (panel.reflection - 1.0);
            force = Vector3::combine([1.0, across, with], [force, normal, flux]);
        }
        s.attitude.apply_inverse(force.scale(1.0 / s.mass))
    }

    fn blown(&self, s: &Satellite, factor: f64, density: f64, wind: Vector3) -> Vector3 {
        let v2 = wind.norm_sq();
        let v = v2.sqrt();
        let flow = s.attitude.apply(wind.scale(1.0 / v));
        let k = density * factor * v2 / (2.0 * s.mass);
        let mut sum = Vector3::ZERO;
        for (panel, normal, along) in self.hit(s, flow) {
            let f = k * panel.drag * panel.area * along;
            sum = Vector3::combine([1.0, (1.0 - panel.lift) * f.abs(), panel.lift * f * 2.0], [sum, flow, normal]);
        }
        s.attitude.apply_inverse(sum)
    }
}

impl Surface {
    /// The force on a cross section of 1 m^2 over the pressure.
    fn push(&self) -> f64 {
        match self {
            Self::Single { reflection } => *reflection,
            Self::Classical { absorption, specular } => 1.0 + 4.0 * (1.0 - absorption - specular) / 9.0,
            Self::Cnes95 { absorption, specular } => 1.0 + 4.0 * (1.0 - absorption) * (1.0 - specular) / 9.0,
        }
    }
}

impl Craft<'_> {
    /// Whether it depends on the attitude.
    pub(super) fn turns(&self) -> bool { matches!(self, Self::Panels { .. }) }

    /// Acceleration by a flux (N/m^2).
    pub(super) fn pushed(&self, s: &Satellite, flux: Vector3) -> Vector3 {
        match self {
            Self::Sphere { factor, area, surface } => flux.scale(factor * area * surface.push() / s.mass),
            Self::Panels { factor, panels } => panels.lit(s, *factor, flux),
        }
    }
}

impl Hull<'_> {
    pub(super) fn turns(&self) -> bool { matches!(self, Self::Panels(_)) }

    /// Acceleration by air of a density (kg/m^3) that moves past at a velocity, given a factor for the whole effect and the drag coefficient of a sphere; not a number if the
    /// density is `missing`, even where no panel meets the air.
    pub(super) fn pushed(&self, s: &Satellite, [factor, coefficient]: [f64; 2], density: f64, wind: Vector3, missing: bool) -> Vector3 {
        match self {
            Self::Sphere { area } => wind.scale(wind.norm() * density * (factor * coefficient) * area / (2.0 * s.mass)),
            Self::Panels(_) if missing => wind.scale(density),
            Self::Panels(p) => p.blown(s, factor, density, wind),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn panels_have_a_size() {
        let panel = |area| Panel { facing: Facing::Fixed(Vector3::PLUS_I), two_sided: false, area, drag: 2.0, lift: 0.0, absorption: 0.0, reflection: 0.0 };
        assert_eq!(Panels::new([1.0, 0.0, -1.0, 2.0].map(panel).into()).panels.iter().map(|p| p.area).collect::<Vec<_>>(), [1.0, 2.0]);
    }

    /// Values of Orekit, see `tools/UnitValues.java`.
    #[test]
    fn light_on_a_sphere_of_java() {
        let wanted: [[u64; 3]; 4] = [
            [0x3e4d_9f98_1741_c1de, 0xbe5e_f84d_8cad_7939, 0x3e6b_9a87_e720_2ed3],
            [0x3e4e_1453_2a8a_7982, 0xbe5f_7256_f24a_f365, 0x3e6c_074d_7ee9_c2ad],
            [0x3e4e_85eb_3dcc_5309, 0xbe5f_e918_d7e1_3f89, 0x3e6c_7126_d6ac_f048],
            [0x3e4e_f480_4107_945f, 0xbe60_2e5a_5089_c7bd, 0x3e6c_d831_b0f5_9bb5],
        ];
        for (i, wanted) in wanted.into_iter().enumerate() {
            let k = (i + 1) as f64;
            let craft = Craft::Sphere { factor: 1.1, area: 3.3 + 0.1 * k, surface: Surface::Single { reflection: 1.7 } };
            let s = Satellite { date: Epoch::J2000, p: Vector3::PLUS_I, v: Vector3::PLUS_J, mass: 500.0 + 7.0 * k, attitude: crate::math::Rotation::IDENTITY, seen: None };
            let a = craft.pushed(&s, Vector3::new(1.1e-6, -2.3e-6, 4.1e-6));
            assert_eq!([a.x, a.y, a.z].map(f64::to_bits), wanted);
        }
    }
}
