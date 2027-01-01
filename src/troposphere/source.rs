//! Models of the delay together with what they need: weather, first coefficients of the Vienna functions and horizontal gradients, constant or by place and date.
use super::mapping::FieldShape;
use super::{day_of_year, delays, slant, Delay, Gpt, Humidity, Itu, Mapping, MendesPavlis, Model, Site, Table, Weather, G};
use crate::ellipsoid::field::FieldGeodetic;
use crate::ellipsoid::Geodetic;
use crate::errors::Error;
use crate::math::gradient::Gradient;
use crate::math::scalar::Scalar;
use crate::time::{Epoch, FieldEpoch, Scale, Utc};
use std::f64::consts::FRAC_PI_2;

/// Where and when a signal arrives.
#[derive(Clone, Copy, Debug)]
pub struct Arrival<'a> { pub utc: &'a Utc, pub date: Epoch, pub point: Geodetic }

/// The same with derivatives.
#[derive(Clone, Copy, Debug)]
pub struct FieldArrival<'a, T> { pub utc: &'a Utc, pub date: FieldEpoch<T>, pub point: FieldGeodetic<T> }

/// Numbers without derivatives that are rounded as next to them: those of a place whose derivatives are not wanted.
type Still = Gradient<0>;

/// Such a number next to those of the line of sight.
fn constant(x: Still) -> G { G::constant(x.v) }

const UNKNOWN: f64 = f64::NAN;

impl<'a> Arrival<'a> {
    fn still(&self) -> FieldArrival<'a, Still> {
        let Geodetic { latitude, longitude, altitude } = self.point;
        FieldArrival { utc: self.utc, date: self.date.into(), point: FieldGeodetic { latitude: latitude.into(), longitude: longitude.into(), altitude: altitude.into() } }
    }
}

/// Where weather comes from.
#[derive(Clone, Copy, Debug)]
pub enum Air<'a> {
    /// The same everywhere and always.
    Constant(Weather),
    /// Weather at one altitude, brought to that of the place.
    Reduced(Weather, Humidity),
    Gpt(&'a Gpt),
    Itu(&'a Itu),
}

/// First coefficients of the Vienna mapping functions, hydrostatic and wet.
#[derive(Clone, Copy, Debug)]
pub enum Coefficients<'a> { Constant([f64; 2]), Gpt(&'a Gpt) }

/// Horizontal gradients: north and east hydrostatic, north and east wet.
#[derive(Clone, Copy, Debug)]
pub enum Gradients<'a> {
    None,
    /// None either, but zeros are added, as Orekit does for the Vienna functions. This matters only for the sign of derivatives that are zero.
    Zero,
    Constant([f64; 4]),
    /// Those of a grid; one that has none is the same as [`Self::Zero`].
    Gpt(&'a Gpt),
}

/// Where mapping factors come from.
#[derive(Clone, Copy, Debug)]
pub enum Factors<'a> {
    /// The coefficients are for the Vienna functions only.
    Function(Mapping, Coefficients<'a>),
    /// By ITU-R P.834.
    Itu(&'a Itu),
    /// The optical ones of Mendes and Pavlis, which depend on the temperature.
    MendesPavlis(Air<'a>),
    /// The delays at zenith for all elevations. The counterpart of `DummyMappingFunction`.
    One,
}

/// A model that tells the delay along a line of sight by itself.
#[derive(Clone, Copy, Debug)]
pub enum Whole<'a> {
    Model(Model, Air<'a>),
    Table(&'a Table),
    /// The same everywhere, always and in all directions.
    Constant(Delay),
}

/// A model of the delays at zenith.
#[derive(Clone, Copy, Debug)]
pub enum Zenith<'a> {
    Of(Whole<'a>),
    /// By Askne and Nordius, from weather with a mean temperature and decrease factor.
    AskneNordius(Air<'a>),
    /// By ITU-R P.834.
    Itu(&'a Itu, Air<'a>),
}

/// A model of the delay with all it needs.
#[derive(Clone, Copy, Debug)]
pub enum Source<'a> {
    Whole(Whole<'a>),
    /// Delays at zenith that are brought to the line of sight, and horizontal gradients. The counterpart of `ViennaOne`, `ViennaThree`, `AskneNordiusModel` and `ITURP834PathDelay`.
    Mapped { zenith: Zenith<'a>, factors: Factors<'a>, gradients: Gradients<'a> },
}

/// A whole delay at zenith (m) that may be unknown, brought to the line of sight. The hydrostatic part of it is that of a model. The counterpart of `EstimatedModel`.
#[derive(Clone, Copy, Debug)]
pub struct ZenithDelay<'a, T = f64> { pub delay: T, pub hydrostatic: Zenith<'a>, pub factors: Factors<'a> }

impl Air<'_> {
    pub fn at(&self, a: &Arrival) -> Weather {
        match self {
            Self::Constant(w) => *w,
            Self::Reduced(w, humidity) => w.at_altitude(a.point.altitude, *humidity),
            Self::Gpt(grid) => grid.at(a.utc, a.date, &a.point).weather,
            Self::Itu(itu) => itu.weather(a.utc, a.date, &a.point),
        }
    }

    /// The same with derivatives, next to which Orekit rounds in another way. An error south of a grid, and above 99 degrees Celsius with the steam table.
    pub fn field_at<T: Scalar>(&self, a: &FieldArrival<T>) -> Result<Weather<T>, Error> {
        Ok(match self {
            Self::Constant(w) => Weather::fixed(w),
            Self::Reduced(w, humidity) => Weather::fixed(w).field_at_altitude(a.point.altitude, *humidity)?,
            Self::Gpt(grid) => grid.nearby(a.utc, &a.date, &a.point)?.weather(),
            Self::Itu(itu) => itu.field_weather(a.utc, &a.date, &a.point),
        })
    }
}

impl Factors<'_> {
    fn at(&self, a: &Arrival, elevation: f64) -> [f64; 2] {
        match self {
            Self::Function(mapping, coefficients) => {
                let first = match coefficients { Coefficients::Constant(first) => *first, Coefficients::Gpt(grid) => grid.at(a.utc, a.date, &a.point).a };
                Site::new(*mapping, a.point).factors(elevation, day_of_year(a.utc, a.date), first)
            }
            Self::Itu(itu) => itu.factors(a.utc, a.date, &a.point, elevation),
            Self::MendesPavlis(air) => [MendesPavlis::mapping(elevation, &a.point, air.at(a).temperature); 2],
            Self::One => [1.0; 2],
        }
    }

    /// What tells the factors at any elevation.
    fn field_shape<T: Scalar>(&self, a: &FieldArrival<T>) -> Result<FieldShape<T>, Error> {
        Ok(match self {
            Self::Function(mapping, coefficients) => {
                let first = match coefficients { Coefficients::Constant(first) => first.map(T::from), Coefficients::Gpt(grid) => grid.nearby(a.utc, &a.date, &a.point)?.coefficients() };
                FieldShape::new(*mapping, &a.point, a.date.day_of_year(Scale::Utc(a.utc)), first)
            }
            Self::Itu(itu) => FieldShape::Itu(itu.field_coefficients(a.utc, &a.date, &a.point)),
            Self::MendesPavlis(air) => FieldShape::Same(MendesPavlis::field_coefficients(&a.point, air.field_at(a)?.temperature)),
            Self::One => FieldShape::One,
        })
    }

    /// Hydrostatic and wet factors with derivatives. An error as for [`Air::field_at`].
    pub fn field_at<T: Scalar>(&self, a: &FieldArrival<T>, elevation: T) -> Result<[T; 2], Error> { Ok(self.field_shape(a)?.factors(elevation, |x| x)) }

    fn with_derivatives(&self, a: &FieldArrival<Still>, elevation: G) -> [G; 2] {
        self.field_shape(a).map_or([G { v: UNKNOWN, d: [UNKNOWN; 6] }; 2], |shape| shape.factors(elevation, constant))
    }
}

impl Gradients<'_> {
    /// `None` also for grids without gradients.
    fn at(&self, of_grid: impl Fn(&Gpt) -> [f64; 4]) -> Option<[f64; 4]> {
        match self { Self::None | Self::Zero => None, Self::Constant(all) => Some(*all), Self::Gpt(grid) => grid.has_gradients().then(|| of_grid(grid)) }
    }

    /// Whether Orekit adds zero for gradients that are not there, which leaves no negative zero.
    fn are_zero(&self) -> bool { match self { Self::None | Self::Constant(_) => false, Self::Zero => true, Self::Gpt(grid) => !grid.has_gradients() } }
}

impl Whole<'_> {
    fn delay(&self, a: &Arrival, elevation: f64) -> Delay {
        match self {
            Self::Model(model, air) => model.delay(elevation, &a.point, &air.at(a)),
            Self::Table(table) => table.delay(&a.point, elevation),
            Self::Constant(delay) => *delay,
        }
    }

    /// The delays with derivatives. An error without weather and outside a table.
    fn field_delay<T: Scalar>(&self, a: &FieldArrival<T>, elevation: T) -> Result<Delay<T>, Error> {
        let same = |x: T| x;
        Ok(match self {
            Self::Model(model, air) => {
                let w = model.field_weather(&a.point, air.field_at(a)?)?;
                Delay { zenith: model.field_zenith(&a.point, &w), slant: model.field_slant(elevation, &a.point, &w, same) }
            }
            Self::Table(table) => Delay { zenith: [table.field_zenith(a.point.altitude)?, T::ZERO], slant: [table.field_slant(a.point.altitude, elevation, same)?, T::ZERO] },
            Self::Constant(delay) => Delay { zenith: delay.zenith.map(T::from), slant: delay.slant.map(T::from) },
        })
    }

    fn field_zenith<T: Scalar>(&self, a: &FieldArrival<T>) -> Result<[T; 2], Error> {
        Ok(match self {
            Self::Model(model, air) => model.field_zenith(&a.point, &model.field_weather(&a.point, air.field_at(a)?)?),
            Self::Table(table) => [table.field_zenith(a.point.altitude)?, T::ZERO],
            Self::Constant(delay) => delay.zenith.map(T::from),
        })
    }

    /// The sum of both delays along the line of sight. As in Orekit, unknown for a table that does not reach the zenith.
    fn with_derivatives(&self, a: &FieldArrival<Still>, elevation: G) -> G {
        match self {
            Self::Model(model, air) => {
                let w = air.field_at(a).and_then(|w| model.field_weather(&a.point, w)).unwrap_or(Weather::fixed(&Weather::NAN));
                let [h, w] = model.field_slant(elevation, &a.point, &w, constant);
                h + w
            }
            Self::Table(table) => table.field_zenith(a.point.altitude).and_then(|_| table.field_slant(a.point.altitude, elevation, constant)).unwrap_or(UNKNOWN.into()),
            Self::Constant(delay) => G::constant(delay.slant[0] + delay.slant[1]),
        }
    }
}

impl Zenith<'_> {
    /// Hydrostatic and wet delays.
    fn at(&self, a: &Arrival) -> [f64; 2] {
        match self {
            Self::Of(whole) => whole.delay(a, FRAC_PI_2).zenith,
            Self::AskneNordius(air) => air.at(a).zenith_delay(),
            Self::Itu(itu, air) => itu.zenith(&a.point, &air.at(a)),
        }
    }

    fn hydrostatic(&self, a: &Arrival) -> f64 {
        match self {
            // no more than this is needed
            Self::Of(Whole::Model(Model::ModifiedSaastamoinen, Air::Constant(w))) => delays::pressure_delay(a.point.altitude, w),
            _ => self.at(a)[0],
        }
    }

    /// The same with derivatives.
    pub fn field_at<T: Scalar>(&self, a: &FieldArrival<T>) -> Result<[T; 2], Error> {
        match self {
            Self::Of(whole) => whole.field_zenith(a),
            Self::AskneNordius(air) => Ok(air.field_at(a)?.field_zenith_delay()),
            Self::Itu(itu, air) => Ok(itu.field_zenith(&a.point, &air.field_at(a)?)),
        }
    }
}

impl Source<'_> {
    /// Whether delays depend on the azimuth.
    pub(crate) fn needs_azimuth(&self) -> bool { matches!(self, Self::Mapped { gradients: Gradients::Constant(_) | Gradients::Gpt(_), .. }) }

    pub fn delay(&self, a: &Arrival, azimuth: f64, elevation: f64) -> Delay {
        match self {
            Self::Whole(whole) => whole.delay(a, elevation),
            Self::Mapped { zenith, factors, gradients } => {
                let delay = slant(zenith.at(a), factors.at(a, elevation), gradients.at(|grid| grid.at(a.utc, a.date, &a.point).gradients), azimuth, elevation);
                if gradients.are_zero() { Delay { slant: delay.slant.map(|d| d + 0.0), ..delay } } else { delay }
            }
        }
    }

    /// An error if it is a grid, a table or the weather that has no answer there.
    #[cold]
    pub(crate) fn exists(&self, a: &Arrival, elevation: f64) -> Result<(), Error> { self.field_delay(&a.still(), 0.0.into(), elevation.into()).map(|_| ()) }

    /// The delays with derivatives, next to which Orekit rounds in another way. An error south of a grid, outside a table and above 99 degrees Celsius with the steam table.
    pub fn field_delay<T: Scalar>(&self, a: &FieldArrival<T>, azimuth: T, elevation: T) -> Result<Delay<T>, Error> {
        let (zenith, factors, gradients) = match self {
            Self::Whole(whole) => return whole.field_delay(a, elevation),
            Self::Mapped { zenith, factors, gradients } => (zenith, factors, gradients),
        };
        let ([zh, zw], [h, w]) = (zenith.field_at(a)?, factors.field_at(a, elevation)?);
        let [dry, wet] = match gradients {
            Gradients::None if matches!(zenith, Zenith::Itu(..)) => return Ok(Delay { zenith: [zh, zw], slant: [h * zh, w * zw] }),
            Gradients::None => return Ok(Delay { zenith: [zh, zw], slant: [zh * h, zw * w] }),
            Gradients::Zero => [T::ZERO; 2],
            Gradients::Constant(all) => delays::field_tilt(all.map(T::from), azimuth, elevation),
            Gradients::Gpt(grid) if !grid.has_gradients() => [T::ZERO; 2],
            Gradients::Gpt(grid) => delays::field_tilt(grid.nearby(a.utc, &a.date, &a.point)?.gradients().unwrap_or([T::from(UNKNOWN); 4]), azimuth, elevation),
        };
        Ok(Delay { zenith: [zh, zw], slant: [zh * h + dry, zw * w + wet] })
    }

    /// The whole delay along the line of sight with its derivatives, which come from the azimuth and elevation.
    pub(crate) fn slant_with_derivatives(&self, a: &Arrival, azimuth: G, elevation: G) -> G {
        let a = &a.still();
        let (zenith, factors, gradients) = match self {
            Self::Whole(whole) => return whole.with_derivatives(a, elevation),
            Self::Mapped { zenith, factors, gradients } => (zenith, factors, gradients),
        };
        let ([h, w], [zh, zw]) = (factors.with_derivatives(a, elevation), zenith.field_at(a).map_or([UNKNOWN; 2], |z| z.map(|x| x.v)));
        // as numbers with derivatives, which are zeros but add to the sign of others
        let (h, w) = (h * G::constant(zh), w * G::constant(zw));
        if gradients.are_zero() { let zero = G::constant(0.0); return h + zero + (w + zero); }
        let Some(gradients) = gradients.at(|grid| grid.nearby(a.utc, &a.date, &a.point).ok().and_then(|n| n.gradients()).map_or([UNKNOWN; 4], |g| g.map(|x| x.v))) else { return h + w };
        let [dry, wet] = delays::field_tilt(gradients.map(G::constant), azimuth, elevation);
        h + dry + (w + wet)
    }
}

impl ZenithDelay<'_> {
    /// An error if it is a grid, a table or the weather that has no answer there.
    #[cold]
    pub(crate) fn exists(&self, a: &Arrival, elevation: f64) -> Result<(), Error> {
        let a = &a.still();
        self.hydrostatic.field_at(a)?;
        self.factors.field_at(a, elevation.into()).map(|_| ())
    }

    pub fn delay(&self, a: &Arrival, elevation: f64) -> Delay {
        let dry = self.hydrostatic.hydrostatic(a);
        let wet = self.delay - dry;
        let [h, w] = self.factors.at(a, elevation);
        Delay { zenith: [dry, wet], slant: [h * dry, w * wet] }
    }

    /// The whole delay along the line of sight with its derivatives, and that with respect to the delay at zenith.
    pub(crate) fn slant_with_derivatives(&self, a: &Arrival, elevation: G) -> (G, f64) {
        let a = &a.still();
        let dry = self.hydrostatic.field_at(a).map_or(UNKNOWN, |[dry, _]| dry.v);
        let [h, w] = self.factors.with_derivatives(a, elevation);
        // no number at the horizon, where a factor can be infinite
        (h * G::constant(dry) + w * G::constant(self.delay - dry), h.v * 0.0 + w.v)
    }
}

impl<T: Scalar> ZenithDelay<'_, T> {
    /// The delays with derivatives, also by the delay at zenith.
    pub fn field_delay(&self, a: &FieldArrival<T>, elevation: T) -> Result<Delay<T>, Error> {
        let [dry, _] = self.hydrostatic.field_at(a)?;
        let wet = self.delay - dry;
        let [h, w] = self.factors.field_at(a, elevation)?;
        Ok(Delay { zenith: [dry, wet], slant: [h * dry, w * wet] })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn derivatives_match_differences() {
        let utc = Utc::parse_tai_utc_dat(" 1972 JAN  1 =JD 2441317.5  TAI-UTC=  10.0       S + (MJD - 41317.) X 0.0      S").unwrap();
        let arrival = Arrival { utc: &utc, date: Epoch::J2000, point: Geodetic { latitude: 0.7, longitude: 0.3, altitude: 500.0 } };
        let air = Air::Reduced(Weather { mean_temperature: 280.0, decrease: 3.0, ..Weather::standard() }, Humidity::Wang1988);
        let source = Source::Mapped {
            zenith: Zenith::AskneNordius(air), factors: Factors::Function(Mapping::ViennaThree, Coefficients::Constant([1.2e-3, 5.0e-4])), gradients: Gradients::Constant([1e-3, -5e-4, 2e-4, 3e-4]),
        };
        let at = |azimuth, elevation| source.delay(&arrival, azimuth, elevation).slant.iter().sum::<f64>();
        let variable = |i: usize, v| G { v, d: std::array::from_fn(|k| if k == i { 1.0 } else { 0.0 }) };
        let delay = source.slant_with_derivatives(&arrival, variable(0, 2.0), variable(1, 0.3));
        let slopes = [at(2.0 + 1e-5, 0.3) - at(2.0 - 1e-5, 0.3), at(2.0, 0.3 + 1e-5) - at(2.0, 0.3 - 1e-5)].map(|d| d / 2e-5);
        assert!((delay.v / at(2.0, 0.3) - 1.0).abs() < 1e-14);
        for i in 0..2 { assert!((delay.d[i] - slopes[i]).abs() < 1e-6 * (1.0 + slopes[i].abs()), "{i}: {} for {}", delay.d[i], slopes[i]); }
    }
}
