//! Models of the delay in the troposphere for the C interface, with their weather, mapping functions and horizontal gradients. Points and weather as in `environment`.
use super::environment::{fill, humidity, mapping, troposphere};
use super::earth_models::{gradient, row};
use super::Context;
use crate::ellipsoid::Geodetic;
use crate::time::Epoch;
use crate::troposphere::{Air, Arrival, Coefficients, Delay, Factors, Gpt, Gradients, Itu, Source, Table, Weather, Whole, Zenith, ZenithDelay};
use std::ffi::c_void;
use super::slice;

/// Where weather comes from: `kind` 0 for constant `weather`, 1 for the same brought to the altitude of each place with `humidity` as for `orekit_rs_vapor_pressure`,
/// 2 for a `source` from `orekit_rs_gpt_new` and 3 for one from `orekit_rs_itu_new`.
#[repr(C)]
pub struct GivenAir { kind: i32, pub(super) humidity: i32, source: *const c_void, weather: Weather }

/// A mapping function, `kind` as for `orekit_rs_mapping`; the coefficients of the Vienna functions are `a`, or from a `source` of `orekit_rs_gpt_new` if there is one. Or 6 for the one of ITU-R P.834,
/// whose files are the `source`, 7 for the one of Mendes and Pavlis with the temperature from `air`, and 8 for none, where all factors are 1.
#[repr(C)]
pub struct GivenFactors { kind: i32, a: [f64; 2], source: *const c_void, air: GivenAir }

/// A model by its `kind`: 0 to 4 as for `orekit_rs_troposphere` with a wavelength in micrometres as `values[0]`, 5 by Askne and Nordius, 6 by ITU-R P.834 whose files are the `source`, 7 for the table
/// `source`, and 8 for the constant delays `values`. All but the last two have weather from `air`.
/// If `gradient_kind` is not negative, the delays at zenith are brought to the line of sight by `factors`, which 5 and 6 need; it is 0 without horizontal gradients, 1 with constant `gradients`, 2 with those
/// from the `gradient_source` of `orekit_rs_gpt_new`, and 3 if zeros are added in their place.
#[repr(C)]
pub struct GivenTroposphere {
    kind: i32, gradient_kind: i32, values: [f64; 4], source: *const c_void, gradients: [f64; 4], gradient_source: *const Gpt, air: GivenAir, factors: GivenFactors,
}

impl GivenAir {
    /// Constant weather is replaced by `weather`, if there is any.
    pub(super) unsafe fn air<'a>(&self, weather: Option<&Weather>) -> Option<Air<'a>> {
        let weather = *weather.unwrap_or(&self.weather);
        Some(match self.kind {
            0 => Air::Constant(weather),
            1 => Air::Reduced(weather, humidity(self.humidity)?),
            2 => Air::Gpt(unsafe { self.source.cast::<Gpt>().as_ref() }?),
            3 => Air::Itu(unsafe { self.source.cast::<Itu>().as_ref() }?),
            _ => return None,
        })
    }
}

/// All pointers must be null or valid as long as the results are used. Anything unknown or missing gives `None`.
impl GivenTroposphere {
    /// Whether delays at zenith are brought to the line of sight.
    pub(super) fn is_mapped(&self) -> bool { self.gradient_kind >= 0 }

    pub(super) unsafe fn factors<'a>(&self, weather: Option<&Weather>) -> Option<Factors<'a>> {
        let f = &self.factors;
        Some(match f.kind {
            6 => Factors::Itu(unsafe { f.source.cast::<Itu>().as_ref() }?),
            7 => Factors::MendesPavlis(unsafe { f.air.air(weather) }?),
            8 => Factors::One,
            kind => Factors::Function(mapping(kind)?, unsafe { f.source.cast::<Gpt>().as_ref() }.map_or(Coefficients::Constant(f.a), Coefficients::Gpt)),
        })
    }

    pub(super) unsafe fn zenith<'a>(&self, weather: Option<&Weather>) -> Option<Zenith<'a>> {
        let air = || unsafe { self.air.air(weather) };
        let [a, b, c, d] = self.values;
        Some(match self.kind {
            5 => Zenith::AskneNordius(air()?),
            6 => Zenith::Itu(unsafe { self.source.cast::<Itu>().as_ref() }?, air()?),
            7 => Zenith::Of(Whole::Table(unsafe { self.source.cast::<Table>().as_ref() }?)),
            8 => Zenith::Of(Whole::Constant(Delay { zenith: [a, b], slant: [c, d] })),
            kind => Zenith::Of(Whole::Model(troposphere(kind, a)?, air()?)),
        })
    }

    pub(super) unsafe fn source<'a>(&self, weather: Option<&Weather>) -> Option<Source<'a>> {
        let zenith = unsafe { self.zenith(weather) }?;
        if self.gradient_kind < 0 { return if let Zenith::Of(whole) = zenith { Some(Source::Whole(whole)) } else { None }; }
        let gradients = match self.gradient_kind {
            0 => Gradients::None,
            3 => Gradients::Zero,
            1 => Gradients::Constant(self.gradients),
            2 => Gradients::Gpt(unsafe { self.gradient_source.as_ref() }?),
            _ => return None,
        };
        Some(Source::Mapped { zenith, factors: unsafe { self.factors(weather) }?, gradients })
    }
}

/// Delays along lines of sight, whose azimuths and elevations are each followed by six derivatives: in `values` as from `orekit_rs_troposphere`, and in `out` the whole delays (m) with their derivatives, rounded as
/// Orekit does next to these. If `zenith` is not null it has whole delays at zenith, and the model only tells the hydrostatic part of these; then the last of the eight numbers is the derivative with respect to it.
/// `weather`, if not null, has constant weather for each item in place of that in the model. Returns 1 if something is unknown.
/// # Safety
/// The pointers must be null as told or point to `n` items, and those in the model to what it needs.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_troposphere_partials(ctx: &Context, model: &GivenTroposphere, n: usize, epochs: *const Epoch, sights: *const [[f64; 7]; 2], points: *const Geodetic, weather: *const Weather,
        zenith: *const f64, values: *mut Delay, out: *mut [f64; 8], threads: i32) -> i32 {
    let (d, s, p) = unsafe { (slice::from_raw_parts(epochs, n), slice::from_raw_parts(sights, n), slice::from_raw_parts(points, n)) };
    let (values, out) = unsafe { (slice::from_raw_parts_mut(values, n), slice::from_raw_parts_mut(out, n)) };
    let arrival = |i: usize| Arrival { utc: &ctx.earth.utc, date: d[i], point: p[i] };
    let weather = |i: usize| (!weather.is_null()).then(|| unsafe { &*weather.add(i) });
    if zenith.is_null() {
        let Some(all) = (0..n).map(|i| unsafe { model.source(weather(i)) }).collect::<Option<Vec<_>>>() else { return 1 };
        fill(values, threads, |i| all[i].delay(&arrival(i), s[i][0][0], s[i][1][0]));
        fill(out, threads, |i| row((all[i].slant_with_derivatives(&arrival(i), gradient(s[i][0]), gradient(s[i][1])), 0.0)));
        return 0;
    }
    let one = |i: usize| unsafe { Some(ZenithDelay { delay: *zenith.add(i), hydrostatic: model.zenith(weather(i))?, factors: model.factors(weather(i))? }) };
    let Some(all) = (0..n).map(one).collect::<Option<Vec<_>>>() else { return 1 };
    fill(values, threads, |i| all[i].delay(&arrival(i), s[i][1][0]));
    fill(out, threads, |i| row(all[i].slant_with_derivatives(&arrival(i), gradient(s[i][1]))));
    0
}
