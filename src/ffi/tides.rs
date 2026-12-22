//! Tides for the C interface.
use super::Context;
use crate::bodies::Ephemeris;
use crate::frames::Earth;
use crate::tides::{read_amplitudes, Load, OceanTides, SolidTides, TideWork, Tides, Waves};
use crate::time::Epoch;
use std::slice;

/// The tides chosen by the caller.
pub struct TideModels { solid: Option<SolidTides>, ocean: Option<OceanTides> }

impl TideModels {
    pub(super) fn needs_ephemeris(&self) -> bool { self.solid.is_some() }

    pub(super) fn with<'a>(&'a self, earth: &'a Earth, ephemeris: Option<&'a Ephemeris>) -> Tides<'a> {
        Tides { earth, solid: self.solid.as_ref().zip(ephemeris), ocean: self.ocean.as_ref() }
    }
}

/// Which tides to use.
#[repr(C)]
pub struct TideOptions {
    /// Reference radius and central attraction of the main gravity field.
    ae: f64, mu: f64,
    /// Degree and order of the ocean tides.
    degree: i32, order: i32,
    /// Solid tides, whether the main gravity field contains the permanent tide, and the pole tides of the solid Earth
    /// and the ocean; 0 or 1.
    solid: i32, zero_tide: i32, solid_pole: i32, ocean_pole: i32,
    /// Format of the ocean tide file: 0 for coefficients, else water heights with load deformation from the IERS
    /// conventions (1) or by Gegout (2).
    format: i32,
}

/// Prepares tides. `ocean` is the text of an ocean tide file, or empty for no ocean tides; `amplitudes` is the table of
/// astronomical amplitudes, used with water heights only. Returns null if a file cannot be used.
/// # Safety
/// `ocean` must point to `ocean_len` bytes and `amplitudes` to `amplitudes_len` bytes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_tides_new(o: &TideOptions, ocean: *const u8, ocean_len: usize, amplitudes: *const u8, amplitudes_len: usize) -> *mut TideModels {
    let read = |p, n| String::from_utf8_lossy(unsafe { slice::from_raw_parts(p, n) });
    let (Ok(degree), Ok(order)) = (usize::try_from(o.degree), usize::try_from(o.order)) else { return std::ptr::null_mut() };
    let text = read(ocean, ocean_len);
    let heights = |load| Waves::parse_heights(&text, degree, order, load, &read_amplitudes(&read(amplitudes, amplitudes_len)));
    let waves = if text.is_empty() { None } else {
        let waves = match o.format { 0 => Waves::parse_coefficients(&text, degree, order), 1 => heights(Load::Iers), _ => heights(Load::Gegout) };
        let Ok(waves) = waves else { return std::ptr::null_mut() };
        Some(waves)
    };
    Box::into_raw(Box::new(TideModels {
        solid: (o.solid != 0).then(|| SolidTides::new(o.ae, o.mu, o.zero_tide != 0, o.solid_pole != 0)),
        ocean: waves.map(|w| OceanTides::new(o.ae, o.mu, &w, o.ocean_pole != 0)),
    }))
}

/// # Safety
/// `tides` must come from `orekit_rs_tides_new` and not be used afterwards.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_tides_free(tides: *mut TideModels) { drop(unsafe { Box::from_raw(tides) }); }

/// Changes of the gravity field at `n` dates: for each date, 12 pairs (C, S) for solid tides, if any and if there is an
/// ephemeris, then those for ocean tides, if any. Within each, orders go from the highest to 0 and then degrees from
/// max(2, order) up.
/// # Safety
/// `epochs` must point to `n` dates and `out` to that many pairs for each.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_tides_coefficients(ctx: &Context, models: &TideModels, ephemeris: Option<&Ephemeris>, n: usize, epochs: *const Epoch, out: *mut [f64; 2]) {
    let tides = models.with(&ctx.earth, ephemeris);
    let solid = if tides.solid.is_some() { SolidTides::TERMS } else { 0 };
    let size = solid + tides.ocean.map_or(0, |o| o.terms().count());
    if size == 0 { return; }
    let (epochs, out) = unsafe { (slice::from_raw_parts(epochs, n), slice::from_raw_parts_mut(out, n * size)) };
    let mut work = TideWork::default();
    for (&date, out) in epochs.iter().zip(out.chunks_exact_mut(size)) {
        let e = ctx.earth.eop.at(date);
        tides.update(date, &e, ctx.earth.gcrf_to_itrf_with(date, &e, None).rotation, &mut work);
        out[..solid].copy_from_slice(&work.solid[..solid]);
        out[solid..].copy_from_slice(&work.ocean);
    }
}
