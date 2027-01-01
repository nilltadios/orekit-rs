//! Tides for the C interface.
use super::bodies::{center, frame, FrameOf};
use super::Context;
use crate::bodies::Ephemeris;
use crate::frames::{Conventions, Earth};
use crate::tides::{read_amplitudes, Load, Love, OceanTides, SolidTides, TideWork, Tides, Waves};
use crate::time::Epoch;
use super::slice;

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
    /// Years of the IERS conventions for the solid and the ocean tides.
    solid_year: i32, ocean_year: i32,
    /// Number of degrees of the caller's own Love numbers for solid tides without anything from the conventions, or 0; and number of bodies that raise the tides.
    love_degrees: i32, bodies: i32,
    /// Real and imaginary part and effect on degree 4 for each degree from 0 and order from 0 to the degree.
    love: *const [f64; 3],
    /// The bodies, by number.
    raised_by: *const i32,
}

/// `None` for unknown conventions or bodies, or unsuitable Love numbers.
unsafe fn solid(o: &TideOptions) -> Option<SolidTides> {
    let bodies = unsafe { slice::from_raw_parts(o.raised_by, usize::try_from(o.bodies).ok()?) }.iter().map(|&b| center(b)).collect::<Option<Vec<_>>>()?;
    let degrees = usize::try_from(o.love_degrees).ok()?;
    if degrees == 0 { return Some(SolidTides::iers(o.ae, o.mu, o.zero_tide != 0, o.solid_pole != 0, Conventions::from_year(o.solid_year)?, bodies)); }
    let mut all = unsafe { slice::from_raw_parts(o.love, degrees * (degrees + 1) / 2) };
    let rows: Vec<&[[f64; 3]]> = (1..=degrees).map(|n| { let (row, rest) = all.split_at(n); all = rest; row }).collect();
    Some(SolidTides::with_love_numbers(o.ae, o.mu, Love::new(&rows).ok()?, bodies))
}

/// Prepares tides. `ocean` is the text of an ocean tide file, or empty for no ocean tides; `amplitudes` is the table of
/// astronomical amplitudes, used with water heights only. Returns null if a file, the Love numbers, the conventions or a body cannot be used.
/// # Safety
/// The options must point to as many items as they say, `ocean` to `ocean_len` bytes and `amplitudes` to `amplitudes_len` bytes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_tides_new(o: &TideOptions, ocean: *const u8, ocean_len: usize, amplitudes: *const u8, amplitudes_len: usize) -> *mut TideModels {
    let read = |p, n| String::from_utf8_lossy(unsafe { slice::from_raw_parts(p, n) });
    let (Ok(degree), Ok(order)) = (usize::try_from(o.degree), usize::try_from(o.order)) else { return std::ptr::null_mut() };
    let text = read(ocean, ocean_len);
    let heights = |load| Waves::parse_heights(&text, degree, order, load, &read_amplitudes(&read(amplitudes, amplitudes_len)));
    let waves = if text.is_empty() { None } else {
        let waves = match o.format { 0 => Waves::parse_coefficients(&text, degree, order), 1 => heights(Load::Iers), _ => heights(Load::Gegout) };
        match waves { Ok(waves) => Some(waves), Err(e) => { super::errors::keep(e); return std::ptr::null_mut() } }
    };
    let Some(year) = Conventions::from_year(o.ocean_year) else { return std::ptr::null_mut() };
    let solid = if o.solid == 0 { None } else {
        let Some(solid) = (unsafe { solid(o) }) else { return std::ptr::null_mut() };
        Some(solid)
    };
    Box::into_raw(Box::new(TideModels { solid, ocean: waves.map(|w| OceanTides::iers(o.ae, o.mu, &w, o.ocean_pole != 0, year)) }))
}

/// # Safety
/// `tides` must come from `orekit_rs_tides_new` and not be used afterwards.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_tides_free(tides: *mut TideModels) { if !tides.is_null() { drop(unsafe { Box::from_raw(tides) }); } }

/// Changes of the gravity field at `n` dates: for each date, 12 pairs (C, S) for solid tides, if any and if there is an
/// ephemeris, then those for ocean tides, if any. `place` is the frame of the body on which the tides act, or null for the Earth; it needs an ephemeris. Within each, orders go from the highest to 0 and then degrees from
/// max(2, order) up.
/// # Safety
/// `epochs` must point to `n` dates and `out` to that many pairs for each.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn orekit_rs_tides_coefficients(ctx: &Context, models: &TideModels, ephemeris: Option<&Ephemeris>, place: Option<&FrameOf>, n: usize, epochs: *const Epoch, out: *mut [f64; 2]) {
    let tides = models.with(&ctx.earth, ephemeris);
    let solid = if tides.solid.is_some() { SolidTides::TERMS } else { 0 };
    let size = solid + tides.ocean.map_or(0, |o| o.terms().count());
    if size == 0 { return; }
    let (epochs, out) = unsafe { (slice::from_raw_parts(epochs, n), slice::from_raw_parts_mut(out, n * size)) };
    let mut work = TideWork::default();
    let place = place.zip(ephemeris).and_then(|(f, ephemeris)| frame(ephemeris, *f));
    for (&date, out) in epochs.iter().zip(out.chunks_exact_mut(size)) {
        match place {
            Some(frame) => tides.update_in(frame, date, &mut work),
            None => {
                let e = ctx.earth.eop.at(date);
                tides.update(date, &e, ctx.earth.gcrf_to_itrf_with(date, &e, None).rotation, &mut work);
            }
        }
        out[..solid].copy_from_slice(&work.solid[..solid]);
        out[solid..].copy_from_slice(&work.ocean);
    }
}
