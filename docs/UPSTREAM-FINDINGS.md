# Findings about Orekit and Hipparchus

Found while porting, with Orekit `456fa3608` and Hipparchus 5.0. `tools/java.sh UpstreamFindings` reproduces F1 to F10
and E1 to E3 without any Rust code. Nothing has been reported upstream. The port copies the behaviour of F1 to F4, F8,
E2 and E3 (NaN instead of an exception), because it aims to match; tolerances (E1) come from Java; F5 to F7 concern code paths it does
not have, and the Rust gravity file reader avoids F9 and F10.

## Affects results

**F7. UT1 is one second off during a leap second in the field (automatic differentiation) version.**
At 2016-12-31T23:59:60.5, `UT1Scale.offsetFromTAI` gives -36.4087 s for an `AbsoluteDate` but -37.4087 s for a
`FieldAbsoluteDate`. `EOPHistory.DUT1Interpolator` compares `neighbor.getDate().shiftedBy(-1)` with the date, while
`FieldDUT1Interpolator` compares `neighbor.getDate()`. One second of UT1 is about 460 m at the equator.

**F4. Blank rows at the end of `finals2000A.all` are read as zeros.**
IERS files list future dates whose values are still blank. `RapidDataAndPredictionColumnsLoader` turns those into
UT1-UTC = 0 and pole = 0. With the December 2026 file, UT1-UTC falls from -0.274 s to 0 between 2027-12-03 and
2027-12-04. Interpolation spreads this into the last valid day: -0.291 s at 2027-12-02T12:00, between daily values of
-0.2738 and -0.2740. `getEopDataType` returns UNKNOWN on the blank days, but UT1 and transforms give no warning.

**F8. The automatic first step differs between forward and backward integration.**
For y' = 1 + 10000 t^2, whose backward solution mirrors the forward one, the first trial step is 0.0194 forward and
0.0345 backward. In `AdaptiveStepsizeIntegrator.initializeStep`, the second-derivative estimate is divided by the signed
step, so it is negative when going backward and then loses the `max` that follows. Error control still applies, so this
costs rejected steps rather than accuracy.

**F9. In ICGEM 2.0 gravity files, periodic terms can be counted several times, depending on line order.**
With C20 valid from 2000 to 2010 and C30 from 2003 to 2005, an annual C20 term of 1.0e-10 gives 1.0e-10 if its line
comes before the C30 line, and 3.0e-10 if it comes after. `ICGEMFormatReader.copyContainer` splits the time span but
both parts keep the same `TimeDependentHarmonic` objects, and the term is then added once per part. EIGEN-6S, the file
in orekit-data, is in the older 1.0 format and is not affected.

**F10. Dates outside every interval of an ICGEM 2.0 file end in a `NullPointerException`** from
`PiecewiseSphericalHarmonics.onDate(...).getRawCnm`, with nothing that points to the date or the file.

**E1. The default tolerance provider ignores the kind of angle.**
`ToleranceProvider.getDefaultToleranceProvider(dP).getTolerances(orbit, type, positionAngleType)` always uses the
Jacobian for the true angle. At the perigee of an equinoctial orbit with e = 0.7 and dP = 10 m, it gives 1.92e-6 rad
for the longitude argument whatever its kind, while the Jacobian gives 3.49e-6 rad for the mean and 2.06e-6 rad for the
eccentric argument. Tolerances only guide the step size, so this changes the steps, not the equations.

**E2. A `CircularOrbit` given by its elements has a NaN position when it is retrograde and equatorial.**
With i = pi, `getPosition()` returns NaN without an exception, although the elements define the position and
`KeplerianOrbit` returns it. `getHx` and `getHy` are NaN within 1e-10 rad of pi, and the position is computed from them.

## Small or internal

**F5. `EOPHistory.getEOPHistoryWithoutCachedTidalCorrection()` adds tides to a history built without them.**
For a `simpleEOP = true` history, UT1-UTC changes from -0.0033907 to -0.0034228 s.

**F6. `FramesFactory.getNonInterpolatingTransform` still interpolates UT1 when tides are on.**
`TIRFProvider.getNonInterpolatingProvider` keeps the original UT1 scale, which uses the hourly cache of tidal
corrections. The effect is at most 2.9e-14 rad on the dates tried.

**E3. Kepler's equation occasionally fails for extremely eccentric circular and equinoctial orbits.**
With e = 0.99999, shifting by 1 s from 100,000 places along the orbit throws 3 times for `CircularOrbit` and 7 times for
`EquinoctialOrbit` ("unable to compute eccentric ... argument from the mean one after 50 iterations"), and never for
`KeplerianOrbit`. No failure was seen at e = 0.9999.

**F2. `new TimeOffset(-1e-20)` is not normalized.** It holds -1 s + 10^18 as, so `toDouble()` is 0 but `isZero()` is
false and it compares as less than zero.

**F3. `TimeOffset.divide` rounds negative values inconsistently.** (-1 as)/2 gives -1 as (away from zero), while
(-1 s)/3 gives -0.333333333333333333 s (towards zero).

**F1. `FastMath.rint(-0.5)` returns 0.0,** where `Math.rint` returns -0.0.

## Wasted work (seen in the source, not timed separately)

- `DormandPrince853Integrator` evaluates 15 stages per attempted step. Three serve only dense output and one only the
  next step, so a rejected step needs 11, and an accepted one without dense output 12.
- `getNonInterpolatingTransform` with tides rebuilds its providers, and re-reads the IERS tables, on every call.
- `HolmesFeatherstoneAttractionModel.gradient` divides n/r once per coefficient instead of once per degree.

## Checked and found fine

`FastMath` sin, cos, tan, atan, exp, log and cbrt stay within 1 ulp of `StrictMath` on 3 million random arguments per
case. A suspected null pointer in `TODProvider.getNonInterpolatingProvider` cannot be reached: the caller checks first.
