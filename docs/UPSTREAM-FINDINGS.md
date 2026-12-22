# Findings about Orekit and Hipparchus

Found while porting, with Orekit `456fa3608` and Hipparchus 5.0. `tools/java.sh UpstreamFindings` reproduces F1 to F22
and R1 to R6 without any Rust code. Nothing has been reported upstream. The port copies the behaviour of F1 to F4, F8, F11 to F18, F20 to F22,
R2, R3, R5 (as a frame that is not a number) and R6, because it aims to match; R1 and R4 do not arise in it; F5 to F7 concern code paths it does not have, and the Rust code avoids F9, F10 and F19.

## Affects results

**F15. Brouwer-Lyddane positions are tens of kilometres off, and mean elements are often not found.**
Started from osculating elements at 7,200 km perigee, 97 degrees inclination and e = 0.002, the propagator is 29 km from
a numerical integration of the same zonal terms after 600 s; `EcksteinHechlerPropagator` is 61 m from it. With e = 0.3 it
is 20 km off. Its velocity differs from the derivative of its position by up to 55 m/s, and this shrinks 1000 times when
the zonal terms do: the error is of first order in J2, the order the theory is meant to cover. The conversion from
osculating to mean elements fails after the default 200 iterations for 264 of 1,000 random orbits with e below 0.002, and
a tolerance 1000 times larger does not help (262). The present form of these formulas dates from commit `adf66daf2`
(2024-09-23).

Local note on F15, to be left out of a report unless wanted: `tools/check-brouwer-terms.sh` runs the same comparison with
a temporary copy of the class in which three short-period terms, two in `d2e` and one in `eppd2l`, follow Brouwer (1959),
as remembered rather than checked against the paper. The distance after 600 s then falls from 29,266 to 14 m (e = 0.002)
and from 19,980 to 7 m (e = 0.3), and the conversion to mean elements succeeds for all 1,000 orbits.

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

**F11. Monthly space weather predictions are held constant instead of interpolated.**
`CssiSpaceWeatherData` interpolates after the "last daily predicted date", since only monthly values exist there. The
loader sets that date at the line `BEGIN MONTHLY_FIT`, which in `SpaceWeather-All-v1.2.txt` comes after the monthly
predictions, so it is 2096-10-01, the last date of the file, and not 2027-01-15, the last daily value. The 81-day F10.7
therefore stays at 70.1 through June 2030 and jumps to 69.5 on July 1. Only dates in the long-term predictions are
affected.

**F12. A coefficient missing from an ocean tide file silently becomes NaN.**
For a wave whose lines are only (2,0) and (3,1), C30 is NaN; with a line of zeros for (3,0) it is 0. `OceanTidesReader`
fills its arrays with NaN and `OceanTidesWave` then uses every term up to the largest degree and order found. The FES2004
file of orekit-data has no such gaps.

**F16. Brouwer-Lyddane accepts mean orbits close to 180 degrees of inclination and returns NaN.** At 179.9 and
180 degrees with e = 0.1, positions are NaN without any exception.

**F18. A decaying TLE can give NaN positions without an error, and event detection then ends in an internal error.**
For satellite 22312 in Orekit's own test resources (`SatCode-entry`), `TLEPropagator` gives a position 64 km from the
Earth's centre 19 days after the element epoch, and NaN after 20 days, without an exception. Propagating with a
`NodeDetector` for 480 hours returns the NaN state. For 481 hours it ends in `OrekitInternalError`, "internal error,
please notify development team", from the bracketing check in `EventState.findRoot`, with nothing that points to the TLE.

**F20. The default tolerance provider ignores the kind of angle.**
`ToleranceProvider.getDefaultToleranceProvider(dP).getTolerances(orbit, type, positionAngleType)` always uses the
Jacobian for the true angle. At the perigee of an equinoctial orbit with e = 0.7 and dP = 10 m, it gives 1.92e-6 rad
for the longitude argument whatever its kind, while the Jacobian gives 3.49e-6 rad for the mean and 2.06e-6 rad for the
eccentric argument. Tolerances only guide the step size, so this changes the steps, not the equations.

**F21. A `CircularOrbit` given by its elements has a NaN position when it is retrograde and equatorial.**
With i = pi, `getPosition()` returns NaN without an exception, although the elements define the position and
`KeplerianOrbit` returns it. `getHx` and `getHy` are NaN within 1e-10 rad of pi, and the position is computed from them.

**R6. With C04 files sampled at 12h UTC, UT1 is one second off for twelve hours after a leap second.**
With `eopc04.15` from Orekit's tests, UT1-UTC at 2015-07-01T06:00 is -0.6768 s, while `finals2000A.all` gives 0.3232 s;
both agree before the leap second and after noon. `EOPHistory.DUT1Interpolator` compares the date with one second before
the entry that follows the leap second, which is right only if that entry is at 0h UTC.

**R3. Local orbital frames built without acceleration have the wrong angular velocity for several types.**
`LOF.transformFromInertial` treats a zero acceleration as unknown and then uses the angular velocity of the position for
every type. On an orbit with e = 0.3 at 1.2 rad of true anomaly, TNW and VNC get 8.940e-4 rad/s, while two rotations 0.1 s
apart, and the version with acceleration, give 7.581e-4. For ENU the component along the vertical is 0 instead of
1.327e-3 rad/s. QSW is right. Rotations are not affected, velocities in the local frame are.

**R1. `getPZ9011` ignores its arguments after the first call.**
`getPZ9011(IERS_1996, false)` called after `getPZ9011(IERS_2010, true)` returns the same object, whose parent is ITRF-2008
with IERS 2010 and simple EOP. `AbstractFrames.getPZ9011` stores the frame under one key for all conventions.

**R2. The angular velocity between ITRF realizations has the wrong sign.**
From ITRF-2014 to ITRF-93, `getRotationRate` gives (-0.11, -0.19, 0.07) mas/yr, while two rotations one year apart give
(0.11, 0.19, -0.07). A point fixed on the equator of ITRF-2014 moves by (-2.80, 2.06, 3.38) mm in a year, but its
transformed velocity is (-2.80, -2.26, -8.38) mm/yr. `HelmertTransformation.getTransform` builds the rotation as
`VECTOR_OPERATOR` and passes the published rate unchanged. Only transformations with rotation rates are concerned.

## Small or internal

**F13. Asking for ocean tides with an order above the degree says there are no data.** `getOceanTidesWaves(4, 5)` ends in
"no ocean tide data loaded" although the file goes to 100x100: the order found, 4, never equals the one asked for.

**F14. The pole tides use the mean pole of the 2010 edition of the conventions,** a line extrapolated since 2010: x = 206.2,
y = 343.8 mas in 2024. The IERS web
pages say that updated chapters 6 and 7 replace the mean pole by a secular pole, and also that these updates are working
versions, not an approved edition. The new formula was not checked here, so the size of the difference is not known.
Sources: https://iers-conventions.obspm.fr/chapter7.php and https://iers-conventions.obspm.fr/conventions_versions.php

**F17. `FixedPointConverter` reports one iteration too many when it fails:** "after 201 iterations" with a limit of 200.

**F19. Events found on an analytical propagator can depend on its earlier use.** With six elevation detectors and a low
orbit, 20 days backward give 468 rises and sets on a new propagator, but 466 on one that first went forward; 468 again
if it gets new detectors in between. `EventState.init` does not clear `earliestTimeConsidered`. The missing pair is a
pass of 289 s, shorter than the check interval of 600 s, which the new propagator only finds through events of the
other detectors. The Rust search always starts afresh.

**F5. `EOPHistory.getEOPHistoryWithoutCachedTidalCorrection()` adds tides to a history built without them.**
For a `simpleEOP = true` history, UT1-UTC changes from -0.0033907 to -0.0034228 s.

**F6. `FramesFactory.getNonInterpolatingTransform` still interpolates UT1 when tides are on.**
`TIRFProvider.getNonInterpolatingProvider` keeps the original UT1 scale, which uses the hourly cache of tidal
corrections. The effect is at most 2.9e-14 rad on the dates tried.

**F22. Kepler's equation occasionally fails for extremely eccentric circular and equinoctial orbits.**
With e = 0.99999, shifting by 1 s from 100,000 places along the orbit throws 3 times for `CircularOrbit` and 7 times for
`EquinoctialOrbit` ("unable to compute eccentric ... argument from the mean one after 50 iterations"), and never for
`KeplerianOrbit`. No failure was seen at e = 0.9999.

**R4. The pole from `EOPHistory.getPoleCorrection` depends on the kind of date.** The version for `AbsoluteDate`
interpolates two days with their rates, the one for `FieldAbsoluteDate` four days without rates. They differ by up to
0.14 mas from 1995 to 2026, about 4 mm on the ground.

**R5. ENU and NED fail exactly above a pole when the acceleration is known.** With position (0, 0, 7000 km), velocity
along x and an acceleration, `LOFType.ENU.transformFromInertial` throws "cannot normalize a zero norm vector"; without
acceleration it returns a frame with +y as east. `LOFType.east` uses `isZero`, which is false for a zero with a
derivative.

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
