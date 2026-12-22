# Findings about Orekit and Hipparchus

Found while porting, with Orekit `456fa3608` and Hipparchus 5.0. `tools/java.sh UpstreamFindings` reproduces F1 to F48 and C1 to C9
without any Rust code. Nothing has been reported upstream. The port copies the behaviour of F1 to F4, F8, F11 to F18 and F20 to F23,
because it aims to match; F5 to F7 concern code paths it does not have, and the Rust code avoids F9, F10 and F19.
F24 to F29 are about ephemeris files: the port copies F26, F27 and the use of velocities in F28, and refuses the files of F24,
F25 and F29 and those with unknown lines in F28.
F30 to F38 are about satellite navigation: the port copies F30, F31 and F34 to F37 and avoids F32 and F38; F33 concerns a code
path it does not have.
F39 to F44 are about frames: the port copies F40, F41, F43 (as a frame that is not a number) and F44; F39 and F42 do not
arise in it.
F45 to F48 are about manoeuvres and root finding: the port copies F45, F46 and F48, and at the date of an impulse it always
gives the state after it (F47).
C1 to C9 are about the other CCSDS messages: the port copies C1 to C3 (but refuses an APM without an epoch), C7, C8 and the names of C9,
and refuses the files of C4 and C6, messages that would lose parameters as in C5, and those that end in an exception in C5 and C9.

## Affects results

**F33. A GNSS propagator made through a message's factory is thousands of kilometres off after two hours.**
For a GPS message with a mean motion correction deltaN0 = 3.79e-9 rad/s and no rate deltaN0Dot, the propagator from
`new GNSSPropagator<>(message.factory(inertial, bodyFixed))` has deltaN0Dot = 3.79e-9 rad/s^2. It is 40 km from the one made
from the message itself after 15 minutes, 646 km after an hour and 2,592 km after two. `GNSSOrbitalElements.factory` calls
`reset(factory.getDeltaN0DotDriver(), deltaN0)`. Anything that starts from this factory gets the same elements.

**F30. Positions of geostationary BeiDou satellites are hundreds of kilometres off.**
Two messages of C01 in `Example_Beidou_Rinex400.n`, with reference times one hour apart, give positions that differ by 703 km
at the first reference time and 850 km at the second; for C06, not geostationary, it is 0.8 m. Orekit uses the same
equations for all BeiDou satellites, and nothing in it treats the geostationary ones (D2 messages) differently. The BeiDou
interface document has other equations for them, with a rotation of 5 degrees; with these rotations the two messages of
C01 agree to 0.4 m. They are written here as remembered, not checked against the document; the agreement supports them.

**F31. GLONASS positions jump by up to 440 km at midnight in Moscow.**
Each message of `brdc0130.22g` propagated to the next one of the same satellite, 30 minutes later or less, is 1.9 m from it
(median of 1,047 pairs), but 196 to 439 km from it for the 23 pairs with midnight, 21:00 UTC, in between.
`GLONASSNumericalPropagator.getPVInPZ90` adds the sidereal time at the start of the day of the result to the Earth's rotation
since the start of the day of the message, so the rotation over one day, 360.99 degrees, is counted twice per midnight.

**F32. A navigation file that ends within a message gives a message with invented values.**
When `Example_GPS_Rinex304.n` is cut after the second line of its first message, the parser returns without an error a message
with a = 26,000 km, e = 1e-8 and i = 0.977 rad, which are the defaults of the factory. Cut two lines later, a and e are
those of the satellite, but the inclination is not. `YUMAParser` drops an unfinished last entry without
an error (this last point was seen in the source and in the comparison with Rust, not in `UpstreamFindings`).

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

**F45. A burn propagated backward has no thrust at the first evaluation after it starts, and the propagation can fail.**
Started backward in the middle of a 0.8 m/s2 burn, `ConstantThrustManeuver` gives an acceleration of 0 at the initial
date and 0.8 one millisecond away; forward it gives 0.8 for both. The same happens where a backward propagation enters
a burn, and where it leaves one the thrust is still there. `AbstractManeuverTriggers` and `IntervalEventTrigger` record
the change in a `TimeSpanMap` as valid strictly before the date, but the integrator restarts at the date itself. The first
of the stages of a step then disagrees with the others, however short the step is. Mirrored in time, a propagation
through a burn takes 1,189 evaluations backward against 409 forward, and with a smallest step of 0.1 s it stops with
"minimal step size (1.00E-01) reached, integration needs 7.09E-02".

**F46. Of two impulses at the final date, only the first is done.**
Two `ImpulseManeuver` with the same `DateDetector` date are both done when the propagation goes on after the date. When it
ends at the date only the first is done, and the second is also missing if the same propagator then goes on.

**F47. The ephemeris at the date of an impulse is the state before or after it, depending on the length of the ephemeris.**
With an impulse after 500 s, the mass at that date is the one after the impulse in ephemerides of 600 and 15,600 s, and the
one before it for 3,600 and 30,600 s. `DenseOutputModel.getInterpolatedState` returns the first step it meets that
contains the date, and its search depends on the number of steps.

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

**F23. With the default tolerances, integrating orbital elements is far less accurate than integrating coordinates.**
A tolerance of 1 m applies to each step, and errors in the semi-major axis then grow along the orbit. After one day with
gravity 36x36 (e = 0.002, perigee radius 7000 km), the result is 0.6 km off in Cartesian coordinates and 10 km off in
equinoctial elements, the default. With 1 cm it is 0.6 m and 0.5 km. The step sequence also becomes sensitive to
rounding: replacing the Earth frame by one that differs by about 1e-16 rad moved one result by 53 m in equinoctial
elements, against 0.02 mm in Cartesian coordinates.

**F24. Damaged OEM files are read without a message, with part of the data missing.** In a file of two segments, if the
states of the first are missing, one segment is returned. If the file ends within a covariance matrix, after a complete
row, the states are returned with no covariance. If it ends right after `META_STOP`, the parser throws a
`NullPointerException`.

**F25. OEM state vectors in XML may lack mandatory elements.** Without `X`, the position gets x = NaN; without `EPOCH`, the
state gets a null date. No error is raised in either case.

**F26. The `INTERPOLATION` method of an OEM has no effect on its propagator.** `HERMITE`, `LAGRANGE` and `LINEAR` give the
same position between two states, that of a Hermite interpolation which also uses the velocities.

**F28. CPF files: velocities are not used, and unknown lines are skipped without a message.** Velocity records (`20`) are stored
with the points, but the propagator differentiates the positions instead: with records of (1000, 2000, 3000) m/s it returns
(-629.06, 6970.62, 0) at the date of a record. With `1O` typed for `10` in one position record, the file is read with one
position fewer, and interpolation goes across the hole. An empty comment, a line with `00` alone, throws an
`ArrayIndexOutOfBoundsException`.

**F35. RINEX messages from before 22 August 1999 are moved by 19.6 years or more.**
A GPS message dated 1998-07-05 in week 965 is read with clock and reference dates in October 2037, given Earth orientation
data to January 2028. The file states the year in full, but `GNSSDate` takes every week number below 1024 for a truncated
one and adds multiples of 1024 weeks. The result also depends on the last date in the Earth orientation data.

**F34. `GLONASSDate.getGMST()` loses the precession since 2000,** so it is right at the start of 2000, but 0.15 degrees too small in 2012 and
0.31 in 2024, against the sidereal time of the IERS 2010 conventions. `computeGMST` divides a number of days by
`Constants.JULIAN_CENTURY`, which is in seconds. `GLONASSNumericalPropagator` turns by this angle and back, so positions only
change through the direction of the Moon and Sun. `GLONASSDateTest` allows a difference of 3e-3 rad.

**F36. The reference time of day of GLONASS messages from RINEX files is not the one the propagator assumes.**
`GLONASSNumericalPropagator` subtracts 3 hours from `getTime()`, so it expects the time of day in Moscow. For RINEX 2 files
the time is never read and stays 0, and for later versions it is the time of the message frame in UTC. This only
matters if the message gives no accelerations, when the Moon and Sun are put in the wrong direction. With the accelerations of
`brdc0130.22g` set to zero, the median distance to the next message, 30 minutes later, is 6.4 m, and 1.6 m if the time
is set to the time of day in Moscow.

**F44. With C04 files sampled at 12h UTC, UT1 is one second off for twelve hours after a leap second.**
With `eopc04.15` from Orekit's tests, UT1-UTC at 2015-07-01T06:00 is -0.6768 s, while `finals2000A.all` gives 0.3232 s;
both agree before the leap second and after noon. `EOPHistory.DUT1Interpolator` compares the date with one second before
the entry that follows the leap second, which is right only if that entry is at 0h UTC.

**F41. Local orbital frames built without acceleration have the wrong angular velocity for several types.**
`LOF.transformFromInertial` treats a zero acceleration as unknown and then uses the angular velocity of the position for
every type. On an orbit with e = 0.3 at 1.2 rad of true anomaly, TNW and VNC get 8.940e-4 rad/s, while two rotations 0.1 s
apart, and the version with acceleration, give 7.581e-4. For ENU the component along the vertical is 0 instead of
1.327e-3 rad/s. QSW is right. Rotations are not affected, velocities in the local frame are.

**F39. `getPZ9011` ignores its arguments after the first call.**
`getPZ9011(IERS_1996, false)` called after `getPZ9011(IERS_2010, true)` returns the same object, whose parent is ITRF-2008
with IERS 2010 and simple EOP. `AbstractFrames.getPZ9011` stores the frame under one key for all conventions.

**F40. The angular velocity between ITRF realizations has the wrong sign.**
From ITRF-2014 to ITRF-93, `getRotationRate` gives (-0.11, -0.19, 0.07) mas/yr, while two rotations one year apart give
(0.11, 0.19, -0.07). A point fixed on the equator of ITRF-2014 moves by (-2.80, 2.06, 3.38) mm in a year, but its
transformed velocity is (-2.80, -2.26, -8.38) mm/yr. `HelmertTransformation.getTransform` builds the rotation as
`VECTOR_OPERATOR` and passes the published rate unchanged. Only transformations with rotation rates are concerned.

**C1. `ANGVEL_FRAME` in an AEM has no effect on the angular velocities.** With `REF_FRAME_A = EME2000`, `REF_FRAME_B =
SC_BODY_1` and an angular velocity of (0, 0, 1) deg/s, the spin along the spacecraft axes is read as (0, 1, 0) for a spacecraft
turned by 90 degrees around X, whether `ANGVEL_FRAME` is `SC_BODY_1` or `EME2000`. If the attitudes go from the spacecraft to
the outer frame, both give the values for a velocity in the spacecraft frame. `AemMetadata.isSpacecraftBodyRate` uses only `RATE_FRAME`, a
key of version 1, and tests `isPresent()` where the same method of `Euler`, for APM, tests `isEmpty()`.

**C2. Attitudes that a message gives from the spacecraft to the outer frame are inverted once too often.** For an AEM
with `REF_FRAME_A = SC_BODY_1` and `REF_FRAME_B = EME2000`, `getAngularCoordinates()` holds the rotation from EME2000 to the
spacecraft, but the attitude provider of the segment returns its inverse, which is what the same numbers give with the frames
the other way around. `AttitudeType` inverts such rotations while reading, and `AttitudeEndpoints.build` does so again. APM go
through the same two steps.

**C3. An APM is read with its angular velocity frame ignored, and without an epoch.** `ApmData.getAttitude` gives the same spin for
`ANGVEL_FRAME = SC_BODY_1` and `EME2000`, although the spacecraft is turned by 90 degrees. Without the mandatory `EPOCH`
the message is accepted and its epoch is null.

**C4. A CDM without `MISS_DISTANCE` is read as one with a miss distance of 0 m.** The key is mandatory, and no error is raised.

**C5. User-defined parameters of a CDM can be lost or refused.** They count for the whole message, whichever object holds them. If both
objects of an XML message have some, `OWNER = FIRST` and `OWNER = SECOND`, only those of the second are left, without an error. The
form `<USER_DEFINED parameter="OWNER">`, which the parsers of OPM, OMM, OCM and ACM read, is refused in a CDM; only
`<USER_DEFINED_OWNER>` is read. In a text message they are refused if the second object has no alternate covariance.

**C6. Incomplete CCSDS messages are read without an error, with data missing or repeated.** An OPM whose last manoeuvre lacks
its last line is returned without that manoeuvre. TDM and AEM without the final `DATA_STOP`, and OCM without `TRAJ_STOP`, lose the last segment,
which may be all there is. A second `DATA_START` in a TDM drops the observations before it, and a second `TRAJ_STOP` in an OCM
returns the trajectory twice.

**C7. The `GM` of an OCM is not used to convert its orbital elements.** With Keplerian elements and `GM = 300000` km³/s² in the
perturbations block, `TrajectoryStateHistory.getCoordinates()` uses the value given to the parser, 398600.4, and the velocity is 7546.8 m/s either way.

**C8. Messages are changed or refused when they are written again.** An OMM with `TRUE_ANOMALY` is written with the same number as
`MEAN_ANOMALY`. An OMM with `BTERM` and `AGOM` instead of `BSTAR`, as for SGP4-XP, cannot be written: the writer asks for `BSTAR` and
has no lines for the other two. An OPM with a manoeuvre without `MAN_DURATION`, which the parser accepts, cannot be written, and accelerations of an OPM are left
out. From a CDM of version 2, among others `CLASSIFICATION`, `CONJUNCTION_ID` and the alternate covariance are left out, and so are user-defined parameters.

## Small or internal

**F27. An OEM with a NaN coordinate is written with the text `null`,** which `OemParser` then cannot read, although it
reads `NaN`.

**C9. Smaller things in the CCSDS messages.** `TdmMetadata.getRangeModulus` and `getCorrectionRange` return an `Optional`, but
throw a `NullPointerException` if the message has no such value. The third value of `YesNoUnknown` is spelled `UNKOWN`, so
`UNKNOWN` in a CDM is refused. An XML element whose last child has the same name gives a `NullPointerException`.

**F29. The number of points announced in an STK `.e` file is not checked.** A file that announces 1,000 points and has 3 is
read without a message.

**F37. `ClockCorrectionsProvider` gives a group delay of 0 for Galileo and BeiDou,** whatever the message says: 0 for a Galileo
message with 2.3e-10 s for E5a/E1. These messages have two delays with their own getters, and `getTgd()` stays 0.

**F38. A RINEX header line shorter than 60 characters ends in a `StringIndexOutOfBoundsException`** rather than an
`OrekitException` with the line and the file.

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

**F42. The pole from `EOPHistory.getPoleCorrection` depends on the kind of date.** The version for `AbsoluteDate`
interpolates two days with their rates, the one for `FieldAbsoluteDate` four days without rates. They differ by up to
0.14 mas from 1995 to 2026, about 4 mm on the ground.

**F43. ENU and NED fail exactly above a pole when the acceleration is known.** With position (0, 0, 7000 km), velocity
along x and an acceleration, `LOFType.ENU.transformFromInertial` throws "cannot normalize a zero norm vector"; without
acceleration it returns a frame with +y as east. `LOFType.east` uses `isZero`, which is false for a zero with a
derivative. For the same reason `LofOffset.getAttitude` with ENU or NED throws there, although `getAttitudeRotation` works.

**F2. `new TimeOffset(-1e-20)` is not normalized.** It holds -1 s + 10^18 as, so `toDouble()` is 0 but `isZero()` is
false and it compares as less than zero.

**F3. `TimeOffset.divide` rounds negative values inconsistently.** (-1 as)/2 gives -1 as (away from zero), while
(-1 s)/3 gives -0.333333333333333333 s (towards zero).

**F48. A weight in `BracketingNthOrderBrentSolver` starts over after 32 steps.**
`(1 << p) - 1` is computed with 32-bit integers, so it returns to 0 when one end of the bracket has stayed in place 34 times.
The solver still converges; only the points it tries, and so the last digits of event dates, depend on it. This happens
when the root lies almost at one end of a bracket more than 2^34 times wider than the accuracy: a straight line from -100
to 0 with its root at -1e-13 takes 47 evaluations. The port met it with impulses that set off the next ones.

**F1. `FastMath.rint(-0.5)` returns 0.0,** where `Math.rint` returns -0.0.

## Wasted work (seen in the source, not timed separately)

- `DormandPrince853Integrator` evaluates 15 stages per attempted step. Three serve only dense output and one only the
  next step, so a rejected step needs 11, and an accepted one without dense output 12.
- `getNonInterpolatingTransform` with tides rebuilds its providers, and re-reads the IERS tables, on every call.
- `HolmesFeatherstoneAttractionModel.gradient` divides n/r once per coefficient instead of once per degree.

## Checked and found fine

`FastMath` sin, cos, tan, atan, exp, log and cbrt stay within 1 ulp of `StrictMath` on 3 million random arguments per
case. A suspected null pointer in `TODProvider.getNonInterpolatingProvider` cannot be reached: the caller checks first.
