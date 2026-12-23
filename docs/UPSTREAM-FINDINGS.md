# Findings about Orekit and Hipparchus

Found while porting, with Orekit `456fa3608` and Hipparchus 5.0. `tools/java.sh UpstreamFindings` reproduces F1 to F100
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
F49 to F57 are about models of the Earth's environment: the port copies F49 and F51 to F54, gives NaN for F50 and refuses the files of
F56 and F57; F55 was not compared.
F58 to F71 are about observation, clock, antenna and station files: the port copies F58, F63, F67, F70 and F71, refuses the files
of F59 to F62, F64 and F65, and avoids F66, F68 and F69, where it keeps all entries with their times.
F72 to F74 are about state transition matrices: the port copies F72, and F74 for `SolarRadiationPressure`; it always keeps the two
values of F73 apart, as Orekit does without matrices.
F75 to F77 are about event detectors: the port gives an attitude where Orekit throws (F75), forgets what filters hold as Orekit does but
leaves counting to the caller (F76), and reports the propagation as failed instead of not ending (F77).
F78 to F86 are about the other CCSDS messages: the port copies F78 to F80 (but refuses an APM without an epoch), F84, F85 and the names of F86,
and refuses the files of F81 and F83, messages that would lose parameters as in F82, and those that end in an exception in F82 and F86.
F87 to F100 are about attitudes, orbit determination, first orbits, collisions, mean elements and laser ranging: the port copies F87, F88, F90,
F91, F94, F96 to F100, and of F95 the covariance only; it always estimates all six coordinates (F89), refuses the orbits of F92, and has no
table that threads share (F93).
NEW-1 to NEW-8 are about more CCSDS messages: the port copies NEW-1, NEW-5 and NEW-8, refuses the files of NEW-2 and NEW-3 and text as in NEW-6,
and avoids NEW-4 and NEW-7.
NEW-9 to NEW-13 are about other files: the port copies NEW-9 and NEW-10, writes what fails in NEW-11, and refuses the files of NEW-12 and NEW-13.
NEW-14 to NEW-16 are about files with Earth orientation: the port refuses those of NEW-14 and NEW-16 and copies NEW-15.

## Affects results

**F66. A satellite antenna is also given for dates when it was not in use.** `igs20-small.atx` in Orekit's tests has two for C19:
C201, valid from 5 November 2017 to 12 June 2018, and C102, valid from 14 June to 10 November 2018. `AntexLoader` gives C201
for 2016 and C102 for 2030.

**F68. After a second earthquake, the deformation from the first one is dropped.** `ITRF2020-psd-gnss.snx` lists
corrections of TSKB for earthquakes in 2008 and 2011. Together they are 15.74 mm one second before the second
earthquake and 0.00 mm one second after it, because `getPsdTimeSpanMap()` then only has the four of the second one.
TSK2, SOLO, SIN1 and P101 in the same file also have two earthquakes.

**F69. Entries of a SINEX station are given at times they are not for, or lost.** With eccentricities for 1988 to 1991 and
for 1995, those of 1995 are also given in 1993. Of several solutions for a station only the last one is kept: station 7839 has three
positions in `SLRF2008_150928_2015.09.28.snx`, for 1983 to 1995, 1995 to 1999 and since 1999, and `getPosition()` is the third at all dates.

**F67. SINEX dates are a second early after a leap second in the middle of a year.** `15:200:00000`, the start of 19 July 2015,
is read as 2015-07-18T23:59:59 UTC; `15:100:00000`, before the leap second, is right.

**F71. Combinations of two frequencies include pairs that do not belong together, and some twice.** With L1X, L2X, L5X and the ranges
C1X, C2X, C5X, the Melbourne-Wubbena combination is given for six sets of signals, three of which mix different pairs, such as
L2X and L5X with C1X and C2X. With no ambiguities and 10 m of ionospheric delay on G01, the matching ones are 0.00 m, as they should be, and the
others -0.56, 4.35 and 3.79 m. With ranges on four signals, the pair of the second and third is given in both orders,
once with a frequency of -30.69 MHz.

**F61 and F62. Some scale factors are ignored without a message.** In version 3, 14 observations of 100 stay 100 with a
`SYS / SCALE FACTOR` of 100 for all 14 types: the factor is lost when the list needs a second line. In version 2, an
`OBS SCALE FACTOR` for 0 types, which stands for all of them, changes nothing.

**F63. In Hatanaka files, a satellite that comes back gets the flags it had before.** If G01 has loss of lock 1 and signal
strength 7, is missing at the next epoch and then starts again without flags, it has 1 and 7 again.

**F59. Observation files that are cut are read without a message.** A file that ends within its header gives no observations, and one
cut after the first of two satellites of an epoch gives that satellite only.

**F74. State transition matrices are wrong with sunlight pressure and the Earth's shadow, hugely with `ConicallyShadowedLightFluxModel`.**
For a satellite of 500 kg and 5 m^2 at 7,000 km, a day long, compared with differences of propagations started 1 m or 1 mm/s
apart (largest error over largest value, position by position):

| Tolerance | no sunlight | `SolarRadiationPressure` | `ConicallyShadowedLightFluxModel` |
|---|---|---|---|
| 1 m | 4.0e-6 | 1.5e-4 | 36 |
| 1 mm | 6.6e-9 | 1.4e-4 | 140 |
| 0.01 mm | 1.1e-8 | 2.7e-5 | 21 |

Starting 0.1 mm away changes the matrix by 5.3e-9 without sunlight, by up to 3.6e-4 with `SolarRadiationPressure` and by 0.3 to 2 times its largest value with the other model.
The trajectories themselves are not affected. (For sixteen low orbits, `PartialsBench` finds matrices up to 2.8e-3 apart between
Orekit's usual Earth frame and the exact one of the port.) One source of error is the derivative of the lighting ratio next to the edges of the
shadow, where it should fall to zero with the square root of the distance: 1 mm from the edge of the umbra it is 2.7e-4 per metre
in `SolarRadiationPressure` and 6.7e-7 in the other model instead of 4.7e-9, and at 100 m both are right. The steps
after an edge start on it. That this explains the errors of the matrices was not shown, and for
`ConicallyShadowedLightFluxModel`, which the port does not have, the cause was not traced.

**F72. State transition matrices ignore how an impulse depends on the state.** Compared with differences over 8,000 s, the
matrix is right to 3e-8 when an impulse of 100 m/s has a fixed direction and date. It is off by 0.3 to 0.7% of its largest values
when the impulse is along the velocity (`LofOffset`), and by 9% when it is set off by the ascending node. The matrix is
carried through `ImpulseManeuver` unchanged, without a warning, and the documentation of `setupMatricesComputation` does not mention it.

**F73. Asking for matrices can change the trajectory.** With an orbit whose mu is 1e-6 larger than that of the gravity field, the
propagator uses both values. After `setupMatricesComputation`, the gravity field takes the mu of the orbit, even if no parameter
is selected, and the satellite is 1.1 m away after a day. `setUpRegularParametersJacobiansColumns` puts all parameters in a
`ParameterDriversList`, which gives those of the same name the same value.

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

**F49. `ModifiedHopfieldModel` does not use the water vapour pressure.** Its wet zenith delay is 0.00975 m at 288.15 K,
whether the weather it is given has a vapour pressure of 0, 1000 or 3000 Pa.

**F50. `GlobalPressureTemperature2`, `2w` and `3` fail near the South Pole.** With the 5 degree grids of Orekit's tests, whose
southernmost points are at -87.5 degrees, `getWeatherParameters` throws an `ArrayIndexOutOfBoundsException` at latitudes
-88 and -90. At 88 and 90 degrees north it returns a result.

**F51. Vienna grids (`ViennaModelCoefficientsLoader`) are not joined at the prime meridian.** Between the last longitude of the
file and the first, values are extrapolated from one side, so they jump. At latitude 7.5 degrees, the zenith wet delay of
the VMF1 file in the tests is 0.3204 m at longitude 359.9 degrees and 0.2920 m at 0. With the 5 degree VMF3 file it is 0.2396 and 0.2642 m.

**F52. In IONEX maps, 9999 is used as a measurement.** The files say "9999, if no value available". With 9999 in place of the
values around the North Pole in `gpsg0150.19i`, `GlobalIonosphereMapModel` gives a vertical delay of 162 m there for L1, instead of 1.5 m.

**F53. The undulation of `Geoid` depends on the reference radius of the gravity field.** The same field, with its zonal terms
converted to a reference radius 0.1 % larger, gives 1.376 m instead of -0.335 m at 45 degrees north. `getCorrectedCnm` scales
the terms of the ellipsoid by the ratio of the radii to the power n/2, for degree n. In proportion, the usual difference of
less than 1 m between the two radii matters by 0.1 to 0.2 mm.

**F54. The Kp values for DTM2000 are not those its interface describes.** `DTM2000InputParameters` asks for the 3-hour index
with a delay of 3 hours (pole) to 6 hours (equator), and the mean of the last 24 hours. `CssiSpaceWeatherData` returns the
index of the current 3 hours and the mean of the current calendar day, including the hours still to come. In the storm of
2003-10-29, the 3-hour value goes from 4.0 to 9.0 at 06:00, and at 00:00 the 24-hour value is already 7.3, while
that of the day before was 3.8.

**F56. Ocean loading files (BLQ) with a missing column are read with invented values.** If a line has 10 numbers instead of 11,
the last one is split: with `.00037` at the end, the amplitudes of Mm and Ssa become 0.0003 and 7 m, and the other
tides after the gap get the values of their neighbours. No error is raised.

**F78. `ANGVEL_FRAME` in an AEM has no effect on the angular velocities.** With `REF_FRAME_A = EME2000`, `REF_FRAME_B =
SC_BODY_1` and an angular velocity of (0, 0, 1) deg/s, the spin along the spacecraft axes is read as (0, 1, 0) for a spacecraft
turned by 90 degrees around X, whether `ANGVEL_FRAME` is `SC_BODY_1` or `EME2000`. If the attitudes go from the spacecraft to
the outer frame, both give the values for a velocity in the spacecraft frame. `AemMetadata.isSpacecraftBodyRate` uses only `RATE_FRAME`, a
key of version 1, and tests `isPresent()` where the same method of `Euler`, for APM, tests `isEmpty()`.

**F79. Attitudes that a message gives from the spacecraft to the outer frame are inverted once too often.** For an AEM
with `REF_FRAME_A = SC_BODY_1` and `REF_FRAME_B = EME2000`, `getAngularCoordinates()` holds the rotation from EME2000 to the
spacecraft, but the attitude provider of the segment returns its inverse, which is what the same numbers give with the frames
the other way around. `AttitudeType` inverts such rotations while reading, and `AttitudeEndpoints.build` does so again. APM go
through the same two steps.

**F80. An APM is read with its angular velocity frame ignored, and without an epoch.** `ApmData.getAttitude` gives the same spin for
`ANGVEL_FRAME = SC_BODY_1` and `EME2000`, although the spacecraft is turned by 90 degrees. Without the mandatory `EPOCH`
the message is accepted and its epoch is null.

**NEW-1. Attitudes between the lines of an ACM are NaN, or jump.** The provider of an `AttitudeStateHistory` uses one line for the
interpolation (`getInterpolationSamples` is 1). Without rates in the lines, every attitude is NaN, also at the dates of the lines. With
rates, the attitude of the line before is turned on at its rate: lines with 0 and 20 degrees, 10 s apart, both with 1 degree/s, give 9.999
degrees at 9.999 s and 20 degrees at 10 s.

**NEW-2. Values that are missing in an ACM are read as 0.** A manoeuvre without `MAN_BEGIN_TIME`, which is mandatory, begins at 0 s and no
error is raised. With `IXX` only, the other moments of inertia are 0; in an OCM they are NaN.

**F81. A CDM without `MISS_DISTANCE` is read as one with a miss distance of 0 m.** The key is mandatory, and no error is raised.

**F82. User-defined parameters of a CDM can be lost or refused.** They count for the whole message, whichever object holds them. If both
objects of an XML message have some, `OWNER = FIRST` and `OWNER = SECOND`, only those of the second are left, without an error. The
form `<USER_DEFINED parameter="OWNER">`, which the parsers of OPM, OMM, OCM and ACM read, is refused in a CDM; only
`<USER_DEFINED_OWNER>` is read. In a text message they are refused if the second object has no alternate covariance.

**F83. Incomplete CCSDS messages are read without an error, with data missing or repeated.** An OPM whose last manoeuvre lacks
its last line is returned without that manoeuvre. TDM and AEM without the final `DATA_STOP`, and OCM without `TRAJ_STOP`, lose the last segment,
which may be all there is. A second `DATA_START` in a TDM drops the observations before it, and a second `TRAJ_STOP` in an OCM
returns the trajectory twice.

**NEW-3. An ACM is read with parts missing.** Of two blocks of physical properties (also of attitude determination or user-defined
parameters) only the last one is kept. Attitudes without `ATT_STOP` are dropped, like covariances and manoeuvres without their ends.
Columns beyond those of `ATT_TYPE` and `RATE_TYPE` are ignored; a line with too few ends in an `ArrayIndexOutOfBoundsException`.

**F84. The `GM` of an OCM is not used to convert its orbital elements.** With Keplerian elements and `GM = 300000` km³/s² in the
perturbations block, `TrajectoryStateHistory.getCoordinates()` uses the value given to the parser, 398600.4, and the velocity is 7546.8 m/s either way.

**F85. Messages are changed or refused when they are written again.** An OMM with `TRUE_ANOMALY` is written with the same number as
`MEAN_ANOMALY`. An OMM with `BTERM` and `AGOM` instead of `BSTAR`, as for SGP4-XP, cannot be written: the writer asks for `BSTAR` and
has no lines for the other two. An OPM with a manoeuvre without `MAN_DURATION`, which the parser accepts, cannot be written, and accelerations of an OPM are left
out. From a CDM of version 2, among others `CLASSIFICATION`, `CONJUNCTION_ID` and the alternate covariance are left out, and so are user-defined parameters.

**NEW-5. An AEM of version 1 written as XML can have another attitude.** With `ATTITUDE_TYPE = QUATERNION/ANGVEL` and `QUATERNION_TYPE = FIRST`,
the four numbers are written with the names Q1, Q2, Q3 and QC, in this order, although the first one is the scalar component. The quaternion
(0.8, 0.6, 0, 0) is read again from the file as (0, 0.8, 0.6, 0).

**NEW-7. The second conjunction data message from one `CdmWriter` lacks the relative metadata.** They are written only the first time.
Without them, among others the time of closest approach and the miss distance are gone, and `CdmParser` refuses the message.

**NEW-14. Earth orientation from XML and CSV files can be wrong by a factor of 1000.** `EopXmlLoader` and `EopCsvFilesLoader` take
the same units for all files, although each file names its own. From `bulletinb-421.xml` and `bulletinb-423.csv` in Orekit's tests, which have
milliseconds and thousandths of an arcsecond, UT1-UTC on the first day is -19.9 s and -15.1 s, and the pole is up to 319 arcseconds, 10 km, off the axis.
The length of day and the offsets of the celestial pole in `eopc04_20.2022-now.xml` are in seconds and arcseconds, and become 1000 times too small.

**NEW-10. An IIRV can have a state a day too early.** The format has thousandths of seconds. A state at 2024-03-01T23:59:59.9996 is written with
the time 00:00:00.000 and the day of 1 March, not of 2 March.

**NEW-12. Lines of an IIRV that `IIRVParser` cannot read are skipped, and their state is lost.** `Test-IIRV-Metadata-All-Vectors.iirv` has two states;
without its last line it is read without a message, with one state. The same happens to a line with a wrong checksum.

**NEW-13. Records of an ORBEX file can be lost.** `OrbexParser` skips records in `EPHEMERIS/DATA` that it does not recognize. These are all with an
exponent in a number, and velocities with flags, as for G30 in Orekit's own `ultra-rapid-igs.obx`. If the position of the satellite is
there, its velocity then is 0.

**F87. Yaw compensation of a fixed target gives a random yaw angle.** `YawCompensation` turns the satellite so that the target slides
along its X axis, but accepts a `TargetPointing`, whose target does not slide. Its velocity over the ground is then a rounding error,
and the yaw angles of six attitudes one second apart are -80.58, -83.00, -81.10, -80.51, 100.83 and -75.56 degrees, without a message. With
`NadirPointing` they are all within 0.01 degrees of -3.33. The port copies this.

**F88. A bias of the second angle alone cannot be estimated.** `Bias.modify` counts only the selected drivers when it picks the
derivatives, so with the elevation bias selected but not that of the azimuth, it gives those of the azimuth: 1 for the azimuth and 0 for the
elevation. With 20 perfect pairs of angles whose elevation is 1 mrad too high, `BatchLSEstimator` finds the bias and the orbit in 4 iterations if
both biases are selected, and does not finish in 50 if only that of the elevation is. The port copies this.

**F89. A Kalman filter that does not estimate one of the first coordinates forgets the last ones.** `KalmanModel.getErrorStateTransitionMatrix`
looks for the selected columns among the first n of the six, where n is how many are selected. If x is not estimated, the column of vz is
never set: after 600 s in a low orbit, y should change by 7.567 m for each m/s of vz, but the matrix says 0. All is right if only the last coordinates are left out.
The port always estimates all six.

**F90. Gooding's method guesses the ranges with a wrong second observer, and fails with an unexpected exception.** `IodGooding.makeNextRangeGuess`
passes the third position of the observer as the second one too. For an observer in a low orbit with 300 s between the observations that is 2243 km off,
and `GaussRangeGuess` gives 20249 km for a range of 1118 km, instead of 1807 km. The port copies this. If no guess leads to an orbit and no full revolution
is asked for, the search for a second solution throws an `IndexOutOfBoundsException` instead of the `OrekitException` for too many restarts.

**F91. The probability of collision is wrong if the second covariance is about Keplerian elements.** `computeCombinedCovarianceInReferenceTNW`
converts the second covariance to the frame of the first orbit, which changes nothing if it is in that frame already, and then labels it Cartesian whatever it is about.
For one encounter with the same covariance given in three ways, the second object gives 4.8233e-3 with Cartesian coordinates and with a local orbital
frame, but 3.4031e-3 with Keplerian elements, without a message. The first object gives 4.8233e-3 for all three. The port copies this.

**F92. DSST with tesseral harmonics stops with a `NullPointerException` when the orbit has changed enough.** In a propagation of type MEAN, `DSSTTesseral`
looks for resonances between orbit and Earth once, at the start, and makes Hansen coefficients for the pairs (j, m) it finds. Later it takes the same m but computes j anew
from the present period; if that rounds to another number, there are no coefficients. A transfer orbit with a perigee of 150 km, which drag lowers from a = 24346 km, fails after 53 days
at 23144 km with a 20x20 field. The type OSCULATING, which has all coefficients, goes on. The port refuses such an orbit too, without the exception.

**F93. DSST with tesseral harmonics can fail when several propagators run in threads.** Hipparchus' `PolynomialsUtils.createJacobiPolynomial` keeps its coefficients in a
static `HashMap` that is not protected, and `DSSTTesseral` calls it, through `JacobiPolynomials`, with a lock for each pair of parameters only. Threads that need new polynomials at the same time
get a `NullPointerException` now and then: some 10 of 160,000 polynomials made in four threads, and once 47 of 200 orbits in `MeanElementsParity`, which fills the table in one thread since then.
The table can also be damaged for good: two of the runs of the same program did not end, with all threads in `HashMap.TreeNode` for minutes.

**F94. The short-period terms of drag and sunlight in DSST are wrong.** Over one revolution with weak sunlight and no shadow, the osculating semi-major axis from `DSSTPropagator` differs from numerical
propagation by 17% of its variation, for eccentricities from 0.01 to 0.4; for J3 the same comparison gives less than 0.01%. With an area of 1 m2 for 100 kg and a perigee at 20,000 km, the position along the orbit is wrong by
0.2 m (e = 0.01), 2.3 m (0.4) and 11 m (0.6). There are five errors in `AbstractGaussianContribution`, and with all of them corrected the difference is 0.2 to 0.5%, and 0.004 m, 0.04 m and 0.2 m:
1. The number of points of the quadrature is chosen for the mean rates, often 12, and then also used for the Fourier coefficients up to the 12th, which need more. This is most of the error for small eccentricities.
2. `computeU1V1Coefficients` subtracts `getCij(i, kIndex) * currentRhoSigmaj[1][j + kIndex]` from `u1ij`, in both loops over j, but must add it.
3. The coefficients C of j = 0 are those of 1/pi times the integral; the terms with the true less the mean longitude need half of that, less the mean rate.
4. `computeU2V2Coefficients` adds the last line of its loop to `u2ij`, but it belongs to `v2ij`.
5. The second integral lacks the terms that C(0, 0) gives: 2 C(0, 0) rho_j / j^2 must be subtracted from U2 of j, and 2 C(0, 0) sigma_j / j^2 from V2.

The mean elements are not affected. The port copies all of this.

## Units, times and compressed files

Numbered from NEW-1 again, for a second round of numbers. The port copies NEW-3, NEW-8, NEW-9 and NEW-10 of this section and points as in NEW-1, refuses the numbers of NEW-1 that
are too large, the files of NEW-5, NEW-7, NEW-11 and NEW-12 and codes as in NEW-4, and has nothing like NEW-2 and NEW-6. It does not use the files of NEW-13, as Orekit, and says that it has none
if there are no others; and it refuses the damaged files of NEW-14.

**NEW-1. `Unit.parse` misreads numbers without a message.** A point is a multiplication sign, so `2.5m` is 10 m, and `10.5 km` is 50 km. Whole numbers of more than 31 bits
overflow: `4294967297 m` is 1 m.

**NEW-10. Earth orientation from a SINEX file of several days is wrong on the last day.** `Sinex.getEopLoader` puts copies of the last estimate in the five seconds before the end of the file,
but they are copies of the first one, as the list has grown by then. For `cod20842-small.snx`, with estimates at 0 h on four days, x of the pole is 97.432 and 95.804 mas
on the last two, and 101.379 mas in the seconds before the end, the value of the first. 12 h before the end it is 99.406 mas.

**NEW-12. Joined clock files can lack data.** `RinexClock.splice` keeps only one of two files that start at the same date, such as those of two analysis centres or of stations and satellites: they are in a `TreeSet`
sorted by that date. `part-1.clk` without its last 30 lines, joined with the whole file, gives the former, without a message.

**NEW-13. XML files with rapid data and predictions are not found.** The default names in `FramesFactory`, `^(:finals2000A|eopc04_\\d\\d_IAU2000)\\..*\\.xml$` and the one for 1980, begin with `(:` instead of `(?:`,
so they fit `:finals2000A.daily.xml` but not `finals2000A.daily.xml`. A folder with that file and leap seconds only gives a history without any days, and no error.

**NEW-14. Damaged files with Earth orientation are skipped without a message** if there is another format. `LazyLoadedEop.getEOPHistory` keeps an error only as long as there are no data. With EOP C04 files of 2003 to 2005 and a
Bulletin B of 2006 that is cut off, the history ends with 2005.

**NEW-3. Calendar segmented time codes are read as binary numbers.** CCSDS 301.0-B-4 has two decimal digits in each byte. The code `20 24 12 31 23 59 58` (hexadecimal) for
2024-12-31T23:59:58 is refused for its month, 18, and `07 E8 0C 1F 17 3B 3A` is read as that date.

**NEW-5. Some files made by `compress` cannot be read.** `UnixCompressFilter` ends in "file is corrupted" for files made with at most 12 or 14 bits (`compress -b 12`) once their
table has been cleared, and for all files made without block mode (`compress -C`). `gzip -dc` reads them. It skips a wrong number of bytes when the table is cleared at
codes of 10 to 15 bits, and without block mode it takes the first new code for 257, not 256. The default, 16 bits in block mode, is read correctly.

**NEW-6. The stream of `UnixCompressFilter` can seem to end too early.** `read()` without arguments gives bytes from 128 as negative numbers: 233 is -23, and 255 is
-1, which means the end of the stream. `java.util.zip` reads that way, so a `.gz.Z` file fails with "returned value out of range -1..255".

**NEW-7. Leap seconds can be lost.** `UTCTAIHistoryFilesLoader` skips lines that it does not recognize. With `37 s` instead of `37s` in the last line of
`UTC-TAI.history`, TAI-UTC in 2024 is 36 s, without a message. `AGILeapSecondFilesLoader` does the same. Both also read some damaged lines:
the last day in a line of `UTC-TAI.history` may be missing or be several numbers, and `20.0 46137.1` in `LeapSecond.dat` is taken for three numbers.

## Small or internal

**NEW-2. Units can be equal and have different hash codes.** `deg/yr` from `Unit.parse` and from `Unit.divide` are equal, as scales may differ by one unit in the last
place, but a `HashSet` keeps both.

**NEW-4. Unsegmented time codes with more than 7 bytes for the fraction of a second,** which the extended preamble allows, end in an `ArrayIndexOutOfBoundsException`.

**NEW-8. The unit `ER` has the dimension of an electric current.** `UnitsConverter` turns 5 `ER` into 5 `A` and refuses to turn them into kilometres.

**NEW-9. Comments of a DAF go on after their end.** `DAFParser` stops at the end mark within a record of 1024 bytes, but adds the records after it. `spkw09_ex.bsp` has no comments,
the mark first and then zeros, and `getComments` gives 4000 line ends.

**NEW-11. A small damaged DAF can use up all memory.** `DAFParser` does not check the number of summaries in a record against the size of the record before it asks for the memory, and it follows a
summary record that names itself as the next one without end. Both changes to `spkw09_ex.bsp` end in an `OutOfMemoryError`.


**F95. After a rejected step, `BatchLSEstimator` keeps parts of the orbit that was rejected.** The Levenberg-Marquardt optimizer may end just after it tried a point and found it worse than the one before.
Then the drivers of the measurements (biases) and `getLastEstimations` are those of the rejected point, and as `AbstractBatchLSModel` has a single matrix for all evaluations, `getPhysicalCovariances` uses the derivatives there.
The last steps are small, so the effect is too: in one fit the bias is 7.22400767e-4 in the optimum and 7.22400816e-4 by its driver. The port gives the biases and estimates of the optimum, but the covariance of Orekit.

**F96. The unscented Kalman filter leaves out good measurements as outliers.** `UnscentedKalmanModel.getInnovation` takes the predicted state from the
propagators, which `getPredictedMeasurements` left at the last sigma point, not at the mean. An `OutlierFilter` judges the measurement by the estimate from there; only afterwards is the
estimated value replaced by the right one. So a perfect measurement of position and velocity from the true orbit is rejected with a limit of five standard deviations,
as the last point is 0.35 m/s off in vz. The extended filter accepts it. `getPredictedSpacecraftStates()` also gives the last point. `DynamicOutlierFilter` is not affected.
`SemiAnalyticalUnscentedKalmanModel` uses the mean, as this should.

**F97. The delay rates of two-way range rates are twice what they should be.** A two-way `RangeRate` is half the sum of the rates of both ways, so the atmosphere changes it by the rate of the delay of one way.
`RangeRateTroposphericDelayModifier` and `RangeRateIonosphericDelayModifier` multiply that by 2 for two-way measurements. For a satellite that sets, the correction of a two-way range by `RangeTroposphericDelayModifier`
changes by 28.39 mm/s, while that of the range rate is 56.78 mm/s; both are 28.39 mm/s for one-way measurements.

**F98. `CRDParser` changes every word that starts with "na".** To read values that are not available, it replaces ` na` by ` NaN` in each line, but also in longer words:
the station `nagoya` becomes `NaNgoya`, and a comment "the name of the station" becomes "the NaNme of the station".

**F99. After a leap second, laser ranges are 1 s early.** Times of the day after midnight are moved to the next day by adding 86400 s, but the day before may have 86401 s: a range at 60 s in a pass that started
on 2016-12-31 gets the date 2017-01-01T00:00:59.

**F100. The unscented Kalman filter burns the propellant many times.** `UnscentedKalmanModel.predictState` follows one orbit for each sigma point. After each it sets the mass of the builder to that at the end, but
resets only the orbit for the next one. So with six unknowns, each manoeuvre uses 13 times its propellant: after a burn that needs 10 of 1000 kg, the filter goes on with 870 kg.
The acceleration by later burns, drag and sunlight is then wrong too. The extended filter gives 990 kg.

**F55. `JB2008` gives an infinite density within 0.2 nm above 105 km,** from 1.5e-11 to 1.7e-10 m above, when called with an altitude.

**F57. A BLQ site whose coordinates cannot be read is left out without a message,** with all its tides: a file with `11.92o4`
for a longitude gives an empty list.

**F58. Seven observation types on band 1 are taken as signals on G02 for GPS:** C1M is on G01, but D1M, L1M, S1M, D1P, S1P, D1R and
S1R in `PredefinedObservationType` are on G02.

**F60. Observation files with an epoch without satellites or an event record cannot be read** in these cases: in version 2, an epoch with 0
satellites or an event with 0 lines followed by another epoch; in version 3, an event with 0 lines followed by an epoch,
or with a header line such as `MARKER NAME`.

**F64. A Hatanaka file with a blank third line is never finished:** `HatanakaCompressFilter` was still reading after 5 s.

**F65. A version 2 file of several systems with `PRN / # OF OBS` lines ends in a `NullPointerException`.**

**F70. Phase centers from SINEX are filed under the number of the space vehicle instead of the PRN.** `ESA0OPSFIN_20241850000_01D_01D_SOL.SNX` says
that vehicle G061 is PRN 02, and gives a phase center for G061; `getSatellitesPhaseCenters()` has G61, and nothing for G02.

**F27. An OEM with a NaN coordinate is written with the text `null`,** which `OemParser` then cannot read, although it
reads `NaN`.

**F86. Smaller things in the CCSDS messages.** `TdmMetadata.getRangeModulus` and `getCorrectionRange` return an `Optional`, but
throw a `NullPointerException` if the message has no such value. The third value of `YesNoUnknown` is spelled `UNKOWN`, so
`UNKNOWN` in a CDM is refused. An XML element whose last child has the same name gives a `NullPointerException`.

**NEW-4. An NDM with a CDM can be read but not written.** `NdmWriter` throws an `OrekitInternalError` for it.

**NEW-6. Messages with `&` or `<` in a text are written as XML that cannot be read.** `XmlGenerator` does not escape them, as in the object name `A & B`.

**NEW-8. The dates of manoeuvres in an OCM are written with rounded seconds.** With `TIME_ABSOLUTE`, 40.123456789012345678 s become
40.123456789012344 s, while all other dates keep all of their digits.

**NEW-15. Rates of the pole in XML files are used only from `finals` files.** For `eopc04_20.2022-now.xml`, which has them, `EopXmlLoader` leaves them out, and
`EOPHistory` computes them from the days around: -0.001617 instead of -0.001480 arcseconds per day on the first day. The same data in `eopc04_20.2022-now.csv` give the rate in the file.

**NEW-16. A table of a Bulletin A is skipped if its title directly follows the last line of the table before.** `BulletinAFilesLoader` has then read the title as the end
of the first table. Without the blank lines before "IERS Final Values", `bulletina-xix-001.txt` is read without a message, but UT1-UTC
on the first day of the final values, MJD 53680, is NaN instead of -0.62828 s.

**NEW-9. `SP3Writer` writes `NaN` for a clock that is not known.** The format has 999999.999999 for it, which `SP3Parser` reads as NaN.

**NEW-11. An IIRV with a coordinate of 0 can be read but not written** if the 0 follows a blank and not a minus sign, or a speed of 0 follows a
minus sign. The writer takes the other sign, keeps the checksum of the line that was read, and ends in an `OrekitIllegalArgumentException`.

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

**F75. Attitudes that point to the ground sometimes fail far from the Earth.** `NadirPointing.getAttitude` throws "0 is larger than the
maximum (0)" at 10 of 2,000 places on an orbit with a semi-major axis of 10^9 m; `getAttitudeRotation` works at all of them. The message
comes from `AngularCoordinates.inverseCrossProducts`. A propagator computes the full attitude for every state it hands out, so one such
place ends the propagation, even if nothing uses the attitude.

**F76. The handler of a `BooleanDetector` starts over after every change of the state.** `BooleanDetector.reset` calls `super.init`, which
initializes the handler again. After an impulse, `RecallLastOccurrence` on a `BooleanDetector` returns the infinite past instead of the event
100 s before; on a plain detector it keeps the event.

**F77. A propagation does not end if a filtered detector is not a number at the start.** `EventSlopeFilter` returns 0 for a function that
is NaN, and `EventState.reinitializeBegin` moves the start by half the threshold until the function is not 0. A `FieldOfViewDetector`
whose target has a larger radius than its distance is NaN: alone, the propagation ends without an event; in an `EventSlopeFilter` it is
still running after 5 s.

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
