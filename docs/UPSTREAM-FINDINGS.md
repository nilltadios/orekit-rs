# Findings about Orekit and Hipparchus

Found while porting, with Orekit `456fa3608` and Hipparchus 5.0. `tools/java.sh UpstreamFindings` reproduces F1 to F494
without any Rust code; F227, F340, F386, F390, F396 and F404 are missing, since they turned out to be the same as other findings. Nothing has been reported upstream. The port copies the behaviour of F1 to F4, F8, F9, F11 to F18 and F20 to F23,
because it aims to match; F5 to F7 concern code paths it does not have, and the Rust code avoids F10 and F19.
F24 to F29 are about ephemeris files: the port copies F26, F27 and the use of velocities in F28, and refuses the files of F24,
F25 and F29 and those with unknown lines in F28.
F30 to F38 are about satellite navigation: the port copies F30 to F37 (and marks a file as in F32 as unfinished) and avoids F38.
F39 to F44 are about frames: the port copies F40, F41, F43 (as a frame that is not a number) and F44; F39 and F42 do not
arise in it.
F45 to F48 are about manoeuvres and root finding: the port copies F45, F46 and F48, and at the date of an impulse it always
gives the state after it (F47).
F49 to F57 are about models of the Earth's environment: the port copies F49 and F51 to F54, gives NaN for F50 and refuses the files of
F56 and F57; F55 was compared for the density with derivatives, which copies it.
F58 to F71 are about observation, clock, antenna and station files: the port copies F58, F63, F67, F70 and F71, refuses the files
of F59 to F62, F64 and F65, and avoids F66, F68 and F69, where it keeps all entries with their times.
F72 to F74 are about state transition matrices: the port copies F72, and F74 for `SolarRadiationPressure`; it always keeps the
values of F73 apart, as Orekit does without matrices, so matrices never change its orbits.
F75 to F77 are about event detectors: the port gives an attitude where Orekit throws (F75), forgets what filters hold as Orekit does but
leaves counting to the caller (F76), and reports the propagation as failed instead of not ending (F77).
F78 to F86 are about the other CCSDS messages: the port copies F78 to F80 (but refuses an APM without an epoch), F84, F85 and the names of F86,
and refuses the files of F81 and F83, messages that would lose parameters as in F82, and those that end in an exception in F82 and F86.
F87 to F100 are about attitudes, orbit determination, first orbits, collisions, mean elements and laser ranging: the port copies F87, F88, F90,
F91, F94, F96 to F100, and of F95 the covariance only (and the root mean square, F288); it copies F89, refuses the orbits of F92, and has no
table that threads share (F93).
F101 to F109 are about integer ambiguities and GNSS observations: the port copies F101 to F103 and F106 to F109, refuses covariances as in F104, and fixes
all ambiguities of a covariance or none (F105).
F110 to F112 are about attitudes of navigation satellites: the port copies them.
F113 and F114 are about messages of receivers and correction services: a field without data is not a number in the port (F113), which copies F114.
F304 is about streams of such messages: the port gives the frames after both kinds. F305 is about navigation files: the port copies it.
F115 to F118 are about subframes of GPS: the port copies them.
F119 to F125 are about less common forces and torque-free attitudes: the port copies F119, F120 and F122 to F124, has no table that threads share (F121),
and gives an attitude that is not a number where Orekit fails (F125).
F126 to F133 are about more CCSDS messages: the port copies F126, F130 and F133, refuses the files of F127 and F128 and text as in F131,
and avoids F129 and F132.
F134 to F138 are about other files: the port copies F134 and F135, writes what fails in F136, and refuses the files of F137 and F138.
F139 to F141 are about files with Earth orientation: the port refuses those of F139 and F141 and copies F140.
F142 to F149 are about writing RINEX files: the port copies them, but gives an error instead of the exceptions of F146 and F148.
F150 to F152 are about models of the Earth's environment: the port copies F150, refuses the tables of F151, and never has the mean of F152.
F153 and F154 are about ways of a chaser around its target: the port gives only the position and velocity of F153, and copies F154.
F155 to F162 are about optimal control: the port copies them except F155.
F163 and F164 are about lines of constant azimuth, F165 and F167 about frames: the port copies all four.
F229 to F231 are about interpolated frames and the one along the magnetic field: the port refuses the spans of F229 and copies the others.
F232 to F236 are about motion without a central body: the port copies F232, F233 and F236, gives the derivatives of F234 as Orekit does if their first
values are already in the state, and has no parameters where F235 needs them. F272 and F273 too: the port gives an error for both.
F237 to F239 are about geometry: the port copies F237 and F238, and gives the area and the cap where F239 ends in an exception.
F240 to F242 are about air density with derivatives: the port copies all three.
F243 is about clock models: a polynomial without terms is zero at any date in the port, also with derivatives.
F244 to F247 are about joining SP3 files: the port copies F244 and F245, and refuses files where F246 gives a date twice or F247 ends in an exception.
F248 to F253 are about messages written while orbits are computed, or from whole ephemerides: the port copies F248 to F251 and writes what fails in F252 and, unless the number is too large, in F253.
F254 to F256 are about polygonal fields of view: the port copies F254 and F255, and has a field of view where F256 ends in an exception.
F168 to F175 are about the circular restricted three-body problem: the port copies all.
F176 to F178 are about tiles on the ground: the port copies F177, gives for F176 always the same one of the results that Orekit gives, and for F178
an error after 4 million nodes.
F179 to F182 are about covariances between dates: the port copies F180 to F182 and gives no covariance for F179. F183 to F186 are about stored orbits
and GLONASS almanacs: the port copies F184 to F186. For the dates of F183 its stored orbits answer with the state at the end, its common interface for all propagators gives an error, and it copies the event that is not told.
F187 is about ambiguities: the port copies it.
F188 to F195 are about measurements and their corrections: the port copies F188, F189 and F191 to F193, and takes the derivatives of F195 as zero; F190 and F194
concern ways of calling that it does not have.
F196 to F206 are about units, times, compressed files, SINEX and SPICE files: the port copies F198, F203, F204 and F205 and points as in F196, refuses the numbers of
F196 that are too large, the files of F200, F202 and F206 and codes as in F199, and has nothing like F197. It reads the files of F201, but fails as Orekit does when it reads like Orekit.
F220 to F222 are about files that are read together: the port copies F220, refuses the damaged ones of F222, and, as Orekit, does not use those of F221, but says so if there are no others.
F207 is about delays with derivatives: the port copies it.
F208 to F212 are about simulated measurements: the port copies F209, gives an error for F208 and F210, counts all events of another satellite in F211, and has no
threads that could wait as in F212.
F213 to F219 are about Kalman filters over mean elements: the port copies them, and its unscented one ends where F216 has an exception.
F223 to F225 are about intervals with drivers and derivatives by the date: the port copies F223 and F224, and always starts those derivatives from 0 (F225).
F226 is about matrices with forces that have parameters: the port copies it.
F228 is about regions on the ground: the port takes the cap around a region from the caller, so it is not concerned.
F257 to F262 are about state transition matrices of orbit models: the port copies F258 to F262, and always starts from the identity (F257).
F263 is about collisions: the port needs both orbits in one inertial frame.
F264 is about corrections of measurements with parameters: the port copies it. F336 is about antennas of receivers: the port reads the file in the same way.
F409 and F410 are about impulse planning: the port copies F409, and has no least-squares converter for impulses (F410).
F265 to F271 are about changes of the state in analytical propagators, small effects and propagators one after the other: the port copies them, but gives
matrices for the parameters of F268, takes only the first dates of the parts themselves (F269), and keeps the old state after a refusal (F271).
F274 and F275 are about models of the Earth's environment: the port gives NaN there. F276 is about messages: the port copies it, with an error where Orekit fails.
F277 is about gravity files: the port copies it.
F278 to F282 are about stations on an Earth whose prime meridian and pole are looked for: the port copies F279 and F281, gives derivatives where F278 ends in an exception, and avoids F280 and F282.
F283 to F289 are about orbit determination with mean elements, F288 also with others: the port copies F283 and F285 to F289, and refuses what F284 is about.
F290 is about steps of an integration that are much too long: the port goes on where Hipparchus stops, except in steps with air, sunlight or other less common forces that come within 6,600 km of the center of the Earth, where it stops too.
It also stops as Hipparchus does if a law of the propagator turns the satellite, if engines burn while elements are integrated, or if numbers are integrated or given beside the motion.
F291 to F293 are about frames of the user: the port copies F291, interpolates the frames of F292, and copies F293.
F294 to F298 are about dates with derivatives: the port copies F294, F295 and F297, has no date where F296 ends in an exception, and minus infinity for F298.
F299 to F303 are about messages of navigation satellites as parameters: the port copies F299 (but gives the derivatives for all), F300 and F303, has no impulses (F301) there, and refuses the parameters of F302.
F306 to F309 are about NeQuick: the port copies F306, F308 and F309, and gives NaN for F307.
F310 to F319 are about orbit determination of several satellites, and with several measurements as one: the port copies F310, F313, F316 and F317, of F311 the zeros and of F312 the exchange, takes for F319 one of the two, finds the clock of F314, and has nothing like F315 and F318.
F320 is about attitude laws in propagations with forces: the port copies it.
F321 to F325 are about coordinates with derivatives and values that change at such dates: the port copies F321 to F323, and always gives the real last value (F324) and number of values (F325).
F326 to F334 are about messages, ephemeris files and their frames: the port copies F326 to F328 and F330, has the bits but not the new frames of F329, refuses the files of F331 and F333, converts the trajectories of F332, and has one sign for F334.
F360 to F363 are about frames and searches with derivatives: the port copies them, with no result where Orekit throws an exception.
F335 is about checks for events near an apside: the port reports the propagation as failed.
F337 to F339 are about gravity files: the port copies F337 and F338, and refuses the EGM files of F337 and the files of F339.
F344 to F350 are about derivatives by the dates and thrusts of burns, and what estimators make of them: the port copies F345 to F347, F349 and F350 and avoids F344 and F348.
F351 is about two events at the same time, and the port copies it: such a search does not end in it either. F352 is about tiles along a track: the port gives no track there. F353 is about a propagation without length:
the port gives the state at the start and has no ephemeris. F354 is about sunlight on a satellite whose state is not a number: the port gives no numbers. F355 is
about mean elements over no time: `dsst::propagate` converts them, and only the bridge gives the initial state as Orekit does.
F356 is about state transition matrices over no time: the port gives the identity. F357 is about GLONASS almanacs with an eccentricity close to 1: the port gives no numbers. F358 is about
the ephemeris of a DSST propagation: the port gives the states between the steps as the step handler of Orekit sees them, and only the ephemeris of its common interface for all propagators copies Orekit.
F359 is about gravity files with an impossible header: the port refuses them with a message.
F379 to F389 are about files, most of them damaged. Reading strictly, the port refuses those of F379 to F384 and F387 to F389, and reads those of F385 correctly. Reading like Orekit, it copies F379 to F381, F383, F384, F387 and F388; in the
cases without a usable result it takes ITRF 2014 and says so (F382), or gives an error (F385, F389 and the unfinished files of F384).
Where it says above that the port refuses damaged files, it still does so when reading strictly, which is the usual way. When it reads like Orekit it copies F56, F57, F59 to F62, F69, F138, F139, F141, F196, F202, F222 and F333 too, and gives a list of what is wrong; "Damaged and
unfinished files" in `docs/PORTING.md` has all of these.
F446 and F447 are about fits of orbit models to states: the port copies them, but gives an error if states are never reached or the loop for the points does not end.
F448 is about orbit determination with impulses: the port copies it.
F449 is about memory only, and the port keeps nothing.
F393 to F405 are about what all propagators have in common: the port copies F393, F394, F397, F399 to F403 and what an impulse does in F405. It watches the orbit of F398 like others;
in the case of F395 nothing is left over from a propagation that failed, and later propagations do not change its ephemerides (F405).
F442 to F445 are about covariances: the port copies F443 to F445 and is not concerned by F442.
F462 to F467 are about numbers and matrices that are integrated beside a motion: the port copies F462, F463, F465, F466 and the truncation of F467, whose missing coefficients it refuses, and cannot clear matrices as in F464.

F468 to F471 are about casters and navigation messages, F472, F473, F476, F477 and F479 about calendars, F474, F475 and F478 about files, F480 to F483 about orbit determination: the port copies all but F474, F475 and F483.

## Affects results

**F320. Forces do not see the turn of `YawCompensation` and `YawSteering`.** `getAttitude` turns the satellite around the line to the ground, but `getAttitudeRotation` is inherited from
`GroundPointing` and gives the law without that turn. For an orbit at 620 km the two are 3.336 degrees apart for the first and 116.323 degrees for the second. `NumericalPropagator` takes
the rotation alone for accelerations unless a force depends on the rate of the attitude. An hour with a thrust of 10 N along X for 1000 s, on 500 kg, ends 176 m and 325 km from where the rotation of
`getAttitude` leads. The states that the propagator gives have the attitude with the turn. The port copies this.

**F335. A check at periapsis can repeat forever.** Run `tools/java.sh UpstreamFindings zeroApsideInterval`.
A Keplerian orbit starts at periapsis. Going back 1e-10 s with a threshold of 1e-13 s, the periapsis interval
from `ApsideDetectionAdaptableIntervalFactory` is zero. In `EventState.nextCheck` the number of checks
is then 2147483647. The shift of about -4.66e-20 s rounds to zero at the resolution of `AbsoluteDate`.
The reproduction stops after four calls at the same date, each with interval zero.
As for F77, the port reports the propagation as failed when the checks cannot advance.

**F257. State transition matrices of the analytical models ignore the matrix they should start from.** `setupMatricesComputation` takes
an initial matrix. With twice the identity, the derivative of x by x at the start is -2.698688 after 6,000 s from `NumericalPropagator` and
-1.349344 from `KeplerianPropagator`, the same as with the identity. `AbstractAnalyticalMatricesHarvester.setReferenceState` sets the matrix
to zero before it adds the derivatives. The same class serves the other analytical propagators.

**F258. State transition matrices of Brouwer-Lyddane and Eckstein-Hechler are wrong if the propagator was made from mean elements.** For
an orbit at 830 km with an eccentricity of 0.02, the derivatives of the position after 6,000 s differ from differences by up to 2 % (Brouwer-Lyddane)
and 4 % (Eckstein-Hechler) of the largest one; for a propagator made from osculating elements it is 1e-9. The gradient converters
take the initial orbit for an osculating one in both cases. They then look for mean elements that nobody needs, which can fail: of 200 mean orbits with
an inclination below 0.5 degrees, all can be propagated, and 7 of them no longer when matrices are asked for.

**F260. Some two-line elements can be propagated, but not with a state transition matrix.** Of the 29 satellites in Orekit's own test resources
(`SatCode-entry`) this happens for three far from the ground: 23333 with "too large eccentricity for propagation model", 25954 and 28626 (geostationary)
with "unable to compute TLE mean parameters after 101 iterations". `TLEGradientConverter` does not use the elements that the propagator has. It looks for
elements that give the state at the epoch.

**F261. The state transition matrix of two-line elements with an inclination of 0 is not a number.** With 14.5 revolutions per day the position after 6,000 s is
the same to a metre for inclinations of 0.0001 rad and 0, but the derivative of x by x at the start is -0.652540 for the first and NaN for the second, without an error.

**F262. Derivatives by the corrections of a navigation message are 0 at the start and jump right after it.** For a GPS orbit whose sine term of the
radius Crs is 50 m, `GnssHarvester.getParametersJacobian` gives 0 for the derivative of x by Crs at the reference date and -0.516280 a millisecond later. The
later values are those of orbits with the same Keplerian elements (-0.222364 after an hour, also from differences), whose states at the start differ. The state
transition matrix is for a given state at the start; with the same state there and new elements, x changes by 0.497615 per metre of Crs after an hour.
The derivatives by the other corrections of the orbit are formed in the same way.

**F263. The probability of collision depends on the inertial frame of the second orbit.** `ShortTermEncounter2DDefinition` takes orbits in different frames, but
makes the axes of the encounter from the coordinates of the second orbit in its own frame and uses them with those of the first. For one encounter, with the first orbit and
all covariances the same, Patera's method gives 3.593369e-3 with the second orbit in GCRF, 3.593249e-3 in TOD at J2000.0 and 3.602485e-3 in the ecliptic frame; the
distance in the plane is 22.2316, 22.2317 and 21.6943 m, and the encounter lasts 0.146710, 0.146716 and 0.147484 s.

**F265. `TLEPropagator` ignores a new state except for its mass.** With `resetInitialState` and a state that is 100 m/s faster, the velocity at that date and the
position 3,000 s later do not change at all, and the mass does. An `ImpulseManeuver` of 100 m/s burns 33.4 kg of 1,000 kg and changes nothing else. There is no
error. `resetInitialState` and `resetIntermediateState` build the elements by `TLEFactory.createFromDrivers` from the template, without the state.

**F266. After a change of the state, `GNSSPropagator` puts a satellite at the wrong place.** When a GPS satellite gets the state that it already has, 60 s after the
reference date of its message, it is then 235 km away from there, and 13,848 km for 3,600 s. It comes to the place of the new state at the reference date.
`buildOrbitalElements` finds elements for the date of the state, but `toField` keeps the time of ephemeris of the message. Besides, `resetIntermediateState`
changes the orbit and the mass for all dates, also those on the other side of the change. For states that go almost straight up or down the search for elements can
diverge: after 177 of 1,000 such states the position is not a number, without an error, and a search for events along such an orbit need not end.

**F267. State transition matrices of the analytical models ignore changes of the state on the way.** For an orbit at 660 km, the derivative of y after 6,000 s by the
velocity along y at the start is -6953.175 s from `KeplerianPropagator` and from differences. With an `ImpulseManeuver` of 100 m/s after 3,000 s it is still -6953.175 s, and
-6267.516 s from differences. `AbstractAnalyticalMatricesHarvester` computes everything from the initial state; what `resetIntermediateState` changes does not reach it.
`KeplerianPropagator`, `BrouwerLyddanePropagator`, `EcksteinHechlerPropagator` and `TLEPropagator` are the same in this. There is no error.

**F268. A `GNSSPropagator` with a selected parameter cannot get another state.** After `getParametersDrivers().get(0).setSelected(true)`, `resetInitialState` with the state that
the satellite already has ends in `ArrayIndexOutOfBoundsException: Index 6 out of bounds for length 6`; without a selected parameter it is accepted. An `ImpulseManeuver` ends in the
same way. `buildOrbitalElements` uses gradients with 6 parameters, and the drivers ask for a seventh.

**F269. `AggregateBoundedPropagator` ignores the dates in the map that it gets.** The constructor with a `NavigableMap` says that each propagator is used from the date of its key. With
a low orbit from 0 s and a high one from 3,000 s, which can both be used from 0 s to 6,000 s, it is on the high one at 1,000 s, 9,725 km from the low one. The constructor
takes the first date of each propagator instead of the key, so here the second one replaces the first.

**F270. `AdapterPropagator` adds its effects again at every event that changes the state.** A satellite gets the effect of a small impulse of 0.1 m/s after 1,000 s
(`SmallManeuverAnalyticalModel`). After 6,000 s it is 1,663.7 m away from the orbit without it, with a semi-major axis that is 175.3 m larger. With an `ImpulseManeuver` of 0 m/s after
3,000 s it is 3,327.6 m, and 350.6 m larger, and the mass falls twice as much. `resetIntermediateState` gives the state with the effects to the
propagator without them, on top of whose motion they are then added.

**F271. After a refused state, propagators report it as their initial state.** `EcksteinHechlerPropagator.resetInitialState` throws for an orbit with a = 40,000 km and an eccentricity of
0.5. After that `getInitialState()` gives this orbit, while `propagateOrbit` goes on with the old one of 7,200 km. `BrouwerLyddanePropagator` does the same for a
hyperbola with a = -10,000 km. If matrices were asked for before, every further propagation ends in the same exception.

**F163. The length of a line of constant azimuth is wrong by up to 0.3 %.** From (10 N, 0 E) to (40 N, 60 E) on the WGS84 ellipsoid
`LoxodromeArc.getDistance()` gives 6811.0 km, while integrating dφ M(φ) / cos(azimuth) gives 6820.9 km, and the point at that distance along
the same arc is 9.9 km from its end. Along a meridian the end is reached to 4 mm. From (0 N, 0 E) to (60 N, 90 E) the miss is 28.9 km.

**F164. The first point of a line of constant azimuth is at another altitude than the others.** For a `Loxodrome` at 1000 m that starts from a point at
0 m, `pointAtDistance(0)` is at 0 m and `pointAtDistance(1)` at 1000 m.

**F165. Velocities in the rotating frame of two bodies do not fit the positions.** A point at rest in the inertial frame of the Earth, as far away as
the Moon, has a velocity in `CR3BPRotatingFrame` that is 0.106 m/s off the one from differences of its positions 20 s apart (999 m/s). For
the Sun and Jupiter it is 0.173 m/s of 10277 m/s. `CR3BPRotatingTransformProvider` takes the rates of the three Cardan angles for the angular velocity.

**F166. The static rotating frame of two bodies is upside down for dates with derivatives.** `CR3BPRotatingTransformProvider.getStaticTransform` for
a `FieldAbsoluteDate` is turned by 180 degrees from the one for the same `AbsoluteDate`, for the Earth and the Moon as for the Sun and Jupiter.
Matrices of a motion in this frame with sunlight are thus corrected at the edges of the shadow with the Sun on the wrong side; the port copies this.

**F167. `LocalMagneticFieldFrame` is not aligned with the magnetic field.** Its x axis should be along the field. At 700 km altitude over (0, 0) it is
89 degrees away from it, over (45 N, 0 E) 135 degrees and over (89 N, 0 E) 178 degrees. The north, east and down parts of the field given by
`GeoMagneticField.calculateField` are used as if they were along x, y and z of the Earth-fixed frame.

**F229. An interpolated frame whose points may span too short a time never ends.** `InterpolatingTransformProvider` with 6 points an hour apart and a `maxSpan` of 4.5 hours
does not return from its first `getTransform`; with 6 hours it does. `GenericTimeStampedCache` makes one point more than it needs at one end, drops points at the other end until
the span fits, and then lacks some there. No argument is refused.

**F230. `LocalMagneticFieldFrame` does not turn if the acceleration of the satellite is known.** On a circular orbit at 700 km altitude `transformFromInertial` gives a rotation rate of 0 for
the state of the orbit, and of 1.06e-3 rad/s for the same state without its acceleration, which is the rate of the orbit. Between rotations 2 s apart it is 3.35e-3 rad/s. The version of
`rotationFromInertial` for differentiated numbers makes a constant of the rotation, and the other rate is that of frames tied to the direction to the center, as in F41.

**F168. The correction of a Lyapunov orbit can fail, and says nothing.** For the orbit of 20000 km around L1 of the Earth and the Moon,
`applyDifferentialCorrection` returns normally, but after one period the motion is 129935 km away from its start.
`CR3BPDifferentialCorrection.computeLyapunov` takes the acceleration along y where the slope of the velocity along x needs the one along x, which
`computeHalo` uses. For 10000 km the velocity along x at the crossing is 2e-7 after seven corrections, and 1e-14 after five with the acceleration along x. After
30 corrections the last orbit is returned whatever is missing, for halo orbits as well.

**F169. Multiple shooting mixes up its unknowns if some are fixed.** For a halo orbit in two arcs, `CR3BPMultipleShooter` reaches a wanted x of the second
patch point to 2e-14. With y of the first patch point fixed as well, 7e-4 are still missing after 20 iterations. A closed orbit is found with y of the first
patch point fixed, but not with y of the last one (13 units missing). `computeAdditionalJacobianMatrix` uses the number of a component as that of its column, although
fixed components have no column. If that number is too large, an `ArrayIndexOutOfBoundsException` is thrown.

**F170. Two bodies of similar mass are refused.** `CR3BPSystem` works for a mass ratio of 0.022 and throws "interval does not bracket a root" for 0.023,
and so for Pluto and Charon (0.1085). It looks for L1 no further than 0.01 from an approximation for small ratios.

**F171. One coefficient of Richardson's series is off by 0.6 %.** Around L1 of the Earth and the Moon `a31` is 0.91620, while the third harmonic of a
small orbit found by integration gives 0.91083. Richardson's paper has 3 c3 (2 a23 - k b21) in it, `RichardsonExpansion` 2 c3 (2 a23 - k b21).

**F172. The first guess for the period of a Lyapunov orbit is too long.** Around L1 of the Earth and the Moon it is 2.839 for 10000 km and 9.001 for 50000 km, while
the corrected orbits have 2.704 and 2.713. `LyapunovOrbit` gives the size along y to `getLyapunovOrbitalPeriod`, which takes it for the size along x.

**F173. The first guess of a Lyapunov orbit never leaves the x axis.** A quarter of a period after the start on an orbit of 1000 km,
`computeLyapunovFirstGuess` gives y = 0 km, integration 1007 km. y and the velocity along x are always 0, so only the start is right.

**F174. A stable manifold may not be one.** `LibrationOrbit.getManifolds` takes the first eigenvector for the unstable and the second for the stable manifold, but
`EigenDecompositionNonSymmetric` does not sort them. For the halo orbit of 30000 km around L2 of the Earth and the Moon the second
eigenvalue is 0.999999 + 0.001368 i; the stable one, 0.0396, is the fourth.

**F175. State transition matrices in the rotating frame of two bodies are wrong.** After one unit of time on a halo orbit the derivative of x by the velocity along
y at the start is 0.83205 from `NumericalPropagator.setupMatricesComputation`, 1.73173 from `STMEquations` and from differences.
`CR3BPForceModel.dependsOnPositionOnly()` returns true, but the acceleration depends on the velocity.

**F232. `MultipleShooter` forgets the mass of the spacecraft.** Two patch points of 500 kg come back from `compute()` with 1000 kg: from the first correction on
the states are made anew without it, so forces that depend on the mass change between iterations.

**F233. `FieldAbsolutePVCoordinates.getPosition(date, frame)` ignores the frame.** For a satellite at 7000 km it gives the coordinates in GCRF when asked for those in ITRF, thousands of km from what
`AbsolutePVCoordinates` gives. It takes the change of frame from its own frame to itself. The shadow of the Earth is therefore in the wrong place in the derivatives of
`SolarRadiationPressure` without an orbit, and those derivatives are not corrected at its edge.

**F234. Derivatives by parameters need an orbit.** With `AbsolutePVCoordinates` and a selected parameter of a force, a propagation after `setupMatricesComputation` ends with "orbit not defined, state
rather contains an absolute position-velocity-acceleration". It works if the state at the start already has additional data with the name of the parameter.

**F235. `MultipleShooter` reads wrong derivatives by the epoch if a parameter is selected.** `EpochDerivativesEquations` puts the columns of the parameters and of the epoch side by side, by rows, but the last six
numbers are taken for the column of the epoch. After a day near the Earth and the Moon these start with -0.1334 m/s without a parameter, and with -3.6e-12 with one.

**F236. Derivatives by the epoch count one kind of force only.** After a day at 150000 km from the Earth, the position changes with the epoch by (-0.133; 0.089; 0.054) m/s because the Moon
moves. `EpochDerivativesEquations` gives that with `ThirdBodyAttractionEpoch`, but zero with `ThirdBodyAttraction`, `SingleBodyAbsoluteAttraction` and all other forces, without a warning.

**F272. A propagation does not end with an `AlignmentDetector` for a body at the origin of the frame.** In a frame around the Moon without a central body, 600 s with a detector for the
Moon itself are still running after 5 s, while one for the Earth finishes. The direction to such a body is a zero vector, so the function is always 0, and `EventState.reinitializeBegin` moves the start by
half the threshold until it is not (as in F77). The same happens with a `NodeDetector` for motion that stays in its plane.

**F273. Empirical accelerations with an attitude of their own have no derivatives without an orbit.** `ParametricAcceleration` with an attitude provider works with `AbsolutePVCoordinates`, but with
`EpochDerivativesEquations` or `setupMatricesComputation` the propagation ends with "orbit not defined, state rather contains an absolute position-velocity-acceleration".
`AbstractParametricAcceleration.getAccelerationDirection` asks whether there is an orbit in its version for numbers, and not in that for fields.

**F237. Elliptical fields of view measure from the wrong end of the ellipse for directions on its major axis.** With half apertures of 0.4 rad along x and 0.2 rad along y the center
is 0.2000 rad from the boundary, but `EllipticalFieldOfView.offsetFromBoundary` gives -0.4000 rad. For 0.2 and 0.4 rad and the direction (0; 0.35; 1) it gives -0.3896 instead of -0.0633 rad; a direction
1e-9 beside it gets the right value, so the offset jumps. `projectToBoundary` takes an end of the x axis for the closest point of the boundary whenever the direction is on the major axis, also if that axis is y or the direction
is close to the center. If both half apertures are equal this holds for every direction: for 0.3 rad and (0; 0.1; 1) the offset is -0.3156 instead of -0.2003 rad.

**F238. Normal gravity of the reference ellipsoid is off by up to 1.1 mm/s².** `ReferenceEllipsoid.getNormalGravity` gives 9.779778 m/s² on the equator of WGS84 and 9.833277 at the poles; the closed formulas
of the ellipsoid (Heiskanen and Moritz) give 9.780325 and 9.832185. The series for both values take the second eccentricity where they need its square. The geoid uses these values, too.

**F239. The complement of a region fails once its boundary was needed.** For two squares on the sphere that overlap, `RegionFactory.getComplement` works, but after a call of `getSize()` it ends in a
`NullPointerException`. The nodes whose cut is not on the boundary then have attributes without a list of splitters. `SphericalPolygonsSet.getEnclosingCap` runs into this itself for such regions if no hemisphere holds them (F228, F256).

**F240. `HarrisPriester` leaves the rotation of the Earth out of the derivative by the date.** For a fixed position in GCRF 400 km above the Earth on 2015-04-10 the density changes by 4.9e-19 kg/m³ per second
according to differences over 20 s, but the version with derivatives gives -1.6e-16. For a position in ITRF both are 1.2e-16. `getDensity(FieldAbsoluteDate, ...)` turns the position into the frame of the Earth with
`date.toAbsoluteDate()`, but the Sun with the date that has derivatives. The other models turn both with the latter.

**F241. The derivative of the density by the date leaves out the activity.** With `DTM2000` and `CssiSpaceWeatherData` the density at the same place and date falls by 9.9e-15 kg/m³ per second (1.6e-14 for a position in ITRF)
because the magnetic index changes within three hours, while the version with derivatives gives -3.6e-18 (4.7e-17). With `JB2008` it rises by 6.2e-17 and the derivative is 2.3e-19. The activity is always asked for a date without derivatives.

**F242. On the axis of the Earth all derivatives of the density are `NaN`** for `DTM2000`, `NRLMSISE00`, `JB2006` and `JB2008`, though the density itself is a number: `OneAxisEllipsoid.transform` takes the square root of
x² + y² = 0, whose derivatives end up in the latitude. `HarrisPriester` and `SimpleExponentialAtmosphere` do not use that.

**F243. A `PolynomialClockModel` without terms works only in part.** Its constructor takes an empty list of terms, and `getOffset` then gives zeros, but `getValidityStart` and `getValidityEnd` throw
`NoSuchElementException`, so that it cannot be part of a sum or difference whose validity is asked for, and `getOffset` of the models from its `toField` and `toGradient` throws "empty polynomials coefficients array".

**F244. `SP3.splice` leaves out only one of the satellites missing from a file.** Joining a file of G01, G02 and G03 with one of G01 only gives a file of G01 and G03, in which G03 has the
accuracy `NaN` and ends with the first file. Only satellites in all files are meant to be kept; the search stops at the first one that is not in a file.

**F245. `SP3.splice` loses points before gaps.** If the last date of a file is the first one of the next, the last point is left out not once but in every stretch without a gap: a satellite with points at
0:00, 0:15, 0:45 and 1:00 loses those of 0:15 and 1:00, and only the second one is in the next file.

**F246. `SP3.splice` can keep a date twice.** Whether the last date of a file is left out depends only on the last satellite of both files: if G02 has no data at the first date of the second file, then G01 has two points at 0:30.
If two dates are in both files, only one of them is left out, and the earlier one is there twice. Nothing reports this.

**F247. `SP3.splice` throws `NullPointerException` if a satellite has no data in one of the files,** though the satellite is in its header, as happens for one that is out of service.

**F248. OEM and AEM in XML from the streaming and ephemeris writers have no `<segment>`.** `StreamingOemWriter`, `EphemerisOemWriter`, `StreamingAemWriter` and `AttitudeWriter` put `<metadata>` and `<data>` directly
into `<body>`, while `OemWriter` and `AemWriter` put them into a `<segment>` for each pair, as the schema of the CCSDS wants it.

**F249. XML by `StreamingOcmWriter` is not well-formed.** It ends with `</data></ocm></segment></body>`, and Orekit cannot read it again. Text and `EphemerisOcmWriter` are not affected.

**F250. `StreamingOcmWriter` writes all dates in UTC, whatever `TIME_SYSTEM` says.** With a metadata template in TAI the message says `TIME_SYSTEM = TAI`, but a state for 00:00:37 TAI is written with
00:00:00, so that it is 37 s off when the message is read again. `StreamingOemWriter` converts the dates.

**F251. `EphemerisOcmWriter` gives states another frame without converting them.** `TRAJ_REF_FRAME` stays that of the template, and the coordinates are those of the ephemeris: with a template in EME2000 and
an ephemeris in ITRF, coordinates in ITRF are labelled EME2000. `EphemerisOemWriter` writes the frame of the ephemeris. The message also loses `OBJECT_NAME`, `TIME_SYSTEM`, `TIME_SPAN` and the
identifiers and dates of the messages before and after, which `OcmMetadata.copy` does not copy; the satellite is then looked up by `INTERNATIONAL_DESIGNATOR`, else by `OBJECT_DESIGNATOR`.

**F252. AEM with angular velocities cannot be written by `StreamingAemWriter` and `AttitudeWriter`.** For the types `QUATERNION/ANGVEL` and `EULER_ANGLE/ANGVEL` they throw an exception about a missing
`ANGVEL_FRAME` although the template has one: `AemMetadata.copy` does not copy it. `AemWriter` writes the same message.

**F253. `StreamingOcmWriter` fails for a `TRAJ_ID` without a number at its end,** such as `orbit`, with `DuplicateFormatFlagsException`, and for a number that does not fit into 32 bits, such as
`20240101001`, with `NumberFormatException`. Both are valid identifiers.

**F254. The footprint of a `PolygonalFieldOfView` that contains the whole Earth does not go around it.** The points on the limb are found with directions in the axes of the satellite that are taken for
directions in those of the Earth. From 30,000 km, the largest gap between the 67 points around the limb is 5.4 degrees if the axes are parallel, but 48.6 degrees for another orientation, and with the center of the
Earth on the y axis of the satellite all points are in two places. `CircularFieldOfView` gives an even line for all of them, with gaps of 1.1 degrees.

**F255. The same footprint is a line without points if the step is larger than the angle that the Earth takes.** With the Earth 0.43 rad wide, a step of 0.4 rad gives one line of 3 points, and 0.5 rad one line
of 0 points, because the angle around the limb is the arc cosine of a number below -1.

**F256. `DoubleDihedraFieldOfView` can throw `NullPointerException` for a half aperture of 90 degrees,** which it accepts otherwise: with 90 degrees around the x axis and 0.1 rad around the y axis, but not with
0.5 rad. The exception comes from Hipparchus, which looks for the smallest cap around the region, as in F239.

**F176. `EllipsoidTessellator` gives other tiles from call to call.** For a zone of three parts close to each other and tiles of 240 km, 200 equal calls in one
program gave two different results, about equally often, whose tiles are up to 120 km from each other. For four parts far from each other the tiles
are the same, but the lists of tiles came in 24 different orders in 100 calls. The tiles found so far are kept in an `IdentityHashMap`, whose order depends on where objects are in memory, and
meshes that overlap are merged in that order.

**F177. The last corner of tiles that overlap is misplaced.** For tiles of 500 km towards north around 60 degrees of latitude with an overlap of 100 km,
three corners are within 2 m of the place that the overlap asks for, the fourth is 2825 m away. `extractTiles` moves the fourth corner along the
directions at the third one, `node2` instead of `node3`.

**F351. Two detectors of the same event may keep a propagation in one place.** If both answer with `RESET_DERIVATIVES`, as every law change of an `AttitudesSwitcher` does, the propagation starts again
after each event, and rounding can let the other one happen again 1e-12 s later, and so on in turns. For an orbit with a semi-major axis of 14,000 km and an eccentricity of 0.1 and two `ApsideDetector`s, 100,000 events
take the propagation 6e-8 s further; each keeps a state in the `KeplerianPropagator`, so it ends when the memory is full. One detector finds 2 events in the whole period. 4 of 36 orbits tried do that. The port copies this.

**F352. `AlongTrackAiming` fails for eccentric orbits.** It looks for the extreme latitudes of three periods with checks a quarter of a period apart, which can miss two that are close to each other. If no complete half of the track is
left, `findHalfTrack` ends in a `NullPointerException`: for an eccentricity of 0.55, a semi-major axis of 20,000 km, an inclination of 60 and an argument of perigee of 160 degrees from 82 of 360 places of the satellite. The port says that
there is no such track.

**F353. There is no ephemeris of a propagation that ends where it starts.** `NumericalPropagator.propagate` then gives the initial state, but `getGeneratedEphemeris()` of a generator taken before
ends in a `NullPointerException`, because it asks for the last step, and no step was made. With an end 1e-9 s later there is an ephemeris. `DSSTPropagator` does the same, while propagators by formula give an ephemeris of one date.
In the port there is no ephemeris (`None`).

**F354. Sunlight on a satellite whose state is not a number ends in a `NullPointerException`.** `Ellipsoid.pointOnLimb` uses the section of a plane that does not exist then. A Kalman filter that loses its
satellite, so that its estimate is not a number, stops with this error if `SolarRadiationPressure` is among the forces; with other forces it goes on, or gives an error of Orekit.

**F355. Over no time, `DSSTPropagator` does not convert the elements.** If the propagation ends at the date of the initial state, it returns that state, also when that holds mean elements and osculating
ones are wanted, or the reverse. For an orbit with a semi-major axis of 7,200 km
and J2 alone, the step from mean to osculating elements is 6,392 m after 1 ms, and nothing after 0 s.

**F358. The ephemeris of a DSST propagation can have wrong short-period terms in its last long step.** Where the last step passes the end by a rounding error, the integrator adds a step that goes back by it. `createSlot` takes the direction
of a step for that of the propagation: for a step backwards at the end of a propagation forwards it calls `addValidBefore`, which puts the terms of this tiny step in the place of those of the step before it (and `addValidAfter` the other way round).
All states that the generated ephemeris gives inside that long step then have the terms of its end. With J2 alone and a last step of -1.1e-13 s, the position in the middle of the step before is 0.35 m from the one that the step handler gave there; without a step back
there is no difference. For a geostationary satellite with the Moon and a last step of 3 days followed by one of -5.8e-11 s, it is 1.1 km; other spans give 0.8 and 1.9 km. How often this happens depends on the propagation: with J2 alone, two of the first 2,569
with random lengths have such a step, and in another test 30 of 1000 had one. While the propagator is on its way, step handlers get the right states. The port gives those at all dates; only the ephemeris of its common interface for all propagators (`src/propagator`) copies Orekit.

**F359. `SHAFormatReader` stops with an `ArrayIndexOutOfBoundsException` for a header with an impossible order.** An order two or more above the degree makes `Flattener` drop more cells than there are, and the first coefficient has the index -1.
Other lines that cannot be read give an `OrekitException` with the line and the name of the file. With degree 3 and order 4, the file is read.

**F356. Over no time, the state transition matrix can be for two kinds of elements at once.** If a `NumericalPropagator` integrates Keplerian elements, starts from a Cartesian orbit and ends at the date of that orbit,
it returns the orbit as it was given, and the matrix of the harvester holds the derivatives of the Cartesian state by the elements instead of those of the elements by the elements. For a = 7,200 km and e = 0.01, its first two diagonal elements, for a by a and e by e,
are both 1.0 after 1 ms, but 0.964 and 3,919,079 after 0 s; from a Keplerian orbit they are 1.0 in both cases. The port gives the identity.

**F357. A GLONASS almanac with an eccentricity close to 1 never gives a propagator.** `GLONASSAnalyticalPropagator.computeSma` repeats its approximation until the semi-major axis changes by at most 1 cm. For an almanac without
corrections and with the perigee at the node, it finds one at an eccentricity of 0.95; at 0.96 it goes back and forth for ever, and `build()` was still running after 3 s. No GLONASS satellite has such an orbit, but nothing refuses
a damaged almanac.

**F178. Tiles near a pole can take forever.** For tiles of 1000 km towards north on a zone of 20 degrees around its center, 45 nodes are enough if the center is at 40 or 60 degrees
of latitude; at 65 and 68 degrees the work was not finished after a million nodes and was stopped. The pole itself is outside these zones, so
`EllipsoidTessellator` does not refuse them.

**F66. A satellite antenna is also given for dates when it was not in use.** `igs20-small.atx` in Orekit's tests has two for C19:
C201, valid from 5 November 2017 to 12 June 2018, and C102, valid from 14 June to 10 November 2018. `AntexLoader` gives C201
for 2016 and C102 for 2030.

**F336. The phase center of a receiver from an ANTEX file is turned by a quarter turn and mirrored at a station.** `AntexLoader` keeps north, east and up of the file as x, y and z of the eccentricities, but the modifiers for phase centers
use them in the axes of the station, where x is east and y north. With an antenna whose center is 1 m to the north, `PhaseCentersRangeModifier` changes the range to a satellite low in the east by -1.000 m, and that to one in the north by 0.000 m.
The variations of the same pattern are changed to azimuths counted from the east when the file is read. The port gives the center as in the file, north first, and says so; whoever makes a correction of it has to swap the first two numbers.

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
`ParameterDriversList`, which gives those of the same name the same value, that of the last one. Two forces of the same kind are
joined too: if sunlight acts on a body with a reflection coefficient of 1.9 and on a sail with 1.1, both get 1.1. With areas of 10
and 100 m2 the position after a day is then 8.6 m from that without matrices, though no parameter is selected. The port does not copy
this: each force keeps its own values, and the comparisons leave out forces whose parameters have the same name and different values.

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

**F337. Gravity file readers skip coefficients that cannot exist, without a message.** If a line gives C31 as C13, `GRGSFormatReader`,
`SHMFormatReader` and `ICGEMFormatReader` ignore it, because `Flattener.withinRange` is also false for an order above the degree. The last two
ignore negative degrees and orders as well. C31 is then 0 if missing coefficients are allowed; otherwise the error is that C31 is missing, and
says nothing of the line. `EGMFormatReader` ends in an `OutOfMemoryError` for such a line (with 2 GB): it doubles the size of its tables until the coefficient fits,
which it never does (also in F389).

**F338. A coefficient of an ICGEM 2.0 gravity file is 0 at dates for which only other coefficients have values.** With C20 given from 2000 to 2005 and
C30 from 2000 to 2010, C20 is -4.8e-4 in 2004 and 0 in 2006, without a message. If no coefficient has a value, the same request ends in an exception (F10).

**F339. Whether an ICGEM 2.0 gravity file can be read depends on the order of its lines.** With C20 given from 2000 to 2005 and from 2010 to 2015, and
C30 from 2000 to 2015, the file is read if the line of C30 comes first. If it comes last, `loadData` ends in a `NullPointerException` without the line or
the file: `ICGEMFormatReader.getActive` takes the span from 2005 to 2010, which has no data yet, as it is, and only makes data for the spans that it splits. This
happens whenever the dates of a line include all of a gap between those of the lines before.

**F11. Monthly space weather predictions are held constant instead of interpolated.**
`CssiSpaceWeatherData` interpolates after the "last daily predicted date", since only monthly values exist there. The
loader sets that date at the line `BEGIN MONTHLY_FIT`, which in `SpaceWeather-All-v1.2.txt` comes after the monthly
predictions, so it is 2096-10-01, the last date of the file, and not 2027-01-15, the last daily value. The 81-day F10.7
therefore stays at 70.1 through June 2030 and jumps to 69.5 on July 1. Only dates in the long-term predictions are
affected. F385 is about files without that line.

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
1.327e-3 rad/s. QSW is right. Rotations are not affected, velocities in the local frame are. F230 has another frame with this rate.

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

**F207. Ionospheric delays have no derivatives for a satellite exactly at the zenith.** `EstimatedIonosphericModel.pathDelay` with `Gradient` gives a delay of 1.624 m there, but NaN for all derivatives, also for the one
with respect to the content of the layer, which is 0.162 m per TECU for a satellite 1000 m beside. The elevation comes from `FieldVector3D.getDelta`, whose arc sine has no derivative at 1. The other models take it from there too.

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

**F126. Attitudes between the lines of an ACM are NaN, or jump.** The provider of an `AttitudeStateHistory` uses one line for the
interpolation (`getInterpolationSamples` is 1). Without rates in the lines, every attitude is NaN, also at the dates of the lines. With
rates, the attitude of the line before is turned on at its rate: lines with 0 and 20 degrees, 10 s apart, both with 1 degree/s, give 9.999
degrees at 9.999 s and 20 degrees at 10 s.

**F127. Values that are missing in an ACM are read as 0.** A manoeuvre without `MAN_BEGIN_TIME`, which is mandatory, begins at 0 s and no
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

**F128. An ACM is read with parts missing.** Of two blocks of physical properties (also of attitude determination or user-defined
parameters) only the last one is kept. Attitudes without `ATT_STOP` are dropped, like covariances and manoeuvres without their ends.
Columns beyond those of `ATT_TYPE` and `RATE_TYPE` are ignored; a line with too few ends in an `ArrayIndexOutOfBoundsException`.

**F84. The `GM` of an OCM is not used to convert its orbital elements.** With Keplerian elements and `GM = 300000` km³/s² in the
perturbations block, `TrajectoryStateHistory.getCoordinates()` uses the value given to the parser, 398600.4, and the velocity is 7546.8 m/s either way.

**F85. Messages are changed or refused when they are written again.** An OMM with `TRUE_ANOMALY` is written with the same number as
`MEAN_ANOMALY`. An OMM with `BTERM` and `AGOM` instead of `BSTAR`, as for SGP4-XP, cannot be written: the writer asks for `BSTAR` and
has no lines for the other two. An OPM with a manoeuvre without `MAN_DURATION`, which the parser accepts, cannot be written, and accelerations of an OPM are left
out. From a CDM of version 2, among others `CLASSIFICATION`, `CONJUNCTION_ID` and the alternate covariance are left out, and so are user-defined parameters.

**F130. An AEM of version 1 written as XML can have another attitude.** With `ATTITUDE_TYPE = QUATERNION/ANGVEL` and `QUATERNION_TYPE = FIRST`,
the four numbers are written with the names Q1, Q2, Q3 and QC, in this order, although the first one is the scalar component. The quaternion
(0.8, 0.6, 0, 0) is read again from the file as (0, 0.8, 0.6, 0).

**F132. The second conjunction data message from one `CdmWriter` lacks the relative metadata.** They are written only the first time.
Without them, among others the time of closest approach and the miss distance are gone, and `CdmParser` refuses the message.

**F139. Earth orientation from XML and CSV files can be wrong by a factor of 1000.** `EopXmlLoader` and `EopCsvFilesLoader` take
the same units for all files, although each file names its own. From `bulletinb-421.xml` and `bulletinb-423.csv` in Orekit's tests, which have
milliseconds and thousandths of an arcsecond, UT1-UTC on the first day is -19.9 s and -15.1 s, and the pole is up to 319 arcseconds, 10 km, off the axis.
The length of day and the offsets of the celestial pole in `eopc04_20.2022-now.xml` are in seconds and arcseconds, and become 1000 times too small.

**F135. An IIRV can have a state a day too early.** The format has thousandths of seconds. A state at 2024-03-01T23:59:59.9996 is written with
the time 00:00:00.000 and the day of 1 March, not of 2 March.

**F137. Lines of an IIRV that `IIRVParser` cannot read are skipped, and their state is lost.** `Test-IIRV-Metadata-All-Vectors.iirv` has two states;
without its last line it is read without a message, with one state. The same happens to a line with a wrong checksum.

**F138. Records of an ORBEX file can be lost.** `OrbexParser` skips records in `EPHEMERIS/DATA` that it does not recognize. These are all with an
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
The port copies this.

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

**F101. An ambiguity halfway between two integers can be fixed.** `AbstractLambdaMethod` keeps its candidates in a `TreeSet` ordered by distance alone, so of several candidates at the same distance only one stays.
For an estimate of 0.5 it gives 0 and 2 but not 1, and `AmbiguitySolver` with a `SimpleRatioAmbiguityAcceptance` of 0.2 fixes the ambiguity at 0.

**F102. `LambdaMethod` misses the second best candidate in some cases.** When a new candidate is the best so far, the search goes on only within the distance of that one, though the second best may lie farther out.
In 401 of 10,000 random problems with six ambiguities its second candidate is farther away than that of `ModifiedLambdaMethod`; the best one is always the same. The ratio test then looks better than it is: in one problem the
squared distances are 6.25 and 12.52 by `LambdaMethod` and 6.25 and 8.62 by `ModifiedLambdaMethod`, so that a ratio of 0.5 accepts the first only.

**F103. `IntegerBootstrapping` trusts bad estimates and refuses good ones.** It computes the probability of success from the inverse of the covariance. Estimates of 3.001, -1.999 and 7.0005 with standard deviations of 0.01 cycles
give no candidate, while the same ones with standard deviations of 10 cycles are accepted, with a "probability" of 2.

**F104. The search for ambiguities may never end.** `LambdaMethod` and `ModifiedLambdaMethod` are still running after 3 s for two ambiguities if the covariance is not a number, and the latter also if it is
not positive definite, such as ((1, 2), (2, 1)).

**F105. `AmbiguitySolver` only works if all parameters are ambiguities that are to be fixed.** With a clock offset as a further parameter in the covariance, or with an ambiguity that is not selected,
`fixIntegerAmbiguities` ends in an `ArrayIndexOutOfBoundsException`.

**F106. Phase and range on one signal are combined in different units.** `PhaseMinusCodeCombination` and `GRAPHICCombination` take the phase of an `ObservationDataSet` in cycles, as it is in RINEX files, and the range in metres.
For a range of 22,000 km and the phase of that length, phase minus code is 93,610,780 instead of 0. Combinations of two frequencies convert phases to metres, and so does `PhaseMinusCodeCycleSlipDetector`.

**F107. `GeometryFreeCycleSlipDetector` finds slips that are not there with three signals.** It puts the combinations of L1 with L2 and of L1 with L5 into the same series, which jumps between their two levels.
Perfect phases at 40 epochs give 15 slips on L1 with three signals, and none with two.

**F108. After one missing phase, ranges are not smoothed any more.** `HatchFilter.resetFilterNext` sets a flag that nothing sets back, so the filter returns the measured ranges from then on.
With errors of 1 m, smoothed ranges are within 9 mm after 250 s, but wrong by 1 m if the phase was missing once at 100 s. This holds for `SingleFrequencySmoother` and `DualFrequencySmoother`.

**F109. Smoothing with Doppler shifts uses the wrong sign for RINEX files.** `SingleFrequencyHatchFilter` adds the wavelength times the Doppler shift to the range, but in RINEX files the shift is positive when the range shrinks.
In a file of Orekit's own tests, C1C of G01 changes from second to second by minus the wavelength times D1C within 6 cm, and by plus that within 529 m. If the threshold allows it, smoothed ranges are up to 61 km off.

**F110. The attitude of a navigation satellite in a turn depends on the dates asked for before.** The providers of `gnss.attitude` keep the turns they have met in a set and improve their
start and end from each date asked for; the yaw at the start of the turn comes from its duration, so it changes with them. With the Sun 0.02 degrees above the plane of the orbit, a `GPSBlockIIR` asked for every second
gives attitudes 111.7 degrees apart 287 s after noon, depending on whether it was asked in forward or in backward order; a `GPSBlockIIF` 114.7 degrees at 521 s. A provider asked for that date only gives about the
backward one. `GPSBlockIIA` and, by up to 4 degrees, `Glonass` have the same problem.

**F111. A satellite can jump at the end of a turn.** With the Sun 0.5 degrees above the plane of the orbit, a `GPSBlockIIR` asked for every second in forward order turns by 17.7 degrees between
620 s and 621 s after noon, although its yaw rate is limited to 0.2 degrees per second and it is asked for no date twice. The angular velocity it gives does not contain that jump.

**F112. Turns that are known are not found again.** `AbstractGNSSAttitudeProvider` keeps them in a `TreeSet` sorted by their last dates, but `TurnSpan.updateEnd` changes these dates while the turns are in the set,
so its order is lost. After a `GPSBlockIIF` was asked for 121 dates around one noon in random order, the set has 7 turns for this single one, and `contains` does not find 5 of the 7. The result of `getTurnSpan` then
depends on how the tree was balanced.

**F113. One field without data loses a whole RTCM or IGS SSR message.** `DataType.INT_14` and the others for signed numbers return null for the lowest number, which means "no data", and
`DataField.doubleValue` and `intValue` use it without a check. An RTCM message 1077 with two satellites, in which the fine rate of one signal is missing (DF404 = 100000000000000), as for a receiver that measures no
Doppler shift, ends in a `NullPointerException`, also for the other satellite. The same happens to ephemerides and corrections.

**F114. Satellites with reserved numbers get the data of each other.** `Rtcm1077` and the like look up satellites by their numbers, and those from reserved bits of the mask all have the number -1.
For bits 53 and 54 of an RTCM message 1097 with rough ranges of 0.07 s and 0.08 s, both have 0.08 s.

**F304. One frame can end the reading of a stream.** `StreamMonitor` gives the messages of three RTCM frames in a row. If the second one has the length zero and a right checksum (D3 00 00 47 EA 4B), it stops there: one message,
and `getException` says that the end of the encoded message was reached, also if unknown types are ignored. If the second one is an RTCM message 1077 without a fine rate (F113), `run` ends in a `NullPointerException`: one message again, but
`getException`, and so `NtripClient.checkException`, gives nothing.

**F305. NavIC legacy messages in RINEX files have the issue of data 0 for the clock.** `NavICLnavParser.parseLine01` sets it to that of the ephemeris, since NavIC has one for both, but `parseLine06` replaces it by the last field of the seventh line, which is a spare one there.
A message with issue 17 in `Example_NavIC_Rinex304.n` gives 17 for `getIODE` and 0 for `getIODC`; the same file cut after the second line of the message gives 17 for both.

**F115. Numbers in GPS subframes have the wrong sign.** `SubFrame.getField` returns the bits of a field as an `int`: fields of less than 32 bits are never negative, though IS-GPS-200 has many of them in two's
complement, and those of 32 bits always are signed, also the square root of the semi-major axis and the eccentricity. `SubFrame2.getSqrtA` is -3038.4 for a satellite with 5153.6, and `getCrs` is 2028 m
for -20 m; `SubFrame3.getOmegaDot` is 5.98e-6 rad/s for -8e-9 rad/s. The same holds for the clock in `SubFrame1`, the harmonic terms, the almanac, and the ionosphere and UTC in `SubFrame4D`.
A test in `SubFramesTest` expects -3038.34787940979 for the square root.

**F116. `SubFrame2.getCuc` and `getCus` are too large by a factor of pi.** They are converted from semicircles, but IS-GPS-200 has them in radians, as `Rtcm1019` reads them. For 1e-6 rad, `getCuc` is 3.14e-6.

**F117. Range corrections from the fourth on are read from the wrong bits.** `SubFrame4C` goes 6 bits too far back after each field that is split between two words, so it reads some fields twice and never reaches
the last ones. For corrections of 1 to 30, `getERD` gives 1 2 3 3 4 5 6 7 7 8 9 10 11 11 12 13 14 15 15 16 17 18 19 3 20 21 22 23 7 24.

**F118. Health of satellites 25 to 32 is shifted by one.** `SubFrame4E` stores the first health in the place of its reserved field. `getSvHealth(1)` is that of satellite 26, `getSvHealth(8)` is always 0, and
`getReserved8` is the health of satellite 25.

**F119. De Sitter's acceleration mixes two sets of axes.** `DeSitterRelativity` takes the motion of the Earth in `sun.getInertiallyOrientedFrame()`, whose
axes follow the Sun's equator, but the velocity of the satellite in the frame of the propagation, and multiplies the two. For a satellite in low orbit on
2024-03-01 it gives 2.8e-11 m/s2; with the motion of the Earth along the axes of GCRF, like the velocity, the same formula gives 4.1e-11 m/s2 in a direction
10 degrees away. The port copies this.

**F121. JB2008 gets wrong solar indices when threads share their table.** `JB2008SpaceEnvironmentData` keeps the entries around the latest date in fields
without protection, so that one thread interpolates between the entries of another. No error is raised. Of 200,000 values of F10 for hourly dates in 2024, read by
several threads from one table, about a quarter differ from those read by one thread (52,296 in one run; it varies), the worst by 32,000 solar flux units.

**F180. `LinearKeplerianCovarianceHandler` gives a wrong covariance if the next orbit has another type.** The mapper moves the covariance
in the variables of the first orbit, but labels it with the type of the second one. With a diagonal covariance of 100 m and 0.1 m/s at a Keplerian
orbit and the next orbit 60 s later, the sigma of x is 100.05 m if that orbit is Keplerian, 282 m if it is Cartesian and 14 281 m if it is equinoctial,
though all three are the same orbit.

**F181. Smooth steps from order 3 on do not go from 0 to 1.** `SmoothStepFactory.getGeneralOrder` of Hipparchus computes binomial coefficients with integer
divisions that round. At 1 the steps of orders 1 and 2 give 1, those of orders 3, 4 and 5 give -23, 42 and -12, and at 0.5 they give -0.56, -0.09 and -1.9
instead of 0.5. `StateCovarianceBlender` with such a step throws where the weight is outside of 0 to 1, and is wrong elsewhere.
**F223. An interval that is moved is missed by `ParameterDrivenDateIntervalDetector`.** The time between two checks is chosen from the distance to the dates given to the constructor, not to those of the drivers.
For an interval from 600 to 700 s, whose middle is then moved by 1000 s, a Keplerian propagation over 5000 s meets neither the start nor the stop. Without the move both events are found. Manoeuvres whose dates are estimated use this detector.

**F224. The duration of a `ParameterDrivenDateIntervalDetector` can end up wrong.** If the start is moved behind the stop, the driver of the duration stays at its lower limit of 0, and later changes are added to that.
For an interval of 10 s whose start is set to 20 s and back to 0 s, the start and stop are the first ones again, but the driver says 20 s.

**F225. `EpochDerivativesEquations.setInitialJacobians` puts the derivatives for parameters in the wrong places.** The equations have one column more than there are parameters, for the date, but the values are stored as if they had not.
With one parameter and starting values from 1 to 6, the derivatives of the position after 1 s are 1.00, 3.00 and 5.00 instead of 5.00, 7.00 and 9.00, those of the velocity are about 0 instead of 4 to 6, and those for the date
get 2, 4 and 6 instead of 0. Starting values of 0, as `setInitialJacobians(state)` gives, are not affected.

**F226. Selecting one more parameter of a drag force changes all derivatives.** `AbstractDragForceModel.isGradientStateDerivative` tells by the number of derivatives, 6 to 8, whether the state is among the variables. With 6 columns for the state
and three parameters of one force there are 9, with the mass as in orbit determination two parameters are enough. The derivatives of the density then come from differentiated numbers instead of finite differences, without a message.
On a low orbit with `HarrisPriester`, the derivative of x after 6000 s by the first x is 14.14321999 with one or two drag coefficients of a `TimeSpanDragForce` selected and 14.14322668 with three; in a 7x7 matrix it changes from one to two.
The port copies this.

**F228. `GeographicZoneDetector` cannot be made for some regions that reach over more than half of the Earth.** Its constructor asks Hipparchus for the smallest cap around the region
(`SphericalPolygonsSet.getEnclosingCap`), which ends in a `NullPointerException` in `RegionFactory.recurseComplement` (as in F239 and F256). The union of a pentagon of 40° around 10° N 0° E with one of 30° around 30° S
works if the second is at 60°, 90° or 150° E, and fails at 120° and 180° E. Of 477 such pairs of regular polygons that reach over more than 180°, 146 fail; of 1,323 others none.

**F196. `Unit.parse` misreads numbers without a message.** A point is a multiplication sign, so `2.5m` is 10 m, and `10.5 km` is 50 km. Whole numbers of more than 31 bits
overflow: `4294967297 m` is 1 m.

**F205. Earth orientation from a SINEX file of several days is wrong on the last day.** `Sinex.getEopLoader` puts copies of the last estimate in the five seconds before the end of the file,
but they are copies of the first one, as the list has grown by then. For `cod20842-small.snx`, with estimates at 0 h on four days, x of the pole is 97.432 and 95.804 mas
on the last two, and 101.379 mas in the seconds before the end, the value of the first. 12 h before the end it is 99.406 mas.

**F220. Joined clock files can lack data.** `RinexClock.splice` keeps only one of two files that start at the same date, such as those of two analysis centres or of stations and satellites: they are in a `TreeSet`
sorted by that date. `part-1.clk` without its last 30 lines, joined with the whole file, gives the former, without a message. Of files that overlap, all lines are kept
but one per clock, neither sorted nor without repeated dates: two parts of `part-1.clk` with 7 lines each for the station CHPI, joined, have 13 of them at 11 dates, and its clock model ends in an exception
("duplicated abscissa") next to those that come twice.

**F221. XML files with rapid data and predictions are not found.** The default names in `FramesFactory`, `^(:finals2000A|eopc04_\\d\\d_IAU2000)\\..*\\.xml$` and the one for 1980, begin with `(:` instead of `(?:`,
so they fit `:finals2000A.daily.xml` but not `finals2000A.daily.xml`. A folder with that file and leap seconds only gives a history without any days, and no error.

**F222. Damaged files with Earth orientation are skipped without a message** if there is another format. `LazyLoadedEop.getEOPHistory` keeps an error only as long as there are no data. With EOP C04 files of 2003 to 2005 and a
Bulletin B of 2006 that is cut off, the history ends with 2005. The files of the same folder that would have been read after the damaged one are left out too. The whole bulletin is left out in the same way if one line of `itrf-versions.conf` cannot be read: then only EOP C04 files with columns are used.

**F198. Calendar segmented time codes are read as binary numbers.** CCSDS 301.0-B-4 has two decimal digits in each byte. The code `20 24 12 31 23 59 58` (hexadecimal) for
2024-12-31T23:59:58 is refused for its month, 18, and `07 E8 0C 1F 17 3B 3A` is read as that date.

**F200. Some files made by `compress` cannot be read.** `UnixCompressFilter` ends in "file is corrupted" for files made with at most 12 or 14 bits (`compress -b 12`) once their
table has been cleared, and for all files made without block mode (`compress -C`). `gzip -dc` reads them. It skips a wrong number of bytes when the table is cleared at
codes of 10 to 15 bits, and without block mode it takes the first new code for 257, not 256. The default, 16 bits in block mode, is read correctly.

**F201. The stream of `UnixCompressFilter` can seem to end too early.** `read()` without arguments gives bytes from 128 as negative numbers: 233 is -23, and 255 is
-1, which means the end of the stream. Who takes any negative number for the end already stops at the first of these bytes. `java.util.zip` reads that way, so `GzipFilter` fails for a `.gz.Z` file with an `IOException`, "returned value out of range -1..255".
Reading strictly, the port reads such files correctly; reading like Orekit, it fails too.

**F202. Leap seconds can be lost.** `UTCTAIHistoryFilesLoader` skips lines that it does not recognize. With `37 s` instead of `37s` in the last line of
`UTC-TAI.history`, TAI-UTC in 2024 is 36 s, without a message. `AGILeapSecondFilesLoader` does the same. Both also read some damaged lines:
the last day in a line of `UTC-TAI.history` may be missing or be several numbers, and `20.0 46137.1` in `LeapSecond.dat` is taken for three numbers.

**F294. `FieldAbsoluteDate.toFUD1Field` and `toFUD2Field` lose the derivatives of the date by parameters.** For a date that comes later by a parameter, the derivative of `durationFrom` by this parameter is 1. After either method
it is 0, and only the derivative by the time that the method adds is left: `shiftedBy` takes `getAddendum()` of the shift, which for a `FieldUnivariateDerivative1` or `2` sets the first part, where the derivatives by parameters are, to zero.
Attitudes towards the ground, local orbital frames, transforms with rates and detectors of extrema call these methods. `CartesianAdjointJ2Term` shifts a date by a constant `FieldGradient`, which loses the derivatives of the date in the same way. The port copies this.

**F308. NeQuick gives wrong contents for satellites almost right above the receiver.** If the line of sight passes the centre of the Earth at less than 1 m, but by more than 1e-10 of the distance of the receiver (0.6 mm), `Ray` takes the
direction of the point closest to the centre, which is about a quarter turn away, and `Segment` then has all points along the ray at the latitude and longitude of that point. A satellite 0.01 arc seconds (5e-8 rad) north of the zenith, at an
altitude of 20000 km, has 73.7 TECU with `NeQuickItu` instead of 10.7, and 48.1 with `NeQuickGalileo` instead of 9.6. `FieldSegment` has another limit, 1 mm, so the same content with derivatives is right. The port copies both.

**F309. NeQuick takes the ionosphere above the equator for a satellite straight above a receiver exactly at a pole.** `Ray` and `FieldRay` then use the zenith angle, 0, as the latitude of the point closest to the centre of the Earth, and `Segment` has all
points of the ray there. At latitude 90 degrees, `NeQuickItu` gives 44.6 TECU and `NeQuickGalileo` 18.5; at 89.9999999 degrees these are 8.6 and 6.6 (at the south pole 44.6 and 18.5 instead of 12.7 and 5.0). The port copies this.

**F360. `FieldTransform.interpolate` loses the derivatives of the dates of its samples.** For a frame that moves at 10 m/s, sampled at dates whose derivative by a parameter is 1, the derivative of the interpolated translation by this parameter is 0;
`TimeStampedFieldPVCoordinatesHermiteInterpolator` gives -10 m for the same samples. The method passes on `getDate()`, the date without derivatives, instead of `getFieldDate()`. The samples of `InterpolatingTransformProvider` have dates without
derivatives, so Orekit's own frames are not affected. The port copies this.

**F362. `FieldBracketingNthOrderBrentSolver` of Hipparchus stops too early for a relative accuracy.** For the root of atan(x - 2) between 0.001 and 1e6 and a relative accuracy of 1e-6 it gives 1.98799; `BracketingNthOrderBrentSolver` gives 1.99999999.
The sizes of the two ends, `absXA` and `absXB`, are computed before the loop and never again, so the accuracy is relative to the first interval and not to the present one. The port copies this. The Lagrange points of `L1TransformProvider` and
`L2TransformProvider` are looked for with 1e-14 in an interval of their own size, where it changes nothing that matters.

**F363. `L2Frame` fails at dates with derivatives if the second body is heavy.** For Jupiter and Saturn, whose mass is 0.30 of Jupiter's, the transform at a plain date puts the point 9.785e11 m from Jupiter; at a `FieldAbsoluteDate` it ends in an exception, "interval
does not bracket a root". `L2TransformProvider` widens the interval of its search by a growth of 1 for plain numbers and of 0 for those with derivatives, so that all steps are the first one, a hundredth of the distance of the bodies. For lighter bodies, as the Moon or
the planets of the Sun, the first step is enough and both agree. `L1TransformProvider` has 1 in both. The port copies this and has no result there.

**F379. A SINEX file with biases can change how the next ones are read.** `SinexBiasParser` keeps its state from one file to the next. If a file ends within a block, the block of that name in the files after it is ignored: after `code.bia` cut off within its
biases, the biases of a second file are missing without a message. The time system stays too: a file without `TIME_SYSTEM` is read in UTC if it is alone, but in the time system of the file before if there is one, here 18 s earlier. `SinexParser` has the same with its blocks.

**F381. A negative number of types of observations in a RINEX clock file loses all types.** With `G   -4` instead of `G    4`, `RinexClockParser` gives a header without types and no message.

**F383. An IONEX file without the end of its header is read with the header of the file before.** `GlobalIonosphereMapModel` reads several files with one loader, which takes over the header only at `END OF HEADER`. Without that line in the second of two files,
the radius of the Earth and the height of the ionosphere are those of the first: 2.62 m instead of 2.37 m at 30° above the horizon.

**F384. A word in a magnetic model takes the value of the number before it.** `GeoMagneticModelParser` does not look whether `StreamTokenizer` found a number. With a word instead of h21, that coefficient is the same as g21, and the field to the east -6095 nT instead of 1034 nT.
A file that ends within a model is never finished: it was still being read after 5 s.

**F388. Clock offsets are lost in Hatanaka files of version 1 after an event record.** `HatanakaCompressFilter` fills the line of an epoch up to the column of the clock offset, but counts from the start of the event record before it. The offset then comes too early in the line, and
`RinexObservationParser` gives 0 for it. The file need not be damaged.

**F394. After a new state, a propagator reports the old additional data as its initial ones.** Data that no provider computes are copied from the initial state when a propagation starts (`AbstractPropagator.initializeAdditionalData`), and
`getInitialState` writes that copy over what the state has. After a propagation from a state with n = 1 and `resetInitialState` with n = 2, `getInitialState()` gives n = 1 until the next propagation, which has n = 2. The port copies this.

**F445. `LinearKeplerianCovarianceHandler` gives a wrong covariance if the next orbit is in another frame.** The mapper moves the covariance in the frame of the first orbit, but labels it with that of the second one, without a change of its axes; F180 is the same
for the types of orbits. With deviations of 100, 1 and 1 m along the axes of GCRF, and the next orbit 1 ms later in a frame turned by 90 degrees around z, the result is 100, 1 and 1 m along the axes of the turned frame, where the first two should have changed
places. The port copies this.

**F446. `JacobianPropagatorConverter` takes states before the date of the builder from the first step.** Its `ValuesHandler` and `JacobianHandler` go through the states in the order of the list while the propagation runs once, forward or backward to
10 s after the date of the last state in the list. Every state whose date is not after the end of the step counts as reached, and the interpolator gives it, however far before the step it lies. In a propagation backward this is so for all states from the first step on.
What is not reached by the end keeps the value 0 without a message. With a numerical propagation and eleven exact states of a Keplerian orbit, 300 s apart, from a first guess 137 m away, the fit gives the orbit to 0.4 mm if the states start at the date of the builder.
If they start 300 s or 3000 s before it, or go backward from 300 s before it, or if the latest is the first in the list, the result is still 137 m away, with an RMS between 3e6 and 2e21, and `convert` returns it as a solution.
`FiniteDifferencePropagatorConverter` finds the orbit in all these cases, to 3 mm or better.

**F447. `convert` with a time span and a number of points mostly uses one point less, and never the end.** `AbstractPropagatorConverter.createSample` divides the span by the number of points minus one, but stops before the end. Of 1000 s with 5 points
it uses four, the last after 750 s; with 2 points only the initial state is left. Whether the last one is there depends on rounding: with 100 points there are 100, the last 2.5e-12 s before the end. With 0 points the step is negative and the loop
does not end: it still asked for states after 1000 of them.

**F448. `BatchLSEstimator` leaves out impulses between the date of the builder and the first measurement.** `AbstractBatchLSModel` propagates from one second before the first measurement to one second after the last. `AbstractIntegratedPropagator.propagate(tStart, tEnd)`
goes from the initial state to that date without the detectors of the caller, and the impulses given to `addImpulseManeuver` of a `NumericalPropagatorBuilder` are among them; burns are not. With an impulse of 10 m/s 600 s after the date of the builder and 20 exact positions
from 300 s on, the fit gives the orbit to 4 mm. With positions from 900 s or from 6000 s on it is 6.1 km from the orbit at the start, with an RMS of 0.7 mm and without a message: it is the orbit that would have come there without the impulse. The same happens if the first measurement
is before the date of the builder and an impulse between them. `KalmanEstimator` goes through the impulse in all these cases. The port copies this.

## Small or internal

**F449. A `DSSTPropagatorBuilder` keeps all propagators that it has built.** `DSSTPropagator.addForceModel` adds an observer to the driver of a `DSSTNewtonianAttraction` that refers to the propagator, and nothing takes it away. The builder gives the same
attraction to all its propagators, so none can be collected as long as the builder is there, and with osculating elements each has its short-period terms for all steps. With sunlight and 10 days per propagation, 200 propagators take 30 MB more than one, 0.15 MB for each.
Fits with `FiniteDifferencePropagatorConverter`, all common forces and a gravity field of degree 4 filled 1.5 GB, four of them at a time. `NumericalPropagator.addForceModel` has the same observer, but its propagators are small. No result changes.

**F361. The sign of a zero decides about local orbital frames for `Binary64`.** `LOF.transformFromInertial` takes an acceleration of zero for unknown, but one of (-0.0, 0, 0) for known, because `Binary64.equals` compares bits: the axes of a satellite whose radial
velocity is 500 m/s then have a rotation acceleration of -1.5e-7 rad/s² instead of 0. For a satellite that stays at (-0.0, 0, 7000 km), `ENU` and `NED` have axes (`rotationFromInertial`), but `transformFromInertial` ends in an exception, "cannot normalize a zero
norm vector": at (0, 0, 7000 km) both work. `PVCoordinates` and `Gradient` do not see the sign. The port copies this, with no result in place of the exception.

**F306. NeQuick has no derivatives for satellites right above the receiver.** The content is right, but its derivatives with respect to the place of the satellite are all NaN, with `NeQuickItu` and `NeQuickGalileo`: `FieldRay` takes the square root of
zero. An orbit determination with such a ranging measurement and an ionospheric correction gets NaN. The port copies this.

**F307. `FieldRay` fails where `Ray` does not.** `Ray` has a case of its own for a satellite that is itself the point of the ray closest to the centre of the Earth, `FieldRay` has not. Of 500 such satellites, `NeQuickItu.stec` gives a content for 465, and for
none of them with derivatives: they all end in an `ArrayIndexOutOfBoundsException`. The port gives NaN there.

**F120. ECOM2 looks for the shadow of the Earth but does not use it.** Its two eclipse detectors restart the integration at the edges of the shadow, while the acceleration
is the same inside and outside: 1.00e-7 m/s2 in the middle of the shadow with D0 = -1e-7 m/s2. The port copies this.

**F231. `GenericTimeStampedCache` drops the slot that was made first, not the one unused for longest.** With two slots, asked for days 1, 2, 1, 1 and 3, it drops day 1 and computes it again
when it is asked for next. `lastAccess` is set when a slot is made and never again. The port copies this for interpolated frames.

**F122. `PolynomialAccelerationModel` gives its polynomial one second late.** The loop over the parameters adds `amplitude * dt + parameters[i]` to the amplitude instead of
replacing it, which is the same as a time that is 1 s longer. With the parameters 0, 0 and 1e-12 it gives 1.000e-12 m/s2 at the reference date and 1.210e-10 after 10 s, where
1e-12 t^2 is 0 and 1.000e-10. A constant is not affected. The version for differentiated numbers does the same. The port copies this.

**F123. The integration does not restart where one empirical acceleration follows another.** `TimeSpanParametricAcceleration` has no event detector for the dates of its changes, where
`TimeSpanDragForce` has one, so that a step can lie across the jump. The port copies this.

**F124. `TorqueFree` gives a wrong rotation acceleration around the first two axes.** For moments of inertia of 1, 2 and 3 and a rate of (0.1, 0.2, 0.4) rad/s, `getRotationAcceleration()` is
(0.04, -0.08, -0.00667) rad/s2, but the rates that it gives itself change by (-0.08, 0.04, -0.00667) rad/s2, as Euler's equations say: the first two have the terms of the other axis. Rotation and rate are not affected.
The port copies this.

**F125. `TorqueFree` fails for many bodies that turn exactly around the axis of their smallest or largest moment.** With random moments between 1 and 3 and random rates around the first axis, the constructor throws
"NaN appears during integration near time NaN" for 370 of 2000 bodies, and 333 more have an attitude that is not a number after 10 s. Around the axis of the largest moment these are 371 and 270. The port gives not a number too.

**F142. Scale factors are lost or applied twice when observation files of version 2 are written.** `RinexObservationWriter` multiplies the observations by the factors but writes `OBS SCALE FACTOR` only for version 2.20,
and for mixed files it writes that line without multiplying. A range of 20,000 km with a factor of 10 is 200,000 km after writing and reading a file of version 2.11 for GPS, and 2,000 km for a mixed file of version 2.20.

**F143. Dates of observations move by the offset of the receiver clock each time a file is written and read.** `RinexObservationParser` subtracts the offset from the dates if the file has not applied it, but without a clock model
`RinexObservationWriter` writes the corrected date next to the same offset. With an offset of 1 ms, an observation at 0h is read as 23:59:59.999, after writing and reading as .998, then .997.

**F144. Galileo and BeiDou messages from files before version 4 cannot be read again after writing them as version 4.** They have no type, so the line before them is `> EPH E08` without `INAV`, `FNAV`, `D1` or `D2`, and the parser refuses it.

**F145. A NavIC satellite without a prediction of its accuracy is written as one of the best.** Index 15 is read as an accuracy that is not a number; `NavICLegacyNavigationMessageWriter` writes it as index 0, which stands for 2.4 m.

**F149. Dates in the GLONASS scale are 1 s late during a leap second.** 2016-12-31T23:59:60.5 UTC is 2017-01-01T02:59:60.5 in that scale, but an `AbsoluteDate` built from this is 1 s later. The clocks and observations of files in GLONASS time are read so.

**F150. The ionosphere of the IGS SSR messages is computed with other Legendre functions than the format has.** The IGS SSR format 1.00
(section on the message IM201) defines the vertical electron content with "fully normalized associated Legendre functions";
`SsrVtecIonosphericModel` uses `LegendrePolynomials`, which are not normalized. With C00 = 10 and C20 = 5 TECU the content above the pole is
15.00 instead of 21.18 TECU.

**F153. The chaser of `CWNaturalCircumnavigation` leaves its target when its orbit is shifted.** `getChaserOrbit` keeps the acceleration that a chaser
standing still in the turning axes would have as a non-Keplerian acceleration, up to 8e-5 m/s² for 200 m. Its way is closed: a
`KeplerianPropagator` brings it back to 200 m behind the target after one revolution. `shiftedBy` brings it to 4148 m.

**F154. An offset across the orbit changes the size of the way of `CoEllipticNaturalCircumnavigation`.** The chaser gets the argument of perigee of
the target although its node differs, so that its perigee has another direction in space. For a geosynchronous target with an eccentricity of 0.001, a
radial extent of 100 m and an offset of 1000 m, the radial extent becomes 135 m for an inclination of 0.01 rad. For an inclination of 0 it is 45.7 km
with an offset of 10 m, and the orbit is NaN without an offset.

**F155. The Hamiltonian of optimal control is computed with the adjoint variables in the place of the state.** `evaluateHamiltonian` in
`CartesianAdjointDerivativesProvider` passes `adjointVariables` twice to `getHamiltonianContribution`, whose first array is the state. For a thrust of least
energy it gives 1e23 instead of 0.024. The Field version passes the state.

**F156. The Hamiltonian lacks the term of the thrust.** Forces that do not depend on time leave the Hamiltonian constant along an optimal path. That of
`FieldCartesianAdjointDerivativesProvider` falls from 0.024396 to 0.024239 in 2000 s. The terms are those of the velocity, the forces, the mass and the cost, but not
the acceleration by the thrust times the adjoint variables of the velocity. With this product it is 0.024402076625 all the time.

**F157. The thrust for the least time of flight is not divided by the mass.** `CartesianFlightDurationCost.getThrustAccelerationVector` and its Field version
return the largest thrust as an acceleration: 1 m/s² for 1 N and 1000 kg, 1000 times too much. The rate of the adjoint variable of the mass in the
same classes divides by the mass, and so do all other costs that take a thrust in newtons.

**F158. With a logarithmic barrier, the thrust is the reverse of that of least fuel.** For at most 1 N, a weight of 0.001 and adjoint variables for which least fuel
means no thrust, `LogarithmicBarrierCartesianFuel` gives 0.998 N; where it means full thrust, 0.001 N. The smaller the weight, the farther it is from
`CartesianFuelCost`, which it should approach. `QuadraticPenaltyCartesianFuel` gives the same thrust as `CartesianFuelCost` there. The Field version is the same.

**F159. The search by shooting returns the path before its last correction.** `iterate` corrects the adjoint variables and then propagates those from before
the correction. With at most two iterations it returns the guess, reports one iteration, and has propagated the guess twice. A search
that a single correction brings from 1000 m to 0.05 m needs three.

**F160. The search by shooting has derivatives of the wrong sign where the control changes.** `computeDeltaRates` and `evaluateG` take their direction from the date at
which the step began, one with `isAfter` and the other with `isAfterOrEqualTo`, and only when both agree on forward is the sign right.
If the control changes in the first step of a propagation forward, a unit of an adjoint variable moves the end by -18.7 instead of 13.7 m. After the first
step of a propagation backward, it is -469.0 instead of 469.3 m.

**F161. The same derivatives are those of a second after the control changes.** `evaluateG` shifts the state by
`Gradient.variable(increasedVariables, increasedVariables - 1, 1)`, whose value is 1 and not 0. The end moves by 895.5 instead of 909.3 m
for each unit of an adjoint variable, if the control changes after 790 s.

**F162. The same derivatives can miss that the control changes.** `computeDeltaRates` compares the slopes two thresholds before and after the change. The
state there comes from a step made anew, which is not exactly at the change. With an accuracy of 1e-9 s for events, the second
of two changes is not seen: the end moves by 546.5 instead of 690.5 m. With 1e-6 s it is 691.1 m.

**F151. A table of tropospheric delays with a missing value is accepted, and fails later.** `FixedTroposphericDelay` compares only the first row with the
number of elevations. Without the last value for 1500 m in `tropospheric-delay.txt`, the delay at 1000 m ends in an
`ArrayIndexOutOfBoundsException`.

**F152. Whether there is a mean solar flux at one date depends on earlier calls.** `MarshallSolarActivityFutureEstimation.getAverageFlux`
interpolates between two midnights, and needs months up to 40 days after both. At the last midnight that has them, a new object throws
"unable to generate new data"; after a call for an hour earlier, it returns a value.

**F187. `AmbiguityCache` never finds an ambiguity for a wavelength that differs in the last digit.** Its keys count wavelengths within 1 ulp as equal, but their hash codes come from all bits of the
wavelength, so the map does not compare them. For 1000 wavelengths and their neighbours, the cache gives two ambiguities each time, both with the same name.

**F146. Some numbers cannot be written.** `FastScientificFormatter` with a width of 19 gives 20 characters for negative numbers whose digits round up to 10, such as -10.000000000000e-09 for -9.9999999999999e-9, which `RinexNavigationWriter`
then refuses as too long. For numbers from 1e308 it throws an `ArrayIndexOutOfBoundsException`.

**F147. Navigation files read as version 2 and written as version 3 have a character with code 0** in the lines `IONOSPHERIC CORR`, where the mark for the time would be.

**F148. Files with unusual headers can be read but not written.** `RinexObservationWriter` ends in a `NullPointerException` if the date in `PGM / RUN BY / DATE` has a format that was not recognized, or if a `SYS / PHASE SHIFT` line names no type.

**F197. Units can be equal and have different hash codes.** `deg/yr` from `Unit.parse` and from `Unit.divide` are equal, as scales may differ by one unit in the last
place, but a `HashSet` keeps both.

**F199. Unsegmented time codes with more than 7 bytes for the fraction of a second,** which the extended preamble allows, end in an `ArrayIndexOutOfBoundsException`.

**F203. The unit `ER` has the dimension of an electric current.** `UnitsConverter` turns 5 `ER` into 5 `A` and refuses to turn them into kilometres.

**F204. Comments of a DAF go on after their end.** `DAFParser` stops at the end mark within a record of 1024 bytes, but adds the records after it. `spkw09_ex.bsp` has no comments,
the mark first and then zeros, and `getComments` gives 4000 line ends.

**F206. A small damaged DAF can use up all memory.** `DAFParser` does not check the number of summaries in a record against the size of the record before it asks for the memory, and it follows a
summary record that names itself as the next one without end. Both changes to `spkw09_ex.bsp` end in an `OutOfMemoryError`.


**F95. After a rejected step, `BatchLSEstimator` keeps parts of the orbit that was rejected.** The Levenberg-Marquardt optimizer may end just after it tried a point and found it worse than the one before.
Then the drivers of the measurements (biases) and `getLastEstimations` are those of the rejected point, and as `AbstractBatchLSModel` has a single matrix for all evaluations, `getPhysicalCovariances` uses the derivatives there. F288 has the same cause.
The last steps are small, so the effect is too: in one fit the bias is 7.22400767e-4 in the optimum and 7.22400816e-4 by its driver. The port gives the biases and estimates of the optimum, but the covariance of Orekit.

**F96. The unscented Kalman filter leaves out good measurements as outliers.** `UnscentedKalmanModel.getInnovation` takes the predicted state from the
propagators, which `getPredictedMeasurements` left at the last sigma point, not at the mean. An `OutlierFilter` judges the measurement by the estimate from there; only afterwards is the
estimated value replaced by the right one. So a perfect measurement of position and velocity from the true orbit is rejected with a limit of five standard deviations,
as the last point is 0.35 m/s off in vz. The extended filter accepts it. `getPredictedSpacecraftStates()` also gives the last point. `DynamicOutlierFilter` is not affected.
`SemiAnalyticalUnscentedKalmanModel` uses the mean, as this should.

**F97. The delay rates of two-way range rates are twice what they should be.** A two-way `RangeRate` is half the sum of the rates of both ways, so the atmosphere changes it by the rate of the delay of one way.
`RangeRateTroposphericDelayModifier` and `RangeRateIonosphericDelayModifier` multiply that by 2 for two-way measurements. For a satellite that sets, the correction of a two-way range by `RangeTroposphericDelayModifier`
changes by 28.39 mm/s, while that of the range rate is 56.78 mm/s; both are 28.39 mm/s for one-way measurements.

**F188. The sign of a difference of frequencies (FDOA) can be wrong.** `FDOA.theoreticalEvaluationWithoutDerivatives` takes the second and third participant of the `TDOA` estimate for the prime and the second
station, but `TDOA` lists them in the order in which the signal arrives. If it arrives at the prime station last, the value has the wrong sign: of a satellite that moves away, the farther station should receive the
lower frequency, by 4558.927 Hz in the example, and gets +4558.927 Hz from `estimateWithoutDerivatives` and -4558.927 Hz from `estimate`. The port copies both.

**F98. `CRDParser` changes every word that starts with "na".** To read values that are not available, it replaces ` na` by ` NaN` in each line, but also in longer words:
the station `nagoya` becomes `NaNgoya`, and a comment "the name of the station" becomes "the NaNme of the station".

**F99. After a leap second, laser ranges are 1 s early.** Times of the day after midnight are moved to the next day by adding 86400 s, but the day before may have 86401 s: a range at 60 s in a pass that started
on 2016-12-31 gets the date 2017-01-01T00:00:59.

**F100. The unscented Kalman filter burns the propellant many times.** `UnscentedKalmanModel.predictState` follows one orbit for each sigma point. After each it sets the mass of the builder to that at the end, but
resets only the orbit for the next one. So with six unknowns, each manoeuvre uses 13 times its propellant: after a burn that needs 10 of 1000 kg, the filter goes on with 870 kg.
The acceleration by later burns, drag and sunlight is then wrong too. The extended filter gives 990 kg.

**F189. A turn-around range is different with derivatives, if the state is not at the date of the measurement.** `TurnAroundRange` moves the satellite along its orbit without derivatives, but with a constant
acceleration with them. For a satellite at 620 km, 10 s after the state the ranges differ by 0.70 m, after 60 s by 223 m. The estimators ask for states at the date of the measurement, where they agree. The port copies both.

**F190. Wind-up and the relativity of clocks fail in estimates without derivatives.** `AbstractWindUp` and most of the `RelativisticClock...Modifier` classes use the participants of an estimate, but
`dependsOnParticipantsStates` says that they do not, so `estimateWithoutDerivatives` gives them none. With a wind-up modifier on a `Phase`, or a `RelativisticClockRangeModifier` on a `Range`, it throws an
`ArrayIndexOutOfBoundsException`; `estimate` works. The unscented Kalman filter calls the one that fails.

**F191. Bistatic ranges get half of the Shapiro effect.** `ShapiroBistaticRangeModifier` adds half of the sum over both legs, as for a two-way `Range`, which is half of the way. But a `BistaticRange` is the whole way.
With one station as emitter and receiver, a `Range` of 705533.737 m and a `BistaticRange` of 1411067.475 m both change by 0.9364 mm.

**F192. A turn-around range with derivatives ignores the clock of the primary station.** `TurnAroundRange` corrects the date of the measurement by the clock offset in `estimateWithoutDerivatives`, but not in
`estimate`. With a clock 1 ms ahead the ranges differ by 3.57 m, and `estimate` gives the same as with a perfect clock. The port copies both.

**F193. A `TDOA` takes the clock offsets at different dates with derivatives.** Without them at the dates when the signal arrives at each station, with them at the date when the satellite sent it. With a clock that gains 1e-6 s per
second, the results differ by 2.4 ns for a satellite at 620 km. The port copies both.

**F194. `PolynomialClockModel.toField` keeps its first result.** After the parameters of the clock change, `getOffset` follows but `toField` still gives the old model: 1 s instead of 2 s. `ClockTimeScale` uses it for dates of
type `FieldAbsoluteDate`; the estimators do not.

**F195. An estimator that looks for the clock of a satellite cannot use its positions.** `PositionMeasurement` and `PVMeasurement` list the parameters of the clock as their own, but give no derivatives for them, so `BatchLSEstimator`
ends with an `OrekitIllegalArgumentException`. With ranges only, it finds the clock. The port takes these derivatives as zero.

Findings about simulated measurements (`estimation/measurements/generation`), numbered anew:

**F208. `MultiplexedMeasurementBuilder` confuses satellites.** It measures the parts, and then all of them again with the states that this leaves. But it finds the place of a state with
`getMultiplexedStateIndex`, which returns the contrary, the number of a satellite of the whole in the part. Positions of two satellites at the same time end with a `NullPointerException`. A position of satellite 0, a range from
1 to 0 and a position of satellite 1 give the position of satellite 1 twice and a range of 9e-10 m, without an error. The port copies the values and refuses where Orekit fails.
The observed values are those of the first time, so simultaneous measurements are not in the order of their estimated values either.

**F209. Dates chosen by a `BurstSelector` depend on the steps of the propagator.** The bursts that are left when a step ends are forgotten, and the next step starts with a new one. Bursts every 40 s for 200 s come
at 0, 40, 80, 120 and 160 s in one step, but at 0, 40, 80, 100, 140 and 180 s if a step ends at 100 s. Another step without length there, as comes with several satellites, moves the last ones to 142 and 182 s. The port copies this.

**F210. A `BurstSelector` with a time scale never ends if time goes backwards.** It aligns the start of the next burst with the time scale and can get the same burst again: for bursts of 5 dates 10 s apart, every 60 s, 10 minutes
backwards take all the memory; forwards they give 51 dates. The port refuses such bursts.

**F211. An `EventBasedScheduler` that watches another satellite can give measurements that are not possible.** Measurements of one satellite are made while its propagator runs, in its own thread, and depend on what the detector on the other
propagator has seen until then. Positions every 10 s that are possible only in the first 100 s go on until 380 s or 390 s if the propagator takes steps of up to 300 s; with steps of up to 20 s they end at 90 s. The port has no such case:
it watches first.

**F212. After an error in a step handler, `PropagatorsParallelizer` leaves threads that wait for ever.** The exception of a handler for the common steps passes through `propagate`, but the threads of the propagators stay in
`handOff`. They are not daemons, so a program whose `main` has ended goes on: after the `NullPointerException` of F208 with two satellites, two threads are left, and Java does not end.

Findings about the filters over mean elements (`SemiAnalyticalKalmanEstimator` and `SemiAnalyticalUnscentedKalmanEstimator`), numbered anew:

**F213. The unscented filter over mean elements uses outliers.** `SemiAnalyticalUnscentedKalmanModel.estimateMeasurement` copies the value of an estimate but not its status, so what an `OutlierFilter` rejects is used all the same.
And `KalmanEstimatorUtil.applyDynamicOutlierFilter` multiplies the expected deviation by that of the measurement, which suits a filter with scaled values, but this one has none. With a perfect orbit, a position that is 600 m off
with a standard deviation of 10 m changes the semi-major axis by 280.407 m, with either limit at 5 standard deviations or without. The extended filter leaves it out. The port copies this.

**F214. Filters over mean elements ignore measurements that are all at one date,** also a single one, without an error. `SemiAnalyticalMeasurementHandler` uses those before the end of a step, and there is no step after the only date.
One position or two at the same date change nothing; a position and two at a later date change the semi-major axis by 102.556 m. The port does the same.

**F215. The unscented filter over mean elements takes small uncertainties for none.** It does not scale the unknowns, and the Cholesky decomposition of their covariance, times the factor of the sigma points, takes values below 1e-15 for zero. If ex is 1e-8 too large, which is 7 cm, and has a standard
deviation of 1e-8, 50 perfect positions do not change ex at all. With 2e-8 they correct it by 9.95e-9, and the extended filter corrects it in both cases. The port copies this.

**F216. Filters over mean elements cannot find parameters of measurements.** With a perfect orbit and 50 ranges that have a bias of 50 m, the unscented one ends with "inconsistent dimensions: 6 != 7". The extended one says that the bias
is -629 m and changes the semi-major axis by 535 m: after each step `updateParameters` adds the whole correction to the bias again. F284 and F283 are the same for parameters of forces. The port copies this, and its unscented filter stops at the first measurement.

**F217. Filters over mean elements can apply the last correction twice.** They add it to the orbit after each step of the propagator, and only a measurement sets the orbit back to that without corrections. The last step should end just after
the last measurement, but by rounding another, tiny one may follow. After a perfect position, one that is 100 m off changes the semi-major axis by 47.204 m if it comes 63.134945819 s later, but by 23.605 m if it comes one second after that.
Both filters do this. The port copies this.

**F218. The extended filter over mean elements takes derivatives of the orbit at another date than that of the measurement.** `SemiAnalyticalKalmanModel.getMeasurementMatrix` multiplies the derivatives of the measurement for position and velocity
by the Jacobian of `predictedMeasurement.getStates()[0]`, which is where the satellite was when it sent or returned the signal. For a two-way range to a satellite at 42,000 km its derivative with respect to ex at the date of the range
is -42,169,259 m in the filter, and -42,169,313 m by finite differences. The port copies this.

**F219. Short-period terms with derivatives come from the beginning of a step, those without from its end.** If the coefficients are made for a single state, as `SemiAnalyticalMeasurementHandler` does after each step, `createSlot` uses them for all dates,
but `createSlot` for fields only from the date of the state on. So within a step, `DSSTZonal` still uses those of the step before (`DSSTTesseral` and `DSSTThirdBody` have the same code). In the middle of a step of a day, the term of hx by J2 is 1.04e-5 for plain numbers,
-7.58e-6 for those of a field, and 1.40e-6 with coefficients made for that date. The extended filter over mean elements thus takes derivatives of other terms than it uses. The port copies this.

**F283. The extended filter over mean elements adds corrections of force parameters again after each step.** `SemiAnalyticalKalmanModel.updateParameters` adds the whole correction to the parameters after each step of the propagator (for a bias in F216).
The orbit is set back by the next measurement, the parameters are not, though their correction counts from the first guess. If the attraction of the Earth is 1e-6 too large, 50 perfect positions in 12 hours leave an error of 4.29e-11 with one step,
of -7.87e-7 with steps of three hours, and of 1.13e-6 with steps of one hour. The port copies this.

**F284. The unscented filter over mean elements cannot find parameters of forces.** `SemiAnalyticalUnscentedKalmanModel.computeOsculatingElements` adds six elements and a correction that also has the parameters, and ends with
"inconsistent dimensions: 6 != 7" at the first measurement (for a bias in F216). The port stops there too.

**F285. The extended filter over mean elements goes astray if a parameter changes the short-period terms.** Its measurement matrix has the derivatives of these terms with respect to the parameters (B4), but `computeOsculatingElements` leaves out what
the correction of the parameters does to them. So the filter corrects the same difference again and again. With a perfect orbit, a perfect reflection coefficient of 1.5 and 50 perfect positions with a standard deviation of 1 m, all within one step, it finds a
coefficient of 394.292, and of 9947.356 if the first guess is 1.2. The same filter without these derivatives in the matrix finds 1.519 and 1.366. The port copies this.

**F286. `DSSTPropagatorBuilder.addForceModel` changes the attraction of the orbit without saying so.** All drivers named "central attraction coefficient" are bound together and take the value of the last one, also that of the orbit in the builder,
which keeps its elements. An orbit about 3.986004415e14 m^3/s^2 becomes one about 3.986e14 m^3/s^2 once a `DSSTZonal` with a field of that attraction is added, and so has another period. `DSSTPropagator` itself leaves each force its own.
The port copies this in orbit determination.

**F287. Batch least squares with DSST and osculating elements uses the derivatives of the mean elements.** `DSSTBatchLSModel.configureOrbits` says that it computes the derivatives of the short-period terms, but `setReferenceState` does not, and
nothing calls `updateFieldShortPeriodTerms`, so `DSSTHarvester.getStateTransitionMatrix` adds zeros. With J2 only, the derivatives of a position an hour later are off by up to 2.6e-3 of their size, but with mean elements by 2.2e-9.
The estimates can still converge, and their covariance is off as much. The port copies this.

**F288. After a rejected step, `BatchLSEstimator` divides by the number of measurements of the orbit that was rejected.** `OrekitOptimum` gets the number of residuals that were not outliers from `getLastEstimations()`, which are those of the orbit tried last (F95),
but the residuals are those of the optimum. In one fit of 20 positions with limits for outliers, the 45 residuals of the optimum have a root mean square of 0.4774, but `getRMS()` gives 0.4622, for 48. The port copies this.

**F289. Filters over mean elements can return an orbit whose semi-major axis is nothing.** Where the corrections would make it negative, the driver keeps it at its lower limit of 0, and the filter builds its propagator from that without an exception.
A satellite at 7000 km from the centre of the Earth, whose semi-major axis is known to 10,000 km, has a position on the other side of the Earth 60 s later: both filters return an orbit with a semi-major axis of 9.3e-10 m. The port copies this.

**F344. Ephemerides from `NumericalPropagator` have wrong derivatives by the dates of burns.** For a burn from 1000 s to 1600 s, the derivative of x by its start is 2301.10 m/s after 4000 s and -304.37 m/s after 6000 s when propagated
to these dates, as by differences, but 64.19 m/s from the generated ephemeris, at both dates and also after 1300 s, where -1.24 m/s is right.
The port computes them for each date, as a propagation to it does.

**F345. With a 6x6 matrix, derivatives by the start of a burn are off by about 1 %, and with a second burn by more.** The derivative of x after 6000 s by the start of a burn of 600 s is -300.71 m/s with a 6x6 matrix and -304.37 m/s with a 7x7 one or by
differences. With a second burn it is -792.05 m/s instead of -655.74 m/s. `MassDepletionDelay` is there for the effect of the mass, but adds up accelerations without the change of gravity along the way, and has no thrust but that of its own burn. The port copies this.

**F346. The derivative by the start of a burn that starts with the propagation is zero.** A burn 1e-6 s later has 865.21 m/s for x after 6000 s. A date at the start of the propagation is not an event, and only events make `TriggerDate` compute anything. The port copies this.

**F347. `setupMatricesComputation` ignores columns given for the dates of burns.** A column for the thrust that starts with 1 is 1 a second later; one for `burn_START` is 0. The port copies this.

**F348. A `Maneuver` whose date was a parameter of a propagation with matrices ends later propagations without them in an exception.** `NumericalPropagator` adds resetters for the derivatives to the triggers and never takes them away. The propagator that `BatchLSEstimator.estimate()` returns
after finding the start of a burn cannot be used past it: `unknown additional data "org.orekit.estimation.leastsquares.BatchLSModel-derivatives"`. The port has no such state between propagations.

**F349. With a 7x7 matrix, an engine of `SphericalConstantThrustPropulsionModel` without thrust has no derivatives by its own parameters.** The derivative of y after 6000 s by the magnitude of the thrust is -1496.506 m/N with a 6x6 matrix, and with a 7x7 one for a thrust of 1e-9 N,
but NaN with a 7x7 one for a thrust of 0, which is the lowest value of this parameter. So it is with the two angles. All other derivatives are numbers, also those by the dates of this burn, and so are those by the thrust of `BasicConstantThrustPropulsionModel` and `ScaledConstantThrustPropulsionModel`.
`BatchLSEstimator` and `KalmanEstimator` use 7x7 matrices. The port copies this.

**F350. `BatchLSEstimator` moves burns of several satellites twice if they have the same name.** It joins all parameters of the same name, also start and stop, which are not looked for, so that a change of the duration of one burn moves the start and stop of both, and then that of the other burn does so again.
For burns that last 610 s and a first guess of 600 s, Levenberg-Marquardt finds a duration of 605.000 s, with which the engines burn for 610.000 s. Gauss-Newton goes twice as far as it should each time and ends with `maximal count (50) exceeded`. With different names both find 610.000 s.
So it is with the date in the middle. `KalmanEstimator` joins only the parameters that are looked for, so that durations and burns agree. The port copies this.

**F290. `DormandPrince853Integrator` stops at some steps that it should only shorten.** Three of its stages serve only interpolation, and one is the slope at the end of the step. Their weights are 0, but
`ExplicitRungeKuttaIntegrator.applyExternalButcherWeights` multiplies the slopes there by these weights all the same. If one of them is infinite, the state is not a number, nor is the error, and the integration ends with
"NaN appears during integration", although the error found from the other stages is finite and larger than 1. For y' = -y^3 from 1 this happens with 143 of 1000 first steps between 1 and 1000 s. In orbit
determination, it ended an extended Kalman filter whose satellite had come down to the ground: a step of 12 s with an error of 2948 led one of these stages 1650 km below the ground, where NRLMSISE-00 gives an infinite density.
The stages before and the interpolation inside a step have weights of 0 too. With an equation that a user adds to a propagation (`AdditionalDerivativesProvider`), they give NaN once its rate is infinite, also where all slopes with other weights are finite;
the integration goes on, since such numbers do not count for the error. The port copies this for mean elements, where it takes equations of the user.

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

**F129. An NDM with a CDM can be read but not written.** `NdmWriter` throws an `OrekitInternalError` for it.

**F131. Messages with `&` or `<` in a text are written as XML that cannot be read.** `XmlGenerator` does not escape them, as in the object name `A & B`.

**F133. The dates of manoeuvres in an OCM are written with rounded seconds.** With `TIME_ABSOLUTE`, 40.123456789012345678 s become
40.123456789012344 s, while all other dates keep all of their digits.

**F140. Rates of the pole in XML files are used only from `finals` files.** For `eopc04_20.2022-now.xml`, which has them, `EopXmlLoader` leaves them out, and
`EOPHistory` computes them from the days around: -0.001617 instead of -0.001480 arcseconds per day on the first day. The same data in `eopc04_20.2022-now.csv` give the rate in the file.

**F141. A table of a Bulletin A is skipped if its title directly follows the last line of the table before.** `BulletinAFilesLoader` has then read the title as the end
of the first table. Without the blank lines before "IERS Final Values", `bulletina-xix-001.txt` is read without a message, but UT1-UTC
on the first day of the final values, MJD 53680, is NaN instead of -0.62828 s.

**F134. `SP3Writer` writes `NaN` for a clock that is not known.** The format has 999999.999999 for it, which `SP3Parser` reads as NaN.

**F136. An IIRV with a coordinate of 0 can be read but not written** if the 0 follows a blank and not a minus sign, or a speed of 0 follows a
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

**F259. After a failure, state transition matrices of the analytical models are zero.** For one of the orbits of F258 without mean elements the
derivative of x by x is 1 at the start; the propagation over 6,000 s ends in an exception, as it should; after that, the derivative at the
start is 0, without a warning. `setReferenceState` clears the matrix first and remembers the new date last.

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
is NaN, and `EventState.reinitializeBegin` moves the start by half the threshold until the function is not 0 (as in F272). A `FieldOfViewDetector`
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

**F179. `LinearKeplerianCovarianceHandler` throws a `NullPointerException` for a covariance of elements at a Cartesian orbit.** The kind of position angle
is taken from the orbit, and a `CartesianOrbit` has none.

**F182. The interpolators of covariances cannot use more covariances than orbits.** The samples are first reduced to the number of points of the orbit
interpolator. With 10 covariances, 3 points for covariances and 2 for orbits, `StateCovarianceKeplerianHermiteInterpolator` throws "not enough data (sample size = 2)".

**F183. A generated ephemeris may never answer.** After an impulse at the end date of a numerical propagation, `propagate` on the generated ephemeris does not return
for a date half a second after the end (stopped waiting after 5 s), though `IntegratedEphemeris` allows dates up to 1 s outside. It returns for the end date itself and for a date before, and for all three dates if the impulse comes 300 s earlier.
The last step of the integration is then not longer than the rounding of its time, here without any length. A date detector that resets something 1e-13 s before the end of 1,000 s does the same, one 1e-9 s before the end does not. Such a step
gives the state at the end for all dates after it, and the loop in `AbstractAnalyticalPropagator.propagate` goes on waiting for the target. For the same reason, an event exactly at the end of such an ephemeris is never told: `EventState` looks for the sign of the
event function just after it, but gets the state of the end again, where the function is still 0. For dates after the end, the stored orbits of the port answer with the state at the end, and its common interface for all propagators (`src/propagator`) gives an error.
The port copies that the event is not told.

**F184. `Ephemeris` accepts states in any order but reports wrong dates.** With states at 120, 0, 180 and 60 s, `getMinDate` gives 120 s and `getMaxDate` 60 s, although
the state at 150 s is found.

**F185. `GLONASSAnalyticalPropagator` puts a perigee at the node a quarter turn away.** Where the corrected eccentricity vector points along the node to the last digit,
the argument of perigee becomes pi/2, or -pi/2 if it points away from it. With an eccentricity of 0.01, the position is then 717 km from that for a perigee
1e-9 rad before or after.

**F186. A GLONASS almanac of day 27 counts its days differently.** `GLONASSAnalyticalPropagator` takes an interval of 1460 days instead of 1461 if the number of the day
within four years, not of the interval, is 27. The same elements dated 26, 27 and 28 January 2024 give the same Earth-fixed position 700 days later; 800 days later, that
of 27 January is 20,000 km from the two others.

**F264. Modifiers forget all forces but the central attraction when they look for a parameter.** `AbstractGradientConverter.getState` makes the state again if the model has a selected parameter, by `mapArrayToOrbit` without
the derivatives of the elements, so an acceleration by other forces is lost. Without a selected parameter the state keeps it. With 0.01 m/s² besides the central attraction, the two are 0.5 m apart after `shiftedBy(10)`. The modifiers of
range rates and bistatic range rates take the delay at such a later state: their derivatives with respect to position and velocity change a little when the zenith delay or the content of the ionosphere is selected. The port copies this.
**F274. `GlobalPressureTemperature2`, `2w` and `3` fail right next to the first meridian of the grid.** With the 5 degree grids of Orekit's tests, which begin at 177.5 degrees
west, `getWeatherParameters` ends in an `ArrayIndexOutOfBoundsException` ("Index 73 out of bounds for length 73") for the 17 numbers right below the longitude of -177.5 degrees in radians. `Grid` adds
a turn to such a longitude, and the sum is rounded to a whole turn after the first meridian, one column too far. On the meridian itself and from 8e-15 rad to the west of it there is a result.

**F275. `NeQuickItu` and `NeQuickGalileo` fail for some rays whose lowest point is above a pole or at the satellite.** `stec` ends in an `ArrayIndexOutOfBoundsException` in `ModipGrid`
for 225 of 1000 rays that are tangent to a sphere right above the pole, and for 67 of 1000 whose satellite is itself the point closest to the centre of the Earth, below the receiver. In `Ray`,
`1.0 - sinLatP * sinLatP` or `r2 * r2 - rp * rp` is then rounded to a number below zero, and the square root is no number.

**F276. An OCM whose units have a factor of their own is written with other units or not at all.** `OcmParser` accepts `TRAJ_UNITS = [1000*m,...]` for kilometres, but `OcmWriter` writes
`10001*m`, which Orekit itself then refuses to read ("units km and 10001*m are not compatible"). For `km/2*2` the writer ends in an `OrekitInternalError`. In `AbstractGenerator.siToCcsdsName`,
the factor and the base `1` of a number are put next to each other. `1000m` is written as it was.

**F277. In ICGEM 2.0 gravity files, a term that ends with its interval but begins later spoils the interval that follows.** C20 is -4.8e-4 from 2000 to 2005 and -4.9e-4 from 2005 to 2010. With a trend
of 0 from 2003 to 2005 at the end of the file, C20 in 2006 is -4.8e-4. With the same line right after the first value, the second value is refused as a duplicate. When `ICGEMFormatReader.getActive` splits
an interval, it calls `addValidAfter` with the end of the term, which is the start of the next interval here, and so puts a copy of the first one there. This is another error than F9.
The line of another coefficient does the same: C20 is 1e-6 from 1981 to 2003 and 2e-6 from 2003 to 2013. After a line that gives C30 from 1990 to 2003, C20 in 2008 is 1e-6, without a message; if the line of C30 comes first, it is 2e-6.
If C20 is only given from 1981 to 2003, the line of C30 gives C20 and C30 values for all dates after 2003, where the file has none.

**F278. Four measurements with two `EarthBasedStation`s fail if both look for the prime meridian or the pole.** The six drivers of `EstimatedEarthFrameProvider` have the same names for all stations. For `BistaticRange`,
`BistaticRangeRate`, `TDOA` and `FDOA`, each station counts the selected ones again, so the number of the variable is larger than the number of variables: `estimate` ends in an `ArrayIndexOutOfBoundsException`. `TurnAroundRange` works. In orbit
determination drivers of the same name are selected together, so it is enough to select one at one station. The port gives the derivative for a change of both stations, as for `TurnAroundRange`.

**F279. The derivative of a corrected turn-around range by the prime meridian depends on the station whose driver is asked.** Without corrections, both drivers have the derivative for a change of both stations. The modifiers of
`TurnAroundRange` add to each what the change of this station alone does to the delay. With an ionospheric delay, at 1 MHz to make it large, they differ by a factor of 33. `BatchLSEstimator` and the Kalman filters write both into the same column, so only
the part of the last station counts. The port copies this.

**F280. `EstimatedEarthFrameProvider.getStaticTransform` with indices of parameters moves the origin.** It gives the drifts of the prime meridian and the pole (rad/s) as translations (m); the variants without indices have none. `EarthBasedStation` takes only the
rotation, so its places are right. The port has no such translation.

**F281. `OceanLoading` takes up, west and south in another frame than the point.** It takes the point in the given frame of the Earth, but its directions where that point is in the frame of the ellipsoid, and gives them as if they were in the
given one. For the turned frame of an `EarthBasedStation`, the displacement is turned by this angle; `TidalDisplacement` stays in the given frame. With a real correction of 1e-6 rad this is some nanometres, with a quarter turn the height becomes a horizontal shift. The port copies this.

**F282. Making a `MultiplexedMeasurement` changes the stations.** Drivers of the same name get the same value, that of the last one. Two `EarthBasedStation`s with prime meridian offsets of 1e-5 and -1e-5 rad both have -1e-5 rad afterwards, also for
measurements that do not belong to it: the range of the first is then 2 mm shorter. Simulated measurements with a `MultiplexedMeasurementBuilder` do this during the propagation. The port leaves each station its own values.

**F291. A frame with a peer keeps old transforms when a frame on the way to the peer is updated.** `PeerCache` keeps the transforms by date only. After `UpdatableFrame.updateTransform` has moved the parent of such a
frame from 1 m to 5 m, `getTransformTo` its peer still gives 1 m for the dates that were asked before, and 5 m for others and in the other direction. Calling `setPeerCaching` again empties the memory. Besides, static and
kinematic transforms to a peer are made from the full steps, not from the static or kinematic ones, so that calling it changes some last digits: from MOD to GCRF at 361 of 1000 dates. The port copies both.

**F292. Frames that do not depend on the date cannot be interpolated.** `FixedTransformProvider`, and so `UpdatableFrame`, gives its transform with the date with which it was made, not with the date asked for. An `InterpolatingTransformProvider` or
`ShiftingTransformProvider` around it takes that date for that of the sample and ends in a `TimeStampedCacheException` ("unable to generate new data after ..."). The port interpolates such frames.

**F293. `Orbit.getVelocity` for another date and frame uses the change of frame at the date of the orbit.** The motion is moved to the date asked for, but `getKinematicTransformTo` is called with `getDate()`. For a low orbit and ITRF, the
velocity differs from that of `getPVCoordinates` for the same date and frame by 21 m/s after a minute and by 1097 m/s after 3000 s. `FieldOrbit` does the same. The port copies this in `orbit_velocity_at`; `Tree::orbit` and `Tree::state` always use one date.

**F295. `new FieldAbsoluteDate<>(reference, apparentOffset, timeScale)` loses the derivatives of the reference.** For a date whose derivative by a parameter is 1, that of the date 10 s later is 1 with `shiftedBy(10)`
and 0 with this constructor. The port copies this.

**F296. `new DateTimeComponents(reference, offset)` fails one attosecond before midnight.** For 23:59:59.999999999999999999 and an offset of 0 it ends in an exception, "out of range seconds number: -0 is not in [0, 86,401]". The day is found
from the seconds as a `double`, which rounds up to 86400, but the time in the day from the exact ones. The constructor of F295 uses it. An offset of -1e-9 s or 1 s works.

**F297. Offsets of UTC and UT1 from TAI before 1972 have no derivative by the date.** UTC then drifted against TAI: on 1967-07-01 its offset changes by -3e-8 s per second, but `UTCScale.offsetFromTAI(FieldAbsoluteDate)` gives a derivative of 0, and so
that of UT1 is wrong by the same amount: 0 instead of -3e-8. In 1980 the two agree. The port copies this.

**F298. `getDayOfYear` ends in an exception for the infinite past,** "non-existent date -5877491-12-31", while it gives infinity for the infinite future.

**F299. A navigation message that its factory makes again has lost its issue, health, accuracy and transmission date.** A GPS message with issues 7 and 8, an accuracy of 2.8 m, health 1 and a transmission date comes back from
`message.factory(...).createFromDrivers()` with issues 0, accuracy 0, health 0 and no transmission date, without an error. Without that date `getJacobianWrtParameters` of the factory ends in a `NullPointerException` in `FieldGNSSDate`; almanacs have no such date and give
the derivatives. The port copies the loss, but gives the derivatives for all.

**F300. `resetOrbit` of a `GNSSPropagatorBuilder` puts the satellite somewhere else.** A GPS satellite that gets the orbit that it already has, at the reference date of its message, is then 21,541 km away from there, and 16,124 km with its orbit 3,600 s later.
With `KeplerianPropagatorBuilder` it is 0.000 km. `GNSSOrbitalElementsFactory.reset` takes the elements of the orbit in the Earth-fixed frame stopped at the old reference date, but the node of a message is counted from where the frame was at the start of the week,
so the node lacks the angle by which the Earth turned since then. The port copies this in `Factory::reset`; `Orbiting::through` gives elements for the state.

**F301. `GNSSPropagatorBuilder` ignores impulses.** With an `ImpulseManeuver` of 100 m/s given to `addImpulseManeuver`, 600 s after the start, position and mass after 3,600 s are the same as without. With `KeplerianPropagatorBuilder` the position changes by 291 km and 33.4 kg are
burnt. There is no error.

**F302. `BatchLSEstimator` with a `GNSSPropagatorBuilder` has wrong derivatives or stops.** For positions and velocities on the orbit of an almanac, the Jacobian matrix that the optimizer gets differs from differences by up to 4e7 times the size of the columns.
`fetchEvaluatedMeasurement` multiplies the derivatives of the coordinates by the Keplerian elements of the current orbit with a transition matrix for position and velocity. If a parameter such as `GnssClock0` is selected too, or if the builder comes from a message instead of an almanac (F299),
`estimate` ends in a `NullPointerException`. The port copies these derivatives and refuses such parameters.

**F303. With an eccentricity of 1, `GNSSPropagator` gives a velocity that is not a number.** `GNSSOrbitalElementsFactory` allows eccentricities from 0 to 1 and takes 1 for anything larger, which fits that start far away do try. The position is then a usual one, and the
velocity NaN, without an error. The port copies this.

**F310. A Kalman filter for several satellites corrects the wrong parameter of the forces.** `AbstractKalmanEstimationCommon` gives the propagation parameters columns in the order of their names, for the covariance, the transition matrix and the
derivatives. But the state, the scales and the correction of the drivers go through `allEstimatedPropagationParameters`, which has them in the order in which the builders bring them. These differ if a later satellite has a parameter whose name comes
before one of an earlier satellite. If only the first of two satellites is observed, and burns with 11 N instead of 10 N, the filter finds 11.009 N if its parameter is called `a thrust` and that of the other one `b thrust`. With the names exchanged, the first
engine stays at 10 N and that of the other satellite gets 11.729 N. The port copies this.

**F311. A Kalman filter forgets the errors of measurement parameters if nothing is looked for of the last satellite.** Without a provider of their own, the errors of measurement parameters come with those of each satellite, and the last one counts.
`AbstractKalmanEstimationCommon` does not ask the provider of a satellite of which it estimates neither orbit nor propagation parameters, and writes zeros. For a range to a satellite whose orbit is known, the first guess of a bias has the variance 0 instead of
100 m^2, and the bias stays at 0 m instead of 5 m. The same goes for the process noise. Without any measurement parameter, the constructor asks for a matrix without rows and ends with an exception. The port copies the zeros, and does without the matrix.

**F312. The unscented Kalman filter takes the wrong satellites.** `UnscentedKalmanModel` picks the states of the satellites of a measurement out with `filterRelevant`, and gives them to `estimateMeasurement`, which does the same with the result. That
only works if the measurement has the satellites 0, 1, ... in this order. A position of satellite 1 of two ends with an `ArrayIndexOutOfBoundsException`; the extended filter takes it. Positions of the satellites 1 and 0 as one measurement are exchanged without
an error: with perfect orbits, the first one is 9084 km off the prediction. The port copies the exchange, and takes the right satellites where Orekit fails.

**F313. A Kalman filter only sees the effect of a shared parameter on one of two satellites.** For a measurement between satellites, `KalmanModel.getMeasurementMatrix` writes the derivatives by the propagation parameters of each satellite with
`setEntry`, so those of the second one replace those of the first one if both have the same parameter. A two-way range between two satellites changes by -4.88e-9 m per m^3/s^2 of the attraction that both have, but the matrix has -1.65e-9 or -3.24e-9, depending on
which of the two comes last. `AbstractBatchLSModel` adds them up. The port copies this.

**F314. The clock of a satellite cannot be found with a `MultiplexedMeasurement`.** The list of its parameters has the drivers of the clocks of its satellites twice: as they are, from the constructor of `AbstractMeasurement`, and as delegating drivers like all
others. It only has derivatives for the latter, so `BatchLSEstimator` and `KalmanEstimator` end with "unsupported parameter name sat-0-clock-bias = 0.0, supported names: sat-0-clock-bias = 0.0". On their own, the same ranges and range rates show the clock bias. The
port finds it.

**F315. A `MultiplexedMeasurement` loses parameters when another one has drivers of the same names.** It keeps a list of its delegating drivers, and looks for them by their names in a `ParameterDriversList` for the derivatives. If that list and another one
are brought together, as by `BatchLSEstimator.addMeasurement`, one delegating driver replaces the other in the `ParameterDriversList` but not in the list of the measurement. Ten measurements, each with a `Bias` of its own but with the same name, end with
"unsupported parameter name bias = 0.0, supported names: bias = 0.0"; with one `Bias` for all they show it. The same happens to parameters that stations have in common, such as the prime meridian. The port has no such drivers.

**F316. The derivatives of a `MultiplexedMeasurement` are taken at the date of its last part.** The signals of its parts were at a satellite at different dates, but `getStates` only has one state for each satellite, that of the last part that has to do with it, and the
estimators take the derivatives by the first orbit and by parameters there for all parts. A position with a range after it in the same measurement gets the derivatives of the date when the signal of the range was sent: 3.953821 s instead of 3.953856 s for y by the speed
along y 2700 s before. F317 has the same cause. The port copies this.

**F317. `BatchLSEstimator` compares a position in a `MultiplexedMeasurement` with the orbit at another date.** From the second evaluation on, `AbstractBatchLSModel` gives a measurement the states at the date when the signal was at its first satellite, by the
state that the last evaluation returned. A position on its own returns the state that it got, so nothing changes. But together with a range after it, the state is that of the range, as in F316, and the position is then compared with where the satellite was when the signal was
sent. Ten times the positions of two satellites and the range between them, all without errors, give an orbit that is 239 m off and residuals of 19 standard deviations if the range comes last; with the range first the orbit is right. The Kalman filters always take the states at the date of the measurement. The port copies this.

**F318. A Kalman filter for several satellites cannot be made if one of them knows a parameter that another one looks for.** For the columns of each satellite, `AbstractKalmanEstimationCommon` looks up the names of all its propagation parameters, whether
selected or not, among those that are looked for of any satellite. A parameter that is known for this satellite then gets a column too, and the constructor reads its errors beyond the end of the matrix. Two builders with the attraction, selected in the first one
only, end with "column index (6)". `BatchLSEstimator` instead looks for it with both satellites without a word, as `ParameterDriversList` selects all drivers of one name if one of them is selected, and starts from the value of the first one. In the port each satellite says itself what is looked for.

**F319. The derivatives of a `MultiplexedMeasurement` can change from run to run.** `EstimatedMeasurement` keeps the derivatives by parameters in an `IdentityHashMap`, whose order depends on where objects are in memory. `MultiplexedMeasurement` goes through it, and drivers of the
same name write to the same place. The two stations of a corrected turn-around range have different derivatives by the prime meridian (F279), and chance decides which one stays. With an ionospheric delay at 1 MHz, 1000 measurements made alike have two derivatives, 3.78e6 and 1.24e8 m/rad. The port takes that of the last station.

**F321. `TimeStampedFieldAngularCoordinates.shiftedBy` and `revert` lose the derivatives of the date.** For a date whose derivative by a parameter is 1, that of the turn shifted by 10 s or inverted is 0; `addOffset` keeps it.
The constructor from a date and angular coordinates passes on `date.toAbsoluteDate()`. `TimeStampedFieldPVCoordinates` keeps the derivatives. The port copies this.

**F322. `FieldAngularCoordinates` from two pairs of directions ignores the tolerance where they are nearly parallel.** For two directions 1e-11 rad apart, an error of 1e-13 m/s in a velocity of 1e-3 m/s and a tolerance of 1e-9, `AngularCoordinates` gives the rate
(0, 0, 0.001) rad/s, and `FieldAngularCoordinates` (-0.01, 0, 0.001). The first takes the second direction as redundant, since its matrix is singular within the tolerance; the second one decomposes the matrix without a tolerance. Its test for
redundant directions also multiplies the first direction with itself (`v1.crossProduct(v1)`) and is always true. The port copies this.

**F323. A value given to `FieldTimeSpanMap.addValidBefore` can never be found if another change has the same date with other derivatives.** With a change at a date, a value before the same date holds a second earlier if both dates have the same derivatives. If they
differ, `get` still gives the old value: the new one holds from the date to the same date. `addValidAfter` works for both. The port copies this.

**F324. After `FieldTimeSpanMap.addValidBetween`, `getLastSpan` may not be the last one.** With a change at 100 s, and another value from 0 to 10 s, it gives the value from 0 to 10 s; `getLastTransition` and `getLastNonNullSpan` too. The limits for old
values start from it: with at most four spans and `EXPUNGE_LATEST`, one is left of five; the same changes made by `addValidAfter` leave four. `TimeSpanMap` has the right last span. The port always gives the last value and has no such limits.

**F325. `FieldTimeSpanMap.getSpansNumber` is wrong after a value for ever.** After `addValidBetween` from the infinite past to the infinite future in a map of three spans, there is one, but it still says 3. `TimeSpanMap` says 1. The port says 1.

**F326. `getVelocity` of an ephemeris takes the frame of the first segment for that of all.** `AggregateBoundedPropagator` has no `getVelocity` of its own, and the one of `Propagator` converts the state, which is in the inertial frame of
the segment used, from `getFrame()`, which is that of the first segment. For an OEM with one segment in EME2000 and one in TOD, the velocity in GCRF from the second one is wrong by 5.6 m/s; `getPVCoordinates` and `getPosition` are right. The
port copies this.

**F327. `changeCovarianceFrame` takes the derivatives of elements from an orbit in another frame.** A covariance of orbital elements in one inertial frame is made Cartesian with the derivatives of the orbit in its own frame, and only then turned. If
the two frames differ, so do the elements. An uncertain node of 1e-3 rad in a frame turned by 0.5 rad gives 1114, 3174 and 1734 m along the axes of EME2000 with an orbit in EME2000, and 1241, 2425 and 1236 m with the same orbit in the
turned frame. The port copies this.

**F328. `CenterName.guessCenter` gives "ITRF-2014" as the center of ITRF 2014.** It knows the frames of `FramesFactory` by `FactoryManagedFrame`, but those of a given realization are a `VersionedITRF`, whose name up to the first "/" is then taken for
the center. The port copies this.

**F329. A frame around another center is a new one each time it is asked for.** `getFrame` of the metadata of a message makes a new `ModifiedFrame`, so that it is never equal to the one before, and changes between the two round: a point 7000 km from
Mars moves by 7e-9 m. Orbits and positions of an ephemeris go through two such frames. `Names` gives the same frame for the same names, and a second one where Orekit goes through two, so that the results have the same bits.

**F330. An OCM with the clock of a satellite is written with other times than it is read.** In the time system SCLK, a date given as a number is what the clock shows (`SatelliteClockScale.dateAtCount`), but `AbstractGenerator` writes the seconds from
`EPOCH_TZERO`. A state at which a clock that was 1000 s ahead shows 1060 is written with 60, which is 1000 s earlier when read again. With `TIME_RELATIVE` of a manoeuvre it is the other way round: 60 is read as 60 s after `EPOCH_TZERO`,
and written as what the clock shows, 1060. The port copies both.

**F331. Orekit cannot read OCM and ACM in MET, MRT or SCLK that it has written itself.** The clock is made when `TIME_SYSTEM` is read and needs `EPOCH_TZERO`, which the writers put behind it. The reader ends in a `NullPointerException`; a file with
`EPOCH_TZERO` first can be read. The port refuses such files too.

**F332. Geodetic trajectories of an OCM lose their ellipsoid if another kind comes last.** At the end of the file, `OcmParser.finalizeData` makes all trajectories again, all with the ellipsoid that the last one needs. If that has elements
other than GEODETIC, there is none, and the states of geodetic trajectories before it end in a `NullPointerException`. The same trajectories in another order can be converted. The port converts both.

**F333. An AEM segment with an end of data but no start gets the attitudes of the one before.** `AemParser` makes the block for the attitudes at `DATA_START`, and does not forget it at `DATA_STOP`. If the next segment has metadata and `DATA_STOP`
alone, both share the first block, and the second one has attitudes at dates outside of its own span. No error tells of it. The port refuses such a file.

**F334. The sign of an angle changes while a program runs.** For a rotation that is NaN, `Rotation.getAngles` with three different axes gives 0, ±90° and NaN, and takes the sign from that of a NaN. This depends on whether Java has compiled the code yet: one and the
same rotation has +90° in the first 1,365 calls and -90° after them (the number differs between runs). So the same AEM with Euler angles, one of them NaN, is written in two ways. The port always writes +90°, as Java does without its compiler.

**F341. The derivatives of osculating elements from DSST leave out how the short-period terms change with the start.** `DSSTHarvester.getStateTransitionMatrix` gives B2 + B1 and `getParametersJacobian` B3 + B4, where B2 and B3 are the
derivatives of the mean elements at a date and B1 and B4 those of the short-period terms with respect to the mean elements at that same date and to the parameters. With respect to the elements at the start the terms change by B1 B2, and with
respect to a parameter by B1 B3 + B4. For a satellite 1,400 km high with J2 alone, the matrix differs after a day from differences of propagated osculating elements by up to 0.14 (elements in units of the semi-major axis); B2 + B1 B2
differs by 2e-8. At the start, where B2 is the identity, both are the same. The port gives both.

**F342. Once an event has changed the state, DSST no longer updates the short-period terms.** After an event that resets the state, a `DSSTPropagator` of type OSCULATING adds the terms that were made before the event to the mean
elements for the rest of the propagation, however long it is. A geostationary satellite with the Moon and an `ImpulseManeuver` of 0 m/s after a day is where it is without one until then, 12.9 m away from there after 2 days, 477 m after 5 and
2,130 m after 8.

**F343. An impulse that ends a resonance with the Earth's rotation stops DSST with osculating elements.** With `DSSTTesseral` and a propagation of type OSCULATING, a geostationary satellite whose velocity an `ImpulseManeuver` changes by
50 m/s ends in an `OrekitException` "sample for interpolation is empty" (degree and order 4). With 0 m/s it goes on, and so does the propagation of type MEAN with 50 m/s. The short-period terms from before the event (F342) hold the same
list of harmonics as the force model, and the conversion of the new state to mean elements fills that list again for the new orbit; the harmonics that were resonant before have no coefficients. F405 has the same cause.

**F364. `Laas2015.compute` swaps the lower and upper limits when they are closer than `absoluteAccuracy`.** Both the plain and the `Field` version then pass the upper bound as `lowerLimit` and the lower bound as `upperLimit`.
With `absoluteAccuracy = 1e-3` on `(50, 0, 100, 200, 10)`, both give `lowerLimit = 2.203491e-3` and `upperLimit = 2.200736e-3`; with the default accuracy the limits are in the right order. The port copies this.

**F365. With numbers with derivatives, `Patera2005` ignores the integrator that it was made with.** `AbstractShortTermEncounter1DNumerical2DPOCMethod.compute(T, ...)` takes a new `FieldTrapezoidIntegrator` with at least 3 iterations instead (it does keep
the limit of evaluations). The one of `new Patera2005()` has at least 5, so already the default gives something else: on `(40, 15, 1, 1, 39)`, 9.488273e-5 with `double`, which is right, and 1.813801e-51 with `Binary64`. The port copies this.

**F366. `Patera2005` is wrong if the miss distance is about the combined radius and the errors are not much larger than these.** If both differ by 0.1 m or less, it replaces `(1 - exp(-q)) / q` by a series of five terms, whose last one is
divided by 720 instead of 120, and does so for any `q`, the square of the distance along the edge of the disk in units of the errors, halved. For a radius and a miss distance of 10 m and equal errors of 15 m it gives 0.162977 instead of 0.163382 (0.163451 with 120), for 10 m
0.247656 instead of 0.267120 (0.275000), for 8 m 0.168111 instead of 0.320777 (0.422770), and for 6 m it fails with "-1.561 out of [0, 1] range" instead of 0.373015 (with 120, the sum would be 2.96). This holds with and without derivatives. The port copies this.

**F367. `Alfano2005` divides the disk into at most 10,000 pairs of strips for numbers with derivatives, but 100,000 without.** On `(0, 0, 0.005, 50, 50)`, `double` gives 0.6826894897, which is right, and `Binary64` 0.6826894885. The port copies this.

**F368. The derivatives of Hipparchus' `Erf.erf(T)` and `Erf.erfc(T)` are zero at 0.** `Gamma.regularizedGammaP` returns a constant if the square of the argument is 0, so also for 1e-200; the slope there is 1.128379. That gives `Alfano2005` wrong derivatives where the
second satellite is exactly one radius from the first along the longer axis: on `(10, ym, 25, 35, 8)`, the one by `ym` is -2.084409e-4 at `ym = 8 ± 1e-6`, but -1.636657e-4 at `ym = 8`. The port copies this.

**F369. Hipparchus' Simpson integrators fail with a minimum of one iteration.** `SimpsonIntegrator` with `minimalIterationCount = 1` gives 1/6 for the integral of x from 0 to 1, instead of 1/2, and 1/4 for that of x³ + 1, instead of 5/4: it asks for the second stage of the
trapezoid rule before the first, which it needs. `FieldSimpsonIntegrator` throws a `NullPointerException` there. With a larger minimum both compute the first stage twice, five evaluations instead of three for x. The port has only the one with derivatives, and refuses that minimum.

**F370. `Laas2015` and `Chan1997` give a probability of 0 for certain collisions.** Both start from `exp(-d² / 2)`, where d is the miss distance in units of the errors, which is 0 for d above 38.6. On `(30, 20, 0.1, 0.2, 50)`, satellites 36 m apart with a combined
radius of 50 m and errors of 0.1 m and 0.2 m, both return 0, `Laas2015` with a lower limit of 0 and an upper one of NaN, while `Alfano2005` and `Patera2005` return 1. This holds with and without derivatives. The port copies this.

**F371. Some methods throw an exception for certain collisions.** `ProbabilityOfCollision` and `FieldProbabilityOfCollision` accept nothing above 1, also if only rounding makes it larger: on `(1, 0, 1, 2, 90)`, `Laas2015` and `Alfano2005` fail with "1 out of [0, 1] range". The
port copies this.

**F372. `FieldShortTermEncounter2DDefinition.computeProjectedAndDiagonalizedCombinedPositionalCovarianceMatrix` gives `NaN` derivatives for an isotropic projected covariance.** It computes eigenvalues from `sqrt(((sx2 - sy2) / 2)^2 + cross^2)`, which evaluates `sqrt(0)` when `sx2 == sy2` and `cross == 0`, producing `NaN` derivatives (`0 * Infinity`) that propagate into collision probability derivatives. With isotropic GCRF Cartesian covariances of `sigma = 50 m` (differentiated with respect to `sigma`), miss distance `20 m`, and combined radius `10 m`, `eigX = 5000.0` has derivative `NaN`, and `Chan1997` gives `P = 9.561924e-3` with `dP/dsigma = NaN` (finite difference `-3.654213e-4`). The port copies this.

**F373. `FieldShortTermEncounter2DDefinition.toEncounter()` discards the encounter frame type and TCA tolerance.** It delegates to the 5-argument `ShortTermEncounter2DDefinition` constructor, hardcoding `EncounterLOFType.DEFAULT` and `tcaTolerance = 1e-6`. Converting a `VALSECCHI` encounter silently changes its frame from `ValsecchiEncounterFrame` to `DefaultEncounterLOF`, and converting an encounter built with `dt = 5e-4 s` and `tcaTolerance = 1e-3 s` throws `OrekitException` (`DIFFERENT_TIME_OF_CLOSEST_APPROACH`). The port copies both.

**F374. `FieldCWNaturalCircumnavigation` drops the inclination derivative at zero inclination.** `computeChaserOrbit` skips rotating the injection velocity around V-bar and dividing by `cos(inclination)` whenever `inclination.getReal() == 0.0`, losing `d(velocity)/d(inclination)` even when `inclination` carries a non-zero derivative. For a circular target at `a = 7000 km` and `distanceAlongVBar = 500 m`, `d(vz)/di` in QSW is `0.269503513 m/s/rad` at `i = ±1e-6 rad`, but jumps to `0` at `i = 0`. The port copies this.

**F442. A reference covariance at another date than the start ends in a `NullPointerException`.** `StateCovarianceMatrixProvider.init` keeps the covariance only if the propagation starts at its date, and says nothing otherwise. If the reference is 60 s later than
the start, `getStateCovariance` fails for the state 120 s after it. The port takes the orbit at the date of the covariance together with it, so it is not concerned.

**F443. `getStateCovariance` may answer in another frame than that of the reference covariance.** Its documentation promises the frame of the reference, but the result is in the frame of the state. A reference with deviations of 100, 1 and 1 m in a frame turned by
90 degrees around z comes back at the same date as 1, 100 and 1 m in GCRF. The numbers fit the frame that `StateCovariance.getFrame` names. The port copies this and names the frame too.

**F444. The interpolators of covariances forget the wanted elements in a frame that turns.** `StateCovarianceBlender` and `StateCovarianceKeplerianHermiteInterpolator` take a type of elements together with an output frame that is not inertial. For Keplerian elements in ITRF,
which cannot exist, the blender gives a Cartesian covariance there instead of an error. The port copies this and tells the variables of the result.

## Parameters

The port copies F375 and F378. It does not copy F376, where it refuses the change and leaves all as they were, nor F377: the number of a common parameter always stands for the one that took its place.

**F375. `getActiveDriverIndex` gives the number of another parameter after one that holds for no time.** `BaseParameterDriversSequence` makes its list from the spans that it is given, but looks for dates in a copy made with `extractRange`, from which spans
without length are missing. For values from 0 to 10 s, from 10 to 10 s and from 10 to 20 s, the parameter at 15 s has the number 2 in the list, but `getActiveDriverIndex` says 1, and `IsotropicDrag` then takes the wrong coefficient.

**F376. A limit that another parameter refuses is set for some, and unbinds all.** `ParameterDriversList` passes a new limit on to all parameters of the same name. If one of them cannot have it, there is an exception, but the first ones keep the new limit. The
counter of nested calls in `ChangesForwarder` is then never reset, so later changes of any of them are no longer passed on, without a message. With limits from 0 to 10 and from 0 to 4, a least value of 5 for the first leaves it with that, and a value of 7 set
afterwards reaches only the first.

**F377. A common parameter that was asked for before two lists share a name is no longer up to date.** When a parameter is added to a second list with one of the same name, one `DelegatingDriver` takes the place of the other in all lists. Whoever holds the other one
can still change all parameters with it, but it does not get changes itself: its value, limits and selection stay as they were.

**F378. Models that follow each other in time get their parameters in the order of the first one.** `extractParameters` of `TimeSpanDragForce` and `TimeSpanParametricAcceleration` goes through all parameters of the force and collects those of the
model at the date, so a model gets them in the order of the whole list and not in its own. If names occur in several models in another order, the values are exchanged without a message: a polynomial with the parameters `a` = 1e-6 and `b` = 2e-6 after one
with `b` and `a` gets 2e-6 and 1e-6. This also happens with drag coefficients along time, whose usual names `span-drag coefficient-0` and so on are the same in all spans, where some of them are renamed or missing.

**F380. A frequency without phase center in an ANTEX file gets that of the frequency before.** `AntexLoader` forgets the phase center only at the start of an antenna.

**F382. Days of EOP C04 without the title of the file have no version of the ITRF.** `EOPHistory.getITRFVersion` is then `null`, which ends in a `NullPointerException` where it is used.

**F385. Space weather without the line `BEGIN MONTHLY_FIT` can be read but not used.** `CssiSpaceWeatherData` takes the end of the daily values from this line, and ends in a `NullPointerException` when it is asked for an average. The place of the same line causes F11.

**F387. A second `DATA_STOP` in a TDM makes a segment without metadata.** The metadata and the observations of this segment are `null`.

**F389. Small files can use up all memory.** `ViennaModelCoefficientsLoader` never ends the list of latitudes or longitudes if their step is 0, and `EGMFormatReader` makes room without end for a coefficient whose order is above its degree (as in F337). Files of 92 and 34 bytes end in an
`OutOfMemoryError`.

**F393. A handler of fixed steps gets the end as a step forward but not backward.** With steps of 100 s, `OrekitStepNormalizer` gives the states at 0, 100 and 200 s for a propagation over 200 s, and those at 0 and -100 s for one over -200 s;
the last one is seen by `finish` alone. The comparison of dates is turned round with the direction, and so is the case that they are equal. The port copies this.

**F395. After a propagation that failed, new step handlers are started at once.** `StepHandlerMultiplexer` forgets the state of a propagation in `finish`, which is not called after an exception. A handler that is added later, when nothing
propagates, gets an `init` with the start and the target of the failed propagation, and another one when the next one starts. In the port handlers belong to one propagation, so that there is nothing to forget; `Handlers` that saw a
failure behave as in Orekit until they are used again.

**F397. The ephemeris of an ephemeris has no rate of the mass.** `getEphemerisGenerator` of an analytical propagator makes its states from an orbit and a mass. For the `IntegratedEphemeris` of a satellite whose engine burns 0.01 kg/s, the
states have this rate, and those of the ephemeris made from it have 0. The port copies this.

**F398. An `Ephemeris` with its own attitudes refuses detectors.** An `Ephemeris` made with `null` as its attitude provider gives the attitudes of its states, as its documentation says. With an event detector, `propagate` throws an `UnsupportedOperationException`,
since the list of detectors is then `Collections.emptyList()`, to which nothing can be added. The port watches such an orbit like others.

**F399. A circular GLONASS almanac has no velocity at its own date.** For an eccentricity of 0 the initial state of `GLONASSAnalyticalPropagator` has a position but NaN for velocity and acceleration, since the derivative of a square root is taken at 0;
one second later all numbers are fine. The port copies this, but refuses to let detectors look at such a state.

**F400. The ephemeris of a propagation takes numbers from a later initial state.** `getGeneratedEphemeris` of a propagator that integrates builds the ephemeris anew each time, with the additional data of the initial state of that moment.
After a propagation from a state with a = 1, and then a new initial state with a = 2 and b = 3, the ephemeris of the first propagation gives a = 1 when it was asked for before the new state, and b = 3 as well when it is asked for after it.
The same holds for the attitude law and the providers of additional data. The port copies this.

**F401. A propagator takes only one `AbstractStateModifier`.** Its name is the empty string and `addAdditionalDataProvider` refuses a name that is there already, so the second one fails with "name "" is already used for an additional
state", unless it overrides `getName`. The port copies this.

**F402. A navigation satellite gets a change of its mass twice.** `GNSSPropagator.getMass` returns the mass of `getInitialState()`, which an `AbstractStateModifier` has changed already. With one that takes 0.9 of the mass, a satellite of
1000 kg has 900 kg in its initial state and 810 kg after a propagation; all other propagators give 900 kg. The port copies this.

**F403. The initial state of an `Ephemeris` lacks the additional data of its providers.** `Ephemeris.getInitialState` does not call `updateAdditionalData`, as all other propagators do. With a provider of "a", `propagate` to the first date gives a
state with "a" and `getInitialState` one without it. The port copies this.

**F405. A later propagation changes the ephemeris of an earlier one of DSST.** The short-period terms of `DSSTTesseral` hold the same list of harmonics as the force model (F343), also those of an ephemeris. With osculating elements and
degree and order 4, a position from the ephemeris of a satellite without resonance moves by 114 m once the same propagator has propagated a geostationary one. An impulse on the way does the same to all steps before it, which the port copies;
later propagations do not change an ephemeris of the port. What a harvester of matrices reads follows the list in the port too: after another orbit it lacks terms that are
in resonance now, or `setReferenceState` fails with "sample for interpolation is empty", until its terms are initialised again.

## Sets of data

The port copies F433, F435, F436 and F440 (F435 and F440 only where it reads like Orekit), has no filter that never ends (F432) and never a part of a path (F434), gives bytes as they are (F437), gives the places that
Orekit refuses in F438, and none where it gives wrong ones in F439. In F441 it gives the first value, and the second only at the last piece of a file.

**F432. A `TruncatingFilter` that is used with other filters never ends.** `FiltersManager.applyRelevantFilters` applies the filters again until none of them is for the file any more, but `TruncatingFilter` is for every file, also for the
one that it has just made. The loading of any file then goes on until there is no memory left. The filter can only be applied by hand.

**F433. Which gravity field is used depends on what was asked for before.** `LazyLoadedGravityFields` keeps the last file of each reader and uses it as long as its degree and order are large enough. With two files, of degree 2 and 4, the same question for
degree 2 is answered from the first one, but from the second one after a question for degree 4: with C20 = 0.001 in one and 0.002 in the other, the same call gives both.

**F434. A wrong name in `orekit.data.path` is only told once.** `DataProvidersManager.addDefaultProviders` adds the folders one by one and throws an exception at the first that does not exist. The ones before it stay, and since
there are providers now, the next question for data is answered from them without a message, and the folders after the wrong one are never searched.

**F435. After an error in the file with the amplitudes, a set of data never finds ocean tides again.** `getOceanTidesWaves` adds its first reader before it loads the amplitudes for the second one. If that ends in an exception, there is one reader, so
the second one is never made: models with heights such as `fes2004.dat` are "no ocean tide data loaded" also when the file has been put right.

**F436. The permanent tide of an EGM file depends on the folder in which it is.** `EGMFormatReader` looks for "zerotide", "tidefree" and "2008" in the whole path. The file of EGM96, which is free of tides, has the system `ZERO_TIDE` in a folder with the name
`zerotide-models`, and also in one like `data-2008`.

**F437. Bytes of a `DataSource` made of text are negative.** The `read()` of the stream that `ReaderBasedOpener.openStreamOnce` gives returns the byte with its sign, so -61 for the first byte of "é", where an `InputStream` has to return 0 to 255. The only negative number that a
stream may return is -1, for the end. No reader for text of Orekit meets this with letters of ASCII.

**F438. A date near the end of an ephemeris file is refused after one in a later file.** If a date is after the last piece that is in memory, `JPLEphemeridesLoader` cannot find one after it and gives the last one that it has, but only that of the latest part of its memory. With the files
of the tests, the Moon has a place on 30 September 1969, but it is a `TimeStampedCacheException` ("unable to generate new data") if it was asked for in the year 2003 before.

**F439. Between two ephemeris files that do not touch, the Moon is far outside the solar system.** In a gap of less than 100 days between files, dates near the first file are refused, but in the middle, where both are read, `PosVelChebyshev` goes on with the last piece before the gap
without a check of its span. 31.5 days after the end of `unxp0001.405`, the Moon is at a distance of 41,259,019,946 km, which is 1.7 light days.

**F440. A damaged line in a gravity file of the GRGS, or a date that does not exist in others, keeps the other files of a folder from being read.** `GRGSFormatReader` throws an `OrekitParseException`, which is a `ParseException`, where all other readers throw an `OrekitException`. `DirectoryCrawler` goes on with the next file only after the latter.
With a broken `grim_a` beside a good `grim_b` there is no gravity field; with files in the SHM format there is one.
In the ICGEM and SHM formats and in files with space weather of CSSI the same happens with a date that does not exist, such as 20051301: `DateComponents` throws an `OrekitIllegalArgumentException`, which is no `OrekitException`. With the date 2005xx01 in the first file, the good one is read.

**F441. The last digit of a place depends on the dates asked for before.** The cache of `JPLEphemeridesLoader` looks for two pieces of an ephemeris from a date on, so that at exactly the start of the last piece that is in memory it takes the one before that, at its end. Which one is the last depends on the first
date. Mars has x = 8.040851202056657E10 m on 23 April 2003 at 0 h TDB, where a record of DE440 begins, but 8.040851202056656E10 m if it was asked for on 1 April before.

## The Earth's surroundings with derivatives

The port copies F391. It does not copy F392: it keeps nothing between two calls.

**F391. The mapping function of Niell loses the derivatives by the latitude.** `NiellMappingFunctionModel.mappingFactors(FieldTrackingCoordinates, ...)` takes `point.getLatitude().getReal()` to interpolate in its tables, so its factors only have derivatives by the
elevation, the altitude and the date. The other mapping functions have them.

**F392. `ViennaThree` may use the Legendre functions of another latitude.** The version for numbers with derivatives keeps those of the last latitude, and takes them again if the next one is `equals` to it. For `Gradient` and others, this allows derivatives that
differ in the last digit, so the derivatives of the factors may depend on what was asked before, by about as much.

F406 to F408 are about clocks whose terms are parameters: the port copies them all.

**F406. The offset of a `ConstantClockModel` can be selected, but has no derivatives.** Its `toGradient` does not look at the indices that it gets, and returns a model with a constant. For an offset of 1 ms that is selected, the derivative of the bias by it is 0
instead of 1. An orbit determination that looks for it gets a column of zeros, so a batch estimator ends with a singular problem, and an unscented filter, which has no derivatives, finds it. All such models name it `a0`, so those of all stations and satellites
become one parameter in a `ParameterDriversList`.

**F407. A `PolynomialClockModel` with one term and no reference date works only without derivatives.** A model made from a single `ParameterDriver` that has no reference date gives that term in `getOffset`, whose comment says that a missing date is accepted there. `toGradient` works too, but `getOffset`
of the field model that it returns ends in a `NullPointerException`. The constructor that takes numbers avoids this with an arbitrary date.

**F408. The ionospheric correction of a one-way range has derivatives only if the clock of the sender has a parameter named like a bias.** `OneWayGNSSRangeModifierUtil.modify` asks for `getClockModel().getBiasDriver()` without checking what the clock is. That
looks for a parameter whose name contains `-clock-bias`, and throws if there is none, as for constant and sampled clocks, or more than one, as for sums, though its comment promises null. So a `OneWayGNSSRange` with an `OneWayGNSSRangeIonosphericDelayModifier`
cannot be used in an orbit determination with such a clock, even if nothing of the clock is to be found. The derivative by the bias that it adds is always 0, as the delay does not depend on it.

**F409. A Lambert transfer back in time ignores the number of turns.** `LambertSolver.solve(posigrade, nRevs, conditions)` hands a transfer whose end lies before its start to the version of `solve` without a number of turns. The caller gets the solutions for all
numbers of turns, and too large a number, which is an error forward in time, is none backward.

**F410. An impulse for a mean semi-major axis cannot use the least-squares converter.** `MeanSmaChangeImpulseProvider` takes any `OsculatingToMeanConverter` and always converts an orbit with derivatives, which `LeastSquaresConverter` answers with an
`UnsupportedOperationException` without a message. The provider can be built with it, and fails at the first impulse. With `FixedPointConverter` the same impulse is found.

**F411. The three fixed-step builders for shooting reject absolute coordinates in a turning frame.**
`AbstractIntegratorBuilder.buildIntegrator(AbsolutePVCoordinates)` constructs a `CartesianOrbit` with an arbitrary
gravitational coefficient of 1 in the given frame. Its constructor throws `NON_PSEUDO_INERTIAL_FRAME` before
the propagator can use the inertial forces. This happens for midpoint, classical Runge-Kutta and Luther.
The two Dormand-Prince builders take tolerances from the absolute coordinates and accept the same input.
Run `tools/java.sh UpstreamFindings shootingBuilders` for the five builders in the same non-inertial frame.

**F412. A state with derivatives takes an attitude of another date and frame.** The constructor of `FieldSpacecraftState` with an orbit, an attitude, a mass and additional data does not compare the dates and frames of orbit and attitude. Its other constructors and all those of
`SpacecraftState` do and throw an exception. An attitude in EME2000 one hour after an orbit in GCRF goes through without a message, and fails later in `toSpacecraftState`. The port lets a state be put together from its fields without a check, and has `FieldState::new` and
`checked` with it.

**F413. The mass rate is lost where the derivatives are left out.** `FieldSpacecraftState.toSpacecraftState` hands on the mass but not the mass rate, which is 0 afterwards. The way back, from a `SpacecraftState`, keeps it. A satellite of 1000 kg that loses 0.5 kg/s has 950 kg
after `shiftedBy(100)`, and still 1000 kg if its derivatives were left out before. The port copies it.

**F414. Two-body motion counts the derivatives of its first date twice.** `FieldKeplerianPropagator.propagateOrbit` takes the date of the orbit without its derivatives and shifts the orbit by the time since then. The result has a date with the sum of the
derivatives of both, and its position lacks the part that comes from the first date. For an orbit whose date is a variable, the state 60 s after that date without derivatives has a date with derivative 1 where 0 was asked for, and a position whose derivative by
the first date is 0 instead of minus the velocity. The port copies it.

**F415. It then never arrives.** `FieldAbstractAnalyticalPropagator.propagate` goes on until the date of the state `equals` the target, which also compares derivatives. After F414 the two never agree, so the loop makes steps without length for ever, without a message. The port gives
`Error::Endless` after the first of them. For the same reason an event at such a date ends in an `OrekitInternalError`, since `FieldEventState`
does not find the date it was looking for; the port gives `Error::Event`. Going back from a date with derivatives, two events at one date keep the
search itself from ending: each of them finds the date with other derivatives than before and counts as a new one that comes first. The port gives `Error::Event` after 100,000 turns.

**F416. A copy of a date detector can change direction.** The first date of a `DateDetector` counts as increasing, and those before and after it alternate. The copy that `withHandler`, `withMaxCheck` and the like give gets the
same dates in order of time, so that the earliest one is its first. With dates 100 s and then 50 s ahead, g is 50 s and that of a copy -50 s: every event of the copy goes the other way. The same holds for `FieldDateDetector`.
The port has no such copies.

**F417. The numerical propagator loses the derivatives of the attraction.** `FieldNumericalPropagator.setMu` adds `new NewtonianAttraction(mu.getReal())`, also when it takes mu from the initial orbit. The motion then has no derivative by mu,
and the orbits that come out have a mu without one. After 60 s the derivative of x by mu is 0 instead of -3.7e-11 1/(m²/s²)·m, which `FieldKeplerianPropagator` gives. The port copies it.

**F418. An event cannot reset the state if a provider has several derivatives.** `FieldAbstractIntegratedPropagator` makes room for as many numbers as there are derivative providers when a handler answers `RESET_STATE`, instead of for as many as these have in all. With one provider of
two derivatives it ends in an `ArrayIndexOutOfBoundsException`. The port gives `Error::Length`.

**F419. Detectors in a numerical propagation see states without their additional data.** Unless its event function says that it depends on more than the main variables, a detector is asked with a state that has only orbit, mass and attitude, and the attitude has no rate. A detector whose g uses additional
data gets an exception, and one that uses the spin gets 0, both without a hint. The propagator without derivatives does the same. The port copies it for all measures but those that say what they need.

**F420. An ephemeris with derivatives keeps its attitude law.** `FieldIntegratedEphemeris.setAttitudeProvider` has no effect on the states, since these take the attitude from the state mapper; `IntegratedEphemeris` passes the new law on to the mapper. The port copies it.

**F421. `setIgnoreCentralAttraction(true)` does not take the attraction away.** If the constructor or an initial state has already added the attraction of the central body to the forces, it stays there and goes on to act; without an initial state before it, the added attraction is NaN and so is all that follows. The
propagator without derivatives does the same. In the port the central body no longer attracts.

**F422. Without a central body a state must have an orbit.** `FieldNumericalPropagator.resetInitialState` calls `state.getOrbit()` if no attraction is among the forces, which throws an exception for position and velocity in any frame. `NumericalPropagator` accepts them. The port copies it.

**F423. An ephemeris asked for after another equation was added holds null.** The generator of `FieldAbstractIntegratedPropagator` takes the names and dimensions of the equations that the propagator has when `getGeneratedEphemeris` is called, but the numbers of the propagation before. If that had fewer of them, `FieldIntegratedEphemeris.updateAdditionalData` copies with `Arrays.copyOfRange`, which fills up with null: the states of the ephemeris have the new name, and null as its values. The port refuses to make this ephemeris.

**F424. After a failure attitudes have no spin until the next derivatives are computed.** `FieldAbstractIntegratedPropagator` gives its mapper the attitude law without rates while it makes the state for the derivatives, or for a detector that needs only the main variables, and the full law afterwards, but not in a `finally` block. If the state cannot be made, for example because the attitude law throws an exception, the law without rates stays. The next propagation tells the forces and equations a start without spin, and the ephemeris of the failed propagation has no spin at any date. `setAttitudeProvider` ends it. `AbstractIntegratedPropagator` is written the same way. The port copies it for numbers with derivatives.

**F425. The ephemeris of a propagation gets the dates of the next one if that fails at once.** `getGeneratedEphemeris` takes the steps from the last propagation that got as far as its first state, but the date from which their times count, and the frame, from the mapper, which `integrateDynamics` replaces before anything can fail. If the next propagation fails at its start, for example because the attitude law throws an exception there, the ephemeris still has the motion of the one before, but from the end of that one on instead of from its start. The port copies it.

**F426. `FieldTLEPropagator` loses part of the derivatives by B\*.** Part of the drag takes B\* from the parameters of the propagator, whose `ParameterDriver` holds only the value, the rest from the elements. For a satellite with 15.5 revolutions per day and B\* = 0.001 the derivative of x after a day by B\* is 7,174,423 m, while differences of two propagations give 7,175,743 m. The initial state, which is made with the B\* of the elements, has all of them. The port copies it.

**F427. `FieldGnssPropagator` loses all derivatives of the elements that are not Keplerian.** The constructor puts the values of the rates, of the corrections of the mean motion and of the harmonic terms into parameter drivers, and the motion is computed from these. For a GPS orbit whose correction of the mean motion is the variable, the derivative of x after an hour is 0, while differences of two propagations give 4.92e9 m s; `getOrbitalElements` still has the derivative 1. The port copies it.

**F428. `FieldTLEPropagator` keeps SGP4 or SDP4 after a new state.** `selectExtrapolator` chooses the class by the period of the first elements. `resetInitialState`, and an event that resets the state, find new elements with the model that fits the new period, but the propagator then uses them with the model of the old one. A satellite with 15.5 revolutions per day that gets a state with a semi-major axis of 20,000 km is 4,204 m away from this state at the same date; with 7,200 km it is 0.03 mm. The port copies it.

**F429. `FieldDSSTPropagator` with osculating elements cannot go backward from a date at which an event detector is zero.** It stops with an `OrekitException` "sample for interpolation is empty". The integrator then asks the detector half its accuracy after the start, that is before the date of the first state. For a single state, `createSlot` with derivatives makes the short-period terms valid only from its date on (F219), and those of the first step do not exist yet. `DSSTPropagator` makes them valid for all time and goes on. With J2 and a `FieldDateDetector` of the date of the start, a day backward fails and a day forward works. The port copies it.

**F430. Averaged forces remember the first orbit for which they were used.** `DSSTThirdBody` decides once how many terms count. `AbstractGaussianContribution` looks for the smallest number of points that is good enough when it computes
mean rates for the first time (`isDirty`), and uses it as long as the object lives, also when a propagator gets another initial state or when the same object is given to another propagator. The result of a propagation thus
depends on what was propagated before. With an object that was used for a round orbit first, an orbit with a perigee radius of 6,900 km is after 10 days with sunlight 16 m (eccentricity 0.1), 12 m (0.4) and 497 m (0.7) from where a new
object has it; with drag it is about 1 mm or less. An orbit with an eccentricity of 0.7 under the
Moon is 515 m away if the force was used for a nearly circular one before. The propagators of one `DSSTPropagatorBuilder` have the forces in common, so the same numbers give another orbit after another one was tried. The port looks for the number of points
in each propagation of `dsst` anew, as new objects do, and keeps it, as Orekit does, while one filter runs and through all trials of one fit to states, where the builder gives the same objects to every propagator. A propagator of the interface keeps what was decided from one propagation to the next, but two
propagators have nothing in common, also those of one builder.

**F431. An impulse undoes what an event at the same date has changed, if the propagation goes back.** Additional data that nothing computes are kept in a `TimeSpanMap`. Every event that resets the state of an integrated propagator
puts the data of its state there, also an impulse, which has not changed them. At a date where another event has just set a number from 1 to 2, the map gives the 1 that holds after that date, and that is then taken for
the time before it. At the end the number is 2 after a propagation forwards, but 1 after one backwards. The port copies this.

**F450. Matrices are lost where some detectors start or stop an engine.** `SwitchEventHandler.computeUpdateMatrix` corrects matrices at such an event by the derivatives of the function of the detector. Detectors that have a function for plain
numbers only, such as `LatitudeRangeCrossingDetector`, `LongitudeCrossingDetector`, `BetaAngleDetector` and `RelativeDistanceDetector`, and filters inside of a `BooleanDetector`, get one without derivatives from the default of
`EventFunction.value(FieldSpacecraftState)`. Their rate is then zero, and the division by it makes all of the matrix and all derivatives by parameters NaN from there on, without an exception, while the orbit goes on. With an engine that burns between latitudes of
0.5 and 1.5 rad, the derivative of x by x after 6000 s is NaN; with `LatitudeCrossingDetector`, which gives the same burns, it is -25.337887. Where nothing starts or stops, the matrices are good. A batch or an extended filter goes on
with these numbers until something fails. The port refuses such a propagation with an error once it meets the event.

**F451. It depends on rounding errors whether matrices are corrected where a height starts or stops an engine.** `SwitchEventHandler.findSwitchDetector` knows a detector again if its functions with and without derivatives give values within 1e-11 of each
other, whatever their unit. For heights and distances in metres the last digits alone differ by more, 1e-9 m at a height of 1000 km, and then the correction is left out without a word. With `AltitudeDetector` at 1000 km and starts that are 1 m from each other, the derivative of x after
6000 s by x is by turns -25.8608 and -27.4921; by differences it is always -27.4921. The port copies this.

**F452. Without an orbit, matrices end in an exception at edges of shadows and starts of engines if there is a `NewtonianAttraction`.** `AbsolutePVCoordinates` with this force can be propagated, also with matrices. At the first event that corrects them, `SwitchEventHandler.computeUpdateMatrix`
computes the accelerations on both sides with equations for Cartesian orbits, whatever the state is, and `NumericalTimeDerivativesEquations.addKeplerContribution` asks the state for its orbit: "orbit not defined, state rather contains an absolute position-velocity-acceleration". The port gives an error there too.

**F453. An engine can stay off after its start if two events of one crossing are found in the wrong order.** Run `tools/java.sh UpstreamFindings engineStaysOff`. With `ApsideDetectionAdaptableIntervalFactory`,
the zero of the distance rate at a perigee can be found again after the restart of the integration, so that `IntervalEventTrigger` starts, stops and starts the engine there. In a random comparison (`ForceParity seed=11`, case 167,
a satellite that reaches the perigee after 42 minutes, integrated with a tolerance of 10 m) the third event was dated 0.9 ps before the second one. The handler puts each change into the `TimeSpanMap` of firings by its date with `erasesLater` false, so the "off" of the
second event holds after the third, and the engine does not burn for the 56 minutes up to the next apsis, although the last event started it. The reproduction gives the handler these three dates; a search over 216,000 simple orbits
found no propagation of its own that ends so. The port does the same.

## Attitudes in any frame

The port copies F454 and F456, but not F455: there it gives a rotation without numbers, and the propagation ends with an error.

**F454. `FixedRate.getAttitudeRotation` is wrong in any other frame than that of its reference attitude.** It composes the rotation with the change from the reference frame to the frame asked for, where the change back is needed. `getAttitude` is right.
For an attitude turned by 40 degrees about x in GCRF, asked in a frame turned by 30 degrees about z, the two differ by 56.3 degrees. All that uses the rotation alone gets the wrong one, such as `Maneuver` and `ImpulseManeuver` with an attitude of their own.
The version with derivatives has the same mistake.

**F455. The rotation of the Earth at a date that is not a number never ends.** `EOPHistory` goes on adding corrections to its table up to such a date, which comes after all others: `getStaticTransformTo` from GCRF to ITRF was still running after 5 s, with tides and without.
A numerical propagation gets there by itself: if the first derivatives are not numbers, neither is the first step, `AdaptiveStepsizeIntegrator.initializeStep` asks for the state after it, and an attitude or a force that needs the Earth does not come back.

**F456. The attitude of a Galileo satellite exactly at noon or midnight can be NaN.** `GNSSAttitudeContext` takes the arc cosine of a quotient that is 1 there, or a rounding error more, which gives no angle to noon. A new turn then has no dates and is not used, but if the turn
is already known from another date, `Galileo` computes the yaw from this angle, and the attitude is NaN without an exception. For 1000 dates with the satellite exactly at noon and the Sun 0.5 degrees above the plane of the orbit, 253 attitudes are NaN if the
provider was asked for the date a minute before, and none if not. A turn without dates also stays in the set of turns of all types with turns and changes which one is found later, together with F111.

**F457. Engines burn on for ever with the integrators of Adams.** These start anew after each event that changes the motion, with a small integration by another method that calls `init` of all forces. `AbstractManeuverTriggers.init` then forgets
all firings and decides from the detector at that date whether the engine burns, and the date that was found is often a little before the change of sign. Of 500 burns of 50 to 500 s with `ConstantThrustManeuver` and `NumericalPropagator`, 457 do
not end with `AdamsBashforthIntegrator`, and as many with `AdamsMoultonIntegrator`; the engine then burns until the propagation ends. With `DormandPrince853Integrator` all of them end. The port copies this.

**F458. The methods of Adams have wrong coefficients for ten steps and more.** `AdamsNordsieckTransformer.buildP` multiplies powers of whole numbers as `int`, and 9^9 * 10 does not fit into that. A step must find the derivatives of a
polynomial again whose degree is the number of steps. It does so without any error for up to 9 steps; the largest relative error is 4500 for 10 steps and about 3 million for 11 to 13. The port copies this up to 30 steps.

**F459. The methods of Adams can run away from an end that is nearer than their shortest step.** `MultistepIntegrator.start` lengthens the first step to the shortest one that is allowed, without a look at the end, so that it goes beyond.
`AdamsIntegrator.integrate` then steps back, and where rounding makes it miss the end by a little, it takes the next step in the direction of the last one, away from the end, and goes on so for ever. With two steps remembered, steps of at
least 10 s and `NumericalPropagator`, 231 of 1000 propagations over up to 9.9 s do not end with `AdamsBashforthIntegrator` and 190 with `AdamsMoultonIntegrator`; 62 and 103 end with an exception. `DSSTPropagator` ends when the longitude has
grown so large that Kepler's equation cannot be solved. The port copies both.

**F460. Some eccentric GLONASS almanacs never give a propagator.** `GLONASSAnalyticalPropagator.computeSma` repeats its search for the semi-major axis until that moves by less than 1 cm, without a limit.
For 11 of 84 almanacs with eccentricities of 0.96 to 0.99 and perigees all around it does not end within 5 s, and never does if the steps settle into going to and fro; 31 others end with an exception. Up to 0.95 all of them give a propagator. The
port copies this.

**F461. A satellite with a constant rate of rotation is refused some 34 years after the date of its attitude.** `FixedRate.getAttitude` shifts its reference by the seconds between the two dates as a `double`, so the date of the result is off by
half of its last digit, 119 ns from 2^30 s on. `SpacecraftState` allows 100 ns between orbit and attitude and throws "orbit date does not match attitude date" beyond: at 163 of 1000 dates after 35 years and at 582 after 80 years. The port takes the
attitude at the date that was asked for, and goes on.

**F462. What is computed from integrated numbers is wrong in an ephemeris.** `IntegratedEphemeris.updateAdditionalData` lets the providers of additional data compute first and adds the numbers that were integrated beside the
motion last. Its own initial state has these numbers, so from its first propagation on they count as numbers that nothing manages and keep the values of its first date while the providers compute. With integrated seconds since the
start and a provider that gives twice as many, the propagation ends after 100 s with 200, and its ephemeris gives 0 there, next to 100 integrated seconds. The port copies this.

**F463. An aggregate of ephemerides gives the integrated numbers of its first date for all dates.** `AggregateBoundedPropagator` takes the initial state of its first part as its own. All additional data in that count as numbers that
nothing manages, and replace those that the parts give for a date. So 1000 s after the start an aggregate of a single ephemeris gives 0 integrated seconds instead of 1000, and the state transition matrix of the start. The port copies this.

**F464. Columns for parameters stand nearly still after matrices were cleared.** `clearMatricesComputation` followed by `setupMatricesComputation` makes a new generator for the state transition matrix, but the generators of
the columns that are there already are found by their names and still hear of partial derivatives only from the old one, which is gone. The contribution of the parameter then stays that of the last evaluation before. For the central attraction, 1000 s after the start the norm of the
column is 1.6e-9 instead of 1.1e-8. The port cannot clear matrices.

**F465. After a propagation that failed, providers are told a satellite that does not turn.** While `AbstractIntegratedPropagator` evaluates derivatives and simple event functions, its mapper has a "frozen" attitude provider that gives the
rotation without its rate. The usual one comes back only if the state can be made: if the attitude law throws there, as a table does after its end, or no mass is left, the frozen one stays. The next propagation then starts with states whose
spin is zero for `init` of each `AdditionalDerivativesProvider`, until the first evaluation that succeeds. In the example the spin at the same start is 0.00105 rad/s in the propagation that fails, and 0 in the one after it. The port copies this.
With mean elements only simple event functions do this, also where there is no osculating orbit.

**F466. States from mean elements have no rate of the mass.** The derivatives that an `AdditionalDerivativesProvider` gives for the main state may change the mass. `NumericalPropagator` then shows its rate as `getMassRate()`. The mapper of
`DSSTPropagator` makes its states without it, and so does the one of `GLONASSNumericalPropagator`: the mass changes and `getMassRate()` says 0. A state that is shifted from there keeps its mass. In the example 1 kg/s is lost for 100 s: both
propagators end with 900 kg, one with a rate of -1 kg/s and the one for mean elements with 0. The port copies this.

**F467. Matrices of mean elements can stop with an `ArrayIndexOutOfBoundsException` after an event.** With osculating output, a state that an event gives is converted to mean elements, and the gravity models then decide anew how many
powers of the eccentricity count. They make their Hansen coefficients for the elements again, but not those for the partial derivatives, which stay as they were at the start. In the example an event changes the eccentricity from 0.001 to
0.5, with zonal harmonics up to degree 20: without matrices the propagation goes on, and with them it ends with "Index 5 out of bounds for length 5". Where nothing is out of bounds, the tesseral derivatives keep the truncation of the
first orbit. The port copies the truncation, and refuses the orbits for which coefficients are missing.

**F468. A caster that lists a stream in the format `CMR +` has no source table.** The names in `DataFormat` are regular expressions, and in that of `CMR_PLUS`, `"CMR +"`, the plus sign stands for one or more blanks. `getDataFormat` finds nothing for
`CMR +`, and `DataStreamRecord` ends with "unknown data format: CMR +", so `NtripClient.getSourceTable` gives nothing at all, nor does `startStreaming` start any stream of this caster. The text `CMR` followed by blanks is taken for `CMR_PLUS`.

**F469. An observer that comes after the start hears nothing of a type of messages for which nobody asked before.** `StreamMonitor.run` asks once, before it connects, which types its observers want, and its parser gives only these. `addObserver` accepts others later
without a message. In the example a stream has two messages 1077 and two messages 1097, and an observer for the latter that is added when the first message is there hears none of them, while one that is there from the start hears both.

**F470. With derivatives the clock of a navigation satellite counts from the reference date of its orbit.** `FieldClockCorrectionsProvider` takes `gnssClk.getDate()` for the start of the polynomial, and `getDate` of `FieldGnssOrbitalElements` is the time of ephemeris.
`ClockCorrectionsProvider`, without derivatives, takes `getTimeOfClock()`. In the example the clock has an offset of 1e-4 s and a rate of 1e-11, and its reference date is an hour after that of the orbit: at the latter the plain correction is
9.9964e-5 s, and the one with derivatives 1e-4 s. The port copies this.

**F471. The last value of the seventh orbit line of BeiDou messages CNV3 is lost.** `BeidouCnv123Parser.parseSismaiHealthIntegrity` reads it as a whole number for the issue of data of the clock. In a message CNV3 of a file of Orekit's tests it is -5.064066499472e-09, which
becomes 0, and `getTgdB2bI` of the message, which nothing in the parser sets, is 0 as well. The port copies this.

**F472. Dates of Java before 1970 are refused unless they are at midnight.** The constructors of `AbsoluteDate` and `FieldAbsoluteDate` for `Date` and `Instant` take the time of the day with `%`, which is negative
then: `new AbsoluteDate(new Date(-1), utc)` fails with "out of range seconds number: -0.001 is not in [0, 86,401]", and `new Date(-86400000)` gives 1969-12-31T00:00:00.000Z. The port has no date there either.

**F473. Whole days before midnight end in a leap second.** `new DateTimeComponents(reference, -1, TimeUnit.DAYS)` for 2024-05-10T00:00:00 is 2024-05-08T23:59:60; with -86400.0 s it is 2024-05-09T00:00:00. The number of
days to go back is one too large if the time is a whole number of days before midnight. The port copies this.

**F474. `OrekitEphemerisFile` takes states in a frame that turns with the Earth, but nothing can be made of them.** `OrekitEphemerisSegment.getInertialFrame` gives the frame of the states, whatever it is, so that `getPropagator`
fails with "non pseudo-inertial frame". Files read from a CPF or an OEM find an inertial frame for this. The port interpolates such segments as well.

**F475. `RinexObservation.bundleByDates` never ends for a file without `INTERVAL`.** The tolerance is a hundredth of the interval, NaN then, so that the iterator gives empty lists forever: 1000 of them for a file with one set
of observations. In the port, sets belong together without an interval if they have the same date. An `INTERVAL` below zero has the same effect.

**F476. `AbsoluteDate.toInstant` is ten days off before October 1582.** It takes the day by its name in the Julian calendar for a day of the Gregorian one, as `Instant` counts: 1582-10-04T12:00:00, the day before
1582-10-15, gives the instant 1582-10-04T12:00:00Z, which is eleven days before that of 1582-10-15T12:00:00 and not one. `toDate` counts days and is right. The port copies this.

**F477. A date that is not a number shows the next minute.** `new DateTimeComponents(2024, 5, 10, 0, 0, Double.NaN).toStringWithoutUtcOffset(60, 3)` is 2024-05-10T00:01:00.000, as seconds that are not less than 60 go to
the next minute; `toString` shows NaN. The port copies this.

**F478. Filters see messages within an NDM twice.** `ParserBuilder.withFilter` gives a filter to the parser of the NDM and to those of the messages in it, and `NdmParser.processToken` hands on what
its own filter made. With a filter that gives every COMMENT twice, a comment of an OCM is there twice if the OCM stands alone and four times within an NDM. The port copies this.

**F479. Exponents above 32 bits can give small numbers.** `TimeOffset.parse` adds up the digits of an exponent in an `int` and takes only a negative sum for an overflow, but up to ten digits can wrap around to a positive one:
"1e4294967297" is 10 s, not infinite. The port copies this.

**F480. `SequentialBatchLSEstimator` does not go by an orbit that is known.** `SequentialGaussNewtonOptimizer.withAPrioriData` of Hipparchus takes a state and its covariance, but uses only the number of elements of the state. Its equations say
that each step is zero within the covariance, not that the orbit is the known one. So a known orbit slows the search down and changes nothing else. With an orbit that is 100 m off and known to 1 m, and 20 perfect positions with a standard deviation
of 1 m, the search needs 26 iterations instead of 4 and ends 1e-6 m from the orbit of the positions; if the orbit is known to 0.1 m, 1,000 iterations are not enough. An earlier fit given by `withEvaluation` works the same way, as its residuals are
those of its own orbit. The covariance afterwards contains both. The port copies this.

**F481. Estimators with builders of analytical propagators have right derivatives for Cartesian coordinates only.** The matrices of `AbstractAnalyticalMatricesHarvester` are about position and velocity. `AbstractBatchLSModel` and `KalmanModel` multiply them by the derivatives of the
current orbit for its own elements, and `getStateJacobianVsBuilderParameters` corrects that only for two-line elements and navigation satellites. For a `KeplerianPropagatorBuilder` with Keplerian, circular or equinoctial elements and 20 perfect
positions, `LevenbergMarquardtOptimizer` returns the first guess, 98 m off, after 1 iteration and without an error, and `GaussNewtonOptimizer` finds nothing in 50 iterations. With Cartesian coordinates they end 1e-9 m from the true orbit after 7 and 4 iterations.
Eckstein-Hechler builders fail in the same way.
The orbits of a `BrouwerLyddanePropagator` have Keplerian elements whatever it was given, and so even with Cartesian coordinates both methods stop near the first guess, 98 m off, after 2 iterations and 1. If the central attraction is selected, which these propagators have no column for, `estimate` ends in a `NullPointerException`. The port copies the derivatives and refuses that parameter.

**F482. In a fit of several satellites, all get the drag of the first one.** `ParameterEstimator.getPropagationParametersDrivers` joins parameters of the same name, also those that are not selected, and puts the joined one in the list of each builder. `TleGenerationAlgorithm`
and `BrouwerLyddanePropagatorBuilder` read B* and M2 from these lists, where the later satellites then find the value of the first. In a fit of the orbits of 25544 with B* = -1.16e-5 and 27421 with B* = -8.99e-3 to exact
positions, both have B* = -1.16e-5 afterwards, and the root mean square of the residuals is 6 m. The port copies this.

**F483. A fit of several satellites with analytical propagators can fail by chance.** `PropagatorsParallelizer` lets each propagator run in a thread of its own and asks for states between the steps from the main one. For analytical propagators both threads then may be in
`AbstractAnalyticalMatricesHarvester.setReferenceState`, which clears and fills the matrices that belong to the propagator, without a lock. Seen once in the many fits of `BuiltEstimationParity`, as a `ConcurrentModificationException` from `DoubleArrayDictionary.getEntry`; there is no
reproduction, as 29,600 propagations of two satellites made for it all went well. The matrices could also be wrong without an exception, which was never seen. The port has no such threads.

**F484. A signal is received later than it should be if the search for that starts with a guess.** `AdjustableReceiverSignalTimer.computeReceptionCondition` adds the delay to `approxReceptionDate` instead of the date of the
emission, and `FieldAdjustableReceiverSignalTimer.computeReceptionCondition` does the same. A signal over 20000 km takes 0.066713 s; with a guess 0.1 s after the emission it is received 0.166713 s after it. The delay itself
is right. Only the date of the emission as the guess gives the right point.

**F485. States of several satellites depend on how fast their threads run.** A propagator in `PropagatorsParallelizer.propagate` hands over a step and goes on with the next one, while the handler asks the interpolator of the
former step for states. Both use the same `StateMapper`, whose attitude provider `AbstractIntegratedPropagator` exchanges for one without rates each time that it computes derivatives. So some states have an attitude without a rate, others in
each run. The same holds for models that keep numbers between their calls. The port waits with the next step until nobody has a question about the last one, and so does the comparison with Orekit.

**F486. With several satellites, short-period terms are added twice.** `PropagatorsParallelizer` shortens steps by `restrictStep`, for which `AbstractIntegratedPropagator` turns the two states at the ends into integrated numbers and back.
For a `DSSTPropagator` with osculating states these numbers are osculating elements, and `mapArrayToState` adds the short-period terms again. In the example the semi-major axis at the end of a step is 7194489.891 m by `getInterpolatedState`
and 7188977.561 m by `getCurrentState`. The port gives the same.

**F487. Several satellites never come to the date where they are.** `PropagatorsParallelizer.propagate` waits for the first step of each propagator. From a date to the same one a numerical propagator has none, and the call does not return. One propagator alone
gives its state. In the port this is an error.

**F488. `TorqueFree` with derivatives never ends for a body that turns exactly about one of its axes.** The size of the other rates is the root of zero, whose derivatives are not numbers, so `o1Scale.isZero()` is false and the date of
reference becomes no number either. `DormandPrince853FieldIntegrator` then accepts every step, since an error that is not a number is not above 1, and keeps them all until the memory is used up. Without derivatives the same body has an attitude, unless F125 stops it.
In the port there is none with derivatives (`FieldTorqueFree`).

**F489. The target of `LofOffsetPointing` moves twice as fast in its derivatives.** `getTargetPV` with a date with derivatives finds the target at three dates and interpolates. These samples have positions with the derivatives by the date, but dates without them
(`scToBody.getDate()` is an `AbsoluteDate`), so the interpolation adds the same derivatives again. For a satellite at 7500 m/s the target moves at 6834 m/s, and the derivative of its position by the date is 13667 m/s. `NadirPointing`, which does the same with its
own dates, gives 6834 m/s for both. Yaw compensation takes its attitude from this target. The port gives the same.

**F490. The driver of the drag term does nothing for a `TLEPropagator`.** Another value of it makes new elements (`resetBStar`), but `propagateOrbit` compares them with those that are kept for the date, finds others and goes back to these. Only `getPVCoordinates(date)` uses the new ones, until
something is propagated. For a satellite of 15.7 turns per day and a new term of 1e-3 the two are 58 km apart after a day. The port gives the same: a `Tle` with another drag term is another satellite.

**F491. `StartStopEventsTrigger` with filtered detectors has a `NullPointerException` with derivatives.** `init` for a `FieldSpacecraftState` asks the detectors for their values (`isFiringOnInitialState`), but does not begin with them as the one for a `SpacecraftState` does. An `EventSlopeFilter` or an
`EventEnablingPredicateFilter` has no dates yet then. The same trigger works after a propagation without derivatives. In the port it always does.

**F492. `buildSpacecraftStateTransitionGradient` drops coordinates if the matrix has fewer columns than six.** Run `tools/java.sh UpstreamFindings narrowTransition`. The rows of a matrix with one column, thus derivatives by one parameter,
are used for x alone; y, z and the velocity become constants, because the number of the row is compared with the number of columns. The mass has its derivative again. In the port the caller of `FieldState::varied` chooses.

**F493. Backward and with derivatives, a transition of an `AttitudesSequence` lies one duration too early.** Run `tools/java.sh UpstreamFindings transitionBackward`. Backward the event has to be found one duration after it, so that the transition ends in time where it would end forward. `Switch.g` shifts the
state for that, but the detectors with derivatives ask `getEventFunction()`, which does not. The transition then ends at the event instead of beginning there. Models of transitions without a fixed duration, which are refused backward without derivatives, are used too. The port gives the same (`Following`).

**F494. `RESET_EVENTS` never ends for motions by formula.** Run `tools/java.sh UpstreamFindings lookAgain`. After such an answer `AbstractAnalyticalPropagator.acceptStep` lets the detectors look through the whole step again (`evaluateStep(interpolator)`), not from the event on as Hipparchus does in an integration. The step is
the whole propagation there. An event before has the same sign on its way, so it is found again: a handler that answers `RESET_EVENTS` at every node gets the first two of them over and over. `FieldAbstractAnalyticalPropagator` does the same. The port finds the same events and gives up after 100,000 answers.

**F495. `AdapterPropagator` loses the rates of integrated numbers behind an effect.** `basicPropagate` first adds the numbers of the reference state that an effect has left out, and then the rates of those numbers that the state does not have.
By then it has them all, so no rate is ever added. An `AdapterPropagator` without effects gives the rate of the integrated seconds of an ephemeris, and one with a `J2DifferentialEffect` gives none. The numbers themselves are those of the
first date for all dates in both, as in F463: 0 seconds after a minute. The port copies this condition, but no comparison has integrated numbers behind effects.

**F496. Humidity at a CRD record depends on the preceding query.** Give `CRD.Meteo` three records ten seconds apart with humidity missing, 80 and 90. Ask for the humidity at 5 s and then 10 s.
The second result is NaN. A fresh reader at 10 s gives 80, as does the first reader after a query at 15 s. `bracketDate` reuses a pair up to and including its upper endpoint.
The missing value still contributes NaN when multiplied by zero. The port copies this with `Pass::meteo`. Run `tools/java.sh UpstreamFindings crdHumidity`.

**F497. An ephemeris of an ephemeris still needs the attitude law that was replaced.** The propagator that `getEphemerisGenerator` of an `IntegratedEphemeris` or `Ephemeris` gives takes its orbits from there with `propagateOrbit`, which makes
a whole state with an attitude by the law of the first ephemeris. After `setAttitudeProvider` that attitude is thrown away, but where there is none the propagation still fails. In the example the first law is a table for five minutes: with
another law for both, the first ephemeris gives a state after 500 s, and the one made from it ends with "unable to generate new data". The port copies this.

**NEW-1. `FieldAngularCoordinates` leaves the distance out of its error.** Run `tools/java.sh UpstreamFindings missingDistance`. If the directions and their velocities do not belong to one rotation, the last two checks of `inverseCrossProducts`
give `NUMBER_TOO_LARGE` the parts `0, true` only. The message reads "0 is larger than the maximum (true)": the limit stands in the place of the number and a flag in that of the limit. `AngularCoordinates` gives the distance, 0 and the flag, and the
two checks for a direction of no length before it do so too. The port gives the same texts.

**NEW-2. `FieldDateDetector` does not compare the dates it is made with against its minimum gap.** Run `tools/java.sh UpstreamFindings uncheckedGap`. The constructor sets `minGap` after it has added the dates, so that they only need to differ. Two dates
half a second apart, with the default gap of 1 s, are accepted there; `DateDetector` refuses them, and so does `addEventDate` if the second one is added later. A date given twice ends with an error that names a gap of 0 s, where `DateDetector` leaves the second
one out. The port compares the dates with the gap as `addEventDate` does.

**NEW-3. `AntexLoader` names "tot" as the line that it cannot read.** Run `tools/java.sh ErrorFindings`, also for the findings up to NEW-8. With "x.x" for a number in `ZEN1 / ZEN2 / DZEN`, the error is "unable to parse line 14 of file a.atx:" and then "tot".
The three other places with this message give the text of the line. This one, for all numbers that are damaged, has the word in its place. The port gives the same text.

**NEW-4. `IIRVMessage.add` gives a wrong sequence number in its error.** The message has three parts: a place, the sequence number before, and the one that was found. `add` gives four, with the place once more before the last one. A vector with the number 1 after one with the
number 2 is refused with "expected sequence number 2+1, but found 0". The constructor with the same two vectors says "but found 1". The text itself has "At at line". The port gives the same texts.

**NEW-5. `IIRVParser` counts lines where its error speaks of vectors.** The message is "line break(s) missing after vector number {0} in {1}". Its number is that of the line within the vector, from 0 to 5. If a blank line is missing after the third line of
the second vector, the error names vector number 3, and a file with one vector can be told of its fifth. The port gives the same text.

**NEW-6. `DAFFileRecord` gives the description of a file where its error has the name.** If it is made with a damaged FTP string, the message is "Invalid DAF FTP string found in DAF file" followed by the description, which is a free text within the file.
`DAFParser` looks at the string before and gives the name there, so this only shows where a record is made by hand, as for a file to be written. The port has only the error of the reader.

**NEW-7. Files of laser ranging with a line of blanks, or a comment without text, end in an `ArrayIndexOutOfBoundsException`.** `CPFParser` and `CRDParser` skip empty lines. A line with three blanks has no first word, and a line with only `00` in a CPF no second one. Neither the
file nor the line is named, as they are for other lines that cannot be read. The port says that Orekit has no message for these.

**NEW-8. `CRDHeader.DataType.getDataType` has a message whose number is never filled in.** For a type that does not exist the text is "Invalid data type indicator {0} in CRD file header". It is given to `String.format`, which has other signs for its parts. It is a
`RuntimeException` and not one of Orekit. No reader in Orekit calls it, and the port has nothing like it.

**NEW-9. `UnixCompressFilter` makes up data when a file ends where the table is cleared.** After the code that clears the table, the reader skips to the next full block of codes. If the file ends before that, `getByte` says once that there is nothing more, but leaves its buffer so that the
next calls give what was in it before. The 6 bytes `1f 9d 90 61 00 02` are the letter `a` and such a code: `gzip -d` gives the one letter, Orekit the letter, a byte 2 and then zeros, of which the first 100 were looked at, and reading on ends in an `ArrayIndexOutOfBoundsException` (index 4096).
Other files that were cut off there end in "corrupted file" or are read with wrong contents. The port refuses them with an error of its own.

**NEW-10. Messages of CCSDS that lack a key are refused without the name of the file.** Run `tools/java.sh ErrorFindings`, also for the findings up to NEW-16. `CCSDS_MISSING_KEYWORD` has two parts, the key and the file. Twelve places give the key alone: one in
`CartesianCovariance`, nine in `CdmRelativeMetadata`, one in `AdditionalParameters` and one in `CdmMetadata`. An OPM whose covariance has no `CZ_Z` is refused with "missing mandatory key CZ_Z in CCSDS file {1}". The port gives the same texts.

**NEW-11. An OCM around a body that Orekit does not know is refused even if it has a `GM`.** With `CENTER_NAME = PHOBOS` and `GM = 42828.37` in its perturbations, the error is "the central body gravitational coefficient cannot be retrieved from the ODM", as it is without the `GM`.
F84 is about the same key, for orbital elements around a known body. The port gives the same error.

**NEW-12. An ACM with `NEXT_LEAP_EPOCH` but no `NEXT_LEAP_TAIMUTC` ends in a `NullPointerException`.** An OCM with the same gap is refused with "value for key NEXT_LEAP_TAIMUTC has not been initialized". The port says that Orekit has no message for it.

**NEW-13. An OCM in which a manoeuvre ends that has not begun ends in a `NullPointerException`.** With `MAN_STOP` as the first line after the metadata, neither the line nor the key is named. The port says that Orekit has no message for it.

**NEW-14. Some messages are given fewer parts than they have.** `FUNCTION_NOT_IMPLEMENTED` is "{0} is not implemented" and has no part in `GroundAtNightDetector`, `LocalOrbitalFrame` and three methods of `CR3BPMultipleShooter`. `CANNOT_PARSE_DATA` has none where `ClockOffset` and
`FieldClockOffset` get more than three coefficients. `InvalidPVProvider` of `AggregatedPVCoordinatesProvider` gives `OUT_OF_RANGE_DATE` only the date, so that the limits read "[{1}, {2}]". The places for the missing parts stay in the texts. A run shows it for `ClockOffset`, `InvalidPVProvider`
and one method of the shooter; the others were seen in the source. Where the port has these errors, they have the same texts.

**NEW-15. With derivatives, the error of a root that is not found has no dates and values.** `FieldEventState` gives `FIND_ROOT` the values of the event function as field elements. The message wants a `Number` there, which `Gradient` and the other derivatives are not (`Binary64` is one), so `MessageFormat` throws. `OrekitException`
then shows the pattern itself in every language: "{0} failed to find root between {1} (g={2,number,0.0##############E0}) and …". The same search without derivatives names the dates and the values. The port has these in its text in both cases.

**NEW-16. With derivatives, the error of two states at the same date names an object instead of the date.** `FieldHermiteInterpolator` gives `DUPLICATED_ABSCISSA_DIVISION_BY_ZERO` the field element itself, and the message shows whatever `toString()` says. `Gradient` has none of its own, so two orbits at the same date in
`FieldOrbitHermiteInterpolator` give "duplicated abscissa org.hipparchus.analysis.differentiation.Gradient@72 causes division by zero". Without derivatives the text has the number. The port has it in both cases.

## Wasted work (seen in the source, not timed separately)

- `DormandPrince853Integrator` evaluates 15 stages per attempted step. Three serve only dense output and one only the
  next step, so a rejected step needs 11, and an accepted one without dense output 12.
- `getNonInterpolatingTransform` with tides rebuilds its providers, and re-reads the IERS tables, on every call.
- `HolmesFeatherstoneAttractionModel.gradient` divides n/r once per coefficient instead of once per degree.

## Checked and found fine

`FastMath` sin, cos, tan, atan, exp, log and cbrt stay within 1 ulp of `StrictMath` on 3 million random arguments per
case. A suspected null pointer in `TODProvider.getNonInterpolatingProvider` cannot be reached: the caller checks first.
