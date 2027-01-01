# From the Java bridge to pure Rust

The port was made by comparing it with Orekit itself, bit for bit: a bridge let Java call the library, and 191 comparisons asked both the same. This file says how these comparisons became tests that
need only Rust, what the tests cover, what they do not, and how to bring the bridge back.

**State:** all 191 comparisons are recorded and pass without Java, without network and without other files. The bridge, the C interface of the library and the tools that need Java are removed.

## How it works

- While the bridge was there, `tools/record.sh <Comparison>` ran a comparison with a recorder (`Tape.java`) between Java and the library. It wrote down each call: the
  function, its arguments, all memory that it could reach, what came back, and what functions of the user answered. A tape was kept only if the comparison
  found **all bits equal to Orekit's**, so what is on a tape are results that Orekit has given too. No expected value comes from the port alone.
- What a comparison did not look at must not count as Orekit's. Each of the 784 kinds of results on the tapes was given a wrong last bit while the comparisons ran. Where nothing noticed, the result is in
  `tests/tapes/unchecked.txt`, and the tests leave it out: numbers of steps, some numbers of errors, and bytes between the fields of a row.
- `tests/replay` plays the tapes: `cargo test --profile quick --test replay`. The functions in `tests/replay/calls` take numbers and memory as they are on the tape, make the types of the library of
  them, and call its public interface. They were the C interface of the library before, and contain no mathematics.
- Numbers are compared with all their bits, zeros with their signs. Two NaN are the same, as in the comparisons with Java. Of results of which there are very many, the tape has some in full and a checksum of
  the others, which also notices one wrong bit.
- `TAPES=<folder> TAPE=<name> cargo test --test replay others` plays tapes from another folder.

### Tapes

`tests/tapes/<Comparison>Parity.tape.gz`, more of the same comparison with `-2`, `-3`, and `tests/tapes/pieces` for long pieces that several tapes share, such as files with data. Inside of gzip: how many
bytes, then by turns new bytes and copies from any distance (`unpacked` in `tests/replay/tape.rs`), then marks (`Player::play`). Made with

| | |
|---|---|
| Orekit | 14.1-SNAPSHOT, commit `456fa3608` |
| Hipparchus | 5.0 |
| Java | 25, on x86-64 |
| orekit-data | nothing of it, see below |

The comparisons ask millions of questions, so the tapes have a choice of them. Large tapes were recorded first, and the deliberate errors (below) were tried on these. Kept are the calls that show an error, one call at least for each
function with each combination of its modes, and all that these calls need. Of calls for thousands of items, those items are kept that show an error, and some others.

### Data

orekit-data has no licence file and its README names none, so nothing of it is in this repository. The comparisons were recorded with a folder like it that a script (`tools/make_test_data.py`) made from the test resources
of the same commit of Orekit, which are under the Apache License 2.0 as Orekit is. Where these end, it repeats earlier days with other dates or invents small numbers by rule: this is good for comparing two programs, not for the real
Earth. The tapes have these files inside.

`tests/tapes/casters.gz` has 405 conversations with casters (Ntrip): what the client asked, what a server on this machine answered, and what Orekit's client made of it. The test starts such a server.

## What the tests are worth

`tools/small-errors.jsonl` has 7,250 small errors, the ones that were to show that the comparisons with Java notice small errors. `tools/small-errors.py` puts them into the library and says which of them the
recorded comparisons notice. Of 6,762 that could be tried, **6,017 are noticed (89.0%) and 745 no longer are**; `PURE-RUST-MISSED.md` lists these. The other 488 are outside of functions or do not
compile in the way in which the tool switches them on, so they were not tried.

That share says too much for errors that nobody has thought of, because the calls on the tapes were chosen with the help of these same errors. An honest measure is what the tapes noticed of 2,399 errors with which they had not been chosen: **1,446, or 60%**.
(After that, calls for the others were added too.) So the recorded tests are clearly weaker than the comparisons with Java, which asked up to millions of new random questions where a tape has some hundreds. They may not notice an error that shows only in rare cases. After larger changes to the mathematics, bring the bridge back and run the comparisons.

Errors are missed because the case is too rare for 117 MB, because recording it would have taken hours, or because the error shows only in a result that the comparison with Java did not look at. Most are missed in
PropagatorEquations (55 of 70), DataSet (55 of 110), PropagatorEvent (46 of 85), OtherFrames (24 of 76), Propagator (21 of 87), FieldNumericalPropagator (21 of 61), Estimation (20 of 66), SeveralEstimation (18 of 37), DamagedFiles (18 of 135), AttitudeFlights (18 of 35), Ccsds (16 of 208), FreePartials (14 of 30), FieldOrbit (14 of 214), Event (14 of 140), PropagatorMatrices (13 of 31), FieldDsstPropagator (13 of 36), ForcePartials (12 of 82), ForceFit (12 of 26), AllParameters (12 of 58), PropagatorBuilder (11 of 88), FieldPropagator (10 of 49).

Not recorded at all are the ways that no comparison checked by itself: timings, and checks that were run only by hand with other settings (`-Dsamples=true` of `EventParity`, `-Dorekit.odd=true`, most other seeds).

## The comparisons

All are recorded and pass. 407 tapes, 117 MB with their pieces. The last column has the deliberate errors that are noticed, of those that were tried.

| Comparison | What it compares with Orekit | Tapes | Errors noticed |
|---|---|---|---|
| Aim | Impulses whose size is found from the state with Orekit's package control.heuristics | 4, 296 kB | 22 of 23 |
| AirDensity | Air density by JB2006, JB2008, DTM2000 and the exponential model | 2, 258 kB | 34 of 36 |
| AllParameters | The parameters of all forces of a propagation, by their names | 3, 146 kB | 46 of 58 |
| AlmanacFrames | The propagators from GLONASS almanacs, from Intelsat's elements and from SBAS messages with Orekit's in any frames of a tree | 1, 101 kB | 14 of 14 |
| Almanac | GLONASS almanacs, Intelsat's elements and mean elements by four theories | 2, 813 kB | 23 of 23 |
| Analytical | The Brouwer-Lyddane and Eckstein-Hechler models | 1, 107 kB | 49 of 55 |
| Atmosphere | Geodetic coordinates and air density | 3, 2,038 kB | 38 of 39 |
| AttitudeFlights | Propagations of satellites whose attitude laws work in any frame, those of `AttitudeFramesParity` | 3, 185 kB | 17 of 35 |
| AttitudeFrames | Attitude laws where the law, the satellite and whoever asks each have a frame of their own, in random trees of frames | 3, 492 kB | 36 of 44 |
| Attitude | Attitudes with their rates and accelerations | 4, 207 kB | 76 of 77 |
| BodyFrames | The frames of the Sun, the Moon and the planets | 2, 218 kB | 13 of 13 |
| Body | Positions and velocities of the Sun, the Moon and the planets | 1, 25 kB | 1 of 1 |
| BoundaryFiles | Short files with changes at a column, a date or the end of a satellite's orbit | 1, 7 kB | - |
| BuiltEstimation | Orbit determination with builders of propagators that go by formulas | 3, 82 kB | 8 of 11 |
| BurnEstimation | Orbits, dates and durations of burns, found from positions, velocities and ranges, with those of Orekit's batch least squares and extended Kalman filter | 1, 127 kB | 9 of 14 |
| BurnPartials | State transition matrices where they include the mass, start from any matrix and any columns, and with derivatives by the dates and durations of burns and by many parameters | 2, 113 kB | 26 of 35 |
| Calendar | Calendars, texts of dates, the dates of Java, intervals of time and angles in degrees, minutes and seconds | 1, 2 kB | 12 of 15 |
| CcsdsFrames | The frames that CCSDS messages name, and states, orbits, attitudes and covariances of messages in any frame | 3, 418 kB | 50 of 50 |
| Ccsds | CCSDS messages | 5, 297 kB | 192 of 208 |
| ClockParameters | Clock models whose terms are parameters with Orekit's `ClockModel`s | 2, 14 kB | 20 of 20 |
| Clocks | Clock models, plain and with derivatives, and the interpolation of their samples | 1, 358 kB | 17 of 17 |
| Collision | Probabilities of collision | 2, 1,431 kB | 21 of 21 |
| Control | Optimal control | 2, 1,085 kB | 52 of 54 |
| ControlShooting | Single shooting with several integration methods and in frames that turn: every intermediate state, the guess that comes back and the last candidate, also where the search fails | 2, 139 kB | 28 of 28 |
| Conversion | Models fitted to the states of others | 3, 19 kB | 29 of 31 |
| Correction | Corrected measurements with Orekit's modifiers each correction alone and then several in any order | 2, 860 kB | 59 of 62 |
| Covariance | Covariances carried along with orbit models with those of Orekit's StateCovarianceMatrixProvider on the same propagators | 3, 381 kB | 42 of 43 |
| CrdHistory | The weather of laser ranging at dates that are asked for one after the other, in several orders | 1, 1 kB | 1 of 1 |
| Crd | Laser ranging data read by Rust, and its records written again, with those of Orekit's CRDParser | 1, 97 kB | 13 of 14 |
| Daf | Array files of SPICE that Rust reads and writes | 1, 44 kB | 4 of 5 |
| DamagedFiles | Damaged and unfinished files, read by Orekit and like Orekit in Rust | 4, 469 kB | 117 of 135 |
| DataNames | The names by which files are found with the regular expressions of Orekit's loaders, for names like those in use and copies of them with changes | 1, 1 kB | 22 of 22 |
| Data | The files with data that Rust finds with those of Orekit, by place and content | 3, 637 kB | 10 of 10 |
| DataPlaces | Where data come from | 3, 296 kB | 23 of 25 |
| DataSet | Sets of data with Orekit's lazy contexts | 2, 910 kB | 55 of 110 |
| DelayPartials | Delays in the troposphere and ionosphere with derivatives | 2, 896 kB | 74 of 83 |
| DensityGradient | Air density with derivatives by position and date | 2, 1,212 kB | 27 of 29 |
| Displacement | The displacement of stations by solid tides and ocean loading | 1, 554 kB | 35 of 35 |
| EarthFrames | All Earth frames of the three IERS conventions and all ITRF realizations | 5, 969 kB | 59 of 62 |
| EarthModels | The troposphere of ITU-R P.834, tables of delays, the ionosphere of SSR messages and predicted solar activity | 1, 131 kB | 22 of 22 |
| Effects | Analytical propagations with small effects (AdapterPropagator with SmallManeuverAnalyticalModel and J2DifferentialEffect) and several ones after each other (AggregateBoundedPropagator over generated ephemerides) | 1, 71 kB | 27 of 29 |
| Elements | Orbital elements, and numerical propagation that integrates them | 3, 422 kB | 48 of 48 |
| EopFiles | Earth orientation from Bulletins A and B, XML and CSV files with Orekit's loaders | 2, 56 kB | 7 of 8 |
| EopPrediction | Earth orientation parameters that are predicted from the last months or years of the data (`EOPFitter`, `PredictedEOPHistory`) | 2, 28 kB | 5 of 5 |
| EphemerisFile | OEM, CPF, STK and IIRV ephemeris files | 3, 100 kB | 100 of 102 |
| EphemerisFrames | The frames that CPF, STK, IIRV and SP3 files name, and states and orbits from these files in any frame | 3, 110 kB | 23 of 23 |
| EphemerisOrder | Write DE440 in big-endian order, then visit the beginning and end repeatedly | 1, 9 kB | - |
| Escort | Impulses of chasers that events of the propagation of their target set off with Orekit's RelativeManeuver | 1, 49 kB | 9 of 10 |
| Estimation | Orbits found from simulated measurements with those that Orekit's BatchLSEstimator, KalmanEstimator, UnscentedKalmanEstimator and RtsSmoother find | 2, 216 kB | 46 of 66 |
| Event | Event detectors | 3, 87 kB | 126 of 140 |
| FieldAim | Impulses with derivatives that are given or found from an orbit, and the orbit and mass after them, with Orekit's FieldImpulseManeuver and the package control.heuristics | 2, 449 kB | 9 of 9 |
| FieldAttitude | Attitude laws at dates with derivatives, for satellites whose motion has derivatives too | 1, 473 kB | 13 of 16 |
| FieldCollision | 2D short-term encounter probability of collision methods with derivatives (`Chan1997`, `Alfriend1999`, `Alfriend1999Max`, `Laas2015`, `Alfano2005`, `Patera2005`, custom `Laas2015` limits, custom `Patera2005` integrators/limits, sq | 4, 753 kB | 50 of 51 |
| FieldControl | The adjoint equations of optimal control with derivatives (FieldCartesianAdjointDerivativesProvider and all kinds of FieldCartesianCost) with Orekit the value and every derivative, for all types of numbers and in frames of a tree | 2, 3,428 kB | 8 of 8 |
| FieldCovarianceFrames | Covariances with derivatives | 2, 779 kB | 11 of 12 |
| FieldDetector | Detectors with derivatives | 3, 461 kB | 39 of 41 |
| FieldDsstPropagator | The propagator of mean elements with derivatives | 4, 381 kB | 23 of 36 |
| FieldEncounter | Field local orbital frames (`LOFType`), encounter frames (`DefaultEncounterLOF`, `ValsecchiEncounterFrame`), `FieldStateCovariance` conversions, `FieldShortTermEncounter2DDefinition`, probabilities from encounters and probabilitie | 2, 3,040 kB | 43 of 48 |
| FieldEnvironment | Air density with derivatives by all models, the velocity of the air, and points and lines over the geoid for all types of numbers | 3, 711 kB | 52 of 54 |
| FieldForce | The accelerations by all force models, for states and dates with derivatives | 3, 508 kB | 16 of 21 |
| FieldFrame | Changes between the frames of a tree at dates with derivatives | 3, 1,283 kB | 146 of 149 |
| FieldGnssAttitude | The attitudes of navigation satellites at dates and on orbits with derivatives with Orekit the value and every derivative, for all types of numbers | 2, 523 kB | 4 of 4 |
| FieldGnssPropagator | The propagator for navigation satellites with derivatives | 2, 120 kB | 13 of 20 |
| FieldGround | What depends on where a satellite is above a body with Orekit the value and every derivative, for all types of numbers | 3, 1,296 kB | 74 of 75 |
| FieldIntelsatPropagator | The propagator for Intelsat's eleven elements with derivatives with Orekit between many frames of the Earth, with all that the comparison of the other propagators does | 2, 97 kB | 7 of 9 |
| FieldIonosphere | Delays in the ionosphere with derivatives for all types of numbers | 3, 1,448 kB | 64 of 65 |
| FieldMessage | Navigation messages and almanacs with derivatives (`FieldGnssOrbitalElements` and all that extend it) for all types of numbers | 2, 483 kB | 2 of 2 |
| FieldNumericalPropagator | Numerical propagators with derivatives | 3, 249 kB | 40 of 61 |
| FieldOfView | Fields of view bounded by great circles | 1, 51 kB | 13 of 13 |
| FieldOrbit | Coordinates and orbits with derivatives, their interpolation, and values that change at dates | 4, 3,900 kB | 200 of 214 |
| FieldParameters | Parameters whose values have derivatives with Orekit's `FieldParameterDriver`s, their lists and their sequences, as `ParametersParity` does for plain ones | 2, 2 kB | 3 of 3 |
| FieldPropagator | Propagators with derivatives | 4, 196 kB | 39 of 49 |
| FieldRelativeManeuver | Relative maneuvers with derivatives, forced trajectories, maneuver computer, and natural circumnavigation against Orekit across all `FieldKind`s, including hyperbolic and exactly circular targets, signed zeros, equal dates, refuse | 2, 839 kB | 70 of 70 |
| FieldRelativeMotion | Field relative motion (Clohessy-Wiltshire and Yamanaka-Ankersen equations, matrices, providers, and rendezvous solvers) with Orekit across all `FieldKind`s, then times providers and rendezvous against Orekit | 2, 937 kB | 36 of 36 |
| FieldSpacecraftState | States of satellites with derivatives | 3, 796 kB | 31 of 33 |
| FieldSwitching | Laws of attitude that follow each other at events which a propagation with derivatives finds itself (AttitudesSequence, AttitudesSwitcher) | 1, 372 kB | 4 of 8 |
| FieldTime | Numbers with derivatives, and dates, time scales and what is interpolated in time with such numbers, with Hipparchus and Orekit | 3, 1,636 kB | 165 of 173 |
| FieldTle | Two-line elements with derivatives and character for character | 2, 399 kB | 4 of 4 |
| FieldTlePropagator | SGP4 and SDP4 with derivatives with Orekit on orbits for each part of these models, with new elements from states on the way, with all that the comparison of the other propagators does | 4, 162 kB | 31 of 38 |
| FieldTransform | Changes of frame with derivatives | 3, 1,931 kB | 45 of 47 |
| FieldTroposphere | Delays in the troposphere with derivatives for all types of numbers | 3, 1,226 kB | 57 of 59 |
| FieldWeather | Weather with derivatives for all types of numbers | 2, 702 kB | 32 of 32 |
| FieldZonalPropagator | The models of Eckstein-Hechler and Brouwer-Lyddane with derivatives with Orekit from osculating and mean elements, with drag and without, on orbits that they allow and others, with all that the comparison of the other propagators  | 4, 167 kB | 29 of 37 |
| FlightMatrices | The matrices along analytical orbits whose state has changed with Orekit's harvesters | 1, 35 kB | 14 of 15 |
| ForceEstimation | Orbits and parameters of the less common forces, found from positions and velocities, with those of Orekit's estimators | 1, 63 kB | 11 of 16 |
| ForceFit | Orbits with random forces, engines and burns that are fitted to states, together with parameters by their names | 3, 33 kB | 14 of 26 |
| ForceParameters | Forces whose parameters change over time | 2, 55 kB | 31 of 31 |
| Force | The less common forces, one at a time and in numerical propagation | 3, 524 kB | 49 of 53 |
| ForcePartials | The derivatives of the less common forces | 4, 296 kB | 70 of 82 |
| ForcedShift | How measurements move a satellite whose elements change by other forces too | 1, 157 kB | 10 of 10 |
| FormulaPoles | Bodies that turn by any formula of the user, an own IAUPole of Orekit | 2, 2,204 kB | 13 of 13 |
| FrameFit | Fits in the frames and around the bodies of `OtherFramesParity` | 2, 50 kB | 4 of 5 |
| Frame | The exact GCRF/ITRF transform and UT1, GMST with Orekit with and without tides | 2, 214 kB | 6 of 6 |
| FrameTree | Trees of frames | 2, 1,765 kB | 59 of 68 |
| FreeEvent | Event detectors during a motion without a central body | 2, 45 kB | 13 of 14 |
| FreeForce | The less common forces, among them engines with any trigger and varying thrust, in a motion without a central body | 2, 33 kB | 9 of 16 |
| FreeManeuver | Impulses and engines in a motion without a central body | 2, 33 kB | 12 of 12 |
| FreeMotion | Motion without a central body, in the frames of all bodies, and multiple shooting there | 3, 202 kB | 34 of 37 |
| FreePartials | Derivatives with manoeuvres, less common forces and detectors in a motion without a central body | 2, 48 kB | 16 of 30 |
| Generation | Simulated measurements with those of Orekit's Generator | 3, 136 kB | 27 of 33 |
| Geometry | Fields of view, their footprints, caps around zones and gravity on reference ellipsoids | 1, 39 kB | 26 of 26 |
| GnssAttitude | The attitudes of navigation satellites with Orekit most of them near noon and midnight with the Sun close to the plane of the orbit | 1, 72 kB | 16 of 18 |
| GnssFiles | GNSS observation files and what goes with them | 3, 226 kB | 153 of 162 |
| GnssFit | The elements of navigation satellites as parameters, their search from a state, and messages fitted to states | 3, 60 kB | 19 of 21 |
| GnssMatrices | The state transition matrices of navigation satellites, the derivatives by the corrections in their messages, and those by the elements, with those of Orekit's GnssHarvester | 2, 121 kB | 16 of 16 |
| GnssMessage | Messages of RTCM 3 and of the IGS | 2, 215 kB | 22 of 22 |
| Gnss | Broadcast orbits, clocks and RINEX navigation files | 3, 210 kB | 81 of 84 |
| GnssProcessing | Integer ambiguities, cycle slips, smoothed ranges and dilution of precision | 1, 96 kB | 19 of 21 |
| GpsSubFrame | Subframes of GPS | 1, 3 kB | 10 of 10 |
| GravityFile | Gravity coefficients read by Rust and by Orekit from files in all formats at several dates | 4, 51 kB | 42 of 50 |
| Ground | Station geometry, passes, shadows and node crossings | 2, 155 kB | 4 of 4 |
| Guidance | Propagations with forces of satellites whose attitude laws follow each other (AttitudesSequence, AttitudesSwitcher), or come from tables or torque-free motion | 3, 199 kB | 43 of 50 |
| Hostile | Conversions for numbers that no other comparison gives them | 2, 275 kB | 3 of 5 |
| IersTables | Polynomials, arguments of the nutation and Poisson series read from files with Orekit's `PolynomialParser`, `FundamentalNutationArguments` and `PoissonSeriesParser` | 3, 269 kB | 36 of 36 |
| Impulse | Analytical propagations whose state changes at events | 1, 54 kB | 20 of 23 |
| InitialOrbit | First orbits from three observations | 2, 642 kB | 12 of 12 |
| Integrator | All integrators with Hipparchus' and Orekit's | 3, 68 kB | 56 of 59 |
| IntelsatField | Satellites from Intelsat's eleven elements with derivatives by any parameters with Orekit's FieldIntelsatElevenElementsPropagator | 2, 495 kB | 8 of 8 |
| Interpolation | Orbits with rates, interpolation of states and covariances, and covariances along a trajectory | 2, 408 kB | 65 of 67 |
| Interval | The intervals between checks of detectors with Orekit's factories at the states that every kind of propagator reaches, in both directions | 1, 52 kB | 13 of 13 |
| Ionosphere | Ionospheric delays | 2, 743 kB | 87 of 89 |
| Kepler | Anomalies, Keplerian elements and two-body motion | 3, 273 kB | 14 of 15 |
| LambertCorrection | `LambertDifferentialCorrector` with the port | 1, 30 kB | 13 of 14 |
| Lambert | Lambert solutions | 2, 264 kB | 17 of 18 |
| LeapFiles | Orbit files, Earth orientation and ionospheric delay across the end of 2016 | 2, 11 kB | - |
| LeastSquaresMean | Checks mean elements by least squares with SGP4 and DSST; `ConversionParity` has the other theories | 2, 34 kB | 27 of 27 |
| LocalFrames | Frames of two bodies, of stations and of the magnetic field | 1, 22 kB | 22 of 22 |
| Lof | Every local orbital frame of LOFType with Orekit with and without a known acceleration | 3, 474 kB | 21 of 21 |
| MadeFiles | Ephemerides that are made of known states (`OrekitEphemerisFile`, `OrekitAttitudeEphemerisFile`) and what can be made of SP3 files | 1, 49 kB | 5 of 5 |
| Magnetic | The magnetic field, the geoid and atmospheric refraction | 1, 308 kB | 55 of 56 |
| Maneuver | Attitudes, and numerical propagation with manoeuvres | 2, 518 kB | 12 of 16 |
| Math | Every ported math function with Hipparchus on random and special values | 3, 673 kB | 70 of 76 |
| Matrices | The state transition matrices of two-body motion, Brouwer-Lyddane and Eckstein-Hechler, and the derivatives by M2, with those of Orekit's harvesters | 1, 1,919 kB | 16 of 16 |
| MeanBatch | Orbits found by least squares with mean elements with those that Orekit's BatchLSEstimator finds with a DSSTPropagatorBuilder | 3, 249 kB | 28 of 30 |
| MeanElements | Rates of mean elements and their propagation with Orekit's DSST | 1, 39 kB | 26 of 27 |
| MeanEstimation | Mean orbits found from simulated measurements with those that Orekit's SemiAnalyticalUnscentedKalmanEstimator and SemiAnalyticalKalmanEstimator find | 1, 110 kB | 52 of 61 |
| MeanEvents | Mean elements with event detectors, impulses and other changes of the state, and with other equations beside them, with Orekit's DSST | 2, 253 kB | 16 of 20 |
| MeanForces | Mean elements and their derivatives with Orekit's DSST for drag in every atmosphere and for gravity fields that change with time | 1, 49 kB | 8 of 8 |
| MeanParameters | The parameters of all forces of Orekit's DSST with those of the port | 2, 43 kB | 29 of 29 |
| MeanPartials | Derivatives of the averaged equations and of the short-period terms with Orekit's DSST | 1, 73 kB | 35 of 38 |
| Measurement | Measurements and their derivatives | 1, 816 kB | 75 of 76 |
| MessageSettings | CCSDS messages read with other settings than the usual ones | 2, 22 kB | 9 of 9 |
| MessageStream | Messages written in Rust piece by piece, or whole from other files, with those of Orekit's streaming and ephemeris writers, byte for byte | 1, 178 kB | 19 of 20 |
| MessageTimes | Messages with dates in the rarer time systems (GMST, UT1, MET, MRT and SCLK), and with dates that count from that of a mission or from EPOCH_TZERO: what is read, and what is written of it | 3, 127 kB | 34 of 38 |
| MovingFrames | Interpolated changes of frame, moving Lagrange points and bodies turned by poles of the user | 2, 546 kB | 14 of 14 |
| MsisSettings | NRLMSISE-00 with other settings than the usual ones with Orekit with four derivatives and without | 1, 212 kB | 11 of 13 |
| NamedAmbiguity | Ambiguities as parameters, and how they are fixed at integers, with Orekit's AmbiguityCache and AmbiguitySolver | 3, 77 kB | 13 of 13 |
| NamedEstimation | The orbits of one to three satellites and the parameters of clocks of any kind, places of stations, ambiguities and delays that are found from measurements with those that Orekit's BatchLSEstimator, KalmanEstimator, UnscentedKalma | 1, 128 kB | 7 of 8 |
| NamedMeasurement | Measurements of stations and satellites that have any clock models, some of them in common | 2, 78 kB | 25 of 25 |
| Ntrip | The client for casters with Orekit's `NtripClient` | `casters.gz`, 2,368 kB | 8 of 10 |
| NumericalEvent | Event detectors in numerical propagation | 2, 57 kB | 21 of 23 |
| OcmStates | Orbits between the lines of an OCM with those of Orekit's propagators, for whole satellites and for single trajectories, in frames of a tree | 1, 100 kB | 16 of 16 |
| Orbex | ORBEX files read by Rust with those of Orekit's OrbexParser | 1, 16 kB | 2 of 4 |
| OrbitFactory | The factories of orbits | 2, 30 kB | 18 of 19 |
| OtherFrames | Numerical propagation in other frames than GCRF | 2, 110 kB | 52 of 76 |
| OtherTides | Tides by the IERS conventions of 1996 and 2003, by the caller's own Love numbers, raised by any bodies and on any body | 2, 67 kB | 15 of 16 |
| ParametersEstimation | Orbit determination with parameters that change over time | 2, 51 kB | 6 of 8 |
| Parameters | Parameters with Orekit's `ParameterDriver`s | 2, 6 kB | 33 of 34 |
| Partials | State transition matrices and derivatives with respect to parameters | 1, 52 kB | 20 of 21 |
| Propagation | Gravity accelerations and whole numerical propagations | 1, 116 kB | 22 of 22 |
| PropagatorBuilder | The builders of propagators | 4, 163 kB | 77 of 88 |
| PropagatorData | The numbers that propagators compute for each state | 2, 58 kB | 20 of 28 |
| PropagatorEquations | Numbers that are integrated beside the motion | 2, 85 kB | 15 of 70 |
| PropagatorEvent | Events through the one interface of all propagators | 2, 88 kB | 39 of 85 |
| PropagatorMatrices | State transition matrices and columns for parameters behind the interface of all propagators | 2, 66 kB | 18 of 31 |
| Propagator | The one interface of all propagators | 2, 118 kB | 66 of 87 |
| Random | Random numbers with Hipparchus's Well19937a, and errors made of normal numbers with its CorrelatedRandomVectorGenerator | 2, 48 kB | 16 of 16 |
| RelativeMotion | The motion of a chaser close to a target, its manoeuvres and the ways around the target | 2, 99 kB | 27 of 27 |
| Reuse | Revisit the two sides of a discontinuity, first by integrating and then in a stored orbit | 2, 25 kB | - |
| RinexWriter | Written RINEX files with those of Orekit, byte for byte | 4, 613 kB | 65 of 67 |
| SeveralEstimation | The orbits of up to four satellites, and now and then nine, that are found together, also from what they measure of each other and from measurements that count as one, with those that Orekit's BatchLSEstimator, KalmanEstimator, Un | 3, 236 kB | 19 of 37 |
| Shapes | Geometry on ellipsoids | 2, 285 kB | 17 of 17 |
| ShortPeriod | The factors of short-period terms that Orekit gives by their names (getCoefficients of ShortPeriodTerms and FieldShortPeriodTerms, setSelectedCoefficients of a propagator) for all averaged forces, drag and sunlight with derivative | 3, 649 kB | 13 of 14 |
| Signal | How long signals travel with the package org.orekit.signal for plain numbers and for the value and every derivative of all types of numbers | 3, 407 kB | 13 of 14 |
| Sp3 | SP3 orbits and clocks with Orekit on the files of Orekit's own tests, files joined from parts, and files written again, also from copies with other numbers, flags, accuracies and time systems | 2, 52 kB | 44 of 53 |
| StateChange | Changes of the state of analytical propagators | 2, 34 kB | 22 of 22 |
| StepHandler | What handlers see during a propagation | 2, 83 kB | 21 of 24 |
| Stored | Tables of states, the steps kept by numerical propagations, chains of these and the drift by J2 after manoeuvres | 1, 101 kB | 22 of 26 |
| Tessellation | Regions on the sphere and tiles that cover them | 2, 140 kB | 23 of 24 |
| ThreeBody | The circular restricted three-body problem | 1, 25 kB | 36 of 36 |
| Tides | The changes of the gravity field by solid and ocean tides, and numerical propagations with them | 1, 41 kB | 22 of 23 |
| TimeFiles | Leap seconds from `UTC-TAI.history`, AGI files and Bulletins A, dates from binary time codes, and the content of `.Z` files | 1, 44 kB | 21 of 21 |
| Time | Scale offsets and both calendar conversions with Java Orekit, to the attosecond | 3, 876 kB | 27 of 27 |
| TleMatrices | The state transition matrices of SGP4 and SDP4, the derivatives by B*, and those by the elements, with those of Orekit's TLEHarvester | 3, 190 kB | 18 of 18 |
| Tle | SGP4/SDP4 positions and velocities | 1, 165 kB | 66 of 67 |
| Together | Several propagators side by side (PropagatorsParallelizer, MultisatStepNormalizer) | 1, 44 kB | 5 of 7 |
| Troposphere | Tropospheric delays, mapping functions and the weather models | 2, 631 kB | 31 of 31 |
| Units | Units read and combined by Rust | 1, 79 kB | 9 of 9 |
| Utilities | Motions of frames, ways through points, trends and the normalization of gravity fields | 3, 48 kB | 41 of 43 |
| Walker | Walker constellations | 2, 190 kB | 7 of 7 |
| WindUp | Phases that antennas turn with Orekit's modifiers of wind-up | 2, 271 kB | 8 of 8 |

## Bringing the bridge back

Commit `c20abb5d0` of this repository is the last one with the bridge: `bridge/` (the comparisons and `UpstreamFindings.java`), the C interface (`tests/replay/ffi`, built with the feature `bridge`), and the tools that need Java:
`build.sh`, `quick.sh`, `java.sh`, `parity.sh`, `record.sh`, `make_test_data.py`, `cut_tape.py`, `thin_tape.py`, `check_tapes.py`, `gen_replay_table.py`, `check-small-errors.sh` and others.

To compare with a newer Orekit, or to record something new:

1. `git worktree add ../with-bridge c20abb5d0`. Its README says what it needs: JDK 25, a compiled checkout of Orekit, orekit-data, and where `tools/env.sh` looks for them.
2. For the library as it is now, copy `src` there and put these lines back into `src/lib.rs`: `#[cfg(feature = "bridge")] #[path = "../tests/replay/ffi/mod.rs"] pub mod ffi;`. Where the public interface has changed, `tests/replay/calls` shows how the
   functions call it now; those in `tests/replay/ffi` are the same with `#[unsafe(no_mangle)]` and `extern "C"`.
3. `tools/build.sh`, then `tools/parity.sh` for all comparisons or `tools/java.sh <Comparison>Parity`. With another Orekit the differences are what has changed there, or what the port still lacks.
4. For new tapes: `uv run python tools/make_test_data.py <Orekit> target/tape/data`, `tools/record.sh build`, and `FINGERPRINTS=1 QUOTA=2000000 TAPE_DATA=$PWD/target/tape/data tools/record.sh <Comparison>Parity <cases>`, with the arguments in `tests/tapes/list.txt`.
   `tools/gen_replay_table.py` writes the table of functions anew. `tools/cut_tape.py` cuts a tape: to the calls that are named in a file, or with `BESIDES=<tapes that are there>` to one of each kind that these lack. `tools/thin_tape.py` keeps some items of large calls.
5. The tape, its pieces and a new function in `tests/replay/calls` with its line in `table.rs` come here; a new comparison also gets a line in `tests/replay/main.rs`.

One thing to know: the folder of `make_test_data.py` has planets from January 1989 on, but
`AttitudeFramesParity` gives the port only those from 1990, so with some seeds it finds differences there that are none.

## Generated tables

These files in `src` were written by programs from the sources of Orekit 14.1-SNAPSHOT (`456fa3608`) and Hipparchus 5.0. They stay as they are.

| File | Written by |
|---|---|
| `math/tables.rs` | `tools/gen_fastmath_tables.py` from `FastMathLiteralArrays.java` |
| `propagation/dp853.rs`, `propagation/field/dp853.rs` | `tools/gen_dp853.py` from the integrators of Hipparchus |
| `atmosphere/tables.rs` | `tools/gen_atmosphere_tables.py` from `NRLMSISE00.java` and `HarrisPriester.java` |
| `atmosphere/dtm_tables.rs`, `troposphere/tables.rs`, `ionosphere/tables.rs` | `tools/gen_environment_tables.py` from Orekit's sources and the files in its library |
| `frames/series.rs`, `tides/tables.rs`, `displacement/tables.rs` | `GenerateSeries.java` in the former bridge (`tools/gen_series.sh`). It asks Orekit's own objects by reflection, since the order in which Orekit sums the terms comes from a Java hash map, and the last bits depend on it |
| `frames/tables.rs` | `GenerateFrameTables.java`, in the same way |

`tools/fetch-hipparchus-sources.sh <folder>` gets the sources of Hipparchus. The Python programs need only the source files, the two in Java a compiled Orekit.

## What was moved and what was left

- No calculation was only in the C interface, so none had to move to the library. One convenience is gone with it: the numerical propagation of many satellites at once on several threads, which for a user of Rust is `std::thread::scope` around
  `propagation::propagate`. Propagation by formulas and of two-line elements has such functions in the library.
- Some items of the library became public for the tests, most of them hidden in its documentation (`#[doc(hidden)]`).
- The timings in `README.md` were measured with programs of the bridge. They cannot be repeated without it.
