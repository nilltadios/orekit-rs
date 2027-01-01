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

`tools/small-errors.jsonl` has 7,250 small errors, the ones with which the comparisons themselves were tested: each was once noticed by a comparison with Java. `tools/small-errors.py` puts them into the library, and says which of them the
recorded comparisons notice. 4,100 were tried: **3,749 are noticed (91.4%), 351 no longer**. 0 cannot be switched on in this way (they are outside of functions, or do not compile like that), and 3,150 were not tried.

So the recorded tests are weaker than the comparisons with Java. They ask the same questions every time and far fewer: the comparisons asked up to millions with new random numbers, and some errors show only in one of thousands of cases.
The reasons for those that are missed: the case is rarer than what fits into 106 MB, or the recording of it would have taken hours, or the error shows only in a result that the Java comparison did not look at.
The list is in the last section.

## The comparisons

All are recorded and pass. 346 tapes, 106 MB with their pieces. The last column has the deliberate errors that are noticed, of those that were tried.

| Comparison | What it compares with Orekit | Tapes | Errors noticed |
|---|---|---|---|
| Aim | Impulses whose size is found from the state with Orekit's package control.heuristics | 3, 287 kB | 14 of 14 |
| AirDensity | Air density by JB2006, JB2008, DTM2000 and the exponential model | 2, 258 kB | 34 of 36 |
| AllParameters | The parameters of all forces of a propagation, by their names | 2, 58 kB | 10 of 13 |
| AlmanacFrames | The propagators from GLONASS almanacs, from Intelsat's elements and from SBAS messages with Orekit's in any frames of a tree | 1, 101 kB | 14 of 14 |
| Almanac | GLONASS almanacs, Intelsat's elements and mean elements by four theories | 2, 813 kB | 23 of 23 |
| Analytical | The Brouwer-Lyddane and Eckstein-Hechler models | 1, 107 kB | 49 of 55 |
| Atmosphere | Geodetic coordinates and air density | 3, 2,038 kB | 38 of 39 |
| AttitudeFlights | Propagations of satellites whose attitude laws work in any frame, those of `AttitudeFramesParity` | 2, 161 kB | 6 of 13 |
| AttitudeFrames | Attitude laws where the law, the satellite and whoever asks each have a frame of their own, in random trees of frames | 2, 313 kB | 8 of 13 |
| Attitude | Attitudes with their rates and accelerations | 3, 165 kB | 52 of 52 |
| BodyFrames | The frames of the Sun, the Moon and the planets | 2, 218 kB | 13 of 13 |
| Body | Positions and velocities of the Sun, the Moon and the planets | 1, 25 kB | 1 of 1 |
| BoundaryFiles | Short files with changes at a column, a date or the end of a satellite's orbit | 1, 7 kB | - |
| BuiltEstimation | Orbit determination with builders of propagators that go by formulas | 3, 82 kB | 8 of 11 |
| BurnEstimation | Orbits, dates and durations of burns, found from positions, velocities and ranges, with those of Orekit's batch least squares and extended Kalman filter | 1, 127 kB | 9 of 14 |
| BurnPartials | State transition matrices where they include the mass, start from any matrix and any columns, and with derivatives by the dates and durations of burns and by many parameters | 2, 113 kB | 26 of 35 |
| Calendar | Calendars, texts of dates, the dates of Java, intervals of time and angles in degrees, minutes and seconds | 1, 2 kB | 12 of 14 |
| CcsdsFrames | The frames that CCSDS messages name, and states, orbits, attitudes and covariances of messages in any frame | 2, 398 kB | 13 of 13 |
| Ccsds | CCSDS messages | 4, 247 kB | 142 of 156 |
| ClockParameters | Clock models whose terms are parameters with Orekit's `ClockModel`s | 1, 13 kB | 13 of 13 |
| Clocks | Clock models, plain and with derivatives, and the interpolation of their samples | 1, 358 kB | 17 of 17 |
| Collision | Probabilities of collision | 2, 1,431 kB | 21 of 21 |
| Control | Optimal control | 2, 1,085 kB | 52 of 54 |
| ControlShooting | Single shooting with several integration methods and in frames that turn: every intermediate state, the guess that comes back and the last candidate, also where the search fails | 2, 139 kB | 28 of 28 |
| Conversion | Models fitted to the states of others | 3, 19 kB | 29 of 31 |
| Correction | Corrected measurements with Orekit's modifiers each correction alone and then several in any order | 2, 860 kB | 59 of 62 |
| Covariance | Covariances carried along with orbit models with those of Orekit's StateCovarianceMatrixProvider on the same propagators | 2, 339 kB | 25 of 26 |
| CrdHistory | The weather of laser ranging at dates that are asked for one after the other, in several orders | 1, 1 kB | 1 of 1 |
| Crd | Laser ranging data read by Rust, and its records written again, with those of Orekit's CRDParser | 1, 97 kB | 13 of 14 |
| Daf | Array files of SPICE that Rust reads and writes | 1, 44 kB | 4 of 5 |
| DamagedFiles | Damaged and unfinished files, read by Orekit and like Orekit in Rust | 3, 170 kB | 14 of 14 |
| DataNames | The names by which files are found with the regular expressions of Orekit's loaders, for names like those in use and copies of them with changes | 1, 1 kB | 14 of 14 |
| Data | The files with data that Rust finds with those of Orekit, by place and content | 2, 557 kB | - |
| DataPlaces | Where data come from | 2, 240 kB | 14 of 14 |
| DataSet | Sets of data with Orekit's lazy contexts | 1, 570 kB | 8 of 14 |
| DelayPartials | Delays in the troposphere and ionosphere with derivatives | 2, 896 kB | 74 of 83 |
| DensityGradient | Air density with derivatives by position and date | 2, 1,212 kB | 27 of 29 |
| Displacement | The displacement of stations by solid tides and ocean loading | 1, 554 kB | 35 of 35 |
| EarthFrames | All Earth frames of the three IERS conventions and all ITRF realizations | 4, 873 kB | 50 of 56 |
| EarthModels | The troposphere of ITU-R P.834, tables of delays, the ionosphere of SSR messages and predicted solar activity | 1, 131 kB | 22 of 22 |
| Effects | Analytical propagations with small effects (AdapterPropagator with SmallManeuverAnalyticalModel and J2DifferentialEffect) and several ones after each other (AggregateBoundedPropagator over generated ephemerides) | 1, 71 kB | 27 of 29 |
| Elements | Orbital elements, and numerical propagation that integrates them | 3, 422 kB | 48 of 48 |
| EopFiles | Earth orientation from Bulletins A and B, XML and CSV files with Orekit's loaders | 2, 56 kB | 7 of 8 |
| EopPrediction | Earth orientation parameters that are predicted from the last months or years of the data (`EOPFitter`, `PredictedEOPHistory`) | 2, 28 kB | 5 of 5 |
| EphemerisFile | OEM, CPF, STK and IIRV ephemeris files | 2, 87 kB | 91 of 92 |
| EphemerisFrames | The frames that CPF, STK, IIRV and SP3 files name, and states and orbits from these files in any frame | 2, 98 kB | 14 of 14 |
| EphemerisOrder | Write DE440 in big-endian order, then visit the beginning and end repeatedly | 1, 9 kB | - |
| Escort | Impulses of chasers that events of the propagation of their target set off with Orekit's RelativeManeuver | 1, 49 kB | 9 of 10 |
| Estimation | Orbits found from simulated measurements with those that Orekit's BatchLSEstimator, KalmanEstimator, UnscentedKalmanEstimator and RtsSmoother find | 1, 202 kB | 45 of 65 |
| Event | Event detectors | 2, 74 kB | 103 of 113 |
| FieldAim | Impulses with derivatives that are given or found from an orbit, and the orbit and mass after them, with Orekit's FieldImpulseManeuver and the package control.heuristics | 2, 449 kB | 9 of 9 |
| FieldAttitude | Attitude laws at dates with derivatives, for satellites whose motion has derivatives too | 1, 473 kB | 12 of 14 |
| FieldCollision | 2D short-term encounter probability of collision methods with derivatives (`Chan1997`, `Alfriend1999`, `Alfriend1999Max`, `Laas2015`, `Alfano2005`, `Patera2005`, custom `Laas2015` limits, custom `Patera2005` integrators/limits, sq | 3, 360 kB | 14 of 14 |
| FieldControl | The adjoint equations of optimal control with derivatives (FieldCartesianAdjointDerivativesProvider and all kinds of FieldCartesianCost) with Orekit the value and every derivative, for all types of numbers and in frames of a tree | 2, 3,428 kB | 8 of 8 |
| FieldCovarianceFrames | Covariances with derivatives | 2, 779 kB | 11 of 12 |
| FieldDetector | Detectors with derivatives | 2, 362 kB | 14 of 14 |
| FieldDsstPropagator | The propagator of mean elements with derivatives | 3, 186 kB | 9 of 14 |
| FieldEncounter | Field local orbital frames (`LOFType`), encounter frames (`DefaultEncounterLOF`, `ValsecchiEncounterFrame`), `FieldStateCovariance` conversions, `FieldShortTermEncounter2DDefinition`, probabilities from encounters and probabilitie | 2, 3,040 kB | 13 of 14 |
| FieldEnvironment | Air density with derivatives by all models, the velocity of the air, and points and lines over the geoid for all types of numbers | 2, 314 kB | 13 of 13 |
| FieldForce | The accelerations by all force models, for states and dates with derivatives | 2, 490 kB | 11 of 14 |
| FieldFrame | Changes between the frames of a tree at dates with derivatives | 2, 927 kB | 14 of 14 |
| FieldGnssAttitude | The attitudes of navigation satellites at dates and on orbits with derivatives with Orekit the value and every derivative, for all types of numbers | 2, 523 kB | 4 of 4 |
| FieldGnssPropagator | The propagator for navigation satellites with derivatives | 2, 120 kB | 6 of 12 |
| FieldGround | What depends on where a satellite is above a body with Orekit the value and every derivative, for all types of numbers | 2, 1,268 kB | 14 of 14 |
| FieldIntelsatPropagator | The propagator for Intelsat's eleven elements with derivatives with Orekit between many frames of the Earth, with all that the comparison of the other propagators does | 2, 97 kB | 7 of 9 |
| FieldIonosphere | Delays in the ionosphere with derivatives for all types of numbers | 2, 1,021 kB | 14 of 14 |
| FieldMessage | Navigation messages and almanacs with derivatives (`FieldGnssOrbitalElements` and all that extend it) for all types of numbers | 2, 483 kB | 2 of 2 |
| FieldNumericalPropagator | Numerical propagators with derivatives | 2, 125 kB | 10 of 14 |
| FieldOfView | Fields of view bounded by great circles | 1, 51 kB | 13 of 13 |
| FieldOrbit | Coordinates and orbits with derivatives, their interpolation, and values that change at dates | 3, 3,778 kB | 13 of 13 |
| FieldParameters | Parameters whose values have derivatives with Orekit's `FieldParameterDriver`s, their lists and their sequences, as `ParametersParity` does for plain ones | 2, 2 kB | 3 of 3 |
| FieldPropagator | Propagators with derivatives | 3, 173 kB | 13 of 13 |
| FieldRelativeManeuver | Relative maneuvers with derivatives, forced trajectories, maneuver computer, and natural circumnavigation against Orekit across all `FieldKind`s, including hyperbolic and exactly circular targets, signed zeros, equal dates, refuse | 2, 839 kB | 14 of 14 |
| FieldRelativeMotion | Field relative motion (Clohessy-Wiltshire and Yamanaka-Ankersen equations, matrices, providers, and rendezvous solvers) with Orekit across all `FieldKind`s, then times providers and rendezvous against Orekit | 2, 937 kB | 14 of 14 |
| FieldSpacecraftState | States of satellites with derivatives | 2, 787 kB | 13 of 13 |
| FieldSwitching | Laws of attitude that follow each other at events which a propagation with derivatives finds itself (AttitudesSequence, AttitudesSwitcher) | 1, 372 kB | 4 of 8 |
| FieldTime | Numbers with derivatives, and dates, time scales and what is interpolated in time with such numbers, with Hipparchus and Orekit | 2, 1,280 kB | 13 of 13 |
| FieldTle | Two-line elements with derivatives and character for character | 2, 399 kB | 4 of 4 |
| FieldTlePropagator | SGP4 and SDP4 with derivatives with Orekit on orbits for each part of these models, with new elements from states on the way, with all that the comparison of the other propagators does | 3, 107 kB | 12 of 14 |
| FieldTransform | Changes of frame with derivatives | 2, 1,755 kB | 13 of 13 |
| FieldTroposphere | Delays in the troposphere with derivatives for all types of numbers | 2, 646 kB | 14 of 14 |
| FieldWeather | Weather with derivatives for all types of numbers | 2, 702 kB | 14 of 14 |
| FieldZonalPropagator | The models of Eckstein-Hechler and Brouwer-Lyddane with derivatives with Orekit from osculating and mean elements, with drag and without, on orbits that they allow and others, with all that the comparison of the other propagators  | 3, 118 kB | 9 of 12 |
| FlightMatrices | The matrices along analytical orbits whose state has changed with Orekit's harvesters | 1, 35 kB | 14 of 15 |
| ForceEstimation | Orbits and parameters of the less common forces, found from positions and velocities, with those of Orekit's estimators | 1, 63 kB | 11 of 16 |
| ForceFit | Orbits with random forces, engines and burns that are fitted to states, together with parameters by their names | 2, 23 kB | 8 of 13 |
| ForceParameters | Forces whose parameters change over time | 1, 41 kB | 14 of 14 |
| Force | The less common forces, one at a time and in numerical propagation | 3, 524 kB | 49 of 53 |
| ForcePartials | The derivatives of the less common forces | 3, 269 kB | 53 of 60 |
| ForcedShift | How measurements move a satellite whose elements change by other forces too | 1, 157 kB | 10 of 10 |
| FormulaPoles | Bodies that turn by any formula of the user, an own IAUPole of Orekit | 2, 2,204 kB | 13 of 13 |
| FrameFit | Fits in the frames and around the bodies of `OtherFramesParity` | 2, 50 kB | 4 of 5 |
| Frame | The exact GCRF/ITRF transform and UT1, GMST with Orekit with and without tides | 2, 214 kB | 6 of 6 |
| FrameTree | Trees of frames | 2, 1,765 kB | 13 of 13 |
| FreeEvent | Event detectors during a motion without a central body | 2, 45 kB | 13 of 14 |
| FreeForce | The less common forces, among them engines with any trigger and varying thrust, in a motion without a central body | 2, 33 kB | 9 of 16 |
| FreeManeuver | Impulses and engines in a motion without a central body | 2, 33 kB | 12 of 12 |
| FreeMotion | Motion without a central body, in the frames of all bodies, and multiple shooting there | 3, 202 kB | 34 of 37 |
| FreePartials | Derivatives with manoeuvres, less common forces and detectors in a motion without a central body | 2, 48 kB | 16 of 30 |
| Generation | Simulated measurements with those of Orekit's Generator | 2, 120 kB | - |
| Geometry | Fields of view, their footprints, caps around zones and gravity on reference ellipsoids | 1, 39 kB | 26 of 26 |
| GnssAttitude | The attitudes of navigation satellites with Orekit most of them near noon and midnight with the Sun close to the plane of the orbit | 1, 72 kB | 16 of 18 |
| GnssFiles | GNSS observation files and what goes with them | 2, 214 kB | - |
| GnssFit | The elements of navigation satellites as parameters, their search from a state, and messages fitted to states | 3, 60 kB | 19 of 21 |
| GnssMatrices | The state transition matrices of navigation satellites, the derivatives by the corrections in their messages, and those by the elements, with those of Orekit's GnssHarvester | 2, 121 kB | 16 of 16 |
| GnssMessage | Messages of RTCM 3 and of the IGS | 2, 215 kB | 22 of 22 |
| Gnss | Broadcast orbits, clocks and RINEX navigation files | 3, 210 kB | 81 of 84 |
| GnssProcessing | Integer ambiguities, cycle slips, smoothed ranges and dilution of precision | 1, 96 kB | 19 of 21 |
| GpsSubFrame | Subframes of GPS | 1, 3 kB | 10 of 10 |
| GravityFile | Gravity coefficients read by Rust and by Orekit from files in all formats at several dates | 3, 27 kB | 25 of 33 |
| Ground | Station geometry, passes, shadows and node crossings | 2, 155 kB | - |
| Guidance | Propagations with forces of satellites whose attitude laws follow each other (AttitudesSequence, AttitudesSwitcher), or come from tables or torque-free motion | 2, 162 kB | 10 of 13 |
| Hostile | Conversions for numbers that no other comparison gives them | 2, 275 kB | 3 of 5 |
| IersTables | Polynomials, arguments of the nutation and Poisson series read from files with Orekit's `PolynomialParser`, `FundamentalNutationArguments` and `PoissonSeriesParser` | 2, 254 kB | 13 of 13 |
| Impulse | Analytical propagations whose state changes at events | 1, 54 kB | 20 of 23 |
| InitialOrbit | First orbits from three observations | 2, 642 kB | 12 of 12 |
| Integrator | All integrators with Hipparchus' and Orekit's | 2, 42 kB | 13 of 14 |
| IntelsatField | Satellites from Intelsat's eleven elements with derivatives by any parameters with Orekit's FieldIntelsatElevenElementsPropagator | 2, 495 kB | 8 of 8 |
| Interpolation | Orbits with rates, interpolation of states and covariances, and covariances along a trajectory | 2, 408 kB | 60 of 62 |
| Interval | The intervals between checks of detectors with Orekit's factories at the states that every kind of propagator reaches, in both directions | 1, 52 kB | 13 of 13 |
| Ionosphere | Ionospheric delays | 2, 743 kB | 87 of 89 |
| Kepler | Anomalies, Keplerian elements and two-body motion | 3, 273 kB | 14 of 15 |
| LambertCorrection | `LambertDifferentialCorrector` with the port | 1, 30 kB | 13 of 14 |
| Lambert | Lambert solutions | 2, 264 kB | 17 of 18 |
| LeapFiles | Orbit files, Earth orientation and ionospheric delay across the end of 2016 | 2, 11 kB | - |
| LeastSquaresMean | Checks mean elements by least squares with SGP4 and DSST; `ConversionParity` has the other theories | 2, 34 kB | 27 of 27 |
| LocalFrames | Frames of two bodies, of stations and of the magnetic field | 1, 22 kB | 22 of 22 |
| Lof | Every local orbital frame of LOFType with Orekit with and without a known acceleration | 3, 474 kB | 19 of 19 |
| MadeFiles | Ephemerides that are made of known states (`OrekitEphemerisFile`, `OrekitAttitudeEphemerisFile`) and what can be made of SP3 files | 1, 49 kB | 5 of 5 |
| Magnetic | The magnetic field, the geoid and atmospheric refraction | 1, 308 kB | 55 of 56 |
| Maneuver | Attitudes, and numerical propagation with manoeuvres | 2, 518 kB | 12 of 16 |
| Math | Every ported math function with Hipparchus on random and special values | 3, 673 kB | 70 of 76 |
| Matrices | The state transition matrices of two-body motion, Brouwer-Lyddane and Eckstein-Hechler, and the derivatives by M2, with those of Orekit's harvesters | 1, 1,919 kB | 16 of 16 |
| MeanBatch | Orbits found by least squares with mean elements with those that Orekit's BatchLSEstimator finds with a DSSTPropagatorBuilder | 3, 249 kB | 28 of 30 |
| MeanElements | Rates of mean elements and their propagation with Orekit's DSST | 1, 39 kB | 26 of 27 |
| MeanEstimation | Mean orbits found from simulated measurements with those that Orekit's SemiAnalyticalUnscentedKalmanEstimator and SemiAnalyticalKalmanEstimator find | 1, 110 kB | 52 of 61 |
| MeanEvents | Mean elements with event detectors, impulses and other changes of the state, and with other equations beside them, with Orekit's DSST | 2, 253 kB | 15 of 19 |
| MeanForces | Mean elements and their derivatives with Orekit's DSST for drag in every atmosphere and for gravity fields that change with time | 1, 49 kB | 8 of 8 |
| MeanParameters | The parameters of all forces of Orekit's DSST with those of the port | 1, 24 kB | 14 of 14 |
| MeanPartials | Derivatives of the averaged equations and of the short-period terms with Orekit's DSST | 1, 73 kB | 35 of 38 |
| Measurement | Measurements and their derivatives | 1, 816 kB | 75 of 76 |
| MessageSettings | CCSDS messages read with other settings than the usual ones | 2, 22 kB | 9 of 9 |
| MessageStream | Messages written in Rust piece by piece, or whole from other files, with those of Orekit's streaming and ephemeris writers, byte for byte | 1, 178 kB | 19 of 20 |
| MessageTimes | Messages with dates in the rarer time systems (GMST, UT1, MET, MRT and SCLK), and with dates that count from that of a mission or from EPOCH_TZERO: what is read, and what is written of it | 2, 103 kB | 13 of 14 |
| MovingFrames | Interpolated changes of frame, moving Lagrange points and bodies turned by poles of the user | 2, 546 kB | 14 of 14 |
| MsisSettings | NRLMSISE-00 with other settings than the usual ones with Orekit with four derivatives and without | 1, 212 kB | 11 of 13 |
| NamedAmbiguity | Ambiguities as parameters, and how they are fixed at integers, with Orekit's AmbiguityCache and AmbiguitySolver | 3, 77 kB | 13 of 13 |
| NamedEstimation | The orbits of one to three satellites and the parameters of clocks of any kind, places of stations, ambiguities and delays that are found from measurements with those that Orekit's BatchLSEstimator, KalmanEstimator, UnscentedKalma | 1, 128 kB | 7 of 8 |
| NamedMeasurement | Measurements of stations and satellites that have any clock models, some of them in common | 1, 65 kB | 14 of 14 |
| Ntrip | The client for casters with Orekit's `NtripClient` | `casters.gz`, 2,368 kB | - |
| NumericalEvent | Event detectors in numerical propagation | 2, 57 kB | 20 of 22 |
| OcmStates | Orbits between the lines of an OCM with those of Orekit's propagators, for whole satellites and for single trajectories, in frames of a tree | 1, 100 kB | 14 of 14 |
| Orbex | ORBEX files read by Rust with those of Orekit's OrbexParser | 1, 16 kB | 2 of 4 |
| OrbitFactory | The factories of orbits | 1, 20 kB | 13 of 14 |
| OtherFrames | Numerical propagation in other frames than GCRF | 1, 74 kB | 8 of 12 |
| OtherTides | Tides by the IERS conventions of 1996 and 2003, by the caller's own Love numbers, raised by any bodies and on any body | 2, 67 kB | 15 of 16 |
| ParametersEstimation | Orbit determination with parameters that change over time | 2, 51 kB | 6 of 8 |
| Parameters | Parameters with Orekit's `ParameterDriver`s | 1, 3 kB | 13 of 13 |
| Partials | State transition matrices and derivatives with respect to parameters | 1, 52 kB | 20 of 21 |
| Propagation | Gravity accelerations and whole numerical propagations | 1, 116 kB | 22 of 22 |
| PropagatorBuilder | The builders of propagators | 3, 86 kB | 8 of 14 |
| PropagatorData | The numbers that propagators compute for each state | 1, 48 kB | 11 of 13 |
| PropagatorEquations | Numbers that are integrated beside the motion | 1, 54 kB | 5 of 13 |
| PropagatorEvent | Events through the one interface of all propagators | 1, 45 kB | 3 of 13 |
| PropagatorMatrices | State transition matrices and columns for parameters behind the interface of all propagators | 1, 54 kB | 7 of 14 |
| Propagator | The one interface of all propagators | 1, 72 kB | 11 of 14 |
| Random | Random numbers with Hipparchus's Well19937a, and errors made of normal numbers with its CorrelatedRandomVectorGenerator | 1, 48 kB | 14 of 14 |
| RelativeMotion | The motion of a chaser close to a target, its manoeuvres and the ways around the target | 2, 99 kB | 27 of 27 |
| Reuse | Revisit the two sides of a discontinuity, first by integrating and then in a stored orbit | 2, 25 kB | - |
| RinexWriter | Written RINEX files with those of Orekit, byte for byte | 3, 604 kB | - |
| SeveralEstimation | The orbits of up to four satellites, and now and then nine, that are found together, also from what they measure of each other and from measurements that count as one, with those that Orekit's BatchLSEstimator, KalmanEstimator, Un | 2, 213 kB | 8 of 13 |
| Shapes | Geometry on ellipsoids | 2, 285 kB | 17 of 17 |
| ShortPeriod | The factors of short-period terms that Orekit gives by their names (getCoefficients of ShortPeriodTerms and FieldShortPeriodTerms, setSelectedCoefficients of a propagator) for all averaged forces, drag and sunlight with derivative | 3, 649 kB | 13 of 14 |
| Signal | How long signals travel with the package org.orekit.signal for plain numbers and for the value and every derivative of all types of numbers | 2, 368 kB | 12 of 12 |
| Sp3 | SP3 orbits and clocks with Orekit on the files of Orekit's own tests, files joined from parts, and files written again, also from copies with other numbers, flags, accuracies and time systems | 2, 52 kB | 44 of 53 |
| StateChange | Changes of the state of analytical propagators | 2, 34 kB | 22 of 22 |
| StepHandler | What handlers see during a propagation | 1, 68 kB | 12 of 13 |
| Stored | Tables of states, the steps kept by numerical propagations, chains of these and the drift by J2 after manoeuvres | 1, 101 kB | 22 of 26 |
| Tessellation | Regions on the sphere and tiles that cover them | 2, 140 kB | 22 of 23 |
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

## Errors that are no longer noticed

By comparison and file, with the text that is replaced. `tools/small-errors.py <Comparison>` shows the new text too.

- **AirDensity** (2): `atmosphere/weather.rs` `+ (utc.offset_from_tai(date) - utc.offset_from_tai(day.date))`; `atmosphere/jacchia_bowman.rs` `if km <= 105.0 { ln[5] = ln[4] - 25.0; }`
- **AllParameters** (3): `forces/mod.rs` `Self { named: true, ..self }`; `estimation/filter.rs` `state[c] = again(state[c], i);`; `s/replay/calls/forces.rs` `self.more(ctx)?.by_name()`
- **Analytical** (6): `analytical/dual.rs` `* (inv * inv) }`; `analytical/eckstein_hechler.rs` `if shift.abs() <= 1.0e-11 { return Ok(x); }`; `analytical/brouwer_lyddane.rs` `(5.0 - 3.0 * n2) * (3.0 - 7.0 * ci2)`; `analytical/brouwer_lyddane.rs` `term *= square * (1.0 / (d * (d + 1.0)));`; `analytical/eckstein_hechler.rs` `- 175.0 * q * g6 * s2 * (1.0`; `analytical/eckstein_hechler.rs` `qe * 21.0 / 80.0 * s4`
- **Atmosphere** (1): `atmosphere/weather.rs` `("BEGIN MONTHLY_FIT", &mut *predicted)`
- **AttitudeFlights** (7): `propagation/mod.rs` `acceleration: slope.map_or(Vector3::ZERO,`; `events/flying.rs` `dates.dedup();`; `analytical/flight.rs` `below: self.start, effects`; `events/flying.rs` `(i + 1, l.clone())`; `attitude/guidance.rs` `Phase::Turn(_) => Some(self.motion(date, course, world)?.rotation),`; `frames/interpolated.rs` `// there are no samples up to such a date if !date.is_finite() { retu`; `events/flying.rs` `if law.is_some() && course.flight.has_effects() && !course.remembers &`
- **AttitudeFrames** (5): `attitude/framed/looks.rs` `look.from_ground() && self.inertial != self.ground`; `attitude/framed/looks.rs` `self.axes[0].cross(self.axes[1]) != Vector3::ZERO &&`; `gnss/attitude.rs` `if aside == Vector3::ZERO { lost.set(true); }`; `ellipsoid/field.rs` `if p.latitude.value() > FRAC_PI_2 {`; `frames/interpolated.rs` `(t.shifted(dt), f.shifted(dt))`
- **BuiltEstimation** (3): `estimation/built.rs` `if step.forward() { date > end } else { date <= end }`; `estimation/built.rs` `self.builder.mass = state.mass;`; `estimation/built.rs` `self.builder.set_numbers(&self.builder.numbers()).map_err(|_| Unfit::S`
- **BurnEstimation** (5): `propagation/partials/mod.rs` `Course::<N>::new(&calm, parameters, start, state, steps)`; `propagation/partials/whole.rs` `if k + 1 < ends.len() { &calm } else { forces }`; `propagation/partials/mod.rs` `motion.work.turning = true;`; `estimation/filter.rs` `self.timings.set(k, s.model.parameters, &places.coefficients(k, &value`; `propagation/partials/whole.rs` `&& !(before && f.t == t)`
- **BurnPartials** (9): `propagation/partials/whole.rs` `if forward { f.t <= t &&`; `propagation/partials/whole.rs` `&& (has(Limit::Median) || has(Limit::Duration))`; `propagation/partials/whole.rs` `m.forces.iter().position(which)`; `propagation/partials/whole.rs` `motion.work.turning = true;`; `s/replay/calls/mod.rs` `&& (given.is_none() || result.is_ok())`; `propagation/partials/forces.rs` `if e.has(force, *p) { self.flow[k]`; `propagation/maneuvers.rs` `if whole && plain =>`; `propagation/ode.rs` `self.y1[..controlled].iter()`; `propagation/partials/forces.rs` `if e.has(force, *p) { self.flow[k]`
- **Calendar** (2): `time/text.rs` `if whole % 86400 < 0 || fraction < 0 { return None; }`; `time/offset.rs` `x.wrapping_mul(10).wrapping_add((b - b'0') as i32)`
- **Ccsds** (14): `ccsds/names.rs` `if (88..100).contains(&year) { year + 1900 }`; `ccsds/aem.rs` `(false, false) => start <= old`; `ccsds/cdm.rs` `v.iter().all(|x| !x.is_nan())`; `ccsds/write.rs` `matches!(block.table.keys[i].kind, Type::Vector("1")) => {`; `ccsds/token.rs` `let content = before.trim_end_matches([' ', '\t']);`; `ccsds/xml.rs` `raw.replace("\r\n", "\n").replace('\r', "\n").into()`; `ccsds/block.rs` `let (row, column) = (i.max(j), i.min(j));`; `ccsds/block.rs` `c.is_ascii_alphanumeric() || c == b'-' || c == b'_');`; `ccsds/block.rs` `"yes" | "true" => true, "no" | "false" => false`; `ccsds/ndm.rs` `|| !ndm.messages.is_empty() { return`; `ccsds/ndm.rs` `&& ROOTS.contains(&name)`; `ccsds/tdm.rs` `(self.kinds, self.epochs, self.values) = Default::default();`; `ccsds/aem.rs` `if self.metadata.require(&["REF_FRAME_A", "REF_FRAME_B"]).is_err() { r`; `ccsds/aem.rs` `None if rate => return Ok(true),`
- **Control** (2): `control/mod.rs` `if a.0[0].value().is_nan() { a.0[0] } else { T::ZERO }`; `control/shooting.rs` `Ok(y)`
- **Conversion** (2): `math/levenberg_marquardt.rs` `sum.abs() / (triangle.norms[pj] * current_cost)`; `math/levenberg_marquardt.rs` `if s > longest { (next, longest) = (i, s); }`
- **Correction** (3): `measurements/correction.rs` `Kind::ArrivalTime { .. } | Kind::TurnAroundRange { .. }`; `ionosphere/klobuchar.rs` `((turns + 0.11) / 0.0137).inverse()`; `measurements/correction/atmosphere.rs` `s[k] = within(at, station.limits.shift[k])`
- **Covariance** (1): `covariance/frames.rs` `if turns && from != Variables::Cartesian { return None; }`
- **Crd** (1): `crd.rs` `None => self.configuration.iter().find(|c| c.kind == 0) }`
- **Daf** (1): `daf.rs` `sum::<usize>().div_ceil(NUMBERS))`
- **DataSet** (6): `propagation/icgem/limited.rs` `fill(i, &mut varying.parts[part].base);`; `data.rs` `return Err(Stop::Enough); }`; `bodies/files.rs` `start <= to && from.since(start) <= self.duration + 0.001`; `bodies/files.rs` `file.reads(around(date)[1]) > k &&`; `bodies/files.rs` `if why.is_some() && !cut`; `propagation/icgem/formats.rs` `.is_some_and(|before| !is_free(before))`
- **DelayPartials** (9): `geodetic.rs` `k(a * a / (a * g))`; `geodetic.rs` `k(a * a * (g * g) / a)`; `geodetic.rs` `a > b + 27`; `geodetic.rs` `if r.value() <= THRESHOLD * z.value().abs() {`; `troposphere/source.rs` `h * G::constant(dry)`; `troposphere/weather.rs` `33.93711047 + t.inverse() * -6343.1645`; `troposphere/source.rs` `table.field_zenith(a.point.altitude).and_then(|_| table.field_slant(a.`; `geodetic.rs` `longitude.v += PI;`; `ionosphere/nequick/partials.rs` `!galileo || h.value() >= 100.0`
- **DensityGradient** (2): `atmosphere/gradient/jacchia_bowman.rs` `let below = if km.value() < 500.0`; `atmosphere/gradient/msis.rs` `if ground.value() < ZN2[0] {`
- **EarthFrames** (6): `frames/eop.rs` `if e.ut1_utc - first > 0.9 {`; `frames/eop.rs` `if e.date.shifted(-1.0) <= date`; `frames/eop.rs` `if before_leap { dut } else { dut + 1.0 }`; `frames/eop.rs` `if e.lod.is_nan() { e.lod = -JULIAN_DAY * ut1; }`; `frames/eop.rs` `.map(|[a, _, b, _]| [a, b])`; `frames/eop_c04.rs` `"08" => ItrfVersion::I2008`
- **Effects** (2): `events/scene.rs` `g.is_nan() && !self.at.p.x.is_nan()`; `events/flying.rs` `scene.attitude.is_defined(p, v)`
- **EopFiles** (1): `frames/eop.rs` `[(134..154, 16..55), (154..165, 57..78), (165..185, 95..134)]`
- **EphemerisFile** (1): `ephemeris/iirv.rs` `if x >= 0.0 || n == 0 { " " }`
- **Escort** (1): `relative/mod.rs` `1.0 + self.open * cos(anomaly) <= 0.0`
- **Estimation** (20): `estimation/batch.rs` `let mut columns = transposed(&inverse);`; `estimation/batch.rs` `let large = columns[0].len() * columns.len() > 4096;`; `estimation.rs` `o.bias[..o.quantity.width()].iter().flatten().nth(j) == Some(&other)`; `estimation/unscented.rs` `numbers.is_outlier(&last, self.count + 1, None)`; `estimation/unscented.rs` `state[6] = ends[k][6];`; `propagation/maneuvers.rs` `nominal: thrust, ..self }`; `estimation.rs` `clock: self.clock.changed(0, now)`; `estimation.rs` `sender.clock.changed(3, now)`; `measurements/correction/links.rs` `i == first + AMBIGUITY {`; `estimation.rs` `if value < least { least } else`; `estimation.rs` `if value > most { most } else`; `estimation.rs` `self.numbers.iter().find(|n| n.0 == other)`; `measurements.rs` `{ emitter: emitter.changed(9, 22, now) }, Kind::BistaticRangeRate`; `measurements.rs` `if offset == self.offset { other } else { other.with_offset(offset) }`; `measurements.rs` `Kind::Phase { wavelength, ambiguity: now.of(AMBIGUITY, ambiguity) }`; `troposphere/delays.rs` `((sine + 0.01) * lift(a)`; `estimation/noise.rs` `row[i] = variance(i)`; `measurements.rs` `self.with_clock(self.clock.changed(first, now)).on_shifted_earth(shift`; `measurements.rs` `{ emitter: emitter.changed(9, 22, now) }, Kind::BistaticRangeRate`; `estimation.rs` `o.found.iter().rposition(`
- **Event** (10): `propagation/sunlight.rs` `if d.value() >= 0.0 { d + root }`; `refraction.rs` `e > -2.0 && e < 89.89`; `events/live.rs` `let up = before >= 0.0;`; `events/measures.rs` `if dot.v >= 0.0 { rate } else { -rate }`; `events/handlers.rs` `(true, false) if restart(false)`; `events/driven.rs` `Stop => [(Median, 0.5 * delta), (Duration, delta)]`; `events/driven.rs` `let mut dates = vec![self.start, self.stop];`; `events/driven.rs` `threshold: 1.0e-10`; `math/sphere/boundary.rs` `if parts().any(|a| holds`; `math/sphere/outline.rs` `self.edges[previous].length += self.edges[next].length;`
- **FieldAttitude** (2): `math/field_elliptic.rs` `x * carlson(T::ONE, -T::ONE * x2 + 1.0, -self.m * x2 + 1.0)`; `attitude/framed/field.rs` `Ok(StampedPlace { at: seen.at,`
- **FieldCovarianceFrames** (1): `covariance/field.rs` `(Local(a), Local(b)) if a == b => (*covariance, to),`
- **FieldDsstPropagator** (5): `propagation/field/ode.rs` `let started = if begun { Ok(()) }`; `dsst.rs` `/ (a2.square() * eta);`; `propagation/field/numerical.rs` `if !self.seen.is_empty() { self.here(at)?; }`; `propagation/field/dsst.rs` `let now = t.angles();`; `propagation/field/dsst.rs` `e, ..Auxiliary::new([a, k, h, q, p, longitude])`
- **FieldEncounter** (1): `lof/field.rs` `if are_zero(&place.acceleration.0) {`
- **FieldForce** (3): `propagation/field/forces/gravity.rs` `sum = Some(sum.map_or(a, |sum| sum + a));`; `propagation/field/forces/gravity.rs` `turn.rotation.apply(origin.acceleration) - own`; `propagation/field/forces/craft.rs` `let across = along * (-2.0 * panel.area)`
- **FieldGnssPropagator** (6): `propagation/field/gnss.rs` `while t.value() > 0.5 * cycle { t = t - cycle; }`; `propagation/field/gnss.rs` `(elements[0] * (-elements[1] + 1.0)).value() < 0.0`; `propagation/field/gnss.rs` `let size = Real::abs(a);`; `propagation/field/gnss.rs` `self.mass = state.mass;`; `propagation/field/formula.rs` `Arc::clone(&self.original.as_deref().unwrap_or(&self.common).law)`; `propagation/field/gnss.rs` `Variables::Keplerian(Anomaly::Eccentric), place`
- **FieldIntelsatPropagator** (2): `propagation/field/intelsat.rs` `/ 86400.0;`; `propagation/field/intelsat.rs` `((lat_c * lat_c - lat_s * lat_s) * 0.5)`
- **FieldNumericalPropagator** (4): `propagation/field/ode.rs` `if control.absolute.len() != control.relative.len() ||`; `propagation/maneuvers.rs` `Some(c) if c.0 == date => c.1 = on, _ => self.changes.insert(i, (date,`; `propagation/field/numerical.rs` `for live in &mut self.live { live.restart(forward); }`; `propagation/field/ode.rs` `problem.restart(&here, (end - here.t).value() >= 0.0)?;`
- **FieldSwitching** (4): `attitude/framed/following.rs` `relay.transition.is_none().then(||`; `attitude/framed/switching.rs` `if let Phase::Slew(slew) = &spans[here].1 { slew.range[1] } else { sta`; `attitude/framed/field.rs` `&self.laws()[slew.laws[usize::from(slew.forward)]]`; `attitude/framed/switching.rs` `if k > 0 && matches!(spans[k].1, Phase::Slew(_)) { spans[k - 1].0 } el`
- **FieldTlePropagator** (2): `tle/field.rs` `e.value() > MAX_E`; `tle/field.rs` `k[3] == 0.0 { sum }`
- **FieldZonalPropagator** (3): `propagation/field/eckstein_hechler.rs` `let s6 = s2 * s4;`; `propagation/field/zonal.rs` `&Zonal { mu: mu.value(), ..*field }, m2.value())?`; `propagation/field/zonal.rs` `osculating.semi_major_axis().value() < field.radius`
- **FlightMatrices** (1): `gnss/partials.rs` `if mismatched(elements[0].v, elements[1].v) { return`
- **Force** (4): `forces/drag.rs` `self.shapes.values().flatten().any(|s| s.hull.turns())`; `geodetic.rs` `sp * (0.0 + n * (g * g))`; `propagation/maneuvers.rs` `Some(c) if c.0 == date => c.1 = on, _ => self.changes.insert(i, (date,`; `forces/engine.rs` `if now == 0.0 { return g(0, later(0)) > 0.0 && forward; }`
- **ForceEstimation** (5): `forces/partials/craft.rs` `/ x.mass())`; `forces/partials/craft.rs` `(x.mass() * 2.0)`; `forces/partials/craft.rs` `force.scale(x.mass().inverse())`; `propagation/partials/forces.rs` `let factor = Gradient::<1>::variable(0, mass).inverse()`; `propagation/partials/forces.rs` `Gradient::constant(norm.v) / Gradient::<1>::variable(0, mass)`
- **ForceFit** (5): `conversion/parameters.rs` `return Err(Unfit::Inconsistent(i));`; `conversion.rs` `if state[6] <= 0.0 ||`; `conversion.rs` `elements[i].first }), others)`; `conversion.rs` `fly(&mut flight, scene`; `conversion.rs` `return Err(Unfit::NotCartesian)`
- **ForcePartials** (7): `events/varied.rs` `separation - hidden - size`; `events/varied.rs` `Self::Negative => least(constant(-f64::MIN_POSITIVE), least(-g, g)),`; `events/varied.rs` `Self::Positive => most(constant(f64::MIN_POSITIVE), most(-g, g)),`; `events/varied.rs` `Some(least(date.since_epoch(*start), -date.since_epoch(*end)))`; `forces/partials/light.rs` `moving + (turning - rate)`; `events/mod.rs` `| Self::Night { .. } => true`; `propagation/partials/mod.rs` `self.work.with_rate = true;`
- **FrameFit** (1): `math/levenberg_marquardt.rs` `parameter = max(low, parameter + correction);`
- **FreeEvent** (1): `events/scene.rs` `let [p, v, _] = e.state_in((*b).into(), frame, Moment::new(self.date))`
- **FreeForce** (7): `forces/mod.rs` `is_some_and(|law| law.has_no_axes(q))`; `propagation/free.rs` `let outcome = integrate(&mut motion, state, end.since(start), steps, &`; `forces/light.rs` `s.seen.is_some() && sun.norm() < 2.0 * SUN_RADIUS`; `forces/light.rs` `if s.seen.is_some() && sun == Vector3::ZERO`; `propagation/mod.rs` `self.left_range |= self.work.inside;`; `propagation/free/seen.rs` `(None, (above, StaticTransform { translation: -self.position(body.into`; `propagation/ode.rs` `if ddy.is_nan() { return ddy; }`
- **FreeMotion** (3): `propagation/free/shooting.rs` `if key >= count`; `propagation/partials/mod.rs` `y[3..6].iter().any(|v| v.is_infinite())`; `propagation/free/varied.rs` `FieldTurn::aligning([sight.normalized(), normal], axes, 1.0e-6).is_som`
- **FreePartials** (14): `forces/partials/light.rs` `Some(Gradient { v: self.round_edge(k, p, Triple::from(seen.body(Body::`; `propagation/partials/mod.rs` `if self.free.is_some_and(|f| f.central.is_some()) { (self.underivable,`; `forces/partials/light.rs` `Place::Moon => TURNING_MOON, Place::Earth`; `propagation/free.rs` `_ => seen.lost(law, date) }`; `propagation/free/seen.rs` `of(|x| x.d[0], p.0)`; `propagation/free/varied.rs` `let q = if moving {`; `propagation/free/varied.rs` `p.x == 0.0 && p.y == 0.0 && self.same(law)`; `propagation/partials/forces.rs` `self.whole && burn.own`; `propagation/partials/forces.rs` `to_earth, self.whole && burn.own)`; `propagation/partials/mod.rs` `+ watching + plane;`; `propagation/free/shooting.rs` `if patches.iter().enumerate().any(`; `propagation/maneuvers.rs` `burn.own && work.with_rate`; `propagation/free.rs` `!(rates && matches!(law, Attitude::Nadir(_)))`; `forces/partials/light.rs` `if !seen.within(own) { return None; }`
- **Gnss** (3): `gnss/rinex.rs` `if message == Cnv1 { 1 } else { 2 }`; `gnss/rinex.rs` `(v < 4 || h.leap_seconds[0] >= 0)`; `gnss/glonass.rs` `(date.since(self.start) / 86400.0) as i32 + 1`
- **GnssAttitude** (2): `gnss/attitude.rs` `else if motion.is_some() { self.turns.insert(turn); }`; `gnss/attitude.rs` `let closing = beta * change <= 0.0;`
- **GnssFit** (2): `gnss/factory.rs` `satellite.orbit_at(toe, &self.frame.from_earth(earth, toe))?;`; `gnss/orbit.rs` `let rooted = self.elements[1] != 1.0;`
- **GnssProcessing** (2): `gnss/ambiguity.rs` `wavelength.to_bits());`; `gnss/dop.rs` `(x + y + z + t).sqrt()`
- **GravityFile** (8): `propagation/icgem/formats.rs` `r.3 <= r.2 + 1 &&`; `propagation/icgem.rs` `wanted.0.min(value.parse::<i32>().ok()?.try_into().ok()?)`; `propagation/icgem.rs` `if in_header || empty ||`; `propagation/icgem/formats.rs` `["SIGMA C", "SIGMA S"].iter()`; `propagation/icgem.rs` `if !(0..=24 * 60).contains(&(hour as i64 * 60 + minute as i64)) { retu`; `propagation/icgem/formats.rs` `if words.len() == 4 && !line.ends_with(blank) { return None; }`; `propagation/icgem/formats.rs` `["SIGMA C", "SIGMA S"].iter()`; `propagation/icgem/formats.rs` `count(orders)? as usize`
- **Guidance** (3): `propagation/ode.rs` `{ self.y1[i] = f64::NAN; }`; `propagation/ode.rs` `Place::End => step.k[12]`; `attitude/law.rs` `around.satellite().filter(|s| axes.is_defined(s.position, s.velocity))`
- **Hostile** (2): `orbits.rs` `if m2 == 0.0 { return None; }`; `time/scales.rs` `if !self.ordered || date.0.is_nan() {`
- **Impulse** (3): `analytical/flight.rs` `values[5] = normalize_angle(values[5], self.angle_alone(kind)?);`; `events/scene.rs` `let (p, v) = self.at.motion(); self.itrf()`; `events/measures.rs` `let (p, v) = s.at.motion(); let a`
- **Integrator** (1): `propagation/ode/bulirsch_stoer.rs` `+ (t4 * c_dot + t4_dot * c) / h;`
- **Interpolation** (2): `covariance/mapper.rs` `(from.date.shifted(dt), &ahead)`; `orbits/orbit.rs` `&& values[0] < 0.0 && x.v.is_nan()`
- **Ionosphere** (2): `ionosphere/ionex.rs` `partition_point(|&k| k <= v)`; `ionosphere/nequick.rs` `if h > self.hm_f1 { self.b1_top }`
- **Kepler** (1): `orbits.rs` `if !Lanes::splat(0.1).le(e1 + x * x / 6.0).all()`
- **Lambert** (1): `lambert.rs` `crate::math::fast::min((tau / PI).floor(), i32::MAX as f64)`
- **LambertCorrection** (1): `control/corrector.rs` `self.matrix = first;`
- **Magnetic** (1): `magnetic.rs` `0.0066943799901413169961`
- **Maneuver** (4): `propagation/maneuvers.rs` `exp(-sign * impulse.cost.of(delta_v) / (G0 * impulse.isp))`; `propagation/maneuvers.rs` `(y, kind, Anomaly::Eccentric, &[3, 4]`; `propagation/mod.rs` `if self.burns && y[6] <= 0.0 { self.ends(Fault::State); return [f64::N`; `propagation/maneuvers.rs` `(y, kind, Anomaly::True, &[4]`
- **Math** (6): `math/lanes.rs` `y.abs() < 10.0`; `math/lanes.rs` `let g = (-1.7168146928204136 * inv * inv + 8.0) * inv;`; `math/lanes.rs` `-g + 13.07`; `math/fast.rs` `if x == f64::INFINITY { return f64::INFINITY; } if x > 1e-6`; `math/fast.rs` `if y_exp > 1085`; `math/fast.rs` `if n < -2098 {`
- **MeanBatch** (2): `dsst/follow.rs` `if start == end { continue; }`; `dsst/osculating.rs` `if dates.last() == Some(date)`
- **MeanElements** (1): `dsst/roots.rs` `(z * 0.5 * (z * 0.5) - e).at_least(0.0)`
- **MeanEstimation** (9): `estimation/mean.rs` `named.set(&d.name, g.at(g.start));`; `estimation/mean.rs` `if o.angle(Anomaly::Eccentric).is_nan() {`; `measurements/correction/ends.rs` `s.elements.map_or_else(|| r / (2.0 - r * s.velocity.norm_sq() / s.mu),`; `dsst.rs` `let (t, y) = self.step.at(date.since(start), self.motion);`; `estimation/mean.rs` `self.ellipse(found).map(|_| (date, found, values))`; `dsst/named.rs` `Driver::of(name, reference, ATTRACTION, Driver::POSITIVE)`; `dsst.rs` `starting(Averaged::with(forces.joined(), date, state)`; `estimation/mean.rs` `if elements[0] < 0.0 { elements[0] = 0.0; }`; `estimation/mean.rs` `if self.point.len() > 6 => return Err(Unfit::Stuck)`
- **MeanEvents** (4): `propagation/ode.rs` `if self.whole { 0 } else { self.quiet() }`; `propagation/ode.rs` `if self.whole || since == 0.0 || left == 0.0`; `dsst/course.rs` `w.watching.restart(new.map_or(event.t, |n| n.0));`; `dsst/course.rs` `self.lost |= y[6] <= 0.0;`
- **MeanPartials** (3): `dsst/tesseral.rs` `return [x.a * f64::NAN; 6] }`; `dsst/third_body.rs` `|| x.inverse() * i as f64`; `dsst/roots.rs` `first * first + second * second - p)`
- **Measurement** (1): `measurements/partials.rs` `let again = Moment { date: handed_on(date.date, measured.date), ..date`
- **MessageStream** (1): `ccsds/stream.rs` `self.z < 0.0 && z >= 0.0`
- **MessageTimes** (1): `ccsds/times.rs` `days as f64 + (seconds(&date, from_utc) - seconds(&first, 0)).to_f64()`
- **MsisSettings** (2): `atmosphere/msis.rs` `matches!(value.abs(), 1 | 2)`; `atmosphere/gradient/msis.rs` `if ex.value() > 0.99999 { T::from(0.99999) } else { ex }`
- **NamedEstimation** (1): `measurements.rs` `if dt.abs() <= 60.0 { Some(()) }`
- **NumericalEvent** (2): `propagation/mod.rs` `if self.left_range { return f64::NAN; }`; `propagation/events.rs` `let d = self.threshold;`
- **Orbex** (2): `orbex.rs` `i == 5 && matches!(c, b'-' | b'.')`; `orbex.rs` `.all(|(c, flag)| c == b' ' || c == flag)`
- **OrbitFactory** (1): `orbits.rs` `(a <= 0.0 || a.is_nan()) && 1.0`
- **OtherFrames** (4): `forces/mod.rs` `density.is_nan() && !ground.goes_on(atmosphere, ellipsoid, s, seasons)`; `dsst.rs` `self.forces.seen.is_some_and(|seen| !seen.has_orbits())`; `propagation/free/varied.rs` `let p = Gradient::moved(p, |u| q.apply(u + t.translation), |u| q.apply`; `propagation/mod.rs` `if dt == 0.0 { return w.at_start(k, t, &y, a); }`
- **OtherTides** (1): `tides/solid.rs` `t * (0.00083 * ARC_SECOND / JULIAN_YEAR)`
- **ParametersEstimation** (2): `measurements/correction/atmosphere.rs` `delay: d.value(), ..model`; `estimation.rs` `d.set(d.value());`
- **Partials** (1): `propagation/gravity/hessian.rs` `h[3] = h[3] * u - m * m * (s * a[1] + o * a[0]);`
- **Propagator** (3): `propagator/formula.rs` `(_, Err(_)) => Adopted::Former,`; `propagator/formula.rs` `usable(end)`; `geodetic.rs` `Second { v: normalize_angle(longitude.v, 0.0), ..longitude }`
- **PropagatorBuilder** (6): `builders/propagating.rs` `if self.impulses.is_empty() { Box::new(flight) }`; `propagator/impelled.rs` `w.detector.response.to(event.increasing) == Action::Continue`; `builders/propagating.rs` `d.set(f.values()[k]); f.set(k, d.value());`; `dsst/osculating.rs` `if begun && !turned { self.older = Some((self.from, last)); }`; `propagation/partials/beside.rs` `motion.blind = true;`; `dsst.rs` `|| !argument::solvable(state[1], state[2], state[5])`
- **PropagatorData** (2): `propagator/formula.rs` `self.changed.push((after, state.clone(), before));`; `propagator/formula.rs` `return done;`
- **PropagatorEquations** (8): `propagator/integrated.rs` `common.mass_rates = D::NUMERICAL;`; `propagator/integrated.rs` `self.common.still.set(*why != Failure::NoForce);`; `propagation/mod.rs` `if self.foreseen { Fault::State } else { Fault::Neither }`; `orbits/orbit.rs` `Variables::Keplerian(Anomaly::Mean) if self.values[1] > 1.0 && self.po`; `propagation/maneuvers.rs` `law.has_no_axes(q)) && !y.iter().any(|y| y.is_nan());`; `lof.rs` `square != 0.0 && (square != f64::INFINITY || across.iter().any(|x| x.i`; `propagator/formula.rs` `let date = own;`; `attitude/law.rs` `.filter(|m| !m.rotation.q0.is_nan() || span([body.position - s.positio`
- **PropagatorEvent** (10): `propagator/events.rs` `detector: k, state: &told,`; `propagation/observed.rs` `if self.inner.is_over() || self.watch`; `propagation/events.rs` `if self.pending.is_some_and(|p| self.before(p.t, at.0)) { return Err(`; `dsst/observed.rs` `averaged.short_periods_of(&[(from, mean, mass)], |_| x);`; `propagation/ode.rs` `find_from(near.unwrap_or(self.near), t)`; `propagator/formula.rs` `watch.look.restart(new.date);`; `propagation/observed.rs` `if let Some(watch) = &mut self.watch { watch.look.restart(self.start.s`; `propagator/events.rs` `Answer::Change(Effect::Restart) => None,`; `propagation/events.rs` `if !at.0.serves(pending.t) { track.give_up(&at); return Err(Lost(at.0)`; `dsst/osculating.rs` `self.some.take().map(|s| s.0).or(all)`
- **PropagatorMatrices** (7): `propagator/integrated.rs` `self.dynamics.looks(&first)?;`; `propagator/mean.rs` `is_some_and(|c| c.len() > 6)`; `propagator/formula.rs` `self.former = before.filter(|_| taken.is_err());`; `propagation/maneuvers.rs` `{ let q = self.to_earth_fixed(m.earth, date, work).rotation; law.rotat`; `propagator/mean.rs` `terms.partials_for(mean.date, &here, now.as_deref())`; `dsst/osculating.rs` `else { return (sum, false) };`; `dsst/course.rs` `averaged.keep_reach(reach);`
- **SeveralEstimation** (5): `estimation/batch.rs` `unknowns, sought[0].start,`; `estimation/timings.rs` `find(|b| fit && same(b))`; `estimation/timings.rs` `position(|b| b.satellite == satellite && b.burner == burner)`; `estimation/several.rs` `if own > 0 { each(k) } else { Vec::new() }`; `estimation/several.rs` `row[first + j] = c[i][j]`
- **ShortPeriod** (1): `propagation/field/ode.rs` `let t = part * i as f64 + start; (t, self.at(t))`
- **Sp3** (9): `sp3/write.rs` `NO_SATELLITE => f64::NAN`; `sp3/splice.rs` `if let Some(i) = common`; `sp3/splice.rs` `a.max(b)`; `sp3/splice.rs` `overlap = start`; `sp3/splice.rs` `0.001 * self.interval`; `sp3/splice.rs` `s.start..s.end - drop`; `sp3/splice.rs` `if *bases == self.header.bases { 0 }`; `sp3/splice.rs` `all.header.epochs -= drop as usize;`; `sp3.rs` `"FIT" | "EST" | "BHN" => OrbitType::Fit`
- **StepHandler** (1): `propagation/observed.rs` `if self.inner.is_over() || self.watch`
- **Stored** (4): `stored.rs` `first.since(date) > self.interpolator.threshold`; `stored.rs` `parts[i] = part;`; `propagation/ode.rs` `let mut i = near;`; `orbits/orbit.rs` `if is_fall(p, v) { return None; } let mut values`
- **Tessellation** (1): `tessellation/mesh.rs` `i16::try_from(index[1]).is_err()`
- **Tides** (1): `tides/ocean.rs` `if *start + *len == i => *len += 1`
- **Tle** (1): `tle/deep.rs` `-0.95489237761529999`
- **Together** (2): `propagator/together.rs` `step.of_numbers(inside.date,`; `propagator/integrated.rs` `slope[5] = orbit.angle(kind)?.1;`
- **Utilities** (2): `ellipsoid/loxodrome.rs` `.clamp(-FRAC_PI_2, FRAC_PI_2)`; `propagation/normalization.rs` `if factor < f64::MIN_POSITIVE { return None; }`
