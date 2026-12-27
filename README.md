# orekit-rs

A Rust port of parts of [Orekit](https://www.orekit.org) with no external crates, plus a Java bridge so that both can
run in one program. Unless stated otherwise, results are bit-identical to Orekit 14.1-SNAPSHOT (commit `456fa3608`)
with Hipparchus 5.0. Orekit itself is not modified.

## What is ported

| Part | Rust | Checked against Java by |
|---|---|---|
| Elementary functions (`FastMath`), vectors, rotations | `src/math` | `MathParity` |
| TAI, TT, TDB, TCG, TCB, GPS, BeiDou, UTC, UT1, GMST; calendar | `src/time` | `TimeParity`, `FrameParity` |
| Two-line elements, SGP4 and SDP4 (TEME output); elements for a state, and their text | `src/tle` | `TleParity` |
| Earth orientation (`finals`, `finals2000A`, EOP C04, Bulletins A and B, XML and CSV files), ocean tides optional | `src/frames` | `FrameParity`, `EarthFramesParity`, `EopFilesParity` |
| GCRF, EME2000, MOD, TOD, GTOD, CIRF, TIRF, ITRF (from equinox or CIO) with IERS 1996, 2003 and 2010; TEME, Veis 1950, ecliptic, PZ-90.11 | `src/frames` | `FrameParity`, `EarthFramesParity` |
| Transformations between ITRF realizations, 1988 to 2020 | `src/frames/realizations.rs` | `EarthFramesParity` |
| Local orbital frames (all of `LOFType`), as rotations or full transforms, also with derivatives (`FieldTransform`, `FieldKinematicTransform`, `FieldStaticTransform`) | `src/lof.rs`, `src/lof/field.rs` | `LofParity`, `FieldEncounterParity` |
| Sun, Moon and planets from JPL files | `src/bodies.rs` | `BodyParity` |
| Frames of the Sun, the Moon, the planets and the barycenters (aligned with ICRF, along the equator, turning with the body) by the IAU poles and prime meridians, or by those of the user: polynomials with waves, or any functions of the date (`IAUPole`), then also the turns at dates with derivatives; the Moon and the Sun from a short series; libration of the Moon | `src/bodies` | `BodyFramesParity`, `MovingFramesParity`, `FormulaPolesParity` |
| Frames of two bodies: at the Lagrange points L1 and L2, with their motion as in `L1Frame` and `L2Frame`, and rotating about the center of mass; axes east, north and zenith at a station on any body, with its motion; frames along the magnetic field as in `LocalMagneticFieldFrame` | `src/bodies/pairs.rs`, `src/ground.rs`, `src/magnetic.rs` | `LocalFramesParity`, `MovingFramesParity` |
| Interpolated changes of frame as in `InterpolatingTransformProvider` and `ShiftingTransformProvider`, the same for the same dates in the same order | `src/frames/interpolated.rs` | `MovingFramesParity` |
| Tree of frames as with `Frame`: all frames above in their places below GCRF, and below any of them frames of the user: fixed, moving, interpolated, frozen, updated, attached later, at a station of any body, along the motion of a satellite; changes between any two of them, and positions, motions, orbits and attitudes given in one and wanted in another | `src/frames/tree.rs` | `FrameTreeParity` |
| Circular restricted three-body problem: Lagrange points, motion with state transition matrix, halo and Lyapunov orbits (Richardson's series, differential correction, manifolds), multiple shooting | `src/three_body` | `ThreeBodyParity` |
| Numerical propagation without a central body (`AbsolutePVCoordinates`) in the frame of any body or two bodies (without derivatives also in any frame of the tree): attraction of any bodies, the restricted three-body problem, inertial forces, near the Earth also gravity field, sunlight, drag and tides; impulses at dates, nodes, apsides and any event and constant thrust between dates, with mass loss, in fixed or local axes of any inertial frame, towards the ground or the Earth's centre; the less common forces of the row for motion around the Earth, away from it those of sunlight, empirical ones and engines with any trigger and thrust; event detectors with handlers that continue, stop or change the state; derivatives of all this by the start, its date and parameters; multiple shooting as in `MultipleShooter`, also with manoeuvres and less common forces | `src/propagation/free.rs`, `src/propagation/free` | `FreeMotionParity`, `FreeManeuverParity`, `FreeForceParity`, `FreeEventParity`, `FreePartialsParity` |
| Tiles and points that cover zones on the ground, along an azimuth, the track of a satellite, around a pole or in the user's directions; regions on the sphere with their union, intersection, difference and complement | `src/tessellation.rs`, `src/math/sphere.rs` | `TessellationParity` |
| Circular and elliptical fields of view: angle from the boundary, closest point of it, footprint on an ellipsoid; the smallest cap around a region on the sphere; normal gravity and zonal coefficients of reference ellipsoids | `src/events/ellipse.rs`, `src/math/sphere/cap.rs`, `src/geoid.rs` | `GeometryParity` |
| Fields of view of any shape bounded by great circles, with holes and separate parts, and those by angles from two planes (`DoubleDihedraFieldOfView`): angle from the boundary, closest point of it, footprint on an ellipsoid | `src/events/field_of_view.rs` | `FieldOfViewParity` |
| Walker constellations (delta and star) from a reference orbit, with spares in between | `src/orbits/walker.rs` | `WalkerParity` |
| Ellipsoids: lines of sight, ground points of moving satellites, points at an altitude, plane sections and limb (also with three axes), lines of constant azimuth; points seen from a station and the farthest one | `src/ellipsoid`, `src/ground.rs` | `ShapesParity` |
| Keplerian elements, anomalies, two-body motion | `src/orbits.rs` | `KeplerParity` |
| Equinoctial and circular elements, two-body motion | `src/orbits` | `ElementsParity` |
| Brouwer-Lyddane (with drag parameter M2) and Eckstein-Hechler models: mean elements, positions, velocities | `src/analytical` | `AnalyticalParity` |
| The same models, two-line elements and navigation satellites (GPS, Galileo, BeiDou, QZSS, NavIC) with new states on the way, forwards and backwards, and their mass | `src/analytical/flight.rs`, `src/gnss/refit.rs` | `StateChangeParity` |
| Impulses along all of these (`ImpulseManeuver`), at dates and at all events that can be found along them, states that a user adds to and restarts, with several detectors that go on, stop or change the state | `src/events/flying.rs` | `ImpulseParity` |
| State transition matrices along all of these after such changes, for navigation satellites also by their parameters. Those of the others ignore changes on the way, as in Orekit (F267) | `src/analytical/flight/matrices.rs` | `FlightMatricesParity` |
| Small effects on all of these, of impulses and of the drift by J2 that follows (`AdapterPropagator`, `SmallManeuverAnalyticalModel`, `J2DifferentialEffect`), and several of them one after the other (`AggregateBoundedPropagator`), also with events and impulses | `src/analytical/flight/effects.rs`, `src/analytical/flight.rs` | `EffectsParity` |
| Gravity field (Holmes-Featherstone), Sun and Moon attraction, relativity, sunlight pressure with Earth shadow | `src/propagation` | `PropagationParity` |
| Less common forces: Lense-Thirring and de Sitter relativity, J2 alone, inertial forces for the barycentre of the solar system or in the Earth-fixed frame, sunlight with other bodies in the way, a conical or a cylindrical shadow, light and heat from the Earth (Knocke), ECOM2; drag and light on a box with a solar array or on any panels, for the attitudes of manoeuvres; drag by any of the density models, also with a shape that changes at some dates; empirical accelerations (polynomial, harmonic, one after the other); thrust that is scaled, given by angles or follows a profile, which starts and stops by any event of one satellite; the effect of a small impulse on a later state; together with detectors | `src/forces` | `ForceParity`, `ForcePartialsParity` |
| Solid and ocean tides (IERS 1996, 2003 and 2010), with pole tides, raised by any bodies; solid tides by the user's Love numbers; tides on other bodies, for motion without an orbit; FES2004 files as coefficients or water heights | `src/tides` | `TidesParity`, `OtherTidesParity` |
| Ground coordinates, CSSI space weather, Harris-Priester and NRLMSISE-00 density, drag | `src/ellipsoid.rs`, `src/atmosphere` | `AtmosphereParity`, `PropagationParity` |
| Troposphere: Saastamoinen (canonical, modified), Marini-Murray, Mendes-Pavlis and modified Hopfield delays; Niell, global, Chao and Vienna 1 and 3 mapping functions; GPT, GPT2, GPT2w and GPT3 weather; VMF grids | `src/troposphere` | `TroposphereParity` |
| Weather, mapping functions and delays of ITU-R P.834, tables of tropospheric delays, the ionosphere of SSR messages, solar activity predicted by the Marshall Space Flight Center | `src/troposphere/itu.rs`, `tabulated.rs`, `src/ionosphere/vtec.rs`, `src/atmosphere/forecast.rs` | `EarthModelsParity` |
| Ionosphere: Klobuchar, IONEX maps, NeQuick (Galileo and ITU) | `src/ionosphere` | `IonosphereParity` |
| Magnetic field (IGRF, WMM), undulation of the geoid, refraction of light and radio waves | `src/magnetic.rs`, `src/geoid.rs`, `src/refraction.rs` | `MagneticParity` |
| Density by JB2006, JB2008, DTM2000 and the exponential model, with their activity indices | `src/atmosphere` | `AirDensityParity` |
| Delays in the troposphere and ionosphere with derivatives, as the modifiers of measurements need them: all models of the whole delay, tables of delays, delays at zenith by any of these, by Askne and Nordius or ITU-R P.834 with any of the mapping functions, horizontal gradients with the Vienna functions; weather, coefficients and gradients that are constant or from GPT2, GPT2w, GPT3 and ITU-R P.834; Klobuchar, a thin layer, IONEX maps, SSR messages and NeQuick (Galileo and ITU), between any two points; also with respect to the delay at zenith and the content of the layer | `src/troposphere/source.rs`, `delays.rs`, `src/ionosphere/partials.rs`, `src/ionosphere/nequick/partials.rs` | `DelayPartialsParity` |
| Weather and delays in the troposphere at dates, places and in directions with any derivatives: the pressure of water vapour, weather brought to other altitudes, GPT2, GPT2w, GPT3 and ITU-R P.834 with coefficients and gradients; all mapping functions and models of the delay, tables, horizontal gradients, and delays at zenith with their derivatives | `src/troposphere` (functions named `field_...`) | `FieldWeatherParity`, `FieldTroposphereParity` |
| Delays in the ionosphere with any derivatives of the date, the ends of the signal, the direction and the content of a layer: Klobuchar, a thin layer, IONEX maps, SSR messages and NeQuick (Galileo and ITU) | `src/ionosphere/partials.rs`, `klobuchar.rs`, `nequick/partials.rs` (functions named `field_...`) | `FieldIonosphereParity` |
| Density by all these models with its derivatives by position and date | `src/atmosphere/gradient` | `DensityGradientParity` |
| The same at dates and positions with any derivatives, and the velocity of the air; points above the geoid, both ways, and where a line meets it | `src/atmosphere/gradient`, `src/geoid.rs` (functions named `field_...`) | `FieldEnvironmentParity` |
| Clock models: constant, polynomial, sampled, one after the other, sums and differences, all of them also with derivatives, also by their own terms, which can be parameters with Orekit's names, any number of them | `src/clocks.rs`, `src/clocks/named.rs` | `ClocksParity`, `ClockParametersParity`, `FieldTimeParity` |
| Numbers with derivatives by any number of parameters (`Gradient`), by one variable (`UnivariateDerivative1` and `2`), or by both (`FieldUnivariateDerivative1` and `2`), all their functions with the bits of Hipparchus | `src/math/scalar.rs`, `src/math/gradient.rs` | `FieldTimeParity` |
| Dates with such derivatives (`FieldAbsoluteDate`), all time scales at them, also GLONASS and those that a clock keeps, calendars, Julian dates, sidereal time, the arguments of nutation, UT1, the pole and the length of the day | `src/time/field.rs`, `src/time/field_scales.rs`, `src/frames/sidereal.rs`, `src/frames/eop/field.rs` | `FieldTimeParity` |
| Interpolation in time with such derivatives: the choice of samples, polynomials through values and their rates, pairs of things at the same date | `src/time/interpolation.rs`, `src/math/hermite.rs` | `FieldTimeParity` |
| Coordinates with such derivatives, at dates that have them too: position, velocity and acceleration (`FieldPVCoordinates`), rotations with their rate and acceleration (`FieldAngularCoordinates`), places in frames (`FieldAbsolutePVCoordinates`); shifts, sums, products, inverses, interpolation | `src/coordinates.rs`, `src/coordinates`, `src/math/field_vector.rs`, `src/math/field_rotation.rs` | `FieldOrbitParity` |
| Orbits with such derivatives in Cartesian, Keplerian, circular and equinoctial elements with all kinds of angles, also hyperbolas; the rates of the elements, shifts, conversions, Jacobians, interpolation; values that change at dates (`FieldTimeSpanMap`) | `src/orbits/field.rs`, `src/orbits/field`, `src/time/spans.rs` | `FieldOrbitParity` |
| Changes of frame with such derivatives (`FieldStaticTransform`, `FieldKinematicTransform`, `FieldTransform`): one after the other, inverses, shifts, interpolation, what they do to positions, velocities, accelerations and lines, Jacobians; plain changes of frame for coordinates with derivatives | `src/frames/field.rs`, `src/math/field_line.rs` | `FieldTransformParity` |
| Changes between any two frames of a tree at dates with such derivatives (`Frame.getTransformTo`, `getKinematicTransformTo` and `getStaticTransformTo` for `FieldAbsoluteDate`): all frames of the Earth with all conventions and data, frames of the user, frames that are interpolated, at the origin of another one or turned like it, on orbits, along local orbital axes, at stations, and frames that keep the changes to a peer | `src/frames/earth/field.rs`, `src/frames/interpolated/field.rs`, `src/frames/tree/field.rs`, `src/lof/field.rs` | `FieldFrameParity` |
| Places and orbits with such derivatives in any frame of a tree, at their own or another date (`FieldOrbit.getPVCoordinates(frame)` and its relatives, `inFrame`, `FieldAbsolutePVCoordinates`) | `src/frames/tree/field_states.rs` | `FieldFrameParity` |
| States of satellites with such derivatives (`FieldSpacecraftState`): an orbit or a place in any frame, attitude, mass, further numbers and things with their rates, what they are in other frames and a little later; interpolation between them (`FieldSpacecraftStateInterpolator`) | `src/propagation/field/state.rs`, `src/propagation/field/interpolation.rs` | `FieldSpacecraftStateParity` |
| Propagation with such derivatives: two-body motion (`FieldKeplerianPropagator`) and states that are known (`FieldEphemeris`), with attitude laws, additional data, handlers of steps and of equal distances, and the motion between two dates to be asked later (`FieldBoundedPropagator`) | `src/propagation/field/formula.rs`, `src/propagation/field/kepler.rs`, `src/propagation/field/stored.rs`, `src/propagation/field/steps.rs`, `src/propagation/field/common.rs`, `src/propagation/field/laws.rs` | `FieldPropagatorParity` |
| Numerical propagation with such derivatives (`FieldNumericalPropagator`) by Dormand-Prince 8(5,3) or the classical Runge-Kutta method of order 4, in Cartesian, equinoctial, circular or Keplerian elements or without an orbit: two-body motion, J2 (`J2OnlyPerturbation`), constant thrust between dates, impulses (`FieldImpulseManeuver`) and forces of the user, more numbers integrated along, events that change the state, and the motion to be asked later (`FieldIntegratedEphemeris`) | `src/propagation/field/numerical.rs`, `src/propagation/field/ode.rs`, `src/propagation/field/forces.rs`, `src/propagation/field/integrated.rs` | `FieldNumericalPropagatorParity` |
| Satellites around a flattened body with such derivatives by the models of Eckstein and Hechler and of Brouwer and Lyddane (`FieldEcksteinHechlerPropagator`, `FieldBrouwerLyddanePropagator`), from osculating or mean orbits, also with drag by M2 | `src/propagation/field/zonal.rs`, `src/propagation/field/eckstein_hechler.rs`, `src/propagation/field/brouwer_lyddane.rs` | `FieldZonalPropagatorParity` |
| Two-line elements with such derivatives (`FieldTLE`, `FieldTLEPropagator` with SGP4 and SDP4), and elements for a state | `src/tle/field.rs`, `src/propagation/field/tle.rs` | `FieldTlePropagatorParity` |
| Geostationary satellites from Intelsat's eleven elements with such derivatives (`FieldIntelsatElevenElementsPropagator`) | `src/propagation/field/intelsat.rs` | `FieldIntelsatPropagatorParity` |
| Navigation satellites with such derivatives (`FieldGnssPropagator`) from messages and almanacs, and messages for a state | `src/propagation/field/gnss.rs`, `src/math/field_gradient.rs` | `FieldGnssPropagatorParity` |
| Mean elements with such derivatives (`FieldDSSTPropagator`): zonal and other harmonics, the square of J2 (`DSSTJ2SquaredClosedForm`) and other bodies, from mean or osculating elements to either, with short-period terms, events and the motion to be asked later | `src/propagation/field/dsst.rs`, `src/dsst` | `FieldDsstPropagatorParity` |
| Covariances with such derivatives between all frames and at other dates (`FieldStateCovariance`) | `src/covariance/field.rs` | `FieldCovarianceFramesParity` |
| Events with such derivatives, also in the date where they are found (`FieldEventState`): apsides, nodes, planes, dates, altitude, latitude, longitude, elevation, night at a station, eclipses, beta angle, angles and distances between things, their extrema; filters by slope or condition, shifted, negated and combined detectors, the log of events | `src/propagation/field/events.rs`, `src/propagation/field/measures.rs` | `FieldDetectorParity` |
| The Sun, the Moon, the planets and the barycenters at such dates: their positions, velocities and accelerations in each other's frames, all their frames, also with poles of the user, and those of two bodies (`L1Frame`, `L2Frame`, `TwoBodiesBaryFrame`, `CR3BPRotatingFrame`) | `src/bodies/field.rs` | `FieldFrameParity` |
| Local orbital frames of satellites whose motion has such derivatives (`LOFType`, `LOF`), points and lines above ellipsoids, plane sections and the limb (`OneAxisEllipsoid`, `Ellipsoid`, `FieldEllipse`, `FieldGeodeticPoint`), azimuth, elevation, distance and its rate as seen from stations (`TopocentricFrame`) | `src/lof/field.rs`, `src/ellipsoid/field.rs`, `src/ground/field.rs` | `FieldGroundParity` |
| Displacement of stations by solid tides and ocean loading (IERS 2010), with their plate and after earthquakes; BLQ files | `src/displacement` | `DisplacementParity` |
| Frames that turn, their shifts, sums and vectors (`AngularCoordinates`); ways through points of the Earth, straight, along rhumb lines or great circles; a polynomial with oscillations fitted to values; plain and normalized coefficients of gravity fields | `src/ccsds/turn.rs`, `src/waypoints.rs`, `src/trend.rs`, `src/propagation/normalization.rs` | `UtilitiesParity` |
| Lambert's problem, with any number of revolutions, its limits of the search and the derivatives of a transfer; transfers corrected along numerical propagation, motion without a central body and analytical models, with impulses, thrust and events on the way | `src/lambert.rs`, `src/control/corrector.rs` | `LambertParity`, `LambertCorrectionParity` |
| Impulses whose size is found from the state when they happen: for a wanted semi-major axis, osculating or mean, and for a circular orbit, with a largest size; at dates and at all events, forward and backward; those for osculating orbits also with derivatives | `src/control/aim.rs`, `src/control/aim/field.rs` | `AimParity`, `FieldAimParity` |
| Impulses of chasers in relative motion that events of the target's propagation start, along numerical propagation and analytical models | `src/relative/escort.rs` | `EscortParity` |
| Relative motion by Clohessy-Wiltshire and Yamanaka-Ankersen: a chaser close to its target and ways between two places, manoeuvres along circles, lines and drops, orbits around the target; all also with derivatives | `src/relative`, `src/relative/field.rs`, `src/relative/field_maneuver.rs` | `RelativeMotionParity`, `FieldRelativeMotionParity`, `FieldRelativeManeuverParity` |
| Optimal low thrust: Cartesian adjoint equations and Hamiltonians in any frame, with or without a central body, costs of time, energy and fuel, fixed-time single shooting in moving frames, five integration methods | `src/control` | `ControlParity`, `FreeMotionParity` |
| SP3 precise orbits and clocks, read, joined and written, also in any frame of a tree | `src/sp3.rs`, `src/ephemeris/frames.rs` | `Sp3Parity`, `EphemerisFramesParity` |
| Ephemeris files: CCSDS OEM (text and XML), CPF laser-ranging predictions, STK `.e`, IIRV; states between their points, also in any frame of a tree; CPF and IIRV written | `src/ephemeris` | `EphemerisFileParity`, `EphemerisFramesParity` |
| CCSDS messages: OPM, OMM (with their elements for SGP4), CDM, TDM, AEM, APM, OCM and ACM and NDM, which hold several of them or OEM; read and written as text and XML; attitudes between those of an AEM or ACM; states and orbits between the lines of an OCM; all time systems, also dates that count from that of a mission; frames and centers by name as frames of a tree, and states, orbits, attitudes and covariances of messages in any other one | `src/ccsds`, `src/covariance/frames.rs`, `src/ephemeris/frames.rs` | `CcsdsFramesParity`, `CcsdsParity`, `MessageTimesParity`, `OcmStatesParity` |
| GLONASS almanacs (`GLONASSAlmanac` with dates in any time scale, `GLONASSAnalyticalPropagator`) and Intelsat's eleven elements, both in any frames of a tree with any attitude law and mass; mean elements by Brouwer-Lyddane, Eckstein-Hechler, SGP4 and DSST (package `conversion.averaging`) | `src/analytical` | `AlmanacParity`, `AlmanacFramesParity` |
| Intelsat's elements with derivatives by any parameters: motion, longitude, latitude, radius and orbit (`FieldIntelsatElevenElements`, the formula of its propagator) | `src/analytical/intelsat/field.rs` | `IntelsatFieldParity` |
| Orbit models fitted to states of another one: two-body motion, Brouwer-Lyddane (also its M2), Eckstein-Hechler, DSST, numerical propagation and two-line elements (also their drag term), by finite differences (`FiniteDifferencePropagatorConverter`) or with integrated derivatives (`JacobianPropagatorConverter`); mean elements by least squares with Brouwer-Lyddane, Eckstein-Hechler, SGP4 and SDP4, and DSST (`LeastSquaresConverter`) | `src/conversion.rs`, `src/conversion`, `src/tle/changing.rs` | `ConversionParity`, `LeastSquaresMeanParity` |
| Messages and almanacs of navigation satellites as parameters with names, scales and limits (`GNSSOrbitalElementsFactory`): changed one by one, made again, with elements from an orbit or for a state with the corrections kept, and fitted to states of another trajectory by finite differences with any choice of free elements, corrections, clock terms and reference time (`GNSSPropagatorBuilder` with `FiniteDifferencePropagatorConverter`) | `src/gnss/factory.rs`, `src/conversion/navigation.rs` | `GnssFitParity` |
| OEM, OCM and AEM written piece by piece while orbits and attitudes are computed, or whole from the data of other files, with the same bytes | `src/ccsds/stream.rs` | `MessageStreamParity` |
| Broadcast orbits and clocks of GPS, Galileo, BeiDou, QZSS, NavIC and SBAS; GLONASS by numerical integration (Earth-fixed) | `src/gnss` | `GnssParity` |
| RINEX navigation files 2.0 to 4.02 (the orbits and clocks in them), YUMA and SEM almanacs | `src/gnss` | `GnssParity` |
| RINEX observation files 2.00 to 4.02, plain or Hatanaka compressed, and combinations of two frequencies; RINEX clock files 2.00 to 3.04 with interpolation; ANTEX antennas with their variations; SINEX stations and biases, also from several files, and Earth orientation from them; several clock files joined into one; observation and clock files with types of observations, satellite systems and time scales of a program | `src/gnss` | `GnssFilesParity` |
| Writing RINEX navigation files 2.00 to 4.02, observation files 2.00 to 4.02 and clock files 2.00 to 3.04, with the same bytes; the ionosphere, time offsets and Earth orientation in navigation files | `src/gnss/navigation.rs`, `navigation_writer.rs`, `observation_writer.rs`, `clock_writer.rs` | `RinexWriterParity` |
| Integer ambiguities (LAMBDA, modified LAMBDA, bootstrapping, ratio test or an own one), all or some of them, with the corrections of the other parameters; cycle slips (geometry-free, phase minus code), ranges smoothed by phases or Doppler shifts (Hatch), combinations of phase and range on one signal, dilution of precision; ambiguities as parameters named after the emitter, the receiver and the wavelength (`AmbiguityCache`), and fixing them after an orbit determination by its covariance (`AmbiguitySolver`) | `src/gnss/ambiguity.rs`, `slips.rs`, `smoothing.rs`, `combination.rs`, `dop.rs` | `GnssProcessingParity`, `NamedAmbiguityParity`, `GnssFilesParity` |
| Attitudes of navigation satellites (GPS IIA, IIR, IIF, GLONASS, Galileo, BeiDou, others) with their turns near noon and midnight of the orbit | `src/gnss/attitude.rs` | `GnssAttitudeParity` |
| Messages of receivers and correction services: RTCM 3 (ephemerides, MSM7 observations, orbit and clock corrections) and IGS SSR (also biases, yaw, accuracy, ionosphere), alone or in the frames of a stream | `src/gnss/rtcm.rs`, `frames.rs` | `GnssMessageParity` |
| Subframes of the navigation message of GPS on L1 C/A | `src/gnss/subframe.rs` | `GpsSubFrameParity` |
| Dormand-Prince 8(5,3) in GCRF (in other frames as in the row for every frame of the tree), events, output at chosen dates; integrates Cartesian coordinates | `src/propagation` | `PropagationParity` |
| The same, integrating equinoctial (Orekit's default), circular or Keplerian elements | `src/propagation` | `ElementsParity` |
| Propagation in every frame of the tree in which Orekit's `NumericalPropagator` can: orbits around the Earth, the Moon, the Sun and the planets in any inertial frame (EME2000, ICRF, MOD, TOD, TEME, Veis, ecliptic, frozen ones, those of the user), with the gravity field, tides and air of a central body that turns in its own frame, the Earth among the bodies that disturb, shadows of any of them, relativity, all less common forces, manoeuvres, attitude laws given in another inertial frame, event detectors and output in the frame of the propagation; motion without a central body in any frame of the tree, also turning ones with inertial forces, with the forces near a body; state transition matrices with gravity, bodies, relativity, drag, tides and burns; mean elements (DSST) in inertial frames around any of these bodies | `src/propagation/free/seen.rs` | `OtherFramesParity` |
| Ground stations: azimuth, elevation, range, range rate | `src/ground.rs` | `GroundParity` |
| Values of measurements from stations with the travel time of the signal: range and range rate (one-way or two-way), azimuth and elevation, right ascension and declination, turn-around range, bistatic range and range rate, differences of the times and frequencies at arrival (TDOA, FDOA), phase; range, range rate and phase that a satellite measures of a signal from a station, from a satellite on a known orbit or from another satellite; the two-way range between satellites; with clocks that are ahead or behind, and stations off their given places or moved by tides, ocean loading, plates and earthquakes (as an `EarthBasedStation` with its displacements), on an Earth whose prime meridian and pole are off by an angle and a drift (`EstimatedEarthFrameProvider`, also its UT1), for each station in its own way; also with their derivatives for the states of the satellites, the clocks (offset, drift, acceleration), the places of the stations, the ambiguity and these six numbers of the Earth, or for the parameters of stations and satellites with Orekit's names, which may have any clock model and share it; wind-up of the phase | `src/measurements.rs`, `src/measurements/` | `MeasurementParity`, `NamedMeasurementParity` |
| Corrections of these measurements, with their derivatives as far as Orekit has them: delays by the troposphere (all those with derivatives, and delays at zenith with any of the mapping functions and models of the hydrostatic part, also several that follow each other, as in `TimeSpanEstimatedModel` with the names, limits and selection of its parameters) and the ionosphere (Klobuchar, a thin layer, IONEX maps, SSR messages, NeQuick), also with the derivatives for the delays at zenith and the content of the thin layer, refraction, parallactic refraction, aberration, relativity of the clock on board with the effect of the flattening of the Earth, gravitational (Shapiro) delay, phase centers of antennas with their variations and the attitude of the satellites, and wind-up of the phase, also in the fit and the filters | `src/measurements/correction.rs`, `src/measurements/correction/` | `CorrectionParity`, `WindUpParity` |
| Orbit determination by batch least squares (Gauss-Newton or Levenberg-Marquardt) or an extended or unscented Kalman filter, with outlier filters, and the Rauch-Tung-Striebel smoother, from these measurements of one satellite, with their corrections, and from positions and velocities, with a numerical propagation in Cartesian coordinates: the orbit and, if wanted, the drag and reflection coefficients, the thrusts of up to two manoeuvres, the dates and durations of burns (not by the unscented filter), the parameters of the less common forces, biases of measurements, clocks of the satellite, the stations and other satellites, offsets of the stations, offset and drift of the prime meridian and of the pole in x and y, ambiguities, delays of the troposphere at zenith and the vertical content of the ionosphere, with their covariance, those of the measurements also as parameters that are found by their names; what the forces leave out enters a filter as noise that is constant or grows with time | `src/estimation` | `EstimationParity`, `NamedEstimationParity`, `ForceEstimationParity`, `BurnEstimationParity` |
| Orbit determination of several satellites at once, by the same methods: each with its own forces, manoeuvres and date of the first guess, with parameters that have the same name in common, and with orbits that are known or of which only some coordinates are looked for; also from what two satellites measure of each other when both orbits are looked for (range one-way or two-way, phase, one-way range rate, with their clocks, ambiguities, biases and corrections), and, for one satellite or several, from several measurements that count as one (`MultiplexedMeasurement`); noise for each satellite, and on its own for the numbers of the measurements; the dates and durations of burns of each (not by the unscented filter), which its fit moves twice if burns of several satellites have the same name, as Orekit does (F350 in `docs/UPSTREAM-FINDINGS.md`) | `src/estimation/several.rs` | `SeveralEstimationParity` |
| Mean orbits by an extended or an unscented Kalman filter over mean elements (`SemiAnalyticalKalmanEstimator`, `SemiAnalyticalUnscentedKalmanEstimator`), from the same measurements; the extended one also with parameters of the forces | `src/estimation/mean.rs` | `MeanEstimationParity` |
| Mean orbits by batch least squares (`BatchLSEstimator` with a `DSSTPropagatorBuilder`), from the same measurements with their corrections: mean or osculating elements, compared with the measurements as either, and, if wanted, the drag and reflection coefficients, the attraction of the Earth and of other bodies, factors for all drag and all light, and all that the measurements depend on (biases, clocks, offsets of stations and of the Earth, ambiguities, delays), with their covariance | `src/estimation/mean_batch.rs`, `src/dsst/follow.rs`, `src/measurements/forced.rs` | `MeanBatchParity`, `ForcedShiftParity` |
| Simulated measurements of all these kinds, as Orekit's `Generator` makes them, with the same corrections and noise that has a mean and a covariance (`MeasurementNoise`), of satellites that a numerical propagation in Cartesian coordinates moves: every so many seconds or in bursts, aligned with a time scale if wanted, always or only between events, one at a time or several together (`MultiplexedMeasurement`) | `src/measurements/generation.rs` | `GenerationParity` |
| Random numbers of the generator WELL19937a, even or normally distributed, and errors with a mean and a covariance made of these or of the caller's (Hipparchus's `Well19937a`, `GaussianRandomGenerator` and `CorrelatedRandomVectorGenerator`) | `src/random.rs` | `RandomParity` |
| Laser ranging data (CRD, versions 1 and 2) with the weather at any time of a pass, and its records written | `src/crd.rs` | `CrdParity` |
| First orbits from three positions (Gibbs, Herrick-Gibbs) or three directions (Laplace, Gauss, Gooding) | `src/estimation/initial.rs` | `InitialOrbitParity` |
| Rise and set over many stations, eclipses, node crossings, for two-line elements and Keplerian orbits | `src/passes.rs` | `GroundParity` |
| Event detectors on two-line elements, Keplerian, Brouwer-Lyddane and Eckstein-Hechler orbits: apsides, nodes and planes, latitude, longitude, altitude and their extrema, dates, elevation (minimum, mask, standard or ITU-R P.834 refraction, extrema, night), eclipses by the Earth, Moon or planets (umbra and penumbra), cylindrical shadow, beta angle, position angle, alignment, angular separation and its extrema, distance, closest approach, direct view, strength of the magnetic field, regions on the ground and fields of view that see part of one, intervals whose limits are adjusted, circular, elliptical and polygonal fields of view of satellites and stations, including holes and separate parts; and, or, not, shifter, slope filter, enabling predicate; checks by period, apsides and elevation; combined responses, counts, records, last occurrence and event logs | `src/events` | `EventParity` |
| The same except position angle and shifter in numerical propagation, also with manoeuvres | `src/events/watching.rs` | `NumericalEventParity` |
| Constant thrust between dates, impulses at dates, nodes and apsides, with mass loss, in numerical propagation | `src/propagation/maneuvers.rs` | `ManeuverParity` |
| Attitude laws for thrust directions: fixed, local orbital axes with an offset, towards the ground or the Earth's centre | `src/attitude.rs` | `ManeuverParity` |
| Attitudes with their rate and acceleration: constant rate, local orbital axes with an offset, spin, towards a ground point, the nadir, the Earth's centre or a body, yaw compensation and steering (also for `LofOffsetPointing`), axes along two of seven directions (`AlignedAndConstrained`), without torque, between those of one or several tables (also of offsets from local axes), and laws that follow each other at events, by a transition or at once (`AttitudesSequence`, `AttitudesSwitcher`) | `src/attitude` | `AttitudeParity` |
| The same laws for a satellite in numerical propagation, whose forces, manoeuvres and detectors follow the law that holds: laws that follow each other at events, forward and backward, at once or by a transition, also one of one's own, one whose duration depends on the state, or one that sees the coming law from another path (`withPVCoordinatesProvider`); tables, also several one after the other, and torque-free motion | `src/attitude/guidance.rs`, `src/attitude/law.rs` | `GuidanceParity` |
| Parameters with names, scales, limits, selection and a reference date (`ParameterDriver`), dates as parameters (`DateDriver`), lists in which those with the same name are one (`ParameterDriversList`), and parameters that follow each other in time (`ParameterDriversSequence`) | `src/parameters` | `ParametersParity` |
| Forces whose parameters change over time: drag with a sequence of coefficients (`IsotropicDrag`), drag and empirical accelerations by spans of time (`TimeSpanDragForce`, `TimeSpanParametricAcceleration`), in propagations and with a column of the state transition matrix for each selected parameter of each span, with Orekit's names and order, and in orbit determination | `src/forces/drag.rs`, `src/forces/empirical.rs` | `ForceParametersParity`, `ParametersEstimationParity` |
| State transition matrices with all these forces, in Cartesian coordinates or elements; derivatives for the central attraction, drag and reflection coefficients, thrusts, the parameters of the less common forces and the date of the start (`EpochDerivativesEquations`) | `src/propagation/partials`, `src/forces/partials` | `PartialsParity`, `ForcePartialsParity` |
| The same with the mass (7x7), from any matrix and any derivatives at the start, for up to 64 parameters, among them the start, stop, middle and duration of burns and of engines between dates | `src/propagation/partials/whole.rs` | `BurnPartialsParity` |
| State transition matrices of two-body motion, Brouwer-Lyddane (also derivatives by M2) and Eckstein-Hechler | `src/analytical/partials` | `MatricesParity` |
| The same for two-line elements, with derivatives by B*, and by the elements | `src/tle/partials` | `TleMatricesParity` |
| The same for navigation satellites (GPS, Galileo, BeiDou, QZSS, NavIC), in GCRF or EME2000, with derivatives by the corrections in their messages, and by the elements | `src/gnss/partials.rs` | `GnssMatricesParity` |
| Covariances: propagated with these matrices, converted between elements, position angles, local orbital frames and encounter frames (type and frame conversions also with derivatives, `FieldStateCovariance`) | `src/covariance.rs`, `src/collision/field/encounter.rs` | `PartialsParity`, `FieldEncounterParity` |
| Orbits with the rates of their elements, converted and moved under a constant force; interpolation of orbits, positions, attitudes, masses and other values between dates (`SpacecraftStateInterpolator` with the Hermite interpolators) | `src/orbits/orbit.rs`, `src/interpolation.rs` | `InterpolationParity` |
| Covariances between dates (`StateCovarianceBlender`, `StateCovarianceKeplerianHermiteInterpolator`) and along a trajectory with two-body motion (`LinearKeplerianCovarianceHandler`) | `src/covariance` | `InterpolationParity` |
| Covariances carried along with two-body motion, Brouwer-Lyddane, Eckstein-Hechler, two-line elements and navigation satellites | `src/covariance/along.rs` | `CovarianceParity` |
| Orbits kept to be asked at any date: tables of states with covariances (`Ephemeris`), the steps of a numerical propagation (`IntegratedEphemeris`), several one after the other (`AggregateBoundedPropagator`), and corrected for manoeuvres with the drift by J2 (`AdapterPropagator`, `J2DifferentialEffect`) | `src/stored.rs` | `StoredParity` |
| Probability of collision in a short encounter: Alfano 2005, Alfriend 1999 and its maximum, Chan 1997, Laas 2015, Patera 2005 (also with an integral of one's own); encounter frames (`DefaultEncounterLOF`, `ValsecchiEncounterFrame`), what other methods start from, the duration and the Mahalanobis distance; from orbits or conjunction data messages; all of these also with derivatives (`FieldShortTermEncounter2DDefinition`, custom Laas limits and Hipparchus field integrators) | `src/collision.rs`, `src/collision/field.rs`, `src/collision/field/encounter.rs` | `CollisionParity`, `FieldCollisionParity`, `FieldEncounterParity` |
| All these propagators behind one interface (`Propagator`, `BoundedPropagator`): two-body motion, Eckstein-Hechler, Brouwer-Lyddane, two-line elements, navigation satellites, SBAS, GLONASS (almanac and numerical), Intelsat, numerical propagation with every force above, motion without a central body, mean elements with mean or osculating output, kept orbits, several one after the other and with the drift by J2; one state for all (`SpacecraftState`) with attitude, mass and named numbers; new initial states, forward and backward, one after the other; what a propagation leaves behind (`EphemerisGenerator`) | `src/propagator.rs`, `src/propagator` | `PropagatorParity` |
| Handlers of steps for all of them, at every step or at equal distances, several at once that come and go (`StepHandlerMultiplexer`, `OrekitStepNormalizer`, `OrekitStepInterpolator`, `PropagationStepRecorder`) | `src/propagator/steps.rs` | `StepHandlerParity` |
| Events on the way of all of them: the detectors above with handlers that go on, stop, start anew, give another state or an impulse | `src/propagator/events.rs`, `src/events/lookout.rs` | `PropagatorEventParity` |
| Numbers that any of them computes for each state, in the order in which they depend on each other, and changes of its states (`AdditionalDataProvider`, `AbstractStateModifier`) | `src/propagator/provided.rs` | `PropagatorDataParity` |
| Mean equinoctial elements, propagated as by DSST, with the short-period terms and conversion to and from osculating elements: gravity field, also one that changes with time, the square of J2, Moon and Sun, sunlight, drag in every atmosphere above | `src/dsst` | `MeanElementsParity`, `MeanForcesParity` |
| Mean elements with the same event detectors as in numerical propagation, impulses, states that a user adds to and restarts, and with other equations beside them (`AdditionalDerivativesProvider`), which may also change the rates of the elements and of the mass | `src/dsst/course.rs` | `MeanEventsParity` |
| Derivatives of the averaged equations and of the short-period terms, and of propagated mean and osculating elements (`DSSTHarvester`), with respect to the elements and to parameters of the forces: drag and reflection coefficients and the factors of drag and sunlight, attraction of the Earth and of each body | `src/dsst` | `MeanPartialsParity`, `MeanForcesParity` |
| Orbits, clocks and attitudes of ORBEX files | `src/orbex.rs` | `OrbexParity` |
| Gravity files in the formats ICGEM, SHM, GRGS, EGM and SHA | `src/propagation/icgem.rs` | `GravityFileParity` |
| Array files of SPICE (DAF, such as SPK and binary PCK), read and written: the numbers, not the ephemerides in them | `src/daf.rs` | `DafParity` |
| Units as text, their products, quotients and powers, and conversions | `src/units.rs` | `UnitsParity` |
| Leap seconds from `UTC-TAI.history`, `LeapSecond.dat` and Bulletins A; binary time codes of CCSDS (CUC, CDS, CCS); `.Z` files | `src/time`, `src/compress.rs` | `TimeFilesParity` |
| Files by name in data folders, ZIP archives and `.gz`, `.Z` and Hatanaka files; leap seconds and Earth orientation from all files of a data folder | `src/data.rs`, `src/inflate.rs` | `DataParity` |

Everything else in Orekit is **not** ported: accelerations
in the analytical models, for motion without a central body the usual near-Earth forces in multiple shooting, position angles and events
shifted in time, and derivatives with an attitude towards the ground in another frame than that of the motion, engines switched by other events than dates, or a round shadow along axes that turn, frames of the user in files, orbit determination, multiple shooting and analytical models (`frames::Tree` converts what goes in and comes out), most file
formats (Orekit itself cannot write STK and ORBEX files). Angular separation extrema use bodies and stations in GCRF or TEME.
Ring-shaped fields use spherical polygons with holes, as in Orekit. Checks by apside and elevation require an orbit.
Handlers work on returned lists of satellite, detector, date and direction. They do not store full or reset states, secondary trajectories or Java callbacks. An impulse along the propagator's own attitude, if that points to the ground, can
differ from Orekit's in the last digits. Navigation messages are fitted to states only, not to measurements (Orekit's `BatchLSEstimator` accepts a `GNSSPropagatorBuilder`, but with wrong derivatives, finding F302),
and what only some messages have, as delays of single signals, is not kept by a factory;
GLONASS and SBAS satellites are not fitted, because their builders in Orekit are no `PropagatorBuilder`s.
Orbit models are fitted without parameters of forces, impulses or a free attraction in DSST and numerical propagation; integrated derivatives need Cartesian
coordinates and DSST the mean longitude argument.
Of the parameters of the models that correct measurements only the delay at zenith and the content of a thin layer can be found. What moves a station has no derivatives, as in Orekit, and other forces than the central attraction are constant from the state given to the signal, as in Orekit. The prime meridian and the pole that orbit determination finds are the same for all stations, as Orekit names their parameters alike, and need the reference dates that Orekit's estimators would fill in. A correction that is found by finite differences takes the usual scales of the parameters of a station.
In orbit determination, satellites that send signals and whose orbits are not looked for move on two-body orbits. Mean orbits are found for one satellite at a time. A filter with more than 64 unknowns may round differently from Orekit. There are no other parameters of forces or measurements than those named, at most 8 of forces for each satellite, among them no attraction of a body and no factor for all drag or all light together with the usual drag or sunlight. Parameters keep the limits of Orekit. The unscented filter copies two errors of Orekit: it can take good measurements for outliers, and burns the propellant of a manoeuvre many times (F96 and F100). Filters for several satellites copy more of them (F89, F310 to F313 and F316), and fits with several measurements as one copy F316 and F317.
Batch least squares with mean elements takes the derivatives of osculating elements to be those of the mean ones, as Orekit does (F287).
The filters over mean elements find no parameters of measurements, since Orekit's fail there, and the unscented one no parameters of forces for the same reason. They copy errors of Orekit: they add the correction of a parameter again after each step (F283 and F285), they ignore measurements that are all at one date and can apply the last correction twice; the unscented one also uses outliers unless they are far beyond the limit, and takes uncertainties of the eccentricity below some centimeters for none.
The noise of simulated measurements comes after all corrections, wherever Orekit's user adds that modifier, and WELL19937a is the only random generator of Hipparchus; satellites that share a source of noise take turns, while in Orekit it depends on threads who comes first. Detectors that stop a satellite are refused, and so are bursts that Orekit would never stop choosing (F210). Filters by value are left to the caller. If a detector looks at another satellite than a single measured one, all its events count, while in Orekit it depends on how far that propagator has come (F211).
Probabilities of collision need both orbits in one inertial frame (see F263 in `docs/UPSTREAM-FINDINGS.md`); field covariances (`FieldStateCovariance`) convert types and between the orbit's inertial frame, `LOFType` and `EncounterLOF` (not between two different inertial frames, and without `shiftedBy`). Covariances along Brouwer-Lyddane, Eckstein-Hechler and navigation satellites can be given about elements and inertial local orbital frames only: those that turn need the acceleration of the model.
Manoeuvres of mean elements are impulses, as Orekit's DSST has no engines that burn for some time; after an event has changed an osculating state, the short-period terms stay those of before, as in Orekit (F342), and the propagation fails where the change ends a resonance (F343). There are at most 8 numbers with other equations, and derivatives are not given together with events or other equations. Derivatives of osculating elements are given as Orekit adds them up and by the chain rule, which Orekit does not follow (F341); they are with respect to the mean elements at the start, and propagation with numbers that carry derivatives (`FieldDSSTPropagator`) is not ported. Mean elements are propagated with Orekit's default limits for the short-period terms (whose errors for drag and sunlight are copied, see F94). Drag and sunlight act there on a sphere: panels, lift, other limits for the drag than 1000 km above the ground (`setRbar`) and another atmosphere for the derivatives than for the density are not ported. Gravity fields that change with time come from a file whose coefficients are normalized, not from a provider.
Manoeuvres in the analytical models are impulses, and Eckstein-Hechler and Brouwer-Lyddane models from mean elements get no changes. Other manoeuvres with matrices or in orbit determination have constant thrust and start and stop at dates; engines with other triggers or a thrust that varies belong to the less common forces. Manoeuvres use the rotation of an attitude only. Attitudes are seen from GCRF or the frame of a propagation, and the nadir has no motion for a state without acceleration. Laws follow each other for a satellite on a Keplerian orbit, there only by events that do not depend on the attitude and with the usual transitions seen from its own path, or in numerical propagation. There a propagation always begins with the law that it is told, so the changes of one before are not remembered; what changes the laws cannot look at other satellites; and state transition matrices, orbit determination, mean elements and motion without a central body cannot use laws that follow each other, tables or torque-free motion. Where there is no attitude, as outside of a table, the propagation fails as in Orekit, and forces do not see yaw compensation and steering, as there (F320 in `docs/UPSTREAM-FINDINGS.md`). Those of navigation satellites are relative to GCRF only; as in Orekit, they depend on the dates asked for before (F110).
Derivatives of the less common forces are missing, and matrices and orbit determination with them refused, for shadows that turn with the Moon and for engines that anything but dates or the night at a place starts. The unscented filter needs no derivatives and takes these too. Drag with coefficients along time stops a propagation where there is none, as in Orekit. With three or more parameters of the drag of one force (in orbit determination two), Orekit silently takes the derivatives of the density from other formulas, so that all of the matrix changes with the number of parameters; the port copies this (F226 in `docs/UPSTREAM-FINDINGS.md`). Where a law has no turning rate for a state, Orekit's matrices stop with an error (F75); the port goes on if no force needs that rate. What starts an engine cannot depend on other satellites. The effect of a small impulse is for orbits given by position and velocity. Orbits are propagated in inertial frames only, as in Orekit. In other frames than GCRF (`Seen::among`) these are refused: laws that follow each other; extrema of latitude, longitude and angular separation as events; pointing to the nadir where its turning rate is needed (impulses along the propagator's own attitude, angles of the attitude as events), unless the law is given in GCRF and the Earth is the central body; matrices with sunlight, less common forces, derivatives by the date of the start or by dates and durations of burns, and thrust while pointing to the ground, and all matrices of motion without a central body; events and derivatives of mean elements. DSST gives states at chosen dates as Orekit's step handlers get them, which its ephemeris does not always (F390 in `docs/UPSTREAM-FINDINGS.md`).
For optimal control, `control::Equations` takes the Cartesian state and its adjoint variables in a frame of a tree. The terms are ordered and optional. They cover Kepler, absolute or third-body attraction, J2 and inertial forces.
The Hamiltonian uses the state in the force terms. `provider_hamiltonian` reproduces Orekit's use of the adjoint variables there (F155). Both omit the term of the thrust (F156).
For propagation and single shooting, `Equations::propagate` and `Shooting::solve_in` accept the same forces. Use `Equations::boundary` for endpoints in other frames. The Cartesian check uses norms by default and can be supplied to `solve_checking`. The mass adjoint has a separate tolerance. An unsuccessful search returns the last candidate evaluated, including its iteration count. A singular system or failed propagation gives an error.
The Dormand-Prince methods (5(4) and 8(5,3)) require inertial forces in a turning frame. As in Orekit, midpoint, classical Runge-Kutta and Luther require a pseudo-inertial frame (F411) and use the maximum step as their fixed step. The port copies the errors in two costs and the search (F157 to F162). The general Field interfaces for control are missing.
Corrected Lambert transfers need the matrices of the motion on the way, and what those cannot do is refused here too: small effects and propagators one after the other, and forces without derivatives. The frame of the two places is GCRF for numerical propagation, that of the motion without a central body, and
that of the satellite for two-line elements and navigation satellites. A transfer back in time ignores the number of turns, as in Orekit (F409 in `docs/UPSTREAM-FINDINGS.md`).
Impulses for a mean semi-major axis take the theories of Brouwer-Lyddane, Eckstein-Hechler, SGP4 and DSST by a search for the fixed point. The one of DSST has the zonal terms of degree 2 to 6 alone, with the axis of the frame; other forces of it are missing there. By least squares Orekit always fails (F410).
Any motion with a central body can have such impulses; without one there is no orbit, and the propagation fails, as in Orekit.
In Java, matrices of orbit models are computed from the start for every date, here once per orbit. They are for orbits that begin at the state given, as in Orekit (see F257 to F262 in `docs/UPSTREAM-FINDINGS.md`).
Matrices with the date of the start among the parameters, with detectors that watch, or of motion without a central body start from the identity (and derivatives for the date of the start from 0, see F225) and
take at most 16 parameters. Those with the mass, from another beginning, or by dates and durations of burns are for propagations without detectors of the caller's own. As in Orekit, the derivative by the start of a burn that starts
with the propagation is zero, and derivatives by the start of any burn are off by about 1 % or more unless the matrix has the mass (F345 and F346 in `docs/UPSTREAM-FINDINGS.md`). Orekit has no parameters for single
gravity coefficients, only for the central attraction, and nor has the port. As in Orekit, matrices ignore that an impulse may depend on the state and are only
good to about 1e-3 with sunlight and shadow (F72 and F74 in `docs/UPSTREAM-FINDINGS.md`). Covariances are converted for orbits in GCRF given by position and
velocity, not between other frames.
In the tree of frames, tides in the Earth orientation are exact, frames of a satellite follow an orbit, two-line elements or any function of the date, and a `Tree` keeps no field transforms.
Interpolation works in the frame of its samples, whose results can then be converted, and carries no additional data that are not numbers. Covariances along a trajectory need Cartesian orbits, or orbits given by elements on which only the central body acts.
Behind the interface for all propagators (`src/propagator.rs`) there are no matrices, no numbers that are integrated beside the motion and no propagation of several satellites in step, and only propagators by formula take changes of their states on the way; the functions of each propagator have them as far as this table says.
States of numerical propagation and of mean elements are in GCRF, and detectors work in GCRF, TEME and the frames of bodies. Where Orekit goes on with a state that is not a number, or for ever, a propagator gives an error. It may also give one where forces are so large that they throw a satellite 1e43 m away within a nanosecond, for which Orekit still has a state (one of 3,000 random satellites that began low in the atmosphere).
There is no attitude towards the nadir with its rate for a satellite whose acceleration is exactly zero, such as one from a table without rates.
`src/stored.rs` alone gives no attitudes but those of tables and keeps neither mean elements nor what detectors watch; what a propagator of the interface leaves behind does. At a date where
two steps of a propagation meet, an `IntegratedEphemeris` that was asked before may take the other step than Rust, which answers like a new one.
Keep using Java for those.

Dates, time scales, coordinates, frames and orbits have derivatives (`FieldAbsoluteDate`, `FieldPVCoordinates`, `FieldTransform`, `FieldOrbit`, `EncounterLOF`), and so have states of satellites with their interpolation (`FieldSpacecraftState`), propagators and events (`FieldPropagator`, `FieldEventDetector`). Of the forces of numerical propagation only J2, constant thrust between dates and impulses have derivatives, others are for the user to give; mean elements have them for gravity and other bodies, not for drag and sunlight, and their short-period terms always come from three dates of each step. Of the detectors with derivatives `FieldOfViewDetector` is missing, and so are those of attitude laws, events that make detectors look again (`RESET_EVENTS`), and handlers that come or go during a propagation. What a propagator kept (`getEphemerisGenerator`) is a copy, so a later change of the propagator does not reach it as in Orekit. Frames that hang by code of the user have derivatives only if that code gives them (`FieldTree::give`), and what moves along two-line elements has none: a clear error (`FrameError`) says so. Offsets of UTC before 1972 have no derivatives, as in Orekit (F297 in `docs/UPSTREAM-FINDINGS.md`). Dates more than ten million years away are not compared.
Relative motion, without and with derivatives, keeps the inertial frame of the target's orbit: also the impulses of `FieldRelativeManeuverComputer.convertToImpulseManeuver` come in that frame. Its impulses are computed for given orbits of the target; events of a propagation start those of a chaser whose size is given. With navigation satellites as targets, a chaser is known only after the last change of the orbit, since a new state holds there for all dates (F266).

The models of the Earth's environment have all versions with derivatives that Orekit has; its magnetic field, GPT, grids of VMF and displacements have none. NRLMSISE-00 has only the solar time that Orekit takes by default, and only the whole density.
Densities with derivatives are `None` below the lowest altitude of a model and outside the dates of its data, and so is a line that passes by the geoid. Weather and delays in the troposphere with derivatives are `None` where Orekit throws an exception: south of the grids of GPT2 and its successors, outside a table of delays, and above 99 degrees Celsius with the steam table. So are delays in the ionosphere outside the dates of a file of maps, and those of NeQuick where Orekit cannot integrate.
Predicted solar activity can only be chosen for the drag of `RustForces`. JB2006, JB2008, DTM2000 and the
exponential model likewise, JB2006 with constant activity, and stations move with
their displacements only in measurements, orbit determination and simulated measurements. GPT2 and its successors give NaN south of their grid and in the gap of one that does not go around the Earth, and densities
below the lowest altitude of a model are NaN, where Orekit throws an exception. Damaged files of these models and of gravity fields that Orekit reads while losing or inventing data (VMF, GPT, IONEX, magnetic field, solar activity, BLQ)
are refused by `parse`; `read` with `Reading::like_orekit()` gives the data that Orekit gives, and a list of what is wrong (table in `docs/PORTING.md`).

A measurement can have at most 28 parameters that matter for the time its signals travel, one between satellites 27. Generated measurements have clocks of three numbers, and orbit determination with mean elements is compared with those only. As in Orekit, the offset of a constant clock has no derivatives, and positions and velocities have none by a clock. Two satellites that share a clock whose parameters are looked for work in all measurements, where Orekit ends most of them with an exception (F278 in `docs/UPSTREAM-FINDINGS.md`).

Observation types, satellite systems and time scales of a program have names of at most three characters, different types have different names, and scales with a constant offset from TAI, UTC or that of GLONASS. The scales
for writing navigation files, which Orekit can take from a function too, are those of the format. Event records in observation files are listed, but changes of the header in them have no
effect, neither in Orekit nor here, and they are not written. Orekit gives nothing of the navigation messages L1OC and L3OC of GLONASS, so there is nothing of them here.
A navigation file that ends within a message gives that message with values that Orekit makes up (F32); `Messages::unfinished` tells. A date without seconds in version 2 is refused, unless the file is read like Orekit.
Damaged and unfinished GNSS files (ANTEX, RINEX observations and clocks, Hatanaka compression, SINEX, biases, YUMA, SEM) that Orekit reads while losing or inventing data are refused by `parse`; `read` with `Reading::like_orekit()` gives the data that Orekit gives, and a list of what is wrong (table in `docs/PORTING.md`).
Antennas, eccentricities and biases are only given when they are valid, unlike in Orekit.
Where other parameters of measurements were estimated besides the ambiguities, integers for these are found from numbers alone, not from their parameters, with which Orekit fails (F105 in `docs/UPSTREAM-FINDINGS.md`); other orders of candidates than by distance are missing. The client of casters (NTRIP) and delays by the electron content of IGS messages are missing. Subframes of GPS have the wrong signs and units that Orekit gives them (F115 to F118); use RTCM messages or RINEX files for orbits.
Smoothers give smoothed ranges, not the histories of their filters. All of these copy errors of Orekit (F101 to F103 and F106 to F109).

Files with Earth orientation and leap seconds are refused if Orekit skips a line or a table of them, takes 0 for what is missing, or misreads their units by a factor of 1000 (F139 in
`docs/UPSTREAM-FINDINGS.md`: Bulletin B and EOP C04 in XML, Bulletins A and B in CSV). With `Reading::like_orekit()` they give the data that Orekit gives, and a list of what is wrong; so do ORBEX and
SPICE files, and the search for files (`Data::read_earth`). Refused in any case are fewer than four days of Earth orientation, which Orekit reads but cannot use. Ways through points are Earth-fixed, and trends start their fit from given coefficients.

Earth orientation from SINEX: with several estimates the last day is wrong, as in Orekit (F205 in `docs/UPSTREAM-FINDINGS.md`). Several bias files read as one must have the same time system, or be read like Orekit. SPICE files whose summaries go round in a circle, which Orekit reads without end, are refused in any case.

Files with data are searched for in folders, archives and single files, not on the class path or a network. Where Orekit skips a damaged file or archive because it found others, `Data::find` gives an error; `Data::read` can do the same as Orekit.
Joined clock files lose data as in Orekit: of those that start at the same date only the first given is used, and where files overlap, lines of both are kept but one, so that the clock has no value next to dates that come twice (F220 in the part on units, times and compressed files in `docs/UPSTREAM-FINDINGS.md`).

Units with numbers of more than 31 bits are refused; Orekit takes other numbers, and so does `Unit::read` with `Reading::like_orekit()`. A point
in a unit is a multiplication, as in Orekit: `2.5m` is 10 m. `.Z` files made with `compress -C`, or with `-b` below 16 and a cleared table, cannot be read by either.

In the delays with derivatives, coefficients and delays at zenith from grids of VMF are constants for one place and date, as in Orekit.

Limits of the ephemeris files: states can be converted without a frame tree to GCRF and ITRF from GCRF, ICRF, EME2000 and TEME
around the Earth, and from the Earth-fixed frame of CPF and STK files; from any frame that an OEM, CPF, STK file, IIRV or SP3 file names, a tree converts them to any other one (`Track::placed`, `Sp3::placed`).
Orekit has no frame for the mean equator of B1950 and the systems for JPL in an IIRV. Units in XML may be any that fit, as `m` for `km`; lines of text have none, and are in km and s. Damaged files are read as Orekit reads them:
an OEM without some of its numbers in XML (NaN), covariances without all rows (left out), CPF lines that are unknown or in the wrong place (skipped), STK files with more or fewer points than announced, IIRV lines
with a wrong checksum (skipped) and vectors with another type, source or originator (`Iirv::others`). State vectors without a date are refused, unless an OEM is read with `Reading::like_orekit()`: their date is not a number then. Still refused: an empty covariance in XML (`null` in Orekit), and an OEM that ends after metadata, where Orekit stops with a `NullPointerException`.

Limits of the other CCSDS messages: dates in UT1 and GMST need Earth orientation data, and those in MET, MRT and SCLK the date of the mission, except in OCM and ACM, which have `EPOCH_TZERO` (`Times`; TDM and CDM have none, as in Orekit). Messages in the clock of a satellite are not read as they were written, just as in Orekit (F330). Frames and centres are given
by name, and attitudes from the outer frame that a message names; `Names` makes frames of a tree from the names, always the same one for the same names, and converts. ICRF alone, MCI and other
centres than the Earth need an ephemeris. States of an OCM become coordinates, with interpolation between them, only if they are Cartesian, Keplerian,
equinoctial or geodetic (`Ocm::orbits`); Orekit cannot convert other elements either. Geodetic ones need the ellipsoid of the body, which Orekit forgets if the last trajectory has other elements (F332). Attitudes of an ACM are those of the line before, turned on with its rate, and
NaN without rates (F126 in `docs/UPSTREAM-FINDINGS.md`). Messages with missing or repeated parts
are read as Orekit reads them: parts without end are left out, a missing `MISS_DISTANCE`, `MAN_BEGIN_TIME` or moment of inertia is 0, and manoeuvres of an APM segment are also in those after it; the start of each source file lists what happens.
Refused, but read by `read` with `Reading::like_orekit()`: times that are NaN, APM and attitudes without `EPOCH` (dates that are not numbers), a TDM segment whose data end twice (metadata and data `null` in Orekit, empty here), AEM data without `DATA_START`, which end up in the segment before (F333), AEM metadata without an end that lack keys, and large numbers in units.
Still refused, because Orekit's result cannot be used: CDM without objects, OCM and ACM without metadata, and keys that change the columns of a table in an OCM or ACM after its first line. A message without `CREATION_DATE` cannot be written, where
Orekit puts in the present time, nor XML with `&` or `<` in a text, which Orekit does not escape. Writing does not keep all of a message, just as in Orekit (F85).
Messages written piece by piece, or from other files, copy what Orekit does wrong there (F248 to F251): XML of a streamed OCM is not valid, and its dates are in UTC. Header and metadata come from a message with `CREATION_DATE`; an OCM has one kind
of elements, not those that Orekit does not support either, and orbital elements only in the frames by name that do not turn.

## Any propagator

A function that takes `&mut dyn Propagator` works with all of them, and a list may hold different ones. `examples/propagators.rs` runs (`cargo run --release --example propagators`), and
`docs/PORTING.md` gives the reasons for the interface.

```rust
fn passes<'a>(satellite: &mut dyn Propagator<'a>, scene: &Scene, node: &Detector, hours: f64) -> Result<Vec<Epoch>, Error> {
    let (mut found, mut recorder) = (Vec::new(), Recorder::default());
    let start = satellite.start().ok_or(Error::NoState)?;
    let mut heard = |event: &Event| { found.push(event.state.date); Ok(Answer::Continue) };
    let events = Events { scene, detectors: std::slice::from_ref(node), handler: &mut heard };
    let end = satellite.go(start.shifted(3600.0 * hours), Along { steps: Some(&mut recorder), events: Some(events), keep: true })?;
    println!("{} steps up to {:?}", recorder.states.len(), end.position());
    // what is left behind is a propagator too
    let mut way = satellite.ephemeris().expect("it was asked for");
    println!("halfway {:?}", way.propagate(start.shifted(1800.0 * hours))?.position());
    Ok(found)
}
```

## Running it

Needs Rust, JDK 25, a compiled Orekit checkout and an orekit-data folder; `tools/env.sh` says where they are.

| Command | Does |
|---|---|
| `tools/build.sh` | builds the library and the bridge |
| `tools/quick.sh TidesParity ...` | rebuild in seconds while working and compare the named parts with Java; same bits, slower library |
| `tools/parity.sh` | runs every comparison with Java; exit status 0 only if all bits match |
| `tools/check-frame-tests.sh` | makes small errors in the frames and shows that the comparisons notice |
| `tools/check-ccsds-tests.sh` | the same for the CCSDS messages |
| `tools/check-event-tests.sh` | the same for event detectors |
| `tools/check-small-errors.sh [Force]` | the same for most other parts, or only for the named one; its first lines say which |
| `tools/check-arch.sh` | all comparisons for each x86-64 level this CPU has |
| `tools/check-machine.sh <ssh host>` | runs the Rust code on another machine and compares the bits; it needs Rust, not Java |
| `tools/java.sh TleBench` (or `FrameBench`, `EarthFramesBench`, `FrameTreeBench`, `PropagationBench`, `ManeuverBench`, `PartialsBench`, `EventBench`, `CcsdsBench`, `PiecesBench`) | timings |
| `tools/bench-process.sh` | time, CPU and memory of whole processes |
| `tools/java.sh UpstreamFindings` | reproduces `docs/UPSTREAM-FINDINGS.md` using Java code only |
| `tools/number-findings.sh` | gives the findings of a joined branch their numbers |
| `tools/findings-slides.sh [--run]` | writes `docs/upstream-findings.html`, one slide per finding; stops if a number is not in the Java output |

From Java, use `RustContext`, `RustTles`, `RustFrames`, `RustEarthFrames`, `RustFrameTree`, `RustEphemeris`, `RustBodyFrames`, `RustThreeBody`, `RustFreeMotion`, `RustTessellation`, `RustGeometry`, `RustWalker`, `RustShapes`, `RustGravity`,
`RustTides`, `RustPropagation`, `RustForces`, `RustManeuvers`, `RustImpulses`, `RustAttitudes`, `RustGuidance`, `RustPartials`, `RustCovariance`, `RustInterpolation`, `RustStored`, `RustKepler`, `RustElements`, `RustAnalytical`, `RustFlights`, `RustMatrices`, `RustAlmanacs`, `RustAveraged`, `RustConversion`, `RustGnssFactory`, `RustGround`,
`RustMeasurements`, `RustGeneration`, `RustRandom`, `RustEstimation`, `RustInitialOrbit`, `RustCollision`, `RustCrd`, `RustMeanElements`, `RustEvents`, `RustFieldOfView`, `RustWeather`, `RustLambert`, `RustRelativeMotion`, `RustControl`, `RustSp3`, `RustOrbex`, `RustUnits`, `RustDates`, `RustData`, `RustDaf`, `RustEphemerisFile`, `RustCcsds`, `RustNames`, `RustMessageStream`, `RustGnss`, `RustTroposphere`, `RustIonosphere`, `RustEarthModels`, `RustDelayPartials`,
`RustMagneticField`, `RustGeoid`, `RustAirDensity`, `RustDensityGradient`, `RustClock`, `RustDisplacement`, `RustGnssFiles`, `RustGnssProcessing`, `RustGnssAttitudes`, `RustGnssMessages`, `RustGpsSubFrames` and `RustUtilities` in `bridge/`, next to
normal Orekit code.
Run with `--enable-native-access=ALL-UNNAMED -Dorekit.rs.lib=<path to liborekit_rs.so>`.

For direct checks even where a detector has no zero, run
`JAVA_OPTS="-Xmx2g -Dsamples=true" tools/java.sh EventParity 20000 "extreme separation,radio,polygon,planet,adaptive,handlers"`.
This compares initial values and check intervals and exercises the handlers. The ordinary run compares event dates in both directions, including searches that start or end at earlier events.

## Exact and fast

Orekit's ready-made ITRF interpolates between cached points, and its last digits depend on earlier calls. The Rust
transform is always the exact one, equal to `FramesFactory.getNonInterpolatingTransform`. Tides are exact too, like `SolidTides` and `OceanTides` built with fewer
than two interpolation points. For propagation, passes and eclipses
there is also an opt-in `fast` mode that interpolates precession-nutation on a fixed grid. It is not bit-identical: rotations differ
by at most 3.3e-16 rad (2 nm on the ground) over the 69 days tested by `examples/frames.rs`.

Integrating Keplerian elements can fail for nearly circular orbits, here as in Orekit: a trial step reaches a negative
eccentricity.

## Speed

Ryzen 7 7735HS, portable build, medians after warm-up, 2026-12-22; for broadcast orbits and files (`GnssParity`, `GnssFilesParity`), the best of 4 to 60 rounds. Timings vary by some tens of percent between runs.

| Task | Orekit | Rust | Ratio |
|---|---|---|---|
| SGP4, low orbits, 1 thread | 372 ns/point | 101 ns/point | 3.7 |
| SDP4, geosynchronous, 1 thread | 752 ns/point | 201 ns/point | 3.7 |
| SDP4, 12-hour eccentric, 1 thread | 991 ns/point | 350 ns/point | 2.8 |
| GCRF to ITRF, exact, 1 thread | 70 us/date | 19 us/date | 3.8 |
| GCRF to true of date (TOD), IERS 2010, exact, 1 thread | 230 us/date | 32 us/date | 7 |
| GCRF to ITRF through the equinox, IERS 2010, exact, 1 thread | 470 us/date | 32 us/date | 15 |
| Tree of frames, GCRF to a station below exact ITRF, 1 thread (4 cores in the cloud, 2026-12-25) | 86 us/date | 26 us/date | 3.3 |
| Same machine, local orbital frame to GCRF; 5 fixed frames of the user | 3.6; 1.3 us/date | 2.4; 1.1 us/date | 1.5; 1.2 |
| Broadcast orbits, 32 satellites at 1,000 dates, Earth-fixed, 1 thread | 1,110 ns/point | 153 ns/point | 7 |
| Same in GCRF with clocks, Orekit's usual frame against the exact one | 5,010 ns/point | 790 ns/point | 6 |
| 24 GLONASS satellites, one day in steps of 60 s, 1 thread | 88 ms | 5.2 ms | 17 |
| RINEX navigation file, 354 kB | 2.7 ms | 1.5 ms | 1.9 |
| Observations of one day every 30 s, 8.5 MB Hatanaka compressed | 492 ms | 107 ms | 4.6 |
| The same uncompressed, 29.7 MB | 291 ms | 61 ms | 4.8 |
| RINEX clock file, 60 satellites every 30 s for a day, 13.8 MB | 125 ms | 31 ms | 4.0 |
| Clock interpolated through 4 of its lines, 1 thread | 329 ns | 102 ns | 3.2 |
| ANTEX file, 0.1 MB | 1.6 ms | 0.44 ms | 3.6 |
| Phase center variation in a direction, with azimuth | 134 ns | 137 ns | 1.0 |
| SINEX station file, 0.2 MB | 1.5 ms | 0.70 ms | 2.1 |
| One satellite-day, gravity 36x36, exact frames, 16 threads | 20.3 ms | 4.0 ms | 5.0 |
| Same, Orekit's usual frame against Rust `fast` | 2.07 ms | 0.51 ms | 4.0 |
| One satellite-day, gravity 120x120, usual against `fast` | 12.9 ms | 3.6 ms | 3.5 |
| Same with 36x36, Moon, Sun, relativity, drag, usual against `fast`, 8 threads | 8.2 ms | 1.4 ms | 5.8 |
| Same with solid and ocean tides 20x20 | 37 ms | 3.9 ms | 9.5 |
| One satellite-day with the state transition matrix, 36x36, exact frames, 8 threads | 54.5 ms | 6.7 ms | 8.1 |
| Same, usual against `fast` | 6.5 ms | 1.2 ms | 5.5 |
| Same with Moon, Sun, relativity, sunlight, drag, and derivatives for mu, Cd and Cr | 52 ms | 5.0 ms | 10 |
| Passes of one satellite over 4 stations, 3 days, usual against `fast`, 8 threads | 2.2 ms | 0.49 ms | 4.4 |
| Eclipses of one satellite, 3 days, usual against `fast`, 8 threads | 1.1 ms | 0.21 ms | 5.2 |
| Passes of 128 satellites over 10 stations, one day, usual against `fast`, 8 threads | 8.7 ms/satellite | 1.4 ms | 6.1 |
| Same, usual against `exact` | 8.7 ms/satellite | 3.7 ms | 2.3 |
| Umbra; nodes, latitude and altitude; square views of 10 stations; same conditions | 1.4; 2.6; 8.4 ms | 0.31; 0.51; 1.5 ms | 4.6; 5.1; 5.7 |
| All of these together, `fast`; `exact` | 23 ms | 3.7; 9.2 ms | 6.3; 2.5 |
| Numerical, gravity 36x36, 32 satellites, 10 stations and umbra, `fast`; `exact` | 9.6 ms | 2.8; 14.3 ms | 3.4; 0.7 |
| Brouwer-Lyddane, 1 thread | 3030 ns/point | 405 ns/point | 7.5 |
| Eckstein-Hechler, 1 thread | 2070 ns/point | 288 ns/point | 7.2 |
| Matrix of two-body motion; Brouwer-Lyddane; Eckstein-Hechler, 100 dates per orbit, 1 thread | 9.6; 829; 339 us | 0.65; 1.8; 3.3 us | 15; 460; 100 |
| Matrix of SGP4 in a low orbit; SDP4, geostationary, 100 dates per orbit, 1 thread | 324; 650 us | 0.88; 1.3 us | 370; 510 |
| Matrix of a GPS satellite, 100 dates per message, 1 thread | 6.8 ms | 26 us | 260 |
| Keplerian orbits, 1 thread | 401 ns/point | 118 ns/point | 3.4 |
| NRLMSISE-00 density, 1 thread | 15.7 us | 3.8 us | 4.1 |
| JB2008 density at 450 km, 1 thread | 24.0 us | 10.2 us | 2.3 |
| DTM2000 density at 450 km, 1 thread | 2363 ns | 684 ns | 3.5 |
| GPT3 weather and Vienna coefficients, 1 thread | 3212 ns | 347 ns | 9.3 |
| Vienna 3 mapping, one station, 1 thread | 2100 ns | 244 ns | 8.6 |
| Ionosphere maps, one receiver, 1 thread | 1307 ns | 897 ns | 1.5 |
| NeQuick (Galileo), one signal, 1 thread | 2.03 ms | 1.17 ms | 1.7 |
| Magnetic field, degree 13, 1 thread | 825 ns | 660 ns | 1.3 |
| Solid tides at 40 stations, per station and date, 1 thread | 4044 ns | 610 ns | 6.6 |
| Ocean loading at 8 stations, per station and date, 1 thread | 130 us | 33 us | 4.0 |
| Lambert's problem, 1 thread | 570 ns | 424 ns | 1.3 |
| Optimal thrust: one search of at most 5 iterations, 1 thread | 9.90 ms | 0.40 ms | 24.5 |
| SP3 file of 1.7 MB: reading | 28.7 ms | 4.3 ms | 6.7 |
| SP3: one interpolated point, 1 thread | 575 ns | 116 ns | 5.0 |
| CDM, 5 kB of text: reading | 0.31 ms | 0.034 ms | 9 |
| TDM of 100,000 observations, 4.8 MB: reading | 378 ms | 27.5 ms | 14 |
| Same: writing | 60 ms | 22 ms | 2.7 |
| AEM of 50,000 quaternions, 3.6 MB: reading | 109 ms | 14.5 ms | 8 |
| OCM of 50,000 states, 5.2 MB: reading | 134 ms | 19.4 ms | 7 |
| Gravity file EIGEN-6S to 240x240: reading | 45.8 ms | 16.6 ms | 2.8 |
| Any propagator, calls with random laws, exact frames, 1 thread (4 cores in the cloud, 2026-12-27): two-body motion; Brouwer-Lyddane; Eckstein-Hechler | 72; 156; 206 us/call | 48; 76; 100 us | 1.5; 2.0; 2.1 |
| Same: two-line elements; GPS and others; SBAS; GLONASS; Intelsat | 212; 145; 164; 284; 212 us/call | 104; 104; 99; 132; 114 us | 2.0; 1.4; 1.7; 2.2; 1.9 |
| Same: stored orbits; with small effects or joined | 29; 100 us/call | 17; 53 us | 1.6; 1.9 |
| Same: numerical propagation; mean elements; no central body; numerical GLONASS | 7.4; 8.5; 1.4; 9.0 ms/call | 1.6; 3.9; 0.34; 0.12 ms | 4.5; 2.2; 4.0; 77 |

The rows from Keplerian orbits down are printed by the parity tests, those with matrices by `PartialsBench`, those about 128 and 32
satellites by `EventBench`, those of CCSDS messages (the best of at least ten runs) by `CcsdsBench`, those of any propagator by `PropagatorBench`, the ones above them by `PiecesBench`.

**Rust `exact` is slower than Orekit's usual frame** (4.0 against 2.1 ms at 36x36, and 4.5 against 1.9 ms for passes),
because it evaluates 1,312 nutation terms at every date it needs. Searches for events look for sign changes with interpolated frames and compute exact ones only around
events and where a sign is in doubt, which gives the same bits. Use `fast` unless matching bits matter.

Orbits with derivatives (on a shared Xeon, 1 thread, printed by `FieldOrbitParity`): everything the comparison asks of one orbit, with its conversions, shifts and Jacobians, takes 166 us in Orekit and 20 us in Rust without parameters, 345 and
98 us with six, 640 and 296 us with twenty; interpolation between four orbits 39 and 10 us with six.

Frames with derivatives (same machine, 1 thread, printed by `FieldFrameParity` and `FieldGroundParity`): the transform from GCRF to ITRF at a date with six parameters takes 1210 us in Orekit and 98 us in Rust, with twenty 1912 and 164 us, with time derivatives of
second order 720 and 142 us; what a station sees of a satellite 847 and 57 us with six parameters.

Weather and delays with derivatives (same machine, 1 thread, printed by `FieldWeatherParity`, `FieldTroposphereParity` and `FieldIonosphereParity`, the mean over all their cases): weather with six parameters takes 20 us in Orekit and 3.2 us in Rust, with twenty 57 and
6.5 us; delays in the troposphere 114 and 6.3 us with six, 184 and 14.6 us with twenty; delays in the ionosphere, most of which is NeQuick, 9.9 and 0.38 ms with six, 18.2 and 1.2 ms with twenty.

What the interface for all propagators adds to the functions behind it (same machine as above, 1 thread, printed by `examples/propagator_speed.rs`), for one date by the function, as a whole state with its attitude, and as a call of
`&mut dyn Propagator`, which looks at its start as well: two-body motion 460, 610 and 1,250 ns, Eckstein-Hechler 770, 1,840 and 3,840 ns, Brouwer-Lyddane 1,250, 1,730 and 3,570 ns, two-line elements 150, 780 and 1,640 ns. A numerical day and 30 days of mean
elements take as long as with the functions, within the noise of the machine, and about a quarter more if the steps are kept.

Orekit allocates 350 to 940 bytes per SGP4/SDP4 point; the Rust loops allocate nothing per point.

The observations of that day take 82 MB as Java objects and 18 MB in Rust, the clocks 29 and 8 MB (heap after garbage collection against
the size of the tables; printed by `GnssFilesParity`). Writing RINEX files takes 7.2 ms in Orekit and 1.9 ms in Rust for 0.6 MB of observations (on an M1, printed by `RinexWriterParity`).

Whole processes, including start-up and reading data (`tools/bench-process.sh`, 8 threads):

| Task | Program | Elapsed | CPU | Peak memory |
|---|---|---|---|---|
| 6,000 satellites, one day by the minute, TLE to ITRF | Orekit, default heap | 1.50 s | 9.1 s | 743 MB |
| | Orekit, heap limited to 96 MB | 1.54 s | 9.3 s | 181 MB |
| | Java with the Rust bridge | 0.55 s | 2.3 s | 107 MB |
| | Rust alone (`examples/catalogue.rs`) | 0.19 s | 1.5 s | 9 MB |
| 128 satellites, three days, gravity 36x36 | Orekit, default heap | 1.94 s | 14.6 s | 687 MB |
| | Java with the Rust bridge (`fast`) | 0.48 s | 2.3 s | 128 MB |
| Same with state transition matrices | Orekit, default heap | 3.79 s | 30.1 s | 787 MB |
| | Orekit, heap limited to 96 MB | 3.75 s | 28.4 s | 211 MB |
| | Java with the Rust bridge (`fast`) | 0.69 s | 3.6 s | 139 MB |

Java grows its heap while memory is free, so its default figures overstate what it needs; the 96 MB row is fairer.

## Generated files

`src/math/tables.rs`, `src/frames/series.rs`, `src/frames/tables.rs`, `src/tides/tables.rs`, `src/displacement/tables.rs`, `src/troposphere/tables.rs`,
`src/ionosphere/tables.rs`, `src/atmosphere/dtm_tables.rs` and `src/propagation/dp853.rs` come from the `tools/gen*` scripts. The
last needs the Hipparchus sources: `tools/fetch-hipparchus-sources.sh <folder>`.

Licensed under Apache 2.0, like Orekit and Hipparchus; see `LICENSE.txt` and the `NOTICE` files.
