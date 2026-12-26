# How pieces are ported

Goal: a dependency-free Rust port of Orekit whose results are bit-identical to Java and which is faster and uses less
memory. Java Orekit (`$OREKIT_REPO`, see `tools/env.sh`) is the reference and is never modified.

## Matching bits

- Keep the order of every floating-point operation. No fused multiply-add, no reassociation; `x / 3` is not `x * (1/3)`.
- Use `crate::math::fast` for FastMath and `Vector3` for Vector3D. `Vector3::combine([a, b], [u, v])` is
  `new Vector3D(a, u, b, v)`; `Vector3::dot`, `cross` and `linear_combination` are compensated sums like Hipparchus's.
- Adding or skipping a term that is exactly zero changes nothing. Anything shared between calls may be computed once.
- Orekit's usual frames interpolate, with a memory of earlier calls. The Rust frames are the exact ones. In tests give
  Java `new Frame(gcrf, new ExactEarth(false), "exact ITRF")`.
- Where Orekit has a bug, match it, and record it in `docs/UPSTREAM-FINDINGS.md` with a Java-only reproduction in
  `UpstreamFindings.java`. Describe the problem, not a fix. Only write down what the reproduction shows.
  `tools/java.sh UpstreamFindings <method> ...` runs only the named methods; use it instead of the whole program.
  On a branch, number new findings `NEW-1`, `NEW-2`, …; the merge gives them their numbers (`tools/number-findings.sh`). Single letters are not safe: `C1`
  and `E1` are also gravity coefficients, satellites and signals.

## Frames of any kind

Code that needs a frame other than one fixed kind takes a `&frames::Tree` and `Frame`s of it. The caller makes the tree, which borrows the Earth orientation (`Tree::earth`) and the ephemeris (`Tree::body`); there is
no global one. Frames are small numbers, valid only for their tree. Asking needs `&Tree`, so many threads can do it; adding a frame needs `&mut Tree`.

- `tree.position`, `position_velocity`, `state`, `orbit` and `attitude` take what is given in one frame to another at a date. `tree.transform::<StaticTransform | Transform | FullTransform>(from, to, date)` gives the
  change itself. The kind counts: Orekit's three kinds differ in the last bits, so use the one that Orekit uses at that place.
- `fixed` and `hang` put frames below others; a `Provider` is anything that gives a change for a date, also a closure `|date| -> FullTransform`. `station`, `orbital`, `centered` and `turned` are ready-made; a `Mover` is a `Path`
  given in some frame of the tree, such as an orbit or a function that asks a propagation. Results along such a way are only the same as Orekit's if the frames hang below the same parents as there.
- `Level` is what a kind of change must offer to be put together along the way (`between` in `src/frames/transform.rs`). Changes with derivatives have a `FieldLevel` of their
  own (`src/frames/tree/field.rs`), see below.
- Known frames that a hot loop needs all the time keep their direct functions in `src/frames` and `src/bodies`, which skip the walk through the tree and never allocate.

## Numbers, dates, coordinates and orbits with derivatives

- Write what Orekit has a `Field*` class for once, for `T: Scalar` (`src/math/scalar.rs`). `Gradient<N>` has first derivatives by `N` parameters, `Derivative1` and `Derivative2` are `UnivariateDerivative1` and
  `UnivariateDerivative2`, and `Derivative1<Gradient<N>>` and `Derivative2<Gradient<N>>` those with a field inside. Each has the bits of its Hipparchus class, which differ for the same formula; `f64` has those of `Binary64`.
  The number of parameters is part of the type: where it is known only at run time, take the next larger `N` that is compiled and leave the rest zero, which changes no bits of the others.
- The older `Number` (`src/lof.rs`), `Real` and `Timed` (`src/frames/dual.rs`) are parts of `Scalar`; what is written for them works with it. New code needs only `Scalar`.
- `T::combine`, `combine3` and `sum::<false>` are `linearCombination` of numbers, `sum::<true>` that of arrays, whose last bit can differ for three and four products. `x + 0.0` and `x + T::ZERO` differ too: the second changes the sign of zeros among the derivatives.
- Dates are `FieldEpoch<T>` (`src/time/field.rs`): the exact date and a number, whose value is zero, with the derivatives. `FieldEpoch::from(epoch)` has none, `FieldEpoch::after(epoch, shift)` those of the shift. `moving` and `accelerating` are `toFUD1Field`
  and `toFUD2Field`. Time scales for them are `FieldScale<T>`; with UT1 and sidereal time give it `Eop::ut1_utc` (`FieldScale::with_ut1`). `Eop` has the pole and all other values at such dates (`src/frames/eop/field.rs`).
- What interpolates in time takes its samples by `Interpolation::neighbors` and its polynomials from `FieldHermite`.
- Vectors are `Triple<T>` and rotations `FieldRotation<T>` (`src/math/field_vector.rs`, `src/math/field_rotation.rs`). `v.scale(a)` is a product `a * x`, as `scalarMultiply` and `new FieldVector3D<>(a, v)`, `v.by(a)` is `x * a`: the bits of the derivatives differ.
- `FieldPlace<T>` and `FieldTurn<T>` (`src/coordinates.rs`) are `FieldPVCoordinates` and `FieldAngularCoordinates`, `StampedPlace<T>` and `StampedTurn<T>` the same at a `FieldEpoch<T>`, `FieldAbsolute<T>` a place that knows its frame. `first`, `second`, `moving` and
  `accelerating` make them functions of time (`toUnivariateDerivative1Vector`, `toUnivariateDerivative1PV` and so on); `From` is the way back.
- Orbits are `FieldOrbit<T>` (`src/orbits/field.rs`): one type for all four sets of elements, which `variables` names together with the kind of angle that Orekit calls cached. `get` and `rate` take an `Element` that any orbit has, `convert` is `convertType`, `fixed` and `plain`
  come from and go to an `Orbit` without derivatives. `FieldElements<T>` are elements alone, as `FieldKeplerianParameters`. Functions give `None` where Orekit throws an exception.
- Where Orekit builds a `FieldUnivariateDerivative1<T>` on the way, write `Derivative1<T::Part>` and `part()`, `whole()`: for `f64`, `Derivative1<f64>` is `UnivariateDerivative1`, whose functions round other digits than `FieldUnivariateDerivative1<Binary64>`.
- Changes of frame are `FieldStaticTransform<T>`, `FieldKinematicTransform<T>` and `FieldTransform<T>` (`src/frames/field.rs`), with Orekit's names: `StaticTransform`, `Transform` and `FullTransform` with derivatives. They hold no dates.
  Each is a `Chain`, so `then` and `inverse` put them together; `kinematic` and `at_rest` drop the rates, `fixed` and `plain` come from and go to a change without derivatives. Zeros have other signs in `static_inverse` than in `inverse`,
  as in Orekit. A plain change takes coordinates with derivatives by `field_position`, `field_vector` and `field_apply`, whose last bits differ from those of the same change made `fixed`: look which one Orekit uses.
- Where a step between two frames is not defined, or a satellite has no motion at a date, Orekit throws an exception and never looks at the frames after it. `Tree` and `FieldTree` stop there too: otherwise interpolated frames further on would get samples for
  that date, and later results other last digits.
- `FieldTree::new(&tree)` (`src/frames/tree/field.rs`) sees a `Tree` at dates with derivatives of one kind: `transform::<FieldStaticTransform<_> | FieldKinematicTransform<_> | FieldTransform<_>>(from, to, &date)`. If the date has no derivatives, or only zeros, the result is the
  plain one made `fixed`, as in Orekit, whose last bits differ; `step` never does this, and neither do the samples of interpolated frames. It has its own samples of these, because Orekit has some for each kind of numbers, so keep one `FieldTree` as long as its results are to be
  those of one `Frame`. A frame that hangs by a closure or a `Provider` of the user needs its counterpart by `give`, or there is an error. To let a new `Provider` of the library work with derivatives, add what it does to `Kind`.
- The steps of the Earth are in `src/frames/earth/field.rs`, in the order of Orekit's `Field` versions. Rates of precession and nutation have no derivatives by parameters, because `toFUD2Field` loses them (F294).
- Orekit's transform from a frame to itself hands back what it is given, while one that is applied can change the sign of a zero, and it is a plain identity made `fixed`, so applied, at dates without derivatives. What moves
  coordinates to a frame that may be their own needs this distinction (`given_in` in `src/bodies/field.rs`).
- Bodies are in `src/bodies/field.rs`: `Ephemeris::field_state_in`, `field_position_in` and `field_velocity_in` are the three `getPVCoordinates`, `getPosition` and `getVelocity` of a `CelestialBody`, whose last bits differ from each other. Where the
  ephemeris ends or no axes can be found, a tree answers `FrameError::Undefined`. Poles and meridians (`src/bodies/poles.rs`) take a time that may have derivatives.
- Frames with a memory of the changes to a peer have one of their own for each `FieldTree`. Its changes are made of full steps, even for dates without derivatives, so their last bits differ from those without a peer.
- A `FieldOrbit` does not know its frame, and a `FieldAbsolute<T>` knows it as a `Frame` of a `Tree` (or as anything else, `FieldAbsolute<T, F>`). What changes the frame of either is a method of `FieldTree` (`src/frames/tree/field_states.rs`). Positions,
  velocities and whole places go through transforms of different detail there, as in Orekit, and so end on other digits: do not take one from the other. `Orbit.getVelocity(date, frame)` is left out, because Orekit changes the frame at the date of the orbit (F293).
- What a frame hangs on is a `Route` (`src/frames/tree/field.rs`): the origin of a frame or an orbit without derivatives (`FieldOrbit::fixed`, kept for each `FieldTree`). Local orbital axes are in `src/lof/field.rs`; an acceleration that is zero counts as unknown only if its derivatives are
  zero too. `Tree::standing` is `TopocentricFrame` with the digits that Orekit has at dates with derivatives, `Tree::station` the same for plain dates.
- Points above the ground are `FieldGeodetic<T>` (`src/ellipsoid/field.rs`), and the functions of `Ellipsoid` and `Triaxial` for them begin with `field_`. They work in the frame of the ellipsoid, or take the change to it. Give that change for a frame that is the
  one of the ellipsoid only where Orekit applies it: at dates without derivatives, and never for `transform(point, frame, date)`. `Ellipsoid::field_station` takes a point with derivatives, `FieldTree::tracking` and `range_rate` a station of the tree.
- `equals` and `isZero` of Orekit's numbers see the sign of a zero only for `Binary64`, and for what has a `Binary64` inside (F361). `is_zero` does not; `are_zero` in `src/lof/field.rs` does.
- `FieldSpans<V, T>` (`src/time/spans.rs`) is `FieldTimeSpanMap`. Its limits for old values, `resetDate` and links from one value to the next are left out: nothing in Orekit with derivatives uses them. Orekit's caches of samples and `FieldSortedListTrimmer` are pure Java
  machinery; `Interpolation::neighbors` takes the same samples from any slice in the order of dates.

## The Earth's surroundings with derivatives

What Orekit has with `CalculusFieldElement` in `models.earth`, and where the port has it. "For measurements" and "for drag" are derivatives by some fixed variables, which `src/measurements/correction` and `src/atmosphere/gradient` need: there
the place and date of a station, or the date alone, are constants. The last column has the functions for any `T: Scalar`.

| Orekit | Before | Now for any numbers |
| --- | --- | --- |
| **Weather** | | |
| `WaterVaporPressureProvider` (`CIPM2007`, `Wang1988`, `NbsNrcSteamTable`), `HeightDependentPressureTemperatureHumidityConverter` | values rounded as next to derivatives | `Humidity::field_vapor`, `Weather<T>::field_at_altitude` |
| `GlobalPressureTemperature2`, `2w`, `3`: weather, coefficients of the Vienna functions, gradients (`FieldCellInterpolator`, `FieldEvaluatedGridEntry`) | the same | `Gpt::field_at` |
| `ITURP834WeatherParametersProvider`, `Gravity`, `FieldGridCell` | the same | `Itu::field_weather`; any source: `Air::field_at` |
| `GlobalPressureTemperature` (GPT) | plain | Orekit has none |
| **Troposphere** | | |
| Mapping functions: Niell, global, Chao (both), Vienna 1 and 3, ITU-R P.834, Mendes-Pavlis, `DummyMappingFunction` | for measurements, by the elevation | `Factors::field_at` (`FieldShape`) |
| Delays: Saastamoinen (canonical, modified), Marini-Murray, Mendes-Pavlis, modified Hopfield, Askne-Nordius, ITU-R P.834, tables, constant | for measurements, by the direction | `Source::field_delay`, at zenith `Zenith::field_at` |
| Horizontal gradients (`AbstractVienna`, `FieldAzimuthalGradientCoefficients`) | the same | the same |
| `EstimatedModel`, `TimeSpanEstimatedModel` | for measurements, also by the delay at zenith | `ZenithDelay<T>::field_delay`, `ZenithSpan::at` |
| Grids of VMF (`ViennaModelCoefficientsLoader`) | plain | Orekit has none: constants for one place and date |
| **Ionosphere** | | |
| `KlobucharIonoModel`, `GlobalIonosphereMapModel`, `SsrVtecIonosphericModel` | for measurements, by the place of the satellite | `Source::field_delay`, `field_path_delay`; also `Klobuchar::field_delay`, `Ionosphere::field_delay` |
| `EstimatedIonosphericModel`, `SingleLayerModelMappingFunction` | the same, also by the content | `Source::Layer`, whose content has derivatives too; `field_slant` |
| `NeQuickGalileo`, `NeQuickItu`: content along a ray, density of electrons | the same | `NeQuick::field_content`, `field_density_at_level` |
| **Air density** | | |
| `HarrisPriester`, `SimpleExponentialAtmosphere`, `JB2006`, `JB2008`, `DTM2000`, `NRLMSISE00` | for drag, by position and date | `Atmosphere::field_density`, `field_density_in_gcrf`; with coordinates and indices of one's own `gradient::jb2008`, `gradient::dtm2000` |
| Velocity of the air (`Atmosphere.getVelocity`) | for drag | `gradient::field_wind` |
| **Others** | | |
| `Geoid`: intersection with a line, `transform` both ways | plain undulation | `Geoid::field_geodetic`, `field_position`, `field_intersection` |
| `GeoMagneticField`, `displacement` | plain | Orekit has none |

Orekit writes each of these models twice, for `double` and for `T`, and rounds differently in the two. So plain numbers keep their functions, and those named `field_...` are for any `T: Scalar`, also `f64`, where they have the bits of `Binary64`.
What measurements need is no third version: it calls the same functions, with `Gradient<0>` for the place and the date, whose derivatives are not wanted, and `Gradient<6>` for the direction. Such functions take a `lift` from the one to the other.
Where Orekit throws an exception, they give `None`. The order of two factors changes no bit (three million random products of every kind), but that of three numbers does, and so does what is done at once: `x * x` is not `x.square()` in second derivatives, and `x / T::from(c)`
multiplies by an inverse where `x / c` of a `Gradient` divides.
The base of a signal through the ionosphere has no derivatives, but Orekit builds the frame there with numbers that could have them if the date has some, and as a plain one if not: `to_earth` in `src/ionosphere/partials.rs` does both.
Harris-Priester in GCRF turns the position as if the date had no derivatives, but the Sun with them. The height of the geoid counts as a constant wherever a point is.
What drag needs (`density_with_derivatives`) calls the same code as `field_density`, but finds geodetic coordinates, the Sun and the frame in its own way, for dates that move with constant rates.

## Parameters

Orekit keeps everything that can be found or differentiated for in a `ParameterDriver`: a name, a reference value, a scale, limits, a value, whether it is selected, an interval of validity and a reference date. At the commit that is
ported, a driver has one value for all dates. What changes over time is a `ParameterDriversSequence`, with one driver for each span (`span-<name>-<number>`, or only `<name>` if there is one span), or a model made of several ones
in a `TimeSpanMap`. All drivers have an unlimited validity but those of a sequence.

In the port, `src/parameters` has them as plain values, without observers:

- `Driver` is `ParameterDriver`. `set`, `set_least` and `set_most` clamp and refuse as there; what has no rule there is a public field. `DateDriver` is a date and a `Driver`.
- `Drivers` owns parameters that may share names, and gives them numbers. `List` is `ParameterDriversList`: adding to it joins parameters of one name, and whatever changes one of them through `Drivers` changes all, in the order in
  which Orekit's observers do it. `sort` compares names as Java does. A refused change changes nothing (F376 in `docs/UPSTREAM-FINDINGS.md`).
- `SequenceBuilder` and `Sequence` are `ParameterDriversSequenceBuilder` and `ParameterDriversSequence`. They stand on `Timeline` (`src/time/timeline.rs`), which is `TimeSpanMap`.
- `Models` has models that follow each other in time, each with its own parameters (`TimeSpanDragForce`, `TimeSpanParametricAcceleration`): it gives later ones their names with dates, and `share` makes one table of all parameters and tells each model
  which of them it takes, in Orekit's order (F378).
- Code that is called often asks for numbers of parameters once and keeps them. Names are for the caller. So a force keeps its parameters in a table (`Force::table`), with a `Parameter` for each: the usual ones by their names, others `Parameter::Own { force, k }` with the place `k`
  in Orekit's `getParametersDrivers`. `More::new` gives parameters of one name the same `Parameter`, that of the first force. To give a force a new parameter that may change over time, put a `Driver` into such a table and read it by its number.
- `Adjustable` is a `Parameter` with its `Driver`. `More::parameters` lists them, `More::columns` gives the selected ones in the order of Orekit's matrices, and `More::join` gives all of one name the same value, which Orekit does as soon as it is asked for matrices or
  builds a propagator for orbit determination. Without `join` each force keeps its own values.

These are all places that make drivers. "∞" stands for no limit, `x` for a value from the user, who may also change a value after the reference was set. The last column says where the port has it.

| Orekit | Name | Reference | Scale | Limits | In the port |
| --- | --- | --- | --- | --- | --- |
| **Forces** | | | | | |
| `NewtonianAttraction`, `HolmesFeatherstoneAttractionModel`, `Relativity`, `LenseThirringRelativity`, all DSST forces, `AbstractPropagatorBuilder` | `central attraction coefficient` | x | 2^32 | 0, ∞ | numbers `Forces::mu` and `gm`; `Parameter::CentralAttraction` |
| `AbstractBodyAttraction`, `DeSitterRelativity`, `DSSTThirdBody` | `<body> attraction coefficient` | x | 2^32 | 0, ∞ | numbers of the ephemeris; `Parameter::Attraction` and `Pull` |
| `IsotropicDrag`, `BoxAndSolarArraySpacecraft` | `global drag factor` | 1 | 2^-3 | 0, ∞ | `forces::Exposed`, in the table of `Hulls`; `Parameter::DragFactor` |
| `IsotropicDrag` by `IsotropicDragBuilder`, **a sequence** | `drag coefficient` | x | 2^-3 | x | `forces::Exposed`, in the table of `Hulls`, complete; `Parameter::DragCoefficient` and `Own`. The usual drag `Drag::coefficient` has one value without limits |
| `BoxAndSolarArraySpacecraft`, `IsotropicRadiationClassicalConvention`, `IsotropicRadiationCNES95Convention`, `IsotropicRadiationSingleCoefficient` | `global radiation factor` | 1 | 2^-3 | 0, ∞ | `forces::Craft`; `Parameter::LightFactor` |
| `IsotropicRadiationSingleCoefficient` | `reflection coefficient` | x | 2^-3 | x | `Sunlight::reflection` and `forces::Surface`, without limits; `Parameter::ReflectionCoefficient` |
| `IsotropicRadiationClassicalConvention`, `IsotropicRadiationCNES95Convention` | `absorption coefficient`, `reflection coefficient` | x | 2^-3 | 0, 1 | `forces::Surface`; `Parameter::Absorption`, `ReflectionCoefficient` |
| `ECOM2` (all selected from the start) | `ECOM coefficient B0`, `Bcos<i>`, `Bsin<i>`, `D0`, `Dcos<i>`, `Dsin<i>`, `Y0` | x | 2^-22 | ∞ | `forces::Solar`; `Parameter::Own` |
| `BasicConstantThrustPropulsionModel` | `<engine>thrust`, `<engine>flow rate` | x | 2^-5, 2^-12 | 0, ∞; ∞, 0 | `forces::Engine`, `propagation::Burn`; `Parameter::Own`, `Thrust` |
| `ScaledConstantThrustPropulsionModel` | `<engine>TX scale factor`, `TY …`, `TZ …` | 1 | 2^-5 | ∞ | `forces::Engine`; `Parameter::Own` |
| `SphericalConstantThrustPropulsionModel` | `<engine>thrust magnitude`, `thrust alpha`, `thrust declination` | x | 2^-5, 1, 1 | 0, ∞; ∞; ±π/2 | `forces::Engine`; `Parameter::Own` |
| `PolynomialAccelerationModel` | `<prefix>[<i>]` | 0 | 2^-20 | ∞ | `forces::Size`, in the table of `Empirical`, complete; `Parameter::Own` |
| `HarmonicAccelerationModel` | `<prefix> γ`, `<prefix> φ` | 0 | 2^-20, 2^-23 | ∞; ±2π | the same |
| `CR3BPForceModel` | `<system>CR3BP System Mass Ratio` | x | 2^32 | 0, ∞ | a number; no derivatives |
| **Dates** (`DateDriver`) | | | | | |
| `ParameterDrivenDateIntervalDetector` | `<burn>_START`, `_STOP`, `_MEDIAN` | 0 | 1 | ∞ | `events::Driven`; `Parameter::Timing` |
| the same | `<burn>_DURATION` | x | 1 | 0, ∞ | the same |
| **Orbits** | | | | | |
| `OrbitParamsType.CARTESIAN` | `Px`, `Py`, `Pz`, `Vx`, `Vy`, `Vz` | x | from the accuracy of the position | ∞ | states of `estimation`, `conversion` |
| `CIRCULAR` | `a`, `ex`, `ey`, `i`, `Ω`, `αv`, `αE` or `αM` | x | the same | a 0, ∞; ex, ey ±1; i 0, π | the same |
| `EQUINOCTIAL` | `a`, `ex`, `ey`, `hx`, `hy`, `λv`, `λE` or `λM` | x | the same | a 0, ∞; ex, ey ±1 | the same |
| `KEPLERIAN` | `a`, `e`, `i`, `ω`, `Ω`, `v`, `E` or `M` | x | the same | a 0, ∞; e 0, 1; i 0, π | the same |
| `BrouwerLyddanePropagator` and its builder | `M2` | x | 2^-32 | ∞ | `analytical`, `conversion` |
| `TLEPropagator`, `TleGenerationAlgorithm` | `BSTAR` | x | 2^-20 | ∞ | `tle::changing` |
| `TleGenerationAlgorithm` | `TleMeanMotion`; `TleEccentricity`, `TleInclination`, `TlePeriapsisArgument`, `TleRighAscensionAscendingNode`, `TleMeanAnomaly` | x | 2^-32; 2^-22 | 0, ∞; e 0, 1; i 0, π; ∞ | `tle::changing` |
| `GNSSOrbitalElementsFactory`, `NonKeplerianDriversFactory` | the 21 names in `gnss::factory::parameters` | see there | see there | see there | `gnss::factory::Kind`, complete, with values and references in `Factory` |
| **Measurements** | | | | | |
| `AbstractParticipant` (stations and satellites) | `<participant>-clock-bias`, `-clock-drift`, `-clock-acceleration` | 0 | 2^-10 | ∞ | `measurements::Clock`; numbers of the observations (`Observation::found`) |
| `ConstantClockModel` | `a0` | 0, then a value | 2^-10 | ∞ | `clocks::Clock::Constant`, a number |
| `PolynomialClockModel` | `<prefix>-clock-bias`, `-clock-drift`, `-clock-acceleration`, `-clock-term-<i>` | 0, then a value | 2^-10 | ∞ | `clocks::Clock::Polynomial`, numbers |
| `GroundStation` | `<station>-offset-East`, `-North`, `-Zenith` | 0 | 1 | ∞ | `measurements::Station`; numbers of the observations |
| `EstimatedEarthFrameProvider` | `prime-meridian-offset`, `polar-offset-X`, `polar-offset-Y`; `prime-meridian-drift`, `polar-drift-X`, `polar-drift-Y` | 0 | 2^-22 | ±π; ∞ | numbers of the observations |
| `AmbiguityDriver` | `ambiguity-<emitter>-<receiver>-<wavelength>` | 0 | 2^26 | ∞ | numbers of the observations; `gnss::ambiguity` fixes them |
| `Bias` | x | x | x | x | numbers of the observations (`Observation::bias`) |
| `EstimatedModel` (troposphere) | `total zenith delay` | x | 1 | 0, ∞ | `measurements::ZenithSpan::always`, complete; its value as one of the numbers of the observations |
| `EstimatedIonosphericModel` | `vertical total electron content` | x | 2^3 | 0, 1000 | a correction with a number; numbers of the observations |

What changes over time, besides the sequence of `IsotropicDrag`:

| Orekit | Names of the later spans | In the port |
| --- | --- | --- |
| `TimeSpanDragForce` | the usual ones and ` - Before <date>` or ` - After <date>`, others as they are | `parameters::Models<Exposed>`, then `forces::Hulls`; `Parameter::Own` for all but the usual names |
| `TimeSpanParametricAcceleration` | as given | `parameters::Models<Size>`, then `forces::Empirical`; `Parameter::Own` |
| `TimeSpanEstimatedModel` | as for `TimeSpanDragForce` | `parameters::Models<ZenithDelay>`, then `ZenithSpan::following` with the names, whose places among all numbers of the observations the caller tells |
| `AggregatedClockModel` | as given | `clocks`, without parameters |
| `ProfileThrustPropulsionModel` | no parameters | `forces::Thrust::Profile` |

What is left to move to `Driver`: the forces with single numbers (light, ECOM2, engines, attractions) make theirs when they are asked (`Force::dials`), without the names of ECOM2 and of engines, whose propulsion model would need Orekit's prefix, so that these are never
joined; the usual forces of `propagation::Forces` have numbers only; `estimation::Guess` is what orbit determination needs of a `Driver` (`Guess::from`), and the caller still gives those of the observations as numbers; `gnss::factory::Kind` has its own names, scales and
limits.

## Checking

Each part has a `<Name>Parity.java` in `bridge/`, found and run by `tools/parity.sh`. It compares with Java on random
and edge-case inputs, exits with 0 only if every bit matches, and takes well under a minute. A new test should be shown
to fail when the Rust code is deliberately made slightly wrong.

## Style

Lean, readable Rust: short functions, plain names, comments only for what the code cannot say. No dependencies.
Hot loops allocate nothing. Portable code first: any AVX2 copy of a loop is chosen at run time and gives the same bits.

## Tools

`tools/build.sh`, `tools/cargo.sh check|test|clippy`, `tools/java.sh <Class>`, `tools/parity.sh`. Across worktrees,
two quick builds and two Java runs go at a time (a full build runs alone, and so does `tools/parity.sh` among the Java runs), so a command may pause before it starts. A time limit around a command counts
that pause too; each script says on its error output when it starts waiting and how long it waited.

While working, use `tools/quick.sh <Name>Parity`: it rebuilds in seconds and compares only the named parts with Java.
Its library is slower, so never take timings with it. Before a part is finished, run `tools/build.sh`, its own
comparison and the unit tests once with the full build. The full `tools/parity.sh` is for merging, or for a change to
code that other parts share.
