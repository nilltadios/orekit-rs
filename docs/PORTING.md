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
- Before a finding is written down, look whether it is known: `git fetch`, then `uv run python tools/similar-findings.py "class, method and what happens"`. It also shows the new findings of
  the other branches. Each finding names the class and the method where Orekit goes wrong, not only what one sees; two findings about the same place are found by that. A known defect that is met
  again gets no second entry: another case, a number or a condition that the entry does not have yet goes into it, and its reproduction gets the new case.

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

## The frame of a propagation

In Orekit the frame of the initial state is the frame of the propagation: `StateMapper` makes every state in it, and each force, attitude law and detector finds its own way from there. This is the list of all places where the port took GCRF,
the Earth or one kind of frame for granted, with what Orekit does there. `state` is the frame of the state, `body` the frame fixed to the central body that a force is given, `laws` the inertial frame that an attitude law is given.
`a → b` is `a.getTransformTo(b)` and its kind says which one: static (`getStaticTransformTo`), kinematic (`getKinematicTransformTo`) or full (`getTransformTo`). The three kinds, the two directions, and one change or the inverse of the
opposite one, all differ in the last digits, so each force must ask for its own. Nothing is kept between calls unless it says so; what the port keeps for one date is only what would come out the same again.

| Place in the port | Taken for granted before | What Orekit does, and the port now | Shown by the part of `OtherFramesParity` |
|---|---|---|---|
| `propagation::Forces`, initial state | states are in GCRF | any frame; an `Orbit` in a frame that is not pseudo-inertial is refused by its constructor, an absolute state there by `NumericalPropagator.beforeIntegration` unless there are `InertialForces` | `earth`, `free` |
| central attraction, `relativity` | nothing | no transform (`NewtonianAttraction`, `SchwarzschildRelativity`) | `earth` |
| gravity field | GCRF → Earth-fixed is a rotation | `HolmesFeatherstoneAttractionModel`: static `body → state` and its `getInverse()`; the position goes by the inverse, the acceleration comes back by the first as a vector | `earth`, `bodies` |
| solid and ocean tides, potential | the same | the same model with the same two changes | `earth` |
| solid tides, place of Sun and Moon | GCRF position, then the rotation | `SolidTidesField`: `getPosition(date, body)`, whatever the state is given in | `earth`, `bodies` |
| `bodies` | positions in GCRF | `ThirdBodyAttraction`: `getPosition(date, state)`: static change from the frame along ICRF that the body hangs below, applied to its position there | `earth`, `bodies` |
| `sunlight`, direction | the Sun in GCRF | `SolarRadiationPressure`: `getPosition(date, state)`; no shadow at all if that is less than two radii of the Sun from the origin | `earth`, `bodies` |
| `sunlight`, shadow and its two events | rotation of both positions | `OccultationEngine`: static `state → body` for the satellite, `sun.getPosition(date, body)` for the Sun; it looks for the limb before it asks whether the satellite is inside the Sun, and throws if there is none | `earth`, `bodies`, `sun` |
| `drag`, density | the rotation, the Sun turned by it | static `state → body` for the satellite (all models), `sun.getPosition(date, body)` for the Sun | `earth` |
| `drag`, wind | the same rotation backwards | `Atmosphere.getVelocity`: kinematic `body → state`; the position goes by its `getStaticInverse()`, so it is not the one that the density has; the velocity of the point at rest comes back by the first | `earth` |
| impulses and engines of `maneuvers` | attitude and thrust in GCRF | `getAttitudeRotation(orbit, date, state)`; thrust and impulse come back by its inverse and are added in `state` | `earth` |
| `Attitude::Fixed` | axes given in GCRF | `FrameAlignedProvider`: a frame hangs below `laws`; static `state → that frame`; full with the rate | `earth` |
| `Attitude::Local` | the orbit in GCRF | `LofOffset`: position and velocity by the full `state → laws`; the rotation is that of the static `state → laws`, then the local axes, then the offset; with the rate the full change and the offset by the other convention | `earth` |
| `Attitude::Nadir` | the Earth's centre is the origin | `NadirPointing`: position and velocity by the full `state → laws`, the point below by the static `state → laws`, static `laws → body` and its `getInverse()`; the result times the static `state → laws` | `earth`, `bodies` |
| `Attitude::Centre` | the same | `BodyCenterPointing`: static `state → body`, back by the static `body → laws` | `earth`, `bodies` |
| `attitude::Law` (`Guidance`) | satellite, Earth and bodies in GCRF | each law in its `laws` by the full change, then `withReferenceFrame(state)`; `YawCompensation` and `YawSteering` work in `state` itself | refused in a tree |
| `Force::LenseThirring` | the pole turned by the inverse rotation | static `body → state`, applied to the pole as a vector | `forces` |
| `Force::DeSitter` | the velocity along GCRF | `earth.getPVCoordinates(date, sun.getInertiallyOrientedFrame())`; the velocity of the satellite is taken as it is in `state` | `forces` |
| `Force::OnlyJ2`, constant or by the date (`J2`) | one rotation both ways | `J2OnlyPerturbation`: static `state → body`, back by its `getStaticInverse()`: the opposite direction of the gravity field | `forces` |
| `Force::Light`, limbs | shapes around the Earth, bodies and the Moon seen from GCRF | static `state → frame of the shape`; a sphere that is added hangs below the first pseudo-inertial frame at or above the frame of the first shape | `forces`, `bodies-forces` |
| `Force::Light`, cone and cylinder | Sun in GCRF | `getPosition(date, state)`, the shadow of a sphere around the origin of `state` | `forces`, `bodies-forces` |
| `Force::Rediffused` | Sun and latitude in GCRF | `KnockeRediffusedForceModel`: the Sun in `state`; the latitude of a cell is counted from the z axis of `state` | `forces` |
| `Force::Solar` | Sun and shadow in GCRF | `ECOM2`: the Sun in `state`, an error if that is the origin; its events look at a sphere in GCRF, with the static `state → GCRF` | `forces` |
| `Force::Air` | as `drag` | as `drag`; the attitude of panels as seen from `state` | `forces`, `low` |
| `Force::Empirical` | directions along GCRF | an inertial direction is taken as it is in `state`; the others by the attitude | `forces` |
| `Force::Engine` | detectors and attitude in GCRF | as the engines of `maneuvers`, detectors as below; whether it burns at the start is asked of the initial state, whose attitude comes with its rate (full), later ones without (static) | `forces`, `bodies-forces` |
| `Force::Falling` | `InertialForces` seen from the solar system | full `reference → state`; the reference must be pseudo-inertial | `forces` |
| `craft::Panels`, pointing | target in GCRF | `PointingPanel`: `target.getPosition(date, state)` | `forces` |
| `events::Watching`, `View` | the satellite moves in GCRF or TEME | static `state → frame of the detector` for positions, full with velocities; stations by the static `state → station` | `events`, `bodies-events` |
| `Watching`, orbital elements | elements about the origin of GCRF | elements in `state`, whose `mu` is that of the propagation | `events`, `bodies-events` |
| `events::Measure` with derivatives by date | GCRF or TEME | `FieldTransform` between `state` and the frame of the object | refused |
| `Free` (`free.rs`) | frames of `BodyFrame` only; near the Earth GCRF only | the same forces as with an orbit, each with the changes above | `free` |
| `Pull::Inertial`, `Pull::Relative` | frames of `BodyFrame` | full `reference → state`; `getPVCoordinates(date, state)` with the acceleration | `free` |
| `Free::tides` | a body in a frame of `BodyFrame` | as the gravity field | `free` |
| `dsst`: zonal, tesseral, pole | GCRF → Earth-fixed | `DSSTGravityContext`: static `body → state`, applied to the pole and to the axes | `mean` |
| `dsst`: third bodies, sunlight | GCRF | `getPosition(date, state)` | `mean` |
| `dsst`: drag and sunlight by averages | GCRF | the numerical force in `state` | `mean` |
| `partials`: field, tides | rotation only | the same static changes; the matrix is turned by the rotation | `matrices` |
| `partials`: drag | rotation only | static `state → body`; the density is differentiated in `body`; the wind as above with `FieldTransform`s | `matrices` |
| `partials`: sunlight and its edges | rotation only | positions of `state` are taken for ones in `body` (F233) | refused in a tree |

Decisions that follow from it:

- A propagation gets `Seen` (`src/propagation/free/seen.rs`): the frame of the state, the frame of the laws and the one fixed to the central body, among the frames of a `Tree`. `None` stands for GCRF around the Earth, whose way is as it was
  and asks no tree.
- What is fixed to the Earth is, unless another frame is named, a frame right below GCRF that turns by `Forces`' own Earth orientation: Orekit's exact one of the comparisons, found once for each date.
- The kind of a change is the type that `Seen` asks the tree for (`StaticTransform`, `Transform` for kinematic ones, `FullTransform`), and its direction the order of the two frames; `inverse()` stands only where Orekit has `getInverse()`
  or `getStaticInverse()`. What several forces need at one date (`forces::Near`) is found once for it, each kind when a force first asks.
- A turning frame without inertial forces, an orbit in a turning frame, sunlight on DSST orbits around the Sun and the shadow of the Sun itself are errors, as Orekit throws there.
- Orekit evaluates 16 points in every step that it tries, and gives up if one has no value, though the step would be rejected or the point serves the interpolation only. The port leaves out the last four unless one could have no value:
  with engines or guidance and elements, for elements near a limit (`Problem::doubts`), and in a rejected step if forces may have no value somewhere (`Problem::may_refuse`), which the part `low` shows.
- What needs changes of frame with derivatives by the date is refused in a tree: the nadir with its rate from another frame than GCRF, the edges of shadows in matrices, and extrema of latitude, longitude and angular separation.
- In frames that turn with a planet the comparison takes short motions only: the attraction of distant bodies about distant origins makes accelerations there that cost Orekit tens of thousands of steps.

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
- Frames are values: two that mean the same are one, and a change between them changes nothing. In Orekit a frame is an object, and between two that were made alike (`new L1Frame(sun, earthMoon)` twice, or a frame of a message, F329) it goes to the frame above and back, which rounds. Whoever makes one object there and uses it everywhere gets the numbers of the port.
  that date, and later results other last digits. The way goes on where only the formula of the user for a body gives what is not a number, because Orekit throws no exception then (`Ephemeris::is_by_formula`). It does stop at
  interpolated frames whose samples turn so.
- `FieldTree::new(&tree)` (`src/frames/tree/field.rs`) sees a `Tree` at dates with derivatives of one kind: `transform::<FieldStaticTransform<_> | FieldKinematicTransform<_> | FieldTransform<_>>(from, to, &date)`. If the date has no derivatives, or only zeros, the result is the
  plain one made `fixed`, as in Orekit, whose last bits differ; `step` never does this, and neither do the samples of interpolated frames. It has its own samples of these, because Orekit has some for each kind of numbers, so keep one `FieldTree` as long as its results are to be
  those of one `Frame`. A frame that hangs by a closure or a `Provider` of the user needs its counterpart by `give`, or there is an error. To let a new `Provider` of the library work with derivatives, add what it does to `Kind`. Functions that go on to another frame or law keep
  changes of frame with derivatives in a `Box` and compute in functions of their own (`src/frames/heap.rs`), so that a chain of frames does not fill the stack.
- The steps of the Earth are in `src/frames/earth/field.rs`, in the order of Orekit's `Field` versions. Rates of precession and nutation have no derivatives by parameters, because `toFUD2Field` loses them (F294).
- Orekit's transform from a frame to itself hands back what it is given, while one that is applied can change the sign of a zero, and it is a plain identity made `fixed`, so applied, at dates without derivatives. What moves
  coordinates to a frame that may be their own needs this distinction (`given_in` in `src/bodies/field.rs`).
- Bodies are in `src/bodies/field.rs`: `Ephemeris::field_state_in`, `field_position_in` and `field_velocity_in` are the three `getPVCoordinates`, `getPosition` and `getVelocity` of a `CelestialBody`, whose last bits differ from each other. Where the
  ephemeris ends or no axes can be found, a tree answers `FrameError::Undefined`. Poles and meridians (`src/bodies/poles.rs`) take a time that may have derivatives.
- Frames with a memory of the changes to a peer have one of their own for each `FieldTree`. Its changes are made of full steps, even for dates without derivatives, so their last bits differ from those without a peer.
- An `Orbit` without derivatives has the same `get` and `rate` (`src/orbits/any.rs`), which round as Orekit's own classes for plain numbers do. `with_rates_as` takes elements with one kind of angle for an orbit that keeps another.
- What moves is a `Whereabouts<T>` (`src/propagation/field/laws.rs`): `FieldPath`, `Celestial`, `AtOrigin`, `AtRest`. Its `velocity_at` is a function of its own, since Orekit turns a velocity alone by a shorter way with other last digits. `velocity_by_date` and `place_by_date` are what
  `ExtendedPositionProvider` does for all that only knows positions. For plain numbers they are used with `f64`.
- `FieldTle<T>` (`src/tle/field.rs`) has only the elements. The satellite's names and numbers have no derivatives, so `lines` and `plain` take them from a `Tle`. Its mean motion comes from the text, since Orekit multiplies in another order than for a `TLE`. `LeastSquaresTleGenerationAlgorithm` is
  `mean_elements` with `Theory::Sgp4`.
- A `FieldOrbit` does not know its frame, and a `FieldAbsolute<T>` knows it as a `Frame` of a `Tree` (or as anything else, `FieldAbsolute<T, F>`). What changes the frame of either is a method of `FieldTree` (`src/frames/tree/field_states.rs`). Positions,
  velocities and whole places go through transforms of different detail there, as in Orekit, and so end on other digits: do not take one from the other. `Orbit.getVelocity(date, frame)` is left out, because Orekit changes the frame at the date of the orbit (F293).
- What a frame hangs on is a `Route` (`src/frames/tree/field.rs`): the origin of a frame or an orbit without derivatives (`FieldOrbit::fixed`, kept for each `FieldTree`). Local orbital axes are in `src/lof/field.rs`; an acceleration that is zero counts as unknown only if its derivatives are
  zero too. `Tree::standing` is `TopocentricFrame` with the digits that Orekit has at dates with derivatives, `Tree::station` the same for plain dates.
- Points above the ground are `FieldGeodetic<T>` (`src/ellipsoid/field.rs`), and the functions of `Ellipsoid` and `Triaxial` for them begin with `field_`. They work in the frame of the ellipsoid, or take the change to it. Give that change for a frame that is the
  one of the ellipsoid only where Orekit applies it: at dates without derivatives, and never for `transform(point, frame, date)`. `Ellipsoid::field_station` takes a point with derivatives, `FieldTree::tracking` and `range_rate` a station of the tree.
- `equals` and `isZero` of Orekit's numbers see the sign of a zero only for `Binary64`, and for what has a `Binary64` inside (F361). `is_zero` does not; `are_zero` in `src/lof/field.rs` does.
- `FieldSpans<V, T>` (`src/time/spans.rs`) is `FieldTimeSpanMap`. `Timeline<T>` (`src/time/timeline.rs`) is `TimeSpanMap`. Both can give up values when there are too many (`limit`, `configureExpunge`) and move a change (`move_change`, `resetDate`). Links from one value to the next are left out, since a list of values and dates says the same. Orekit's caches of samples and `FieldSortedListTrimmer` are pure Java
  machinery; `Interpolation::neighbors` takes the same samples from any slice in the order of dates.
- States of satellites are `FieldState<T>` (`src/propagation/field/state.rs`): a `FieldPath` (an orbit with its frame, or a free place), a `FieldAttitude`, mass, and `Named` data and rates. `FieldState::new`, `with_attitude` and `checked` refuse an attitude of another date or
  frame; one that is put together from its fields is not checked, which some code of Orekit relies on (F412). `PlainState` is what `SpacecraftState` holds. The number `x + rate * dt` differs in the sign of zeros between a `dt` of `f64` and one of `T`, so `shifted` and `shifted_by` are two functions.
- Propagators with derivatives are in `src/propagation/field`. `Analytical<F>` (`formula.rs`) is `FieldAbstractAnalyticalPropagator` for a `Formula`, which says where the satellite is at a date and what a reset changes: `Kepler`, `Stored` (`FieldEphemeris`), and `Between`
  for the motion between two dates that another one has. Step handlers and detectors are not kept in it but lent for one propagation in `Along`, and `Common` has what all propagators share. The search for events is the one without derivatives
  (`src/propagation/events.rs`), whose `Clock` says what a date is. The date of a state can have other derivatives than the one asked for (F414), and Orekit then uses that of the state, so a `Track` answers with both.
- What detectors with derivatives watch is a `Measure` (`src/propagation/field/measures.rs`), a function of the state or something made of others; `Live` keeps what filters and dates remember during one propagation, with the rules of `src/events/live.rs`. Rates such as those of
  latitude and elevation need the derivative by time besides the others: they are found with `Derivative1` of the same numbers in a second tree (`Rates`), at a date that has lost its derivatives by parameters, as in Orekit (F294).
- `Numerical` (`src/propagation/field/numerical.rs`) integrates with `ode.rs`, which does what Hipparchus' `EmbeddedRungeKuttaFieldIntegrator` and `FixedStepRungeKuttaFieldIntegrator` do. The weights of a method are computed in the
  numbers that are integrated, since `UnivariateDerivative1` divides by multiplying with the inverse; `dp853.rs` therefore has fractions, written by `tools/gen_dp853.py`. A force is a `Force`, further numbers are `Equations`,
  a manoeuvre is an `Engine` or an `Impulse`. The force models of Orekit are in `src/propagation/field/forces`. They take the shapes, atmospheres, tides and coefficients of those without derivatives, but the frames of a tree, since a state can be in any of them.
  Where the first variables of a `Gradient` are the state itself, as at the start of a propagation, Orekit takes other ways: gravity by the matrix of second derivatives of the field, and air density by differences over a metre, or without the derivatives by speed and
  date (`Air::differences`). `are_variables` asks for that. The cone of shadow remembers where the Sun was at the last date without derivatives. Another atmosphere for derivatives alone (`atmosphereForDerivatives`) is left out. As in Orekit slopes see attitudes without a rate unless a force needs it, detectors see states without data (F419), and a failure leaves attitudes without a rate (F424).
- An analytical model with derivatives is a `Formula` (`src/propagation/field/formula.rs`), whose `Analytical` makes the steps. Rates of a model come from `Derivative1` or `Derivative2` of `T::Part`, since Orekit's `FieldUnivariateDerivative2` of a number has the
  derivatives of that number inside. `FieldGradient<T, N>` (`src/math/field_gradient.rs`) is Hipparchus' class of that name and not a `Gradient` of another number: its products are not compensated, and second derivatives inside count the order of factors.
  Searches for mean elements end by values alone, so derivatives can be one step behind, as in Orekit (`settle` in `zonal.rs`).
- Mean elements with derivatives are integrated by `Numerical` too: `Numerical::averaged` (`src/propagation/field/dsst.rs`) gives it an `Averaging`, with the equations of `src/dsst`. These take any `Term`. For `f64` they round as `DSSTPropagator`, for `Plain` as
  `FieldDSSTPropagator` for `Binary64`. Directions are `Triple<T>` there. The terms of a force are remade whenever a mean orbit is looked for, but a propagation goes on with those it had (F342): `Acting::terms` are the former, `Averages::used` the latter.
- The factors of short-period terms have names (`Angle::names`). `short_period_coefficients` gives those of plain elements at a date. `Numerical::select_coefficients` puts them into the osculating states of averaged motion with derivatives, also with `f64` as numbers; the propagator of the plain interface has no such data in
  its states. `osculating_state` and `mean_state` are the static functions of `FieldDSSTPropagator`.
- `Grid` says at how many dates of each step short-period terms are computed, for plain mean elements in `Forces`, with derivatives by `Numerical::set_grid`. Each term is interpolated between the three nearest of them (`nearest`).
- The quadrature of drag and sunlight (`Reach` in `src/dsst/surface.rs`) asks a function for the acceleration at a place of the orbit. With plain numbers that is `Push`, with the forces of plain numerical propagation; with derivatives
  `MeanForce::pushed` asks the `Air` and `Sunshine` of numerical propagation with derivatives. The number of its points is chosen by the first orbit that a force acts on, and is kept with the force (`MeanForce::Drag`, `MeanForce::Light`). Only events of drag make
  the integration start anew (`Numerical::add_averaged`): Orekit's `DSSTSolarRadiationPressure` does not hand on the detectors of shadows. The places of the orbit come from the elements that Orekit converts, whose mean longitude is not
  brought near zero as that of `Auxiliary` is.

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
| `Geoid`: intersection with a line, `transform` both ways | undulation, `Geoid::geodetic`, `position`, `below`, `intersection` | `Geoid::field_geodetic`, `field_position`, `field_intersection` |
| `GeoMagneticField`, `displacement` | plain | Orekit has none |

Orekit writes each of these models twice, for `double` and for `T`, and rounds differently in the two. So plain numbers keep their functions, and those named `field_...` are for any `T: Scalar`, also `f64`, where they have the bits of `Binary64`.
What measurements need is no third version: it calls the same functions, with `Gradient<0>` for the place and the date, whose derivatives are not wanted, and `Gradient<6>` for the direction. Such functions take a `lift` from the one to the other.
Where Orekit throws an exception, they give `None`. The order of two factors changes no bit (three million random products of every kind), but that of three numbers does, and so does what is done at once: `x * x` is not `x.square()` in second derivatives, and `x / T::from(c)`
multiplies by an inverse where `x / c` of a `Gradient` divides.
The base of a signal through the ionosphere has no derivatives, but Orekit builds the frame there with numbers that could have them if the date has some, and as a plain one if not: `to_earth` in `src/ionosphere/partials.rs` does both.
Harris-Priester in GCRF turns the position as if the date had no derivatives, but the Sun with them. The height of the geoid counts as a constant wherever a point is.
What drag needs (`density_with_derivatives`) calls the same code as `field_density`, but finds geodetic coordinates, the Sun and the frame in its own way, for dates that move with constant rates.

## Attitudes in any frame

`attitude::Law` and `Guidance` see attitudes from GCRF, with a satellite in GCRF: that is what a propagation needs, and it is fast. `attitude::Framed` (`src/attitude/framed.rs`) is for all else: the law, the
satellite and whoever asks each have a frame of a `Tree`. Orekit's laws differ in where they work, which shows in the last bits, so each one goes Orekit's way:

| Orekit | works in | the port in GCRF | in any frame |
|---|---|---|---|
| `FrameAlignedProvider`, `FixedRate`, `TabulatedProvider` with `FixedFrameBuilder`, `TorqueFree` | their own frame, which may be any | `Law::Fixed`, `Turning`, `Table`, `Free` | `Along`, `Turning`, `Table`, `Free` |
| `LofOffset`, `TabulatedLofOffset` | an inertial one, then always the change to the frame asked for, also to itself | `Law::Local`, `Table` | `Local`, `Table` |
| `CelestialBodyPointed` | their own frame, which may be any | `Law::Celestial` | `Celestial` |
| `TargetPointing`, `BodyCenterPointing`, `NadirPointing`, `LofOffsetPointing` | an inertial one and that of the body | `Law::Towards`, `seen` | `Ground` |
| `SpinStabilized`, `AttitudeProviderModifier`, `AggregateBoundedAttitudeProvider` | the frame asked for | `Law::Spinning`, `Joined` | `Spinning`, `Frozen`, `Modified`, `Joined` |
| `YawCompensation`, `YawSteering` | the frame asked for; the rotation alone an inertial one, without the turn (F320) | `Yaw`, `compensated`, `steered` | `Ground` |
| `AlignedAndConstrained`, `GroundPointTarget` | an inertial one and that of the ground | `Law::Aligned` without points on the ground | `Aligned` |
| `AttitudesSequence`, `AttitudesSwitcher`, `TransitionProvider` | the frame asked for; a transition begins and ends in the frame of the state at the event | `Sequence`, `Guidance` | `Switching`, told of events; `Guidance` finds them itself, and with derivatives `Following` |
| events, impulses, thrust, drag and light | the frame of the propagation | `Guidance` | `Law::Framed` in `Guidance` with `More::seen_in`; `events::fly_facing` |
| `gnss.attitude` | an inertial one | `Steering` | `Navigation` |

Orekit computes the rotation alone (`getAttitudeRotation`) in another way than the attitude with its rates: `rotation` and `motion` of a law are not the same bits, and for some laws not the same rotation.

At dates with derivatives the laws are `Framed::field_attitude`, `field_rotation` and `Ground::field_target` (`src/attitude/framed/field.rs`), and `Seen` makes one of them a law for the propagators with derivatives. `Following` does so for laws that follow each other: its detectors come before those of the user, and it says itself what follows from an event (`FieldLaw::switches`, `switched`). After a propagation backward a transition lies elsewhere than without derivatives (F493). They are written from Orekit's `Field` methods, not
from the plain laws, since these compute some things in another way: `GroundPointing` allows a larger tolerance, yaw compensation always goes by the frame of the body and back, and `LofOffsetPointing` gives its samples dates without derivatives (F489). `FieldSky` has
what the laws need beside the tree: frames for the numbers with two more derivatives by the time, in which directions and the point below are followed, bodies, and motions without torque, whose integral is computed once for each type of number. What code of the user
gives for plain dates (builders of attitudes, transitions, things that move) and navigation satellites have no derivatives here: a clear error says so.

Navigation satellites remember their turns, and interpolated and shifting frames their samples, so an answer can depend on all questions before. Orekit's integrator asks for an attitude before the first slope, for each detector and step handler at the start,
for the check interval of each detector, for the function and the response of an event, for the state that an impulse changes, for each detector after a restart, for each date that is wanted, and for the step handler and the result at the end. `Problem::begins`, `wanted`,
`max_check` and `Motion::remembers` in `src/propagation` do the same, and nothing of it where no law or frame remembers. A sample that comes from a shifting frame has a rounded date, from which the next ones are counted (`Provider::dated`, `FieldTree::sample`).
An analytical propagation asks once for each state that Orekit makes there: at the start, at the target of each round, at each point where the events look, after each change, and again at the end; with small effects three times each, since
the flight without them first goes to the date (`Course::turn` in `src/events/flying.rs`).

## Parameters

Orekit keeps everything that can be found or differentiated for in a `ParameterDriver`: a name, a reference value, a scale, limits, a value, whether it is selected, an interval of validity and a reference date. At the commit that is
ported, a driver has one value for all dates. What changes over time is a `ParameterDriversSequence`, with one driver for each span (`span-<name>-<number>`, or only `<name>` if there is one span), or a model made of several ones
in a `TimeSpanMap`. All drivers have an unlimited validity but those of a sequence.

In the port, `src/parameters` has them as plain values, without observers:

- `Driver` is `ParameterDriver`. `set`, `set_least` and `set_most` clamp and refuse as there; what has no rule there is a public field. `DateDriver` is a date and a `Driver`. With `FieldEpoch` in place of `Epoch` a driver, a list or a sequence has values with derivatives, as `FieldParameterDriver` and its relatives, which nothing in Orekit itself takes: `Driver::made`, `Drivers::default` and `SequenceBuilder::made` start these. A value at a limit loses its derivatives there.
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
| `NewtonianAttraction`, `HolmesFeatherstoneAttractionModel`, `Relativity`, `LenseThirringRelativity`, all DSST forces, `AbstractPropagatorBuilder` | `central attraction coefficient` | x | 2^32 | 0, ∞ | numbers `Forces::mu`, `propagation::Central`, `dsst::Central` and `gm`, as drivers in `Named`; `Parameter::CentralAttraction` |
| `AbstractBodyAttraction`, `DeSitterRelativity`, `DSSTThirdBody` | `<body> attraction coefficient` | x | 2^32 | 0, ∞ | numbers of the ephemeris or of the caller, as drivers in `Named`; `Parameter::Attraction` and `Pull` |
| `IsotropicDrag`, `BoxAndSolarArraySpacecraft` | `global drag factor` | 1 | 2^-3 | 0, ∞ | `forces::Exposed`, in the table of `Hulls`; `Drag::factor`; `Parameter::DragFactor` |
| `IsotropicDrag` by `IsotropicDragBuilder`, **a sequence** | `drag coefficient` | x | 2^-3 | x | `forces::Exposed`, in the table of `Hulls`, complete; `Parameter::DragCoefficient` and `Own`. The usual drag `Drag::coefficient` has one value without limits |
| `BoxAndSolarArraySpacecraft`, `IsotropicRadiationClassicalConvention`, `IsotropicRadiationCNES95Convention`, `IsotropicRadiationSingleCoefficient` | `global radiation factor` | 1 | 2^-3 | 0, ∞ | `forces::Craft`; `Sunlight::factor`; `Parameter::LightFactor` |
| `IsotropicRadiationSingleCoefficient` | `reflection coefficient` | x | 2^-3 | x | `Sunlight::reflection` and `forces::Surface`, without limits; `Parameter::ReflectionCoefficient` |
| `IsotropicRadiationClassicalConvention`, `IsotropicRadiationCNES95Convention` | `absorption coefficient`, `reflection coefficient` | x | 2^-3 | 0, 1 | `forces::Surface`; `Parameter::Absorption`, `ReflectionCoefficient` |
| `ECOM2` (all selected from the start) | `ECOM coefficient B0`, `Bcos<i>`, `Bsin<i>`, `D0`, `Dcos<i>`, `Dsin<i>`, `Y0` | x | 2^-22 | ∞ | `forces::Solar`, complete; `Parameter::Own` |
| `BasicConstantThrustPropulsionModel` | `<engine>thrust`, `<engine>flow rate` | x | 2^-5, 2^-12 | 0, ∞; ∞, 0 | `forces::Engine`, `propagation::Burn`, `Maneuvers::names`, complete; `Parameter::Own`, `Thrust`, `Flow` |
| `ScaledConstantThrustPropulsionModel` | `<engine>TX scale factor`, `TY …`, `TZ …` | 1 | 2^-5 | ∞ | `forces::Engine`, complete; `Parameter::Own` |
| `SphericalConstantThrustPropulsionModel` | `<engine>thrust magnitude`, `thrust alpha`, `thrust declination` | x | 2^-5, 1, 1 | 0, ∞; ∞; ±π/2 | `forces::Engine`, complete; `Parameter::Own` |
| `PolynomialAccelerationModel` | `<prefix>[<i>]` | 0 | 2^-20 | ∞ | `forces::Size`, in the table of `Empirical`, complete; `Parameter::Own` |
| `HarmonicAccelerationModel` | `<prefix> γ`, `<prefix> φ` | 0 | 2^-20, 2^-23 | ∞; ±2π | the same |
| `CR3BPForceModel` | `<system>CR3BP System Mass Ratio` | x | 2^32 | 0, ∞ | a number; no derivatives |
| **Dates** (`DateDriver`) | | | | | |
| `ParameterDrivenDateIntervalDetector` | `<burn>_START`, `_STOP`, `_MEDIAN` | 0 | 1 | ∞ | `events::Driven`, as drivers in `Named`; `Parameter::Timing` |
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
| `AbstractParticipant` (stations and satellites) | `<participant>-clock-bias`, `-clock-drift`, `-clock-acceleration` | 0 | 2^-10 | ∞ | `measurements::Participant` with a `clocks::Model`; or three numbers of the observations (`measurements::Clock::Terms`, `Observation::found`) |
| `ConstantClockModel` | `a0` | 0, then a value | 2^-10 | ∞ | `clocks::Model::constant`; `clocks::Clock::Constant`, a number |
| `PolynomialClockModel` | `<prefix>-clock-bias`, `-clock-drift`, `-clock-acceleration`, `-clock-term-<i>` | 0, then a value | 2^-10 | ∞ | `clocks::Model::polynomial`; `clocks::Clock::Polynomial`, numbers |
| `GroundStation` | `<station>-offset-East`, `-North`, `-Zenith` | 0 | 1 | ∞ | `measurements::Participant::station`; `measurements::Station`, numbers of the observations |
| `EstimatedEarthFrameProvider` | `prime-meridian-offset`, `polar-offset-X`, `polar-offset-Y`; `prime-meridian-drift`, `polar-drift-X`, `polar-drift-Y` | 0 | 2^-22 | ±π; ∞ | `measurements::Participant::moved_station`; numbers of the observations |
| `AmbiguityDriver` | `ambiguity-<emitter>-<receiver>-<wavelength>` | 0 | 2^26 | ∞ | `gnss::ambiguity::Cache`, fixed by `gnss::ambiguity::Solver`; or a number of the observations |
| `Bias` | x | x | x | x | numbers of the observations (`Observation::bias`) |
| `EstimatedModel` (troposphere) | `total zenith delay` | x | 1 | 0, ∞ | `measurements::ZenithSpan::always`, complete; its value as one of the numbers of the observations |
| `EstimatedIonosphericModel` | `vertical total electron content` | x | 2^3 | 0, 1000 | a correction with a number; numbers of the observations |

What changes over time, besides the sequence of `IsotropicDrag`:

| Orekit | Names of the later spans | In the port |
| --- | --- | --- |
| `TimeSpanDragForce` | the usual ones and ` - Before <date>` or ` - After <date>`, others as they are | `parameters::Models<Exposed>`, then `forces::Hulls`; `Parameter::Own` for all but the usual names |
| `TimeSpanParametricAcceleration` | as given | `parameters::Models<Size>`, then `forces::Empirical`; `Parameter::Own` |
| `TimeSpanEstimatedModel` | as for `TimeSpanDragForce` | `parameters::Models<ZenithDelay>`, then `ZenithSpan::following` with the names, whose places among all numbers of the observations the caller tells |
| `AggregatedClockModel` | as given | `clocks::Model::Aggregated` |
| `ProfileThrustPropulsionModel` | no parameters | `forces::Thrust::Profile` |

### The parameters of forces

In Orekit every force has a list of drivers. `NumericalPropagator` joins those of one name when it is asked for matrices, selected or not, so that the last force gives the value, and gives a column to each selected name, sorted by names. The builder of
propagators for orbit determination joins them as soon as a force is added, after its own `central attraction coefficient`, which is that of the first orbit. `propagation::Named` does both before a propagation, and `dsst::Named` for mean elements; both keep what
belongs to names in `parameters::Names` and only say where each force has its values (`Owner`). The calculation of forces sees numbers in their places, and no names. Fits of orbit models to states (`conversion::Model`) use the same two and keep
them, with their values, from one orbit that is tried to the next, as Orekit's builders keep their force objects; for mean elements also what the equations decided for the first orbit (finding F430).

| Parameters of | Value in propagation | Column in matrices | In orbit determination |
| --- | --- | --- | --- |
| Newton, gravity field, relativity, tides | `propagation::Central`, one for each | `CentralAttraction`, all of them together | the same |
| Lense-Thirring | in the force | the same | the same |
| Third bodies, de Sitter | list of bodies; in the force | `Attraction(body)` | the same |
| Drag and light on a sphere, `Drag` and `Sunlight` | factor and coefficient | `DragFactor`, `DragCoefficient`, `LightFactor`, `ReflectionCoefficient` | the same |
| Drag and light on other shapes, `Hulls` and `Craft`, also Knocke's light from the Earth | tables | the usual ones and `Own` | the same |
| Lift ratio, absorption and reflection of panels | plain numbers in Orekit too: `BoxAndSolarArraySpacecraft` has only its factors | none | none |
| ECOM2, selected from the start | `forces::Solar` | `Own` | the same |
| Empirical and harmonic accelerations | tables | `Own` | the same |
| Engines and burns: thrust, scale factors, direction, flow | `forces::Engine`, `propagation::Burn` | `Own`, `Thrust`, `Flow` | the same |
| Dates of burns | `events::Driven`; `parameters::Drivers::bind` moves the other two of a burn | `Timing`, not while detectors watch | not by the unscented filter |
| J2 alone, inertial forces, `ProfileThrustPropulsionModel` | no parameters in Orekit | none | none |
| Mean elements (DSST) | `dsst::Central`, factors, coefficients, bodies | the same as above | not by the unscented filter |
| How many | | 64, and 16 for mean elements, whose forces have no more | the same |

Forces that have the same name for a parameter get the same `Parameter`, that of the first one (`share`). What is left to move to `Driver`: `estimation::Guess` is what orbit determination needs of a `Driver` (`Guess::from`), those of the observations
come from `estimation::Numbers`, or the caller gives them as numbers; `gnss::factory::Kind` has its own names, scales and limits.

The speed before (`main` at `51c43811`) and after, with `main` at `223e8dbc` merged. Portable release builds on 4 cores in the cloud, 2026-12-27, two rounds that took turns, in ms per satellite-day:

| Task | Before | After |
| --- | --- | --- |
| `PropagationBench`, 8x8, exact; `fast` | 10.68, 10.83; 0.39, 0.40 | 10.69, 11.16; 0.43, 0.49 |
| 36x36, exact; `fast` | 11.37, 11.70; 1.25, 1.47 | 11.94, 11.82; 1.34, 1.38 |
| 120x120, exact; `fast` | 19.61, 19.66; 9.20, 9.23 | 20.36, 20.46; 9.47, 9.62 |
| `PartialsBench`, two-body, with matrices; without | 0.204, 0.273; 0.098, 0.110 | 0.186, 0.243; 0.084, 0.095 |
| 36x36, exact, with matrices; without | 13.13, 13.15; 11.59, 12.36 | 12.94, 12.75; 11.75, 12.37 |
| 36x36, `fast`, with matrices; without | 2.21, 2.45; 1.43, 1.54 | 2.08, 2.30; 1.39, 1.34 |
| the same with Moon, Sun, relativity, light, drag and 3 parameters | 9.72, 9.54; 4.97, 4.93 | 9.20, 9.79; 4.87, 5.36 |
| `ManeuverBench`, two-body; 36x36, exact | 0.057, 0.075; 12.38, 12.40 | 0.087, 0.065; 12.41, 12.61 |
| `MeanBench`, 29 tasks | 1 | 1.00 in the middle, 0.91 to 1.07 (Orekit itself 1.005) |

`PropagationBench` times some milliseconds only, and the later library always ran second. Its jobs were therefore repeated on one thread, 4 to 100 times in each of four runs for each library that took turns in both orders. The mean of
the middle times after, against before: 8x8 exact +1.1%, `fast` +0.3%; 36x36 +0.3%, -2.0%; 120x120 -0.5%, -1.6%. The runs themselves are up to 10% apart, so there is no difference that can be measured.

### Shadows and attitudes that look down

Where a shadow ends, Orekit adds the change of the acceleration to the matrices, with attitudes that `NadirPointing` takes from the transform of dates with derivatives
(`new ExactEarth(false, true)`). The ordinary matrices of the port use the plain transform instead, as `ExactEarth(false)` does in the older comparisons; the last bits of the matrices
differ. `More::by_name`, which forces with parameters by their names use, takes Orekit's, and so does orbit determination. The older way of the matrices keeps its results.
A comparison of ordinary matrices that meet shadows must therefore give Java's forces the plain frame: with the other one, 3 of 1,999 transfers in `LambertCorrectionParity seed=103` had other last digits. Attitudes of
ordinary propagators are those of the plain transform, too; compared with the other frame, 45 of 290 numerical and 55 of 300 Keplerian propagators differ in the last digits of an attitude (`PropagatorParity 300 0 NUMERICAL,KEPLER`).

## Sets of data

What Orekit has in its package `data` and in the lazily loaded contexts, and what the port has. "Before" is the state at the start of this work; the numbers are the pieces of the plan.

| Orekit | Before | Plan |
| --- | --- | --- |
| `DataProvidersManager`, `DirectoryCrawler`, `ZipJarCrawler`: places one after the other, names by regular expressions, which file counts and when a search ends | `Data` (`src/data.rs`) for folders, archives and single files; names by functions | 1: names of all loaders ready-made |
| `FilesListCrawler`, `AbstractListCrawler`, `DataSource`: files one by one, or from any source | a single file is a place of its own, not a list | 1: lists of files, and contents in memory |
| `FiltersManager`, `DataFilter`: filters of the user, their order, none at all | gzip, `.Z` and Hatanaka only | 1 |
| `TruncatingFilter`: the first lines of a file (it knows no dates) | nothing | 1 |
| `getLoadedDataNames` | nothing | 1 |
| `AbstractSelfFeedingLoader`: a loader with its names | not needed: a function that gets the names | |
| `LazyLoadedTimeScales`, `TimeScales` | `Data::utc`, `Scale` | 2: loaded once; other names and formats |
| `LazyLoadedEop`, `LazyLoadedFrames`, `AbstractFrames`, `Frames` | `Data::earth`, `Tree` with all frames | 2: one Earth for each edition of the conventions, loaded once; other names, the longest gap |
| `LazyLoadedCelestialBodies`, `CelestialBodies`, `JPLEphemeridesLoader` | `Ephemeris::parse` for one JPL file | 2: the choice of files, several files as one, INPOP |
| `LazyLoadedGravityFields`, `GravityFields`, `GravityFieldFactory`, `PotentialCoefficientsReader` | `GravityFile` reads each of the five formats | 2: the choice of format and file, degree and order, what is remembered, the permanent tide |
| ocean tides: `OceanTidesReader`, `FESCnmSnmReader`, `FESCHatEpsilonReader`, `AstronomicalAmplitudeReader` | `tides::waves` reads each file | 2: the choice of file |
| `LazyLoadedGeoMagneticFields`, `GeoMagneticFields` | `MagneticModels` reads a file and gives the field of a year | 2: the choice of file |
| `CssiSpaceWeatherData`, `JB2008SpaceEnvironmentData`, `MarshallSolarActivityFutureEstimation`, by names (not a part of a `DataContext`) | the readers | 2 |
| `DataContext`, `LazyLoadedDataContext` | nothing | 2 |
| `DataContext.getDefault`, property `orekit.data.path` | nothing | 3, without a global value |
| `CompositeDataContext` | nothing | 3 |
| `ExceptionalDataContext` | not needed: there is no default that could be used by mistake | |
| `PoissonSeriesParser`, `PoissonSeries`, `PolynomialParser`, `PolynomialNutation` for files of the user | the tables of the IERS as generated code (`tools/gen_series.sh`) | 4 |
| `BodiesElements`, `DelaunayArguments`, `FundamentalNutationArguments` of the conventions | `Arguments` (`src/frames/poisson.rs`) | 4: arguments from files of the user |
| `IERSConventions`: its tables come from the class path | generated code | |
| `NetworkCrawler`, `ClasspathCrawler`, `Field` versions | left out | |

What came of it: `src/data/places.rs` (1: places, lists, filters, paths, truncation), `src/context` (2 and 3) with a file for each part of a set, `src/bodies/files.rs` (several ephemeris files as one), `src/propagation/icgem/limited.rs`
(a part of a gravity field that has been read), `src/iers` (4). A part of a set reads its files when it is first asked for and keeps the value in a `OnceLock`; an error is not kept. Only `GravityFields` has a lock that everyone needs who asks, since what it remembers of the files
decides which is used next, as in Orekit; the fields that it gives belong to the caller. Search and choice are in `Data::each`: a reader says with `Stop` whether a file, the rest of a place, or everything after an error is left out.

`DataPlacesParity` and `DataSetParity` make random folders, archives and lists with good, damaged and strange files, put the same questions to Orekit and the port, and compare each answer, whether there is an error, and which files were read. `DataPlacesParity 1 17` or `DataSetParity 1 17` runs only case 17, shows both answers
and keeps the files in `target/data-parity`. The last part of `DataSetParity` has sets with one kind of data and many damaged files and archives; `DataSetParity 1000 damaged` runs only that, `DataSetParity 1000 damaged bodies` (or `earth`, `gravity`, `weather`) only those of its sets. A few kinds of sets are made by hand (`byHand`), for what random ones hardly ever show. Not compared are: archives with other layers inside that are damaged by other bytes (what Java hands on depends on the sizes of its buffers), files for which Orekit never ends or takes all memory, ephemeris files that overlap but differ, dates in a gap between two of them or between the records left of one that is cut off and those of another (F439), ephemeris files whose damaged header asks for records of more than 10 MB, for which Orekit makes room, places that are too far away for any number (what is infinite before a rotation is no number after it), and what comes after a file with
which a reader of Orekit breaks off (`NumberFormatException` and others that are not an `OrekitException`; also an index that is too large, if a header says that the data of a body are outside the records: such a file has nothing for that body here, but the others): there the port has an error or goes on. Whether there is a place of a body depends in Orekit on the dates that were asked for before (F438); if it has none, it is asked again without them, near the date, step by step from the start of the file, and for each of the bodies that the place needs after a date of its own, also after the exact starts of the pieces before it: only there does Orekit take one more piece alone. The port has a record if Orekit gives it after some dates (`Files::without_errors`): it reads fifty days on both sides of a date, and then goes on from the last piece that it has by one or two pieces, or from the first by one, which may not come to what is damaged.
### Engines that detectors start and stop, with derivatives

At such an event Orekit corrects the matrices as at the edge of a shadow (`SwitchEventHandler`; `Motion::crossed` and `corrected` in `src/propagation/partials/mod.rs`): the change of the acceleration and of the flow, and the derivatives of the detector's function by the state and by time.

- `src/events/varied.rs` has these functions for `Gradient<7>`: position, velocity and time. `Measure::varies` says for which Orekit has one. All others are constants, as in Orekit, so that the rate is zero: then Orekit goes on with NaN (F450 in `UPSTREAM-FINDINGS.md`). Behind the interface of all propagators the port does so too; the functions of `propagation::partials` end with `Failure::NoDerivatives`.
- The detector is the first of all edges and triggers whose value with derivatives is within 1e-11 of the plain one (`SAME`). If there is none, nothing is corrected (F451), so the last digits of both ways matter: ITRF is one step below GCRF there (`OneStep`), while a `Tree` goes from frame to frame.
- Filters around a detector have a second memory for these values (`Sieve`), which only sees the events.
- Detectors of dates alone, among them the night at a place, are left out, as Orekit does not correct anything there; dates of burns are parameters of their own.
- When an engine is on is kept by the dates of the changes, not by the order in which they are found (`Firing::change` in `src/propagation/maneuvers.rs`): the two can differ by a rounding error at one crossing (F453).

The speed before (`0e2ff436`) and after. Portable release builds on 4 cores in the cloud, 2026-12-27, runs in the order before, after, after, before, in ms per satellite-day:

| Task | Before | After |
| --- | --- | --- |
| `PropagationBench`, 8x8, exact; `fast` | 12.74, 12.66; 0.51, 0.50 | 12.39, 12.60; 0.50, 0.52 |
| 36x36, exact; `fast` | 13.68, 13.79; 1.65, 1.59 | 13.71, 13.66; 1.70, 1.78 |
| 120x120, exact; `fast` | 25.24, 25.15; 11.70, 11.60 | 24.82, 25.16; 11.56, 11.91 |
| `PartialsBench`, two-body, with matrices; without | 0.255, 0.248; 0.118, 0.137 | 0.238, 0.246; 0.110, 0.111 |
| 36x36, exact, with matrices; without | 14.85, 15.39; 13.98, 14.76 | 15.85, 15.29; 14.20, 14.06 |
| 36x36, `fast`, with matrices; without | 2.94, 2.72; 1.65, 1.66 | 2.96, 2.73; 1.81, 1.68 |
| the same with Moon, Sun, relativity, light, drag and 3 parameters | 12.32, 12.50; 5.95, 5.89 | 12.22, 12.07; 6.05, 5.85 |
| `ManeuverBench`, two-body; 36x36, exact | 0.078, 0.095; 14.36, 14.39 | 0.094, 0.091; 14.23, 14.28 |

Runs of the same library are up to 20% apart, so there is no difference that can be measured.

## Damaged and unfinished files

Orekit reads many damaged files without a message, but loses or makes up data. The port has one reader for each kind of file, which works in two ways (`src/reading.rs`):

- `parse(text, ..)` reads strictly: such a file is an error. This is the usual way.
- `read(text, .., &mut Reading)` does what the `Reading` says. `Reading::strict()` is the way of `parse`. With `Reading::like_orekit()` the result is exactly what Orekit gives, and
  `Reading::problems()` lists what was lost, skipped or made up, each with its line. A file has problems if and only if reading strictly refuses it.

In a reader, `how.note(line, what)?` marks each such place. When reading strictly it ends the reading with an error that names the problem; otherwise the problem is noted, and the code after it does
what Orekit does. A place where Orekit throws an exception is an error without a note.
Numbers are written with the digits 0 to 9: Java also takes those of other scripts (`٣`) in whole numbers, and hexadecimal numbers (`0x1p3`), which are errors both ways here. Where Orekit's result is of no use (`null`, a later `NullPointerException`, reading without end) or
where a number in the file asks for any amount of memory, `how.refuse(line, what)` gives the error for both ways. The check of a condition that good files never meet must not cost time per value.
Where the port offers something better than Orekit from the same data (valid times of antennas, eccentricities and biases), that stays, and another function gives what Orekit gives.

Java has the same with `RustReading.strict()` and `likeOrekit()`, which is given to the constructor of a reader. `DamagedFilesParity` reads files with random damage and files with each problem
of this table made on purpose with both, and compares everything that Orekit gives; files read strictly must have no problems, and all others that Orekit reads must have some.

What the readers refuse when reading strictly, and what Orekit does. "Both ways" are errors also when reading like Orekit.

| Files | Problem | Orekit |
|---|---|---|
| ANTEX | the file ends within an antenna | loses the antenna |
| | an antenna that starts within another one | loses the first one |
| | lines outside an antenna | reads them for an antenna that never comes, except its end, which adds an antenna without a type |
| | an unfinished frequency, or its errors (RMS) | goes on with the values of the next one; errors that do not end take the phase center away |
| | no phase center in a frequency | takes that of the frequency before, or zero |
| | a phase center outside of a frequency | takes it for the next frequency without one |
| | directions without values | takes 0 |
| | a frequency given twice | keeps the last one |
| | no line with the number of frequencies, or two of them | shares the frequencies with the antenna before, or loses those before the line; the first antenna has none (`null`) |
| | an antenna without type, with two, or a satellite antenna without satellite | leaves an antenna without type out, uses the last type, and the satellite of the type before |
| | no list of angles | takes one direction for all, whose angle is not a number |
| | two antennas of a satellite from the same date | keeps the last one |
| | more than 10,000 directions in a frequency | reads them |
| | *Both ways:* more than 10 million directions in the file (and one for each byte); satellite numbers beyond 32,767 | reads them, if there is enough memory |
| RINEX observations | the file ends within its header or an epoch (F59) | gives what was read, also part of an epoch |
| | an epoch or event record without lines (F60) | skips the next line, or takes it for the epoch; in version 2 those observations have no satellite |
| | a negative count of lines, types or satellites | takes it for no line or an empty list |
| | scale factors for more than 12 types, or for none in version 2 (F61, F62) | does not apply them |
| | a date without seconds | gives a date that is not a number |
| | a list in the header that does not end, or is interrupted by other lists | loses it, or puts it at the system of the other list |
| | no type in version 2, or values beyond the last type | gives epochs without values, or loses them |
| | *Both ways:* a program that gives two types the same name | keeps them apart |
| Hatanaka | the file ends after the line of an epoch | gives an epoch without observations |
| | no clock offset after an epoch that has one | repeats it |
| | a clock offset after an event record in version 1 | writes it at the wrong place, where it is lost or read with other digits |
| | a satellite twice in an epoch | gives the last values for both |
| | a negative number of lines of an event | goes on with the next line |
| | values beyond the last type | loses them |
| | *Both ways:* a blank third line (F64) | never ends |
| RINEX clocks | the file ends within its header or a clock | gives what was read; the values of the last clock are missing |
| | a clock with less than one or more than six values | gives 0, or fails at the next line, if there is one |
| | a date without seconds | gives a date that is not a number |
| | a negative number of types | ignores this list and all after it |
| | reference clocks whose time ends before it starts | gives them at some dates, depending on what was asked before |
| Joined RINEX clocks | dates that are not numbers, in files read like Orekit | leaves out the line before such a line, and it too unless it is the last one of its clock; a file with nothing else starts last |
| SINEX | the file ends within a block or without a last line | gives what was read, and ignores a block of that name in the next file |
| | a pole, a length of day or the like that is `NaN` (both ways) | gives offsets of the pole that are not numbers |
| | a block within a block | takes the lines of both for the first one |
| | coordinates, velocities, corrections or phase centers that are not complete, or of several stations | puts them together from different stations, or loses them |
| | a time that ends before it starts, or does not start (F69) | gives the entry at some other dates |
| | a unit that is not supported (all but m, m/y, s, as, cyc and rad) | takes the number as it is, or converts it |
| | calendar dates, lines that start with a minus sign, unknown axes of eccentricities | reads them as far as it can; the axes are `null` |
| | an antenna without phase center that is lost for another reason | does not miss it |
| | estimates of a station that is not in the list of stations | loses them, if the last coordinate has one |
| | a bias of both a satellite and a station | takes it for all satellites of the system at this station |
| | a time system after dates, also that of the file before | reads the later dates in this one, and those of the first line again |
| | a block name with a point | takes it for any character |
| | *Both ways:* a block name with other special characters | takes it for a regular expression |
| YUMA and SEM | the file ends within an entry, or has none | loses the entry, or gives none |
| | *Both ways:* a week beyond 1,000,000 or a time beyond 10¹² s | gives some date |
| ORBEX | other first two lines than `%=ORBEX` and `%%`, or no first line at all | gives an empty file, or none of the header |
| | no `%END_ORBEX` | gives what was read |
| | a record or a date of a number form that its patterns do not know, such as `1.0e-5` | skips the record; the ones after a date belong to the date before |
| | a value given twice, a rate without its value, a velocity without a position | keeps the last value; forgets the rate or the velocity (F138) |
| | a name of the header twice, or after the data | keeps the last one, which also changes the dates that are read after it |
| | a date by the day of the year, or one whose seconds are not a number | reads the wrong day; gives a date that is not a number |
| | a block name with a point | takes it for any character |
| | *Both ways:* a block name with other special characters | takes it for a regular expression |
| SPICE arrays (DAF) | an unknown order of bytes | takes the numbers for big-endian ones |
| | a first or last summary record that is not there, less than no summaries, summaries of a wrong size without arrays | gives no arrays |
| | addresses beyond 2²⁸ numbers | counts with 32 bits, and reads from another place |
| | *Both ways:* summary records in a circle; arrays that take 100 MB more than the file | never ends; takes the memory |
| Folders and archives | a file that cannot be read or uncompressed | leaves it out if there is another one with a wanted name, and with it all files after it in the same place or archive if Java had the error; an error of a number or a date in some readers ends the search |
| | `.gz` with something wrong after its end; `.Z` without block mode, with codes of 17 to 28 bits, or with a reset in the middle of a group; two sizes of an entry in an archive | reads them |
| | a `.gz` file in a `.Z` file | cannot read it; the port can, unless it reads like Orekit |
| | *Both ways:* `.Z` with codes of 29 bits or more | takes more than 4 GB of memory, or fails |
| Leap seconds | a line that does not have the usual form | skips it: a leap second is missing |
| | numbers without a blank between them | takes as many digits as it can for the first one |
| | a line after the last one of `UTC-TAI.history` | reads it if it is a last one too |
| | an offset so large that the leaps are not in order | gives an offset that depends on the way of searching |
| | two tables of a Bulletin A without a line between them | skips the second one |
| EOP, Bulletin A | a table before the date of publication | takes the date of the file before, or none: other values replace the ones there or not |
| | two tables without a line between them | skips the second one |
| EOP, Bulletins A and B | year, month and day that are not separated | takes as many digits as it can for the first ones, if the day fits |
| EOP, Bulletin B | no final values, or not all of the days that the first section names | gives the days that are there |
| EOP, XML | another unit than the usual one (F139) | does not look at it: values are wrong by 1000 |
| | a day without `timeSeries` around it | has zeros for the missing values, and other values replace them or not |
| | the number of the day before its date | gives the values the date of the day before |
| | a `date` that has not three parts | takes the date of the day before |
| EOP, CSV | values in thousandths of a second (F139) | takes them for seconds: values are too large by 1000 |
| | `dX` without `dY`, but with `dPsi` and `dEpsilon` | gives a `dY` that is not a number |
| EOP, `finals` | characters that are not ASCII outside of the values | reads the line |
| EOP C04 | values before the line with the series | gives days without a version of the ITRF (`null`); the port gives ITRF 2014, as Orekit does for files that say nothing |
| `itrf-versions.conf` | a wrong line | keeps the lines before it, but uses them only if there was a file without lines before; otherwise leaves out all files but those of EOP C04 |
| All EOP | a file that cannot be read | leaves out all files of this format in this place, and all of this format if none can be read |
| | no files at all | gives an Earth without orientation: the pole does not move, and UT1 is UTC |
| | *Both ways:* one to three days | has them, but fails for every date between them |
| EOP from SINEX | no pole, length of day or UT1-UTC | takes 0 |
| All in XML | *Both ways:* XML 1.1 with characters from U+7F to U+9F or U+2028, a document type with declarations or another file, another encoding than UTF-8 | reads it |
| Gravity, ICGEM | no line with the normalization, or one that says that there is none (no problem of the file) | reads it; the port does too, and `read_plain` gives the coefficients as they are |
| Gravity, SHM | a second table | keeps the last one, with the reference date and the size of the drifts of the first one |
| Gravity, SHA | an empty file, if missing coefficients are allowed | gives a field of zeros, whose radius and constant are not numbers |
| Gravity, EGM | *Both ways:* a coefficient whose order is above its degree and within the wanted order | takes all memory |
| All gravity fields | *Both ways:* a degree above 20,000 | reads them, if there is enough memory |
| VMF1 and VMF3 | a second range | adds its lines to those of the first one |
| | a range that no grid has | takes it |
| | more lines than places in the grid | leaves out the last ones |
| | numbers that are not finite | takes them |
| | *Both ways:* a range without step, or with more lines than the file | never ends, or takes all memory |
| GPT2, GPT2w, GPT3 | a latitude or longitude that is infinite (both ways) | gives values that are of no use |
| | a first line that does not start with `%` | does not look at its first character |
| | a column that is there twice | takes the last one, also where the numbers that follow belong to the first one |
| | words in columns that are not used, numbers that are not finite | reads the line |
| | a grid with a single longitude, also if one is not a number | takes it for all around the Earth |
| | *Both ways:* a grid with a single latitude | fails for all places |
| Klobuchar | numbers that are not finite | takes them |
| IONEX | no end of the header | takes the header of the file before |
| | a file that ends within a map, or without maps | gives the maps that are complete, if the count in the header fits |
| | *Both ways:* a map with `NaN` for its seconds | puts it after all others |
| | a map within a map | goes on with the first one |
| | more values than places in the grid | leaves out the last ones |
| | a range that no grid has | takes it; if rounding makes a line too few, there is one at 0 at the end |
| | maps that are not in the order of their dates | gives values that depend on what was asked before; those of the port are the first answers after reading |
| | a single map without a date | gives no map |
| | numbers that are not finite | takes them |
| Magnetic field | a word where a number should be, or a line that ends too early | takes the last number before it, and goes on with the next words, whatever they are |
| | terms that are missing, or in another order | takes 0; takes a term with an order above its degree for another one |
| | a degree that no model has, a date that is not one | takes them |
| | *Both ways:* a file that ends within a model | never ends |
| | *Both ways:* models with a million terms more than the file has bytes; a degree of 0 | makes room for them; fails for all places |
| Solar indices for JB2008 | days further away than in any file, numbers that are not finite | takes them; next to the latter, answers for a date of the file depend on what was asked before, and those of the port are the first ones after reading |
| | a second line for a date that cannot be read | does not look at it |
| | *Both ways:* years beyond 1,000,000 | gives some date |
| CSSI space weather | a second line for a date that cannot be read | does not look at it |
| | lines of another length among those of the days, numbers that are not finite | skips them; takes them. Both also when reading strictly, but only then without a note |
| | *Only like Orekit:* no line at which the daily or the monthly predictions begin | has no indices (`NullPointerException`); read strictly, the end of the file counts |
| Marshall forecasts | nothing: what Orekit reads, the port reads too. For a single month Orekit has an exception, and the port no answer | |
| Ocean loading (BLQ) | a place that cannot be read | loses the site |
| | numbers without a site | loses them |
| | a line with too few numbers | divides the digits of the last ones until there are enough |
| | a latitude beyond a pole | takes the opposite side of the Earth |
| | no site, numbers that are not finite | gives an empty list; takes them |
| | *Both ways:* such a line of more than 1000 bytes | divides it, or takes very long |
| RINEX navigation | a clock date without seconds in version 2 | gives a date that is not a number |
| | the file ends within a message (F32; no problem, but noted, and in `Messages::unfinished`) | gives the message, with 0 for the values that are missing |
| | *Both ways:* week numbers beyond 1,000,000 and times beyond 10¹² s, an orbit with an eccentricity of 1 | gives some date; an orbit that fails for every date |
| Units | a number of more than 31 bits | counts with 32 bits, and takes another one |
| All CCSDS messages | such a number in a unit | the same |
| | a relative time that is not a number | gives a date that is not one |
| | *Both ways:* no metadata, no data or no objects, metadata without data at the end of an OEM | has only a header, `null`, or a `NullPointerException` |
| APM, AEM, OEM | no `EPOCH` of the message, an attitude or a state vector | gives a date that is `null`; the port gives one that is not a number, and refuses as Orekit does to write it and to interpolate |
| OEM in XML | an empty `covarianceMatrix`, or one with nothing but blanks (F501) | makes two covariances of it, one without an epoch and numbers, and `null`; the port gives two of the first kind, and refuses as Orekit does to write them |
| AEM | data without `DATA_START` (F333) | puts them at the end of those of the segment before, and gives both segments all of them |
| AEM | metadata without `META_STOP` that lack keys, with no attitude after them | gives a segment with the metadata that are there; asking for its attitudes ends in a `NullPointerException`, those of other satellites are of use; the port gives an error or no attitude there |
| | another `ATTITUDE_TYPE` for these data | keeps both, with fewer values where there are fewer; the port has zeros there |
| TDM | data that end twice | gives a segment whose metadata and data are `null`; that of the port has none |
| OEM | *Both ways:* an empty covariance in XML | gives one that is `null` |
| OCM, ACM | *Both ways:* a key after the first line of a table that changes its columns | has rows of different width, of which it does not say which is which |
| CPF, STK, IIRV, SP3, CRD | nothing: what Orekit reads, the port reads too, always like Orekit | |

## One interface for all propagators

`src/propagator.rs` is the counterpart of Orekit's `Propagator` and of the classes that carry it out. It holds no mathematics: every propagator behind it calls what `propagation`, `dsst`, `analytical`, `gnss` and `stored`
have, and those functions stay as they are for whoever needs no more than states at some dates.

- **One state** (`State`): a date, a frame, an orbit or a place with velocity and acceleration (`Path`), the attitude with its rates, the mass and its rate, and numbers with names and their rates. An orbit keeps its own kind of
  elements, since a change to others and back alters bits. Attitudes are always relative to the frame of the state, as in every state that Orekit's propagators give, so they need no frame of their own.
- **The world is borrowed** (`World<'a>`): the tree of frames, which of them is Earth-fixed, the Earth orientation and the ephemeris. It is a few references, copied into each propagator, so that thousands of satellites share one
  world, and it names what Orekit takes from its global data context.
- **A propagator owns the rest**: the initial state, the attitude law (`attitude::Law`, plain data), the settings of the integrator, its forces (which borrow their fields and tables as before). So it can be moved, cloned and sent
  to a thread (`Send`), and nothing it holds can change behind its back. The law of the propagator turns the states that come out, and
  also the satellite for the forces of a numerical propagation, instead of laws that come with these. Only the forces of motion without a central body keep attitudes of their own, which must agree with the law.
- **A law is relative to the frame of the propagator**, except where it looks at the Earth (`Towards`, `Aligned`, also inside others): it then works in GCRF, and the attitude is turned. Orekit's laws ask for whatever frame they need.
- **One small trait** (`Propagator<'a>`), which can be used as an object: a list of different propagators is a `Vec<Box<dyn Propagator<'a> + 'a>>`, and a function for all takes `&mut dyn Propagator`. What must be written for a new
  propagator is `world`, `frame`, `law`, `set_law`, `initial`, `reset`, `start`, `provided`, `provide`, `withdraw`, `run` and `ephemeris`; the rest follows from these. `'a` is how long the world lives.
- **What happens on the way is lent to each call** (`Along { steps, events, keep }`), not kept: handlers of steps are `&mut` for the time of one `run`, so the caller reads their results afterwards without shared ownership or locks. More
  kinds of company become more fields of `Along`, which has a default, and change no signature. Orekit's `StepHandlerMultiplexer` is `Handlers`, a handler made of others that can come and go also while a propagation runs, with derivatives too.
  A handler of events that changes the detectors asks for `Answer::LookAgain` (`RESET_EVENTS`): motions by formula then go through the whole way once more, as Orekit does, and can meet earlier events again (F494). Where that would never end there is an error after 100,000 times.
- **Events** are lent in the same way (`Events { scene, detectors, handler }`): the detectors of `events`, what they look at, and one handler that hears which of them met what (`EventHandler`, or just a function of an
  `Event`). It answers with an `Answer`: go on, stop, go on from another state, or a change that is worked out for it (`Effect`: an impulse, a push, or a new start from the same state). A handler for all detectors needs no shared
  ownership, and can keep what it learns in its own fields. As in Orekit, a handler of steps sees the way up to an event before that is told, then detectors hear of the event in the order in which they were given, those of the forces last,
  and at the end the handler of steps is finished before the detectors. Detectors begin before the handler of steps and start afresh in every propagation. They look at whole states (`Lookout`), but the attitude is only worked out for
  those that need it. They work in GCRF, TEME and the frames of bodies, where the functions of `events` are at home; in other frames they are refused, as are impulses along a law that looks at the Earth in the frame of another body.
  In a propagation by formula the search asks for states as it needs them; an integration has the detectors in `Observed`, beside those of the forces.
- **Numbers that are computed for each state** belong to the propagator (`Provided`, given with `provide`), as they are in every state from then on: those that `initial` and `propagate` give and those that handlers and
  detectors see, also of the `ephemeris`. A `Provider` has a name and says if it waits for others (`waits` is Orekit's `yields`); `Computed` makes one from a function and the names that it needs. It is shared (`Arc`), since the ephemeris has it
  too, so it must be `Send + Sync`. `Provided::Change` is `AbstractStateModifier`. A propagator that integrates refuses that: in Orekit the forces would see the changed states, but the forces of the port work on
  the bare numbers of the integration and do not make a state for each stage. For the same reason `Provided::Numbers` are not computed at stages.
  Nor does an integration ask its law for an attitude where nothing needs one, at stages and where a detector that looks elsewhere is evaluated inside a step: a law that has none exactly there ends the propagation in Orekit alone.
- **Errors come back** as `Result<_, Error>`, an enum with the date where there is one; Orekit throws there. Handlers return a `Result` too, so that `?` works in them and ends the propagation. After an error a propagator can be used
  again: as in Orekit, its initial state is the one before the call unless the error came after a reset.
  A formula that gives something that is not a number is an error at once, where Orekit goes on and fails only when somebody asks for a position; so is a start at an infinite date, which Orekit's integrators walk towards.
- **Steps are asked, not computed ahead** (`Step`): the state at its start, at its end or at a date inside is worked out when a handler wants it, since each needs an attitude and perhaps short-period terms. Nor is the law asked while the date of an event is searched for a detector that needs no attitude; Orekit asks it there, and ends if it has none exactly at that date.
- **By formula** there is one loop (`Analytical<F>`) for every `Formula`, which says where the satellite is at a date and what a new state does to it: `analytical::flight::Flight` (two-body motion, Brouwer-Lyddane, Eckstein-Hechler,
  two-line elements, navigation satellites, with or without small effects), SBAS, GLONASS and Intelsat (`Fixed`, with an Earth-fixed frame of its own), and all that is stored, since Orekit's `Ephemeris` and `IntegratedEphemeris` are analytical propagators as well. `F` is a type
  parameter, so nothing inside is a dynamic call. For many satellites and dates, `states` is one call for each satellite, and `Flight::states`, `tle::propagate_grid` and the like need no interface at all.
- **Integrated** ones are one loop too (`Integrated<D>`) for every `Dynamics`: `Numerical`, `Coasting` (no central body), `Averaging` (mean elements) and `FromMessage` (numerical GLONASS). Such a one gets a `Leg`, from a state to a date, and
  gives back where that ended. The loop has what they share: first to the start of the span, where impulses rest and detectors do not look, then to its end, and which state is the initial one then (`stays` is `setResetAtEnd(false)`).
  Handlers hang into the integrator as a `Problem` around the `Problem` that is there (`Observed`), which hands each accepted step on, cut at the events. Without handlers and events it is not there, so that costs nothing.
- **Exact transforms** to the frame of the Earth take most of the time of a formula. A propagator keeps its latest one (`Site`), since each propagation looks at its start, where the one before ended, as Orekit does.
  What is kept leads from `World::ground`; a `Fixed` that holds in another Earth-fixed frame computes its transform each time.
- **What a propagation leaves behind** is `ephemeris`: a propagator with a span of dates (`Bounded`) that owns its steps and borrows only the world. Orekit's is tied to the propagator that made it. Integrated propagators keep their steps only if `keep` says so.
  Its law and numbers are those of the moment when it is asked for (F400).
  Where an event changed the state there are two states at one date, and Orekit gives the one that is nearer to what it was asked before. The formula keeps that place (`Memory`), and the search for events notes with each date which
  state it got, so that it can leave out questions that Orekit asks and still see the same.
  Tables and flights of `stored` (`Listed`), several such propagators one after the other (`Joined`) and any propagator with small effects (`Adapted`) are formulas as well. Copies of a joined or adapted propagator share its parts, as in Orekit.

How the four kinds fit, which is what the trait was checked against before it was built: two-line elements know their initial state from their own date, cannot take another orbit and are asked at any date in any order; numerical
propagation goes from its initial state, moves it to the end, and may first have to go to the start of the span; mean elements do the same with an initial state that is osculating or mean and states that need the short-period
terms of their step; a stored orbit has a first and a last date, refuses new states and fails outside. All four can say all of the trait, and none needs more.

What follows on this: a builder (`src/builders`, see below) makes a `Box<dyn Propagator<'a> + 'a>` or a type of its own from numbers, since a propagator is made from plain data; and propagators with derivatives are a second trait of the same form with a state of
`T: Scalar`, as nothing here says that numbers are `f64` but `State` itself.

### Matrices, numbers beside the motion, and the ephemerides that keep them

What Orekit has, what the port has without the interface, and what stands behind it.

| Orekit | in the port alone | behind the interface |
| --- | --- | --- |
| `AdditionalDerivativesProvider`, `CombinedDerivatives`: several of them, those that wait (`yields`), increments of the main rates | equations of the user for mean elements alone (`dsst::propagate_with_equations`) | `Equations`, given with `integrate` |
| what an event and a new state do to such numbers, which step handlers and detectors see | nothing | the same |
| `IntegratedEphemeris` with unmanaged, computed and integrated numbers and their rates | nothing | `Kept`, which has them beside its steps |
| `setupMatricesComputation`, `MatricesHarvester` | nothing | `matrices` gives a `Harvester` |
| `clearMatricesComputation` | nothing | left out: a new propagator does the same, and after it Orekit's columns do not change any more (F464) |
| `NumericalPropagationHarvester`, also without a central body | `propagation::partials` | the same derivatives, integrated as numbers beside the motion |
| `ExtendedStateTransitionMatrixGenerator` with the mass, columns for the dates of manoeuvres | nothing | left out |
| `DSSTHarvester` | `dsst::propagate_with_partials` | the same derivatives, as above |
| `AbstractAnalyticalMatricesHarvester` (Kepler, Brouwer-Lyddane, Eckstein-Hechler, TLE, GNSS) | `analytical::partials`, `analytical::flight::matrices`, `tle::partials`, `gnss::partials` | the same functions, as numbers that are computed |
| matrices from `IntegratedEphemeris`, `Ephemeris`, `AggregateBoundedPropagator` | nothing | read from their states like other numbers; none of them computes any |
| `Field...`, orbit determination | in part | left out |

Numbers beside the motion are one row that follows the seven of the motion in the same steps (`propagation/observed/load.rs`); the motion alone decides about these. The row has one of three sizes, so that the
integrator stays a loop over a fixed number of values, and without such numbers it is the one of before. A matrix is such a row too. Its rates need the derivatives of the forces at the same point, which the motion
hands over as a `Flow`; a motion that nobody asks for them (`Varied` or not) does not compute them. At the edge of a shadow it hands over a `Jump`.

What a state is can depend on what was asked for before. An ephemeris remembers which step it looked at last, and where two steps meet that decides which one it takes, so propagators by formula that can hold such a
search (`Formula::SEARCHES`) ask for the end once more after the handlers. Mean elements keep the truncation of the gravity models from the latest orbit that was converted, and the derivatives that of the first one (F467).
Equations that fail at the start do so before detectors hear of the propagation, and their first rates are kept for the integrator.

A matrix by formula is computed for each state. What reads it and what puts it into the states share one memory of the latest date, since Orekit's do. For navigation satellites Orekit
makes a Keplerian orbit of the numbers with derivatives, and for some extreme hyperbolas it finds none, although it finds one for plain numbers (`has_orbit` in `gnss/partials.rs`).
A new state whose attitude fails leaves them with new elements but the old initial state, and the matrices follow the latter (`former` in `propagator/formula.rs`).

With matrices the forces turn the satellite by themselves, because their derivatives need that. An impulse that has no attitude of its own (`Impulse::own`) still takes it from the law of the propagator, which computes it together
with its rate and so rounds it differently (`Motion::aside`).

What the numbers beside the motion show after a failure depends on where Orekit fails. What was wrong first counts: later evaluations of the derivatives give no numbers at once, and once a detector has failed no other one is
asked. `Fault` in `propagation/mod.rs` tells whether a force had no answer at a state that there was, or there was no state or attitude; only after the latter does the attitude of F465 stay behind. A force with no answer (air
below the lowest altitude of a model, a satellite inside a body that hides the Sun) is not the same as one that gives no number (a cone below the surface, an attitude that is none): with the latter Orekit goes on to a state that
is no number, after the first trial of a step size also at a date that is none, and then the law decides (`Common::fails_nowhere`). Orekit makes the state, and with it the attitude, before it asks any force, so a law that has no answer comes before a force that has none (`Motion::fault_at`), and it is asked with the elements as they are, also where some are no numbers (`Orbit::unseen`). An attitude that is no number is no failure by itself; the next state fails only where Kepler's equation is solved, by the elements or by the law. A table of attitudes gives no numbers for a date that is none.
For Keplerian elements with a mean anomaly the equation is that of a hyperbola only with an eccentricity above one, so one that is no number fails nowhere. Axes along finite vectors whose products are infinite are refused like axes along vectors without a length (`span` in `attitude/moving.rs`). So are axes along a velocity of zero, which an orbit has whose size is infinite.
With a mean angle that is no number, Orekit looks for the solution of Kepler's equation after the law has turned the satellite and before it asks any force, so that is a failure after the state. The search for events ends as soon as one function has failed, also if no sign has changed (`propagation/events.rs`).
Where Orekit loses the matrices because the detector of an engine has no derivatives (F450), they are no numbers from there on and the orbit goes on (`Motion::blind`); integrators of fixed steps fail then, as in Orekit.
What is beside the motion is still asked at the last state before one that must fail (`Motion::foreseen`), because an equation or a number that fails there fails first.
A law that looks at the satellite then moves the orbit to that date first, which fails for all variables but Keplerian elements (`Orbit::moves_to`).
With mean elements a new state keeps the short-period terms of all steps before it, and Orekit chooses among them by the date. A new state can lie before the start, so all are kept as soon as anything can change the orbit (`Terms::keep`).
The comparison ends a case where Orekit's own way on cannot be told from outside: an attitude that fails with derivatives of its own, or while a detector is evaluated that does not need it, states farther than 1e40 m
or right in the centre without an attitude, and laws that fail on a way shorter than two nanoseconds that is asked far outside of itself. A propagation that never ends in Orekit is left out.
Beyond a last step without length, a kept way has only the state at its end, and Orekit goes on for ever unless a detector stops it before; the port does the same and refuses the end. Reading matrices of mean elements before the first
propagation (`Harvester::renew`) decides how many terms count for other bodies, as a propagation does.

Several satellites side by side (`PropagatorsParallelizer`) are `propagate_together` in `src/propagator/together.rs`: each propagates in its own thread, which waits in the handler of its step and answers questions about it. Orekit's do not
wait, so that its results change from run to run (F485). `TogetherParity` therefore holds Orekit's threads back in the same way. Where Orekit shortens a step it turns the states at its ends into integrated numbers and back, which alters bits: `Propagator::numbering` and
`Step::of_numbers` do the same. A satellite that an event of another one cuts short is asked for its last state in its next step, before that begins, with the terms of the step before.

### Clocks and ambiguities as parameters

What Orekit has in `time.clocks`, for the participants of `estimation.measurements` and in `estimation.measurements.gnss`, what the port had when this began, and where it goes. This is the plan of the work; the last column says how far it is.

| Orekit | In the port before | Where it goes | State |
| --- | --- | --- | --- |
| `ConstantClockModel`, `PolynomialClockModel` (any number of terms), `AggregatedClockModel`, `ClocksSum`, `ClocksDifference`, `SampledClockModel` as providers of parameters | `clocks::Clock`: values and derivatives by the terms, which the caller numbers; no names | `clocks::Model`: the numbers of the parameters in `parameters::Drivers`; names, scales, the order of `getParametersDrivers`, `getParameterDriverTerm`; read as a `clocks::Clock<Term>` | done |
| `AbstractParticipant`, `ObservableSatellite`, `GroundStation`, `EarthBasedStation`: the clock and the other parameters of a participant | `measurements::Clock` with three terms; `Observation::found` with their numbers | participants with names, which give the parameters in Orekit's order | done |
| `MeasurementParticipant.getOffsetValue` and the like in `Range`, `RangeRate`, `AngularAzEl`, `AngularRaDec`, `TurnAroundRange`, `BistaticRange`, `BistaticRangeRate`, `TDOA`, `FDOA`, `Phase`, `OneWayGNSSRange`, `-RangeRate`, `-Phase`, `InterSatellitesRange`, `-Phase`, `-OneWayRangeRate` | all of them, for clocks with at most three terms that no two participants share | any clock model, with derivatives by number, one for each parameter however often it is used | done |
| The modifiers that differentiate by the parameters of an observer | the same | the same | done |
| `BatchLSEstimator`, `KalmanEstimator`, `UnscentedKalmanEstimator`: the parameters of the measurements, joined by name and sorted; reference dates that are missing | `estimation::Model::others`, numbered by the caller | the numbers from the names, with first guesses, reference dates and the values found | done |
| `AmbiguityDriver`, `AmbiguityCache` | numbers of the observations | `gnss::ambiguity`: names, and the cache by emitter, receiver and wavelength | done |
| `Phase`, `OneWayGNSSPhase`, `InterSatellitesPhase` with their driver | values and derivatives by a number | the same number from the name. Orekit combines phases of two frequencies only as numbers (`gnss::combination`), without parameters; one with the wavelength of the combination has an ambiguity like any other | done |
| `AmbiguitySolver` | the solvers and acceptance tests that it uses (`gnss::ambiguity`) | fixes the parameters of an orbit determination by its covariance | done |

## Impulse planning

What Orekit has for the size of impulses, Lambert transfers and relative manoeuvres, and where it is here.

| Orekit | Here |
|---|---|
| `forces.maneuvers.ImpulseProvider.of`, `ImpulseManeuver` | `control::Aim::Fixed` in `propagation::Impulse` and `events::Effect::Impulse` |
| `control.heuristics`: `AbstractInPlaneImpulseProvider`, `OsculatingSmaChangeImpulseProvider`, `CircularizingImpulseProvider` | `control::Aim::SemiMajorAxis`, `Circular` |
| `MeanSmaChangeImpulseProvider` with `FixedPointConverter` | `control::Aim::MeanSemiMajorAxis` for the theories of Brouwer-Lyddane, Eckstein-Hechler, SGP4 and DSST |
| `MeanSmaChangeImpulseProvider` with `LeastSquaresConverter` | nothing: Orekit's converter refuses orbits with derivatives, so that every such impulse fails (F410) |
| `MeanSmaChangeImpulseProvider` with `DSSTTheory` | the same for `DSSTZonal` up to degree 6 with the axis of the frame; missing for other forces, which would tie every impulse to the data of those |
| `LambertSolver.solve`, `LambertBoundaryConditions`, `LambertBoundaryVelocities`, `LambertSolution` | `lambert` |
| `LambertSolver.computeJacobian` | `lambert::jacobian` |
| `LambertDifferentialCorrector` | `control::Correction`, along numerical propagation, motion without a central body and analytical models |
| `control.relative` with its subpackages, `propagation.relative` | `relative`, `relative::paths` |
| `propagation.relative.maneuver` (`AbstractRelativeManeuver` and its classes) | `control::Aim::Chaser` for what starts it, `relative::Escort` for the chasers of a propagation |
| `FieldAbstractInPlaneImpulseProvider`, `FieldSmaChangingImpulseProvider`, `FieldCircularizingImpulseProvider`, `FieldImpulseProvider` | `control::FieldAim`; Orekit has none for the mean semi-major axis |
| `FieldImpulseManeuver` | `control::FieldImpulse`, for one state; its events need a propagator with derivatives |
| `Field...` in `control.relative` and `propagation.relative` | `relative::field`, `relative::field_maneuver` |

## GLONASS almanacs, Intelsat's elements and poles by formula

What Orekit has at the commit of the port, what was there, and what this piece of work adds. "Compared by" names the comparison in `bridge/`.

| Orekit | Before | Added | Compared by |
|---|---|---|---|
| `GLONASSAlmanac`: constructor with the time of GLONASS, elements | `Almanac::new`, positions | Dates and seconds as given, day and interval of the date, channel, health, offsets of the clocks (`Satellite`) | `AlmanacFramesParity` |
| `GLONASSAlmanac`: constructor with any time scale; wrong days and times fail in `getDate()` | no | `Almanac::in_scale`, `from_node`; `None` for days and times that do not exist | `AlmanacFramesParity` |
| `GLONASSAnalyticalPropagator(Builder)`, `getPropagator`: frames, law, mass | GCRF and one ITRF | Any inertial and any Earth-fixed frame of a tree (`Fixed::ground`), any law and mass | `AlmanacFramesParity`, `PropagatorParity` |
| `IntelsatElevenElements`: elements. This commit has no check of the drift | `Elements` | nothing | `AlmanacParity` |
| `IntelsatElevenElementsPropagator`: `propagateInEcef`, longitude, latitude, radius with two derivatives | `Elements::at` | nothing | `AlmanacParity` |
| The same: frames, law, mass | GCRF and one ITRF | as for GLONASS | `AlmanacFramesParity`, `PropagatorParity` |
| `FieldIntelsatElevenElements`, `FieldIntelsatElevenElementsPropagator` | no | `intelsat::field`: `FieldElements::at` and `orbit` | `IntelsatFieldParity` |
| `IAUPole`, `PredefinedIAUPoles` | `Pole`: polynomials with waves, those of Orekit and others; plain dates | `bodies::Turning`: pole, node and prime meridian as functions of the date, for any numbers | `FormulaPolesParity` |
| `JPLInertialTransformProvider`, `JPLRotatingTransformProvider` with such a pole | for `Pole` | All frames of the body and of two bodies, at plain dates and at dates with derivatives | `FormulaPolesParity`, `FieldFrameParity` |

How it is made, and what to know about it:

- `Turning` is written once for all types of numbers, but Rust translates a generic function only for types that are named. So a body gets a `Formula`, which holds the function for `f64` and the two kinds of derivatives by time that frames without
  parameters need; `Formula::with::<T>()` adds those for dates with numbers `T`. A type that was not named panics with its name. `Pole` stays as it is: its angles are plain data, and their frames keep their bits and their speed.
- `Turns` gives the rotation, the rate and the acceleration of the equator from the formula at a date with derivatives by time, as Orekit's `toFUD1Field` and `toFUD2Field` do, and the turn of the body from its prime meridian now and ten seconds later.
  Where the pole lies along the node, or along the axis z of ICRF with the usual node, there is no such frame: Orekit throws an exception, functions with derivatives give `None`, and the frames at plain dates are not numbers.
- Orekit asks for the place of a body by one change of frame from the origin of the ephemeris (`Tree::center`), not by way of GCRF; the last digits differ. Attitude laws that look at a body in another frame than GCRF need that.
- The frames of a tree must agree with themselves: where a provider of the user gives a static, a kinematic and a full change that contradict each other, Orekit takes now the one and now the other, and the port always the one that the call names.
  The inertial frames of the Moon and the planets do so in the last digits of their rates, so a propagator or a state asked for position and velocity in a frame (`position_velocity`) takes the full change as Orekit's `getPVCoordinates(date, frame)` does.

## Builders and factories

Orekit makes orbits, integrators and propagators from numbers for estimations and searches. This table is the plan of `src/builders`, made from the code of both sides. `Field...`, least squares models, Kalman filters, builders of messages and factories
that only keep global state are left out.

| Orekit | In the port before | Now |
| --- | --- | --- |
| **1. Orbits from numbers and back** (`orbits`) | | |
| `OrbitalStateFactory`, `AbstractOrbitalStateFactory`, `AbstractOrbitFactory`, `CartesianOrbitFactory`, `KeplerianOrbitFactory`, `CircularOrbitFactory`, `EquinoctialOrbitFactory` | scales inside of `conversion.rs` | `OrbitFactory` |
| `OrbitParamsType`: `getDrivers`, `mapOrbitToArray`, `mapArrayToOrbit`, `convertType` | `Orbit::values`, `Orbit::new`, `Orbit::convert` | the drivers in `OrbitFactory` |
| **2. Integrators** (`propagation.conversion`, Hipparchus) | | |
| Dormand-Prince 8(5,3), classical Runge-Kutta | `integrate`, for GLONASS `integrate_evenly` | unchanged, chosen by `Scheme` |
| Euler, midpoint, Gill, 3/8, Luther, Higham-Hall 5(4), Dormand-Prince 5(4), Gragg-Bulirsch-Stoer, Adams-Bashforth, Adams-Moulton | nothing | `src/propagation/ode/`, chosen by `Scheme` |
| `ToleranceProvider`, `CartesianToleranceProvider` | the usual one inside of `conversion.rs` | `Errors` |
| `ODEIntegratorBuilder` and its twelve versions with numbers | nothing | `IntegratorBuilder` |
| **3. Propagators from normalized numbers** (`propagation.conversion`, `propagation.analytical.gnss`, `propagation.numerical`) | | |
| `PropagatorBuilder`, `AbstractPropagatorBuilder`, `AbstractAnalyticalPropagatorBuilder`, `AbstractIntegratedPropagatorBuilder` | nothing public; fits have lists of unknowns of their own | `PropagatorBuilder` |
| Kepler, Brouwer-Lyddane, Eckstein-Hechler, TLE, ephemeris, numerical, DSST | the propagators | one function of `PropagatorBuilder` for each |
| `TleGenerationAlgorithm` with its drivers | the search for mean elements | `TleFactory` |
| `BatchLSEstimator`, `KalmanEstimator`, `UnscentedKalmanEstimator` with builders of propagators by formula | nothing | `estimation::fit_built` and `estimation::BuiltFilter`, which take a `PropagatorBuilder`; with a numerical one or one for mean elements `estimation::fit`, `Filter`, `fit_mean` and `MeanModel` do that |
| Impulses of `AbstractAnalyticalPropagatorBuilder` | detectors for each propagation | `Impelled`, whose impulses stay |
| `GNSSPropagatorBuilder` | `gnss::Factory`, the propagator | the same |
| `SBASPropagatorBuilder`, `GLONASSAnalyticalPropagatorBuilder`, `GLONASSNumericalPropagatorBuilder` | the propagators, made from plain data | `SbasBuilder`, `GlonassBuilder`, `IntegratedGlonassBuilder` with the usual settings |
| **4. Intervals between checks** (`propagation.events.intervals`) | | |
| `PeriodBasedAdaptableInterval`, `ApsideDetectionAdaptableIntervalFactory`, `AdaptableInterval.of`, `getDatesDetectionInterval`, `ElevationDetectionAdaptableIntervalFactory` | `events::Interval` | the same, but near apsides with the mean motion of the Keplerian elements; `Interval::at_state` gives it for a state |
| `getMinGap`, `getSingleDateDetectionAdaptableInterval`, `getDatesDetectionConstantInterval`, the usual limits of the elevation, times since the last apside | callers did it | `Interval::next_of`, `Interval::half_gap`, `Interval::near_horizon` and functions in `src/events/intervals.rs` |

The fits (`src/conversion`) and orbit determination (`src/estimation`) keep their own lists of unknowns: they work on arrays of a fixed size that never allocate and compute derivatives with the states, while a builder makes a whole
propagator with named parameters for each set of numbers. Use a builder where the numbers of any propagator are searched for, and the fits where they have what is needed.

Propagators from builders have the same matrices as others (`PropagatorBuilderParity` with MATRICES as its fourth argument). Impulses of a builder do not count in them, as in Orekit.

`PropagatorBuilderParity` cannot compare, and counts:

- states that are not numbers at the start, which the port refuses at once, while Orekit's handlers hear of the start and may fail later (such a propagator is compared up to there);
- GLONASS almanacs for which neither side ends (F460);
- a law of a constant rate 34 years after its reference, which Orekit refuses (F461) and only methods that run away from their end (F459) get to;
- a table or an integrated ephemeris that another propagator left behind, once its law has ended: Orekit's still asks the law from before;
- propagations that take too many steps, slopes or events, most of them F459: Orekit keeps the terms of all steps of mean elements until there is no memory left.

## Casters, messages with derivatives, and files made of data

- `gnss::ntrip` is `NtripClient`, with its own HTTP: only what Java's `HttpURLConnection` does for a caster, with or without a proxy (HTTP or SOCKS), bodies of a known length or in chunks. Each stream has a thread that reads
  until its attempts are used up; a message goes to the observers of its type and to those of all types, and the last message of each type also to one that comes later, but not if the type was not asked for before
  (finding F469). `NtripParity` starts its own casters on this machine and never leaves it. A body shorter than its announced length is not compared, because Java's client then depends on how the bytes arrive.
- `Navigator` is a `FieldLaw` and `FieldSteering` what it remembers of the turns. As in Orekit turns with derivatives are other ones than those without, so that a satellite asked both ways can have two of the same turn.
  Decisions are made by values. The Sun is asked for without derivatives where `ExtendedPositionProvider` is (`Whereabouts::plain_position_at`): the bits differ.
- `FieldMessage` has the numbers of a message that can have derivatives beside the plain `Broadcast` and `Details`, which hold all else. `with` is `toField` for an orbit and parameters, `plain` is `toNonField`. The health
  is one of these numbers in Orekit only for Galileo.
- `Eop::fitted` and `Eop::extended` are `EOPFitter` and `PredictedEOPHistory`. Orekit interpolates the corrections by tides that the fit takes away again; `EopPredictionParity` compares with a history that computes them.
- `EphemerisFile::add_segment` and `AttitudeFile` take states that are known. Segments in a frame that turns with the Earth can be interpolated, other than in Orekit (finding F474). SP3 files keep the
  accuracies that `Sp3::in_frame` turned apart from those of the file (`Satellite::turned`), since `write` finds the exponents of both.
- `Times::units` and `Times::filter` are the settings of `ParserBuilder` that change what is read. The filter is a function that gets a part of the message and passes on what is to be read; several are one that calls another.
  All other settings of the builders are arguments: `Times` has the leap seconds, the Earth and the date of the mission, `Defaults` attraction and mass, and `Names` the data and frames.
- `DateTime` has no zone. Functions whose result depends on it take the minutes ahead of UTC, as `DateTime::parse` gives them. Zones of a country, with their summer time, are left to the caller.
- `Observation::covariance` is for errors that go together. As in Orekit the filters divide it by the standard deviations and a fit ignores it; only the unscented filter over mean elements takes it as it is.
  `Filter::matrices` and `MeanFiltered::matrices` are what `KalmanEstimation` calls physical: there are none after an outlier, and an unscented filter has neither a transition nor derivatives of the measurement.
- `fit_built` and `BuiltFilter` follow signals for satellites with two-body motion in Cartesian or equinoctial elements and with Eckstein-Hechler, in GCRF. The orbits of Brouwer-Lyddane and of navigation satellites have Keplerian elements in Orekit, by which it also moves them while a signal travels,
  and two-line elements are in TEME: these take positions and velocities only.
- First orbits take directions and positions; `Tree::line_of_sight` makes a direction from the angles of a measurement, and `Tree::state` gives where a station is.
- `ShortSeries` gives velocities and accelerations with Orekit's bits only in frames that do not turn against EME2000, because Orekit differentiates the change of frame together with the series.
- Dates of Java are durations since 1970 (`Epoch::from_unix`, `unix_milliseconds`, `unix_nanoseconds`), refused where Orekit refuses them (finding F472), and with days before 1582-10-15 as Orekit counts them (finding F476).

## Where the port is known to differ from Orekit

This is the one list of them. What can be said is that the port has the bits of Orekit in everything that a comparison has run, but for what stands here. It cannot be said of inputs that no comparison has had: the
comparisons draw them at random, and the last section of this list shows how rare some differences were before they were found.

Errors of Orekit that the port copies are not here, as there is no difference; they are in `docs/UPSTREAM-FINDINGS.md`, which also has the details of each finding (F...). The commands are for `tools/java.sh`, and show what
Orekit does; those of the port are in the comparisons named in the README. What the port does not have at all is under [Code without results](#code-without-results).

### On purpose: another result

Orekit's result depends on chance, on what was asked for before, or on how many threads run, so that there is nothing to have the same bits as; or it belongs to another question than the one that was asked.

| Finding | Input | Orekit | The port | Command |
|---|---|---|---|---|
| F39 | PZ-90.11 asked for with other conventions after the first call | the frame of the first call | the frame asked for | `UpstreamFindings frames` |
| F47 | an ephemeris at the date of an impulse | the state before or after it, by the length of the ephemeris | the state after it | `UpstreamFindings maneuvers` |
| F19 | events of a propagator by formula that was used before | can depend on that use | always those of a new propagator | `UpstreamFindings events` |
| F66, F69 | antennas and SINEX entries at dates at which they were not in use | the one before or after, or only the last one | only those that are valid. What Orekit gives has a function of its own | `UpstreamFindings gnssFiles` |
| F68 | the ground after a second earthquake | without the deformation of the first one | with both | `UpstreamFindings gnssFiles` |
| F73 | an orbit with another attraction than the gravity field, with matrices | the gravity field takes the attraction of the orbit | each force keeps its own, with and without matrices | `UpstreamFindings partials` |
| F76 | what a handler of a `BooleanDetector` has counted, after a change of the state | starts over | is kept by the caller, who decides | `UpstreamFindings detectors` |
| F95 | biases and estimates after a fit whose last step was rejected | those of the rejected step | those of the result; the covariance as in Orekit | `UpstreamFindings rejectedStep` |
| F121, F93 | solar indices and DSST used by several threads | wrong, or an exception, by chance | each thread the same | `UpstreamFindings sharedSolarIndices`, `UpstreamFindings jacobi` |
| F152 | the mean solar flux at the last midnight that has one | there or not, by what was asked for before | never there | `UpstreamFindings earthModels` |
| F153 | the orbit of a chaser from `CWNaturalCircumnavigation` | with an acceleration that takes it away from the target when shifted | position and velocity only | `UpstreamFindings relativeMotion` |
| F155 | the Hamiltonian of optimal control without derivatives | computed with the adjoint variables in the place of the state | computed with the state; `provider_hamiltonian` gives that of Orekit | `UpstreamFindings optimalControl` |
| F176 | tiles of a zone whose parts are close to each other | one of several results, by chance | always the same one of them | `UpstreamFindings tiles` |
| F195 | the clock of a satellite looked for with its positions | an exception | the derivatives by the clock are zero | `UpstreamFindings clocks` |
| F211 | measurements set off by events of another satellite | depend on how far that one has come | count all its events | `UpstreamFindings generation` |
| F225 | derivatives for the date of the start from given first values | put in wrong places | always start from 0 | `UpstreamFindings adjustableIntervals` |
| F235 | multiple shooting with a parameter | wrong derivatives by the epoch | has no parameters there | `UpstreamFindings freeMotion` |
| F257 | matrices of orbit models from a matrix of one's own | ignore it | always start from the identity, and no other one can be given | `UpstreamFindings modelMatrices` |
| F270, F271 | effects behind a change of the state; the state after one that was refused | added again at every event; the refused one | as Orekit for the effects; a refused state is an error and changes nothing | `UpstreamFindings effectsAndParts`, `UpstreamFindings matricesOfChangedStates` |
| F280, F282 | the estimated frame of the Earth; two stations with other values of one parameter | a translation in m from drifts in rad/s; both get the last value | no translation; each station keeps its own | `UpstreamFindings sharedEarth` |
| F298 | the day of the year in the infinite past | an exception | minus infinity | `UpstreamFindings fieldDates` |
| F312 | the unscented filter, satellites of a measurement in another order | exchanged, or an exception | exchanged as in Orekit, and right where Orekit has the exception | `UpstreamFindings severalSatellites` |
| F319 | derivatives of a `MultiplexedMeasurement` with a parameter of two stations | one of the two, by chance | that of the last station | `UpstreamFindings sharedEarth` |
| F324, F325 | the last span and the number of spans of a `FieldTimeSpanMap` after `addValidBetween` | can be those of before | the real ones | `UpstreamFindings fieldOrbits` |
| F329 | a frame around another center, asked for twice | two frames | one frame, and two where Orekit goes through two, for the same bits | `UpstreamFindings framesOfMessages` |
| F334 | the angle of no rotation about one axis | +90° or -90°, by whether Java has compiled the method | +90° | `UpstreamFindings signOfNoAngle` |
| F341 | derivatives of osculating elements of DSST | leave out a product | as in Orekit, and by another function with it | `UpstreamFindings osculatingDerivatives` |
| F344 | derivatives by the dates of burns from an ephemeris | wrong after the burn | as a propagation to each date has them | `UpstreamFindings burnDates` |
| F348, F395, F416 | later propagations after one with matrices by dates of burns; handlers after a failure; copies of date detectors | an exception; started at once; another direction | nothing is kept from one to the next, and there are no copies | `UpstreamFindings burnDates`, `UpstreamFindings propagators`, `UpstreamFindings fieldSpacecraftStates` |
| F355, F356 | DSST and matrices over no time | elements are not converted; a matrix for two kinds of elements | `dsst::propagate` converts them, `src/propagator` does not; the identity | `UpstreamFindings meanElementsOverNoTime`, `UpstreamFindings matricesOverNoTime` |
| F358, F405 | short-period terms of an ephemeris of DSST | can be wrong in the last step, or change with a later propagation | right ones from the functions of DSST; the ephemeris of `src/propagator` copies F358 | `UpstreamFindings stepsBack`, `UpstreamFindings propagators` |
| F430 | averaged forces used again for another orbit | remember the first orbit | start afresh with each propagator | `UpstreamFindings pointsOfFirstOrbit` |
| F437 | bytes of a source made of text | negative above 127 | as they are | `UpstreamFindings dataSets` |
| F441 | a planet at exactly the date at which a record of an ephemeris begins | from the record before or after, by the dates asked for before (last digit) | as when it is the first date asked for | `UpstreamFindings ephemerisFiles` |
| F461 | an attitude with a constant rate more than 34 years after its date | an exception at some dates | an attitude at each | `UpstreamFindings constantRateForLong` |
| F421 | `setIgnoreCentralAttraction(true)` after the attraction was added | it goes on to act | it does not act | `UpstreamFindings fieldNumericalPropagation` |
| F485, F483 | several satellites propagated together | states by how fast threads run; an exception by chance | the states that belong to the step | `UpstreamFindings propagatorsTogether` |
| F492 | derivatives of a state by fewer than six numbers | only some coordinates have them | the caller says which | `UpstreamFindings narrowTransition` |

### On purpose: a result or an error where Orekit has none

Orekit ends in an exception that it does not mean (`NullPointerException`, an index that is out of bounds), does not end at all, or refuses what it could do.

| Finding | Input | Orekit | The port | Command |
|---|---|---|---|---|
| F75 | an attitude towards the ground from very far away | an exception at some places | an attitude | `UpstreamFindings detectors` |
| F104 | integers for ambiguities whose covariance is not a number or not positive definite | never ends | an error | `UpstreamFindings ambiguities` |
| F105 | a covariance with other parameters than ambiguities | an exception | integers for the whole matrix that is given | `UpstreamFindings ambiguities` |
| F113, F304 | a message with a field without data; a frame of length zero in a stream | the message or the rest of the stream is lost | the field is not a number, the stream goes on | `UpstreamFindings messages`, `UpstreamFindings streams` |
| F129 | a CDM within an NDM, written | an exception | written | `UpstreamFindings attitudeHistories` |
| F136 | an IIRV with a coordinate of 0, written | an exception | written | `UpstreamFindings writtenFiles` |
| F178 | tiles of zones close to a pole | may never end | an error after 4 million nodes | `UpstreamFindings tiles` |
| F183 | an ephemeris asked for after its end, where an impulse was | never ends | the state at the end, or an error by `src/propagator` | `UpstreamFindings storedOrbits` |
| F221 | only XML files with rapid data, by their usual names | no days and no error | says that there are none | `UpstreamFindings filesTogether` |
| F239, F256 | the cap around some regions and fields of view of 90° | `NullPointerException` | the cap, and the field of view | `UpstreamFindings geometry`, `UpstreamFindings polygonalFootprints` |
| F243 | a clock polynomial without terms | an exception for its validity and with derivatives | zero at any date | `UpstreamFindings clockWithoutTerms` |
| F252, F253 | angular velocities, and a `TRAJ_ID` without a number, written while orbits are computed | an exception | written; a number beyond 32 bits is an error | `UpstreamFindings messageStreams` |
| F278, F314, F315, F318 | parameters that two stations, satellites or measurements share | an exception in most measurements and filters | derivatives for both | `UpstreamFindings sharedEarth`, `UpstreamFindings severalSatellites` |
| F292 | a fixed frame, interpolated | an exception | interpolated | `UpstreamFindings treeOfFrames` |
| F296 | an offset added to a date one attosecond before midnight | an exception | no date (`None`) | `UpstreamFindings fieldDates` |
| F299 | a navigation message made again, with derivatives | `NullPointerException` | has derivatives | `UpstreamFindings navigationFactories` |
| F311 | a filter without any parameter of measurements for some satellites | an exception | goes on | `UpstreamFindings severalSatellites` |
| F332 | geodetic trajectories of an OCM before one of another kind | `NullPointerException` | converted | `UpstreamFindings geodeticTrajectories` |
| F268 | matrices for parameters of a navigation satellite that gets another state | `ArrayIndexOutOfBoundsException` | the matrices | `UpstreamFindings matricesOfChangedStates` |
| F398 | an `Ephemeris` with its own attitudes and detectors | an exception | watched like others | `UpstreamFindings propagators` |
| F432 | a filter that fits its own result | never ends | each filter is used once | `UpstreamFindings dataSets` |
| F474 | states of an `OrekitEphemerisFile` in a frame that turns | no propagator | interpolated | `UpstreamFindings calendars` |
| F475 | sets of observations of a file without `INTERVAL` | never end | sets with the same date belong together | `UpstreamFindings calendars` |
| F491 | an engine started by filtered detectors, with derivatives | `NullPointerException` if it is new | always works | `UpstreamFindings filteredTriggers` |
| F494 | `RESET_EVENTS` for motions by formula | never ends | the same events, and an error after 100,000 answers | `UpstreamFindings lookAgain` |
| - | an OEM whose center is not a body with a known gravitational parameter, if none is given | an exception | read, as the positions and velocities need none | `MessageSettingsParity`, which gives one for OEM |
| F28 | a CPF file with an empty comment, a line with `00` alone | `ArrayIndexOutOfBoundsException` | read | `EphemerisFileParity`, which counts them as "only Orekit refuses it: empty comment" |
| - | SP3 files without any comment, with more or longer comments or more satellites than their version allows, with unknown data used, wrong bases of the accuracies, or dates that do not follow in the interval of the header | an exception | read: the port checks neither the order of the lines of the header nor these values | `Sp3Parity`, whose notes name such files |
| F50, F274 | GPT2, GPT2w and GPT3 south of the grid and next to its first meridian | an exception | not a number | `UpstreamFindings environment` |
| F275, F307 | NeQuick for rays above a pole, or whose lowest point is the satellite | an exception | not a number | `UpstreamFindings environment` |
| F125, F455 | some bodies that turn freely about one axis; the rotation of the Earth at a date that is not a number | an exception; never ends | not a number | `UpstreamFindings torqueFree`, `UpstreamFindings earthAtNoDate` |
| F354 | sunlight on a satellite whose state is not a number | `NullPointerException` | not a number | `UpstreamFindings sunlightNowhere` |
| F357, F460 | GLONASS almanacs with an eccentricity close to 1, or a perigee that is not a number | never end | not a number from the model; the propagator may not end either | `UpstreamFindings longGlonassOrbits`, `UpstreamFindings neverEndingAlmanacs` |
| F77, F272, F335 | detectors that are not a number, or zero all the time, at the start | never end | an error after steps without progress | `UpstreamFindings detectors`, `UpstreamFindings freeMotionWithDetectorsAndForces`, `UpstreamFindings zeroApsideInterval` |
| F92, F343 | DSST whose resonances change on the way | `NullPointerException` | an error | `UpstreamFindings resonance`, `UpstreamFindings resonanceAfterEvent` |
| F353, F179, F352 | an ephemeris over no time; a covariance of elements at a Cartesian orbit; a track of an eccentric orbit | `NullPointerException`, or an exception | `None` or an error | `UpstreamFindings ephemerisWithoutLength`, `UpstreamFindings covariancesBetweenDates`, `UpstreamFindings trackOfEccentricOrbit` |
| F415, F418, F423 | propagation with derivatives: a target with other derivatives, a provider of several numbers, an equation added late | never ends; an exception; `null` in the states | an error | `UpstreamFindings fieldSpacecraftStates`, `UpstreamFindings fieldNumericalPropagation` |
| F446, F447 | a fit to states before the start, or with 0 points | an orbit that was compared with zeros; never ends | an error | `UpstreamFindings fitsToStates` |
| F455, F487, F488 | a propagation with an attitude at no date, of several satellites over no time, or with a body that turns about one axis and derivatives | never ends | an error | `UpstreamFindings earthAtNoDate`, `UpstreamFindings propagatorsTogether`, `UpstreamFindings attitudesWithDerivatives` |

### On purpose: refused

Orekit gives something, but it is made up, incomplete or wrong, or it ends in an exception and the port in an error.

| Finding | Input | Orekit | The port | Command |
|---|---|---|---|---|
| F57, F59 to F65, F24, F25, F81 to F83, F127, F128, F137 to F139, F141, F196, F201, F202, F206, F222, F246, F331, F333, F337, F339, F359, F379 to F389 | damaged or unfinished files | reads them, and loses or makes up data | refuses them if read strictly, which is the usual way, and gives the data of Orekit with `Reading::like_orekit()`. Every problem is in the table of [Damaged and unfinished files](#damaged-and-unfinished-files); those marked "both ways" are refused in any case | `UpstreamFindings damagedFiles`, `DamagedFilesParity` |
| F131, F146, F148 | texts with `&` or `<` in XML, and some numbers and headers in RINEX | writes what cannot be read, or an exception | an error | `UpstreamFindings writtenMessages`, `UpstreamFindings writers` |
| F38 | a line in the header of a RINEX file that is shorter than 60 characters | `StringIndexOutOfBoundsException` | an error | `UpstreamFindings gnss` |
| F199, F200 | time codes with more than 7 bytes for the fraction, files of `compress -C` | an exception | an error | `UpstreamFindings timeFiles` |
| F151 | a table of tropospheric delays with a missing value | accepts it and fails later | an error | `UpstreamFindings earthModels` |
| F208, F210 | measurements of several satellites that it confuses, bursts by a time scale backwards in time | an exception, or never ends | an error; the values that Orekit does give are copied | `UpstreamFindings generation` |
| F229 | an interpolated frame whose points may span too short a time | never ends | an error | `UpstreamFindings movingFrames` |
| F234, F273 | motion without a central body with parameters of forces or of empirical accelerations | an exception | an error | `UpstreamFindings freeMotion`, `UpstreamFindings freeMotionWithDetectorsAndForces` |
| F263 | collisions of orbits in different inertial frames | a probability that depends on the frame | an error | `UpstreamFindings encounterFrames` |
| F266 | a satellite of a message whose elements do not converge after a change of its state | a state that is not a number, or never ends | an error | `UpstreamFindings changedStates` |
| F301, F302, F481 | navigation satellites and models by formula with parameters or impulses in estimators | an exception, or ignores them | an error; the wrong derivatives of Orekit are copied | `UpstreamFindings navigationFactories`, `UpstreamFindings builtElements` |
| F216, F284 | parameters in the unscented filter over mean elements | an exception at the first measurement | an error at the same place | `UpstreamFindings meanFilters`, `UpstreamFindings meanParameters` |
| F369 | Simpson's rule with a minimum of one iteration | a wrong integral | an error | `UpstreamFindings fieldCollisionMethods` |
| F399 | detectors along a circular GLONASS almanac | go on with a velocity that is not a number | an error | `UpstreamFindings propagators` |
| F410 | impulses for a mean semi-major axis with the least-squares converter | an exception | is not there | `UpstreamFindings impulsePlanning` |
| F450 | matrices where a detector without derivatives starts or stops an engine | matrices that are not numbers | an error | `UpstreamFindings matricesWithDetectors` |
| F464, F467 | matrices that are cleared; matrices of mean elements after some events | wrong columns; an exception | cannot be cleared; an error | `UpstreamFindings clearedMatrices`, `UpstreamFindings derivativesAfterEvent` |

### Not on purpose, or at too high a price

Each of these was found by a comparison. Their causes are known, except where it says otherwise.

| Input | Orekit | The port | Why it stays | Command |
|---|---|---|---|---|
| partial derivatives of a single force by something on which it does not depend (C5 in `docs/ADVERSARIAL-CHECK.md`) | 0 with the sign that its products give | 0 with the other sign, in some of them. In sums with other forces this is not seen | the port leaves out products with derivatives that are always zero. To have all signs, each force would have to do every one of these products at each step | `ForcePartialsParity 300`, which counts them, as do `ForceParametersParity` and `AllParametersParity` |
| a step of Dormand-Prince 8(5,3) that is taken, in which one of the three slopes for the interpolation alone is not finite, and nobody asks for a state within it (rest of F290) | ends the integration | goes on | the three slopes would have to be computed in each step, 15 instead of 12. No input is known for which the other ten slopes of the same step are finite, and the unit test of `src/propagation/ode.rs` shows all other cases | `UpstreamFindings infiniteStages` shows what Orekit does |
| forces that throw a satellite 1e43 m or more away within a nanosecond (two of 3,000 satellites that began low in the atmosphere) | still has a state | an error | such a state is of no use, and its square is beyond the largest number | - |
| a stored way asked for up to a second after its end, where an impulse was (F183), with a handler of steps that fails | takes steps without length for ever, and ends only because the handler fails: it has seen the way up to the end before | an error before the handler sees a step | without that handler Orekit never ends. To copy it, all handlers would be called until some limit before the same error | `PropagatorDataParity 3000 13 STORED`, case 1598: one of 2,943 |
| stored states that are asked for a position only, where they have no attitude (two of 3,000 random tables) | an exception about the attitude | the position | nobody asked for the attitude | - |
| the state at a date where two steps of an ephemeris meet, if it was asked before | can be that of either step | that of a new ephemeris | depends on earlier questions | `StoredParity` |
| infinite times against the first and last second that can be counted (F498) | `compareTo` says that they are equal, or not, by which side asks | `TimeOffset::compare_to` has the same answers; `<`, `>` and sorting have one order | an order that contradicts itself cannot be used to sort | `UpstreamFindings infiniteOrder` |
| numbers that are infinite, not a number, or beyond about 1e150 | see "Known differences with strange numbers" in `docs/ADVERSARIAL-CHECK.md` | neither side has a result that can be used, but not the same one | derivatives that are always zero are not multiplied, and overflows come at other places | `-Dorekit.odd=true` with the comparisons that are named there |
| numbers in files with digits of other scripts, or hexadecimal ones | reads them | an error | no file has them | - |

### Limits that Orekit does not have

The port gives an error, or cannot be asked, but never another number.

| Limit | Where |
|---|---|
| Frames with derivatives: chains of at most 50 frames that ask each other for their change. `FieldTree::allow_chains` allows longer ones, for which the thread needs about 50 kB of stack each. Without derivatives there is no limit, as longer chains get a thread of their own | `FrameError::LongChain` in `src/frames` |
| A measurement has at most 28 parameters that matter for the time its signals travel, one between satellites 27 | `src/measurements` |
| Matrices: 16 columns for parameters in the one interface and for mean elements, 64 otherwise; 240 numbers beside a motion, 8 beside mean elements | `src/propagator.rs`, `src/dsst` |
| Integrators with steps of one length: at most 100 million steps; those of Adams remember 2 to 30 steps | `src/propagation/ode.rs` |
| Tiles: 4 million nodes of a mesh (F178). Answers that look again: 100,000 (F494) | `src/tessellation.rs`, `src/propagation/events.rs` |
| Names of observation types, satellite systems and time scales of a program: three characters | `src/gnss/custom.rs` |
| Functions that say in their documentation when they panic, such as those for tables without points (G13 in `docs/ADVERSARIAL-CHECK-2.md`) | `src/ephemeris/made.rs`, `src/math/hermite.rs` |

The README names what other parts of the port cannot do, each with the part that it belongs to.

### How they were found

These were differences too until they were repaired. They show how rare an input can be that tells the port from Orekit, and thus what may still be there.

| Input | How it was found | Cause |
|---|---|---|
| NRLMSISE-00 with variations that are off, and an activity near the largest number | 6 of 1,200 values of one of 60 settings (`MsisSettingsParity 60`), once the comparison had made-up activity | zero times infinity, which Orekit does not compute for a variation that is off |
| zeros of a measurement for a date whose derivatives are all zero (C6) | 4 of 12,600 values, all from one orbit in the plane of the equator | a change to the same frame, which Orekit computes in full |
| slopes that are not finite in steps that are much too long (F290) | by reading Hipparchus; comparisons then had single cases among thousands | the port left out slopes that count for nothing |
| averaged drag and sunlight (DSST) after the first turn, with a point of the quadrature within about a second of the satellite | 743 of 57,956 values of one set of filters, all from one filter, with one of four series of random numbers (`MeanEstimationParity 20 extended: all 6x6 with parameters`, `-Dorekit.seed=4 -Dcase=1`): the last digit of one force, at one of 48 points, in one of 92 evaluations | Orekit's `shiftedBy(double)` rounds a time to whole attoseconds, which the port did for orbits but not here, and not for some other callers with a time that is no difference of dates. `MeanElementsParity` now looks for satellites at such places: 60 of them showed 141 wrong values |
| derivatives of rates and frequencies by parameters that do not matter, from a station on an Earth that is turned besides its known orientation | 9 zeros with the wrong sign in one of three series of random numbers (`MeasurementParity`, `seed=5`), in 3 of 42,000 measurements | Orekit turns the velocity of the station on the Earth, which is zero, into the other frame; zero times negative numbers is -0. The port left it out |
| measurements of a satellite without a central body | `AbstractParticipant` has lines that no comparison reached | the port moved satellites on orbits only. With an attraction of zero they now keep their acceleration, as in `AbsolutePVCoordinates` |
| the derivatives of corrections of range rates for such a satellite, if a number of the delay is looked for | 387 of 52,500 values of `CorrectionParity`, once it had satellites without a central body | Orekit forgets all forces but the central attraction there (F264), but only for orbits. The port dropped the acceleration here too |
| filters with a covariance or noise that has not a row and a column for each unknown | by asking why no comparison reaches `KalmanEstimatorUtil.checkDimension`: all comparisons gave matrices of the right size | the port used the part that fits, where Orekit refuses the matrix |
| a CDM in XML whose `relativeMetadataData` holds nothing but blanks | one damaged message of `CcsdsParity`, which had passed with other random numbers | such an element is read like a value, and the port had no rule for it at this place |
| an OEM in XML with a `covarianceMatrix` that holds nothing but blanks (F501) | by giving each message a blank element at each place, 6,805 in all, to catch a deliberate error | Orekit has `null` in its list of covariances. The port refused the message, also when it was to read like Orekit |
| the azimuth from a station on a turned Earth, by a parameter that does not matter | one zero with the wrong sign in 112,000 measurements, after the zeros in the rows above were right | a frame has no derivatives in Orekit at a date that has none, while the port gave it zeros |
| infinite times, products of times, and the first day that can be counted (H6 to H8) | by reading both sources; 40,497 questions of `CalendarParity` had not shown them | other checks than in Orekit |
| chains of more than some 250 frames that ask each other | by thinking of it; no comparison has such chains by itself | the stack was full, and the process ended |
| turn-around ranges between stations that move, on an Earth that is not turned | 6 zeros with the wrong sign in one of 3,000 measurements, with one of six series of random numbers (`MeasurementParity 1200`, `-Dorekit.seed=9`, case 1112) | for such stations (`EarthBasedStation`) Orekit applies the turn of the Earth also if it is zero. The port left it out unless it was looked for |

### Reported differences that the port does not have

These had been noted as differences. Each was run again.

| Noted | Result |
|---|---|
| `FreeEventParity 1600 seed=11`, case 242 | a fault of the comparison, which gave Orekit two objects for one frame: the way from one to the other, over the frame above both, costs the last digits. With one object the whole run is identical |
| `NamedEstimationParity 200` with seeds 4 and 6 (with 6 it is the fit of case 171) | a fault of the comparison, which read the estimates of the last evaluation in Orekit also where the fit had rejected it, and compared them with those of the accepted one (see also F317). It now takes the accepted one. With seeds 5 and 6 the run still ends with `FAIL kinds of cases`, since none of their 200 cases has a clock with a constant offset; no value differs |
| `NamedEstimationParity 200` with seed 4, case 53 (25,635 values, NaN in the port) | a fault of the comparison. Made-up terms of a clock put a reception 590 days earlier, and the comparison had given the port the Sun and the Moon, which the tides of a station need, for 40 days only. It now gives them for 90 years, as `NamedMeasurementParity` does |
| `SeveralEstimationParity`, case 27 | not seen again with the usual random numbers and ten other series. That comparison had the same fault, which is repaired there too, but whether it was the cause is not known |
| `PropagatorParity 3000 31 NUMERICAL`, case 2443; `BROUWER_LYDDANE`, case 5149; `STORED`, cases 5017 and 4380 | not seen again. The first is identical with the command as it was noted. For the others no series of random numbers was noted; they are identical in every series from 0 to 7500. Their cause is not known, so that they cannot be called repaired |
| the propagators with derivatives, seed 10, case 14 (six parameters, second derivatives, two sets of zonal terms and the Moon) | not seen again: `FieldPropagatorParity 15`, `FieldNumericalPropagatorParity 15` and `FieldDsstPropagatorParity 15` are identical with `seed=10`. Its cause is not known either |

## Code without results

This is the counterpart of what is ported in the packages `files`, `gnss`, `propagation.analytical.gnss`, `estimation`, `time`, `frames`, `bodies`, `data`, `errors`, `models`, `ssa`, `control`, `geometry`, `compiler` and `annotation`.
It has every line of Orekit there that no comparison runs, as JaCoCo counts them, and some classes that run but say nothing about results (messages of exceptions, factories that take the default data, files on disk). Everything else there is ported and
compared with Java. `tools/coverage.py` reads this section, so its counts are those given here. The numbers are lines without comments and imports; a class can have several reasons:

- failure: exceptions, their messages and translations, and the checks that lead to them. The port returns `None` or an error of its own, and the comparisons check that it does so where Orekit throws; which text Orekit has does not count.
- access: methods that give or set a field, a name or an item of a list. In Rust these are fields, slices and maps.
- hands on: constructors and methods with other arguments or usual ones, which call one that is compared.
- usual data: what goes through the default `DataContext`, and its factories. The port has no global data.
- loading: finding and opening files, streams and archives, filters on the way, and what is kept so that it is loaded only once.
- declaration: interfaces, annotations and constants without code that runs.
- text and equality: `toString`, `equals`, `hashCode` and serialization, where no file or name depends on them.
- state of a parser: which part of a file comes next, where the port has another structure that reads the same files.
- never used by Orekit: code that nothing in Orekit calls, not even with other settings.
- cannot be reached: lines within a method that is compared, which no input of Orekit's own functions gets to. The table below says why for each class. Lines for rare cases that are not in this list have inputs in the comparisons.
- rare case: the same, but without a proof: no input was found that gets there.
- kept for speed: the corrections by tides that `EOPHistory` interpolates between kept ones, at dates with derivatives. The port computes them at each date.
- compiler plugin: what warns at compile time where the default data context is used.

What keeps the lines that "cannot be reached", and those of a "rare case", from running:

| Class | What does not run | Why |
| --- | --- | --- |
| `NRLMSISE00` | four branches for heights below 72.5 km | the methods around them return before that, or are called above it only |
| `KalmanEstimatorUtil` | `checkDimension` for the matrices that the filter makes, and its message | the matrix is made with the number that is checked. They differ only if a program selects a parameter after the filter was made, which the port does not allow: it takes what is looked for once. Covariances and noise of a wrong size are compared (`MeanEstimationParity`) or refused |
| `OcmParser`, `OmmParser`, `OpmParser`, `CdmParser`, `AcmWriter`, `CdmWriter`, `OcmWriter`, `OemWriter`, `OmmWriter`, `OpmWriter`, `TdmWriter` | functions that give 0, 1, `STRICT_COMPLIANCE` or the conventions to a context; blocks that are made if there are none; `inData` of messages with one segment | nobody asks the context for these in such a message, the blocks were always made before, and nothing calls `inData` there |
| `EphemerisOcmWriter`, `EphemerisOemWriter`, `AttitudeWriter`, `CPFWriter`, `IIRVFileWriter` | the end of writing where there is no ephemeris | a file without any is an exception before, or nothing in Orekit hands on `null`; in the port a file is a value and never missing |
| `AbstractMessageWriter`, `CdmMessageWriter` | the present time as date of creation | such a text cannot be compared. The port has no clock and refuses a message without this date |
| `AbstractGenerator` | units with negative powers only, and a method that nothing calls | no message has such a unit |
| `Oem`, `OemWriter` | metadata without name and number, states without velocity | the parser refuses the first, and what it reads always has velocities |
| `PrecessionFinder` | a spin of zero | it gets a turned unit vector, which is never zero |
| `AttitudeEndpoints` | the frame of the satellite | nothing calls it |
| `CPFParser`, `CRDParser` | a flag that is always false; an empty eighth field; what comes after `H9` | fields of a line that is split at blanks are not empty, and reading ends at `H9` |
| `CRD` | a constructor with usual values, the name of a range of another kind | nothing calls them |
| `HatanakaCompressFilter` | blanks after the epoch | this part always has its full width |
| `AbstractNavigationMessageWriter` | a date of a GLONASS message | these have a writer of their own |
| `BaseRinexWriter` | closing the output, and its exceptions | only writing to files and streams has that; the port gives the text |
| `DAFWriter` | filling up a constant of 28 characters, an empty text, a record before the last one that is not full | they are always full |
| `IIRVTermUtils`, `DoubleValuedIIRVTerm`, `IIRVVector` | filling up on the right, numbers without decimals, lines of the wrong kind | all terms are filled up on the left and have decimals, and the parser checks the lines first |
| `LambdaMethod`, `IntegerLeastSquareComparator`, `AmbiguitySolver` | "never reached", as Orekit says itself; comparisons with `null`; fixing parameters that are no ambiguities | the loop before it ends with an exception (F105) |
| `IgsSsrMessageType` | a message whose number is beyond all systems | no message of the list has one |
| `NtripClient`, `StreamMonitor`, `PeerCache` | interrupted threads, a cache that another thread changes meanwhile | needs two threads at the same moment; the port takes `&mut` for what changes, so it cannot happen |
| `FieldRay` | the angle seen from above a pole | the method is called only if the point is not there |
| `ModipGrid` | latitudes below -90 degrees | points are brought to -90 to 90 degrees when they are made |
| `CR3BPSystem` | a point that is none of the five | there are five |
| `IodLambert`, `LambertSolver` | a solution without velocities | the solver ends with an exception instead. The port returns `None`, which has no matrix |
| `Frames` | frames made from bodies instead of from a function | only hands on |
| `EstimatedMeasurement`, `EstimatedMeasurementBase` | derivatives by a parameter that the measurement does not have; names of parameters | an exception, and lists that are fields in the port |
| `Mesh`, `EllipsoidTessellator` | a mesh of one node, spikes of its boundary, an arc without length | the first node is always taken for one inside, so it gets neighbours, and nodes are added in blocks, which have no spikes. None of 36,000 random zones had any, which is no proof |
| `ClockOffset` | made from fewer or more than three terms | its only caller, `PolynomialClockModel`, always gives three |
| `EarthBasedStationTransformProvider` | a station as seen from the frame that its axes belong to | measurements ask for stations in the inertial frame of the satellite. In the tree of frames of the port that is the frame of the station itself |
| `NonKeplerianDriversFactory` | a parameter that is wanted, in a propagator with derivatives that gets another state | ends in an `ArrayIndexOutOfBoundsException` (F268), as the message then has no room for it |
| `RinexObservationWriter` | a scale factor for more than twelve of the types of a system | what was read never has one, as Orekit loses such factors (F61). Only a header made by a program can. The port has the same lines, unchecked |
| `Acm` | the name of a satellite with a designator and no `OBJECT_NAME` | `OBJECT_NAME` is mandatory in an ACM, and a file without it is refused before |
| `JPLEphemeridesLoader` | whether the Earth still takes data | nobody asks, as the Earth is not read from a file |
| `SemiAnalyticalUnscentedKalmanModel` | changing parameters | this filter ends with an exception if there are any (F284) |
| `MarshallSolarActivityFutureEstimation` | adding means of the flux before those that are kept | any earlier date begins a new list |
| `TimeOffset` | rounding an infinite time | only times of a day are rounded, which are finite |
| `PolynomialClockModel` | a clock without terms, with derivatives | ends with an exception before (F243) |

What "never used by Orekit" would give to somebody who calls it from a program of their own:

| Class | What it gives | The port |
| --- | --- | --- |
| `AbstractCartesianAdjointEquationTerm` | terms of the adjoint equations from any acceleration of one's own, by its derivatives | has it: `control::own::Acceleration`, compared by `FieldControlParity` |
| `GeneralTerm`, `LuniSolarTerm`, `NoFarPlanetsTerm`, `PlanetaryTerm` | values and rates of series of periodic terms at dates with derivatives. What runs in Orekit are the series that were compiled from them | has it: `iers::PoissonSeries` with `NutationArguments::at_date`, compared by `IersTablesParity` |
| `RMSConvergenceChecker` | the end of a fit by its root mean square | has it: the same rule is a setting of `src/estimation/batch.rs`, compared by `EstimationParity` |
| `GLONASSEphemeris` | nothing that is computed: it keeps the numbers of a broadcast message and gives them back, and the date, which is a `GLONASSDate` | `gnss::StateMessage` has these numbers, and the date of such a message is compared by `GnssParity` |
| `DataType` | whole numbers of 1 to 64 bits from a message, also with a sign. The fields of messages have their own copies of the kinds that they need | the reader of `src/gnss/rtcm.rs` takes any number of bits with and without sign, with the same mark for no data; its functions are internal, as single bits of a message are of no use without its fields |
| `Mesh` | the nodes of a mesh of tiles at work | the class cannot be seen from outside of its package, and the part that is not used is a remainder in Orekit |
| `TEMEProvider` | the frame TEME at dates with derivatives, and without the corrections by tides | the class cannot be seen from outside of its package. Orekit interpolates the frame from samples without derivatives, also at dates that have them, and that is in the port and compared by `FieldFrameParity` |
| `TruncatedCcsdsFormatter` (`utils`) | numbers in messages with at most 16 digits, which another program reads as slightly other numbers | not there. Its text is made by `java.text.DecimalFormat`, whose digits are not those of Java's usual text of a number (in Java 25, 2e23 becomes `1.9999999999999998E23`, and 4 % of all numbers get another 16th digit), so that the same bits would mean a port of the inner parts of a Java version |

| Package | Reason | Classes with their lines |
| --- | --- | --- |
| annotation | declaration | DefaultDataContext 6, Nullable 5 |
| bodies | access | Ellipse 1, FieldEllipse 1, FieldGeodeticPoint 11, FieldTimeStampedGeodeticPoint 33, JPLEphemeridesLoader 1, OneAxisEllipsoid 1, PredefinedIAUPoles 2, SexagesimalAngle 11, TimeStampedGeodeticPoint 40 |
| bodies | declaration | CelestialBodies 16, CelestialBody 7, CelestialBodyLoader 3 |
| bodies | failure | JPLEphemeridesLoader 5 |
| bodies | hands on | BodyShape 21, FieldGeodeticPoint 2, JPLLibration 8, Loxodrome 4, PredefinedIAUPoles 4 |
| bodies | loading | LazyLoadedCelestialBodies 40 |
| bodies | cannot be reached | CR3BPSystem 1, JPLEphemeridesLoader 2 |
| bodies | text and equality | FieldGeodeticPoint 27, GeodeticPoint 2 |
| bodies | usual data | CelestialBodyFactory 107, PredefinedIAUPoles 31 |
| compiler/plugin | access | DefaultDataContextPlugin 31 |
| compiler/plugin | compiler plugin | DefaultDataContextPlugin 59 |
| control/heuristics | access | FieldAbstractInPlaneImpulseProvider 2 |
| control/heuristics | failure | MeanSmaChangeImpulseProvider 2 |
| control/heuristics | hands on | CircularizingImpulseProvider 3, MeanSmaChangeImpulseProvider 3, OsculatingSmaChangeImpulseProvider 3 |
| control/heuristics/lambert | access | LambertDifferentialCorrector 6, LambertSolution 22 |
| control/heuristics/lambert | failure | LambertSolver 4 |
| control/heuristics/lambert | hands on | FieldLambertBoundaryVelocities 3 |
| control/heuristics/lambert | cannot be reached | LambertSolver 7 |
| control/heuristics/lambert | text and equality | FieldLambertBoundaryVelocities 3, LambertBoundaryConditions 8, LambertBoundaryVelocities 3, LambertSolution 2 |
| control/indirect/adjoint | access | CartesianAdjointJ2Term 1 |
| control/indirect/adjoint | failure | CartesianAdjointDerivativesProvider 2 |
| control/indirect/adjoint | hands on | FieldCartesianAdjointDerivativesProvider 6 |
| control/indirect/adjoint/cost | access | BoundedCartesianEnergy 2, CartesianCost 4, CartesianFlightDurationCost 3, CartesianFuelCost 4, FieldAbstractCartesianCost 3, FieldBoundedCartesianEnergy 2, FieldCartesianCost 10, FieldCartesianFlightDurationCost 2, FieldCartesianFuelCost 2 |
| control/indirect/adjoint/cost | failure | FieldPenalizedCartesianFuelCost 2, PenalizedCartesianFuelCost 2 |
| control/indirect/adjoint/cost | hands on | BoundedCartesianEnergy 5, CartesianCost 25, CartesianFuelCost 5, FieldBoundedCartesianEnergy 4, FieldCartesianFlightDurationCost 5, FieldCartesianFuelCost 4, FieldLogarithmicBarrierCartesianFuel 4, FieldQuadraticPenaltyCartesianFuel 6, FieldUnboundedCartesianEnergy 4, FieldUnboundedCartesianEnergyNeglectingMass 3, QuadraticPenaltyCartesianFuel 6, UnboundedCartesianEnergy 4 |
| control/indirect/shooting | access | NewtonFixedBoundaryCartesianSingleShooting 1, ShootingBoundaryOutput 3 |
| control/indirect/shooting/propagation | usual data | ShootingPropagationSettings 8 |
| control/relative | failure | RelativeManeuverComputer 6 |
| data | access | AbstractListCrawler 2, DataContext 9, DataProvidersManager 8, NetworkCrawler 10 |
| data | declaration | DataFilter 3, DataLoader 5 |
| data | failure | DirectoryCrawler 3, FundamentalNutationArguments 5, PoissonSeriesParser 8 |
| data | hands on | PoissonSeries 11 |
| data | loading | AbstractSelfFeedingLoader 21, ClasspathCrawler 62, DataProvidersManager 15, DataSource 88, ExceptionalDataContext 24, NetworkCrawler 22, SimpleTimeStampedTableParser 7, ZipJarCrawler 61 |
| data | usual data | DefaultDataContextHolder 11, FundamentalNutationArguments 10 |
| errors | failure | FrameAncestorException 7, LocalizedException 5, OrekitException 76, OrekitIOException 35, OrekitIllegalArgumentException 35, OrekitIllegalStateException 35, OrekitInternalError 34, OrekitMessages 397, OrekitParseException 36, TimeStampedCacheException 37, UnsupportedParameterException 22 |
| estimation/iod | access | ConstantRangeGuess 17 |
| estimation/iod | declaration | IodGoodingRangeGuess 9 |
| estimation/iod | failure | IodGibbs 1, IodHerrickGibbs 3 |
| estimation/iod | hands on | IodGooding 8 |
| estimation/iod | cannot be reached | IodLambert 2 |
| estimation/leastsquares | access | BatchLSEstimator 27, RMSConvergenceChecker 3 |
| estimation/leastsquares | declaration | BatchLSObserver 9, ModelObserver 4 |
| estimation/measurements | access | AbstractRangeRelatedMeasurement 6, AngularRaDec 5, BistaticRangeRelatedMeasurement 10, DualReceiverMeasurement 10, EarthBasedStation 13, EstimatedEarthFrameProvider 2, EstimatedMeasurementBase 9, EstimationsProvider 9, FDOA 1, MultiplexedMeasurement 4, ObservedMeasurement 5, PVMeasurement 2, PositionMeasurement 3, TurnAroundRange 8 |
| estimation/measurements | failure | EarthBasedStation 2, EstimatedEarthFrameProvider 9, EstimatedMeasurement 5, MeasurementQuality 6 |
| estimation/measurements | hands on | AbstractMeasurement 24, EarthBasedStation 8, MeasurementQuality 6, ObserverSatellite 20, PVMeasurement 71, PseudoMeasurement 6 |
| estimation/measurements | cannot be reached | EarthBasedStationTransformProvider 2, EstimatedMeasurement 9, EstimatedMeasurementBase 2 |
| estimation/measurements | text and equality | ComparableMeasurement 6, ObservableSatellite 2 |
| estimation/measurements/filtering | access | DualFrequencyHatchFilter 3, DualFrequencySmoother 2, HatchFilter 6, SingleFrequencySmoother 2 |
| estimation/measurements/filtering | hands on | MeasurementFilter 5, ResidualFilter 3 |
| estimation/measurements/generation | access | MeasurementBuilder 10 |
| estimation/measurements/generation | declaration | GeneratedMeasurementSubscriber 4 |
| estimation/measurements/generation | hands on | AngularAzElBuilder 3, AngularRaDecBuilder 3, ContinuousScheduler 5, EventBasedScheduler 8, Generator 3, MeasurementBuilder 36, MultiplexedMeasurementBuilder 6 |
| estimation/measurements/gnss | access | AbstractDualFrequencyCombination 2, AbstractLambdaMethod 3, AbstractSingleFrequencyCombination 1, AbstractWindUp 2, CombinationType 1, CombinedObservationData 3, CombinedObservationDataSet 11, CommonParametersWithDerivatives 3, CommonParametersWithoutDerivatives 3, InterSatellitesPhase 2, MelbourneWubbenaCombination 2, OneWayGNSSPhase 2, Phase 1 |
| estimation/measurements/gnss | declaration | AmbiguityAcceptance 4, CycleSlipDetectors 3, IntegerLeastSquareSolver 4, MeasurementCombination 4 |
| estimation/measurements/gnss | failure | AbstractDualFrequencyCombination 6, AbstractSingleFrequencyCombination 6 |
| estimation/measurements/gnss | cannot be reached | AmbiguitySolver 3, IntegerLeastSquareComparator 3, LambdaMethod 1 |
| estimation/measurements/gnss | text and equality | AmbiguityCache 2 |
| estimation/measurements/model | failure | RaDecModel 2, TopocentricAzElModel 2 |
| estimation/measurements/model | hands on | OneLeggedRangeRateModel 4, RaDecModel 3, TopocentricAzElModel 3, TwoLeggedRangeRateModel 5 |
| estimation/measurements/model | usual data | TopocentricAzElModel 3 |
| estimation/measurements/modifiers | access | AberrationModifier 2, AbstractRelativisticClockModifier 2, AbstractRelativisticJ2ClockModifier 2, AbstractShapiroBaseModifier 2, AngularIonosphericDelayModifier 2, AngularRadioRefractionModifier 2, BaseOneWayGNSSRangeIonosphericDelayModifier 2, BaseRangeIonosphericDelayModifier 2, BaseRangeRateIonosphericDelayModifier 2, BaseRangeRateTroposphericDelayModifier 2, BaseRangeTroposphericDelayModifier 2, Bias 2, DynamicOutlierFilter 2, MeasurementNoise 2, OnBoardAntennaTurnAroundRangeModifier 1, OutlierFilter 2, ParallacticRefractionModifier 5, PhaseCentersGroundReceiverBaseModifier 1, PhaseCentersInterSatellitesBaseModifier 1, PhaseCentersOneWayGNSSBaseModifier 2, PhaseIonosphericDelayModifier 2, PhaseTroposphericDelayModifier 2, TDOAIonosphericDelayModifier 2, TDOATroposphericDelayModifier 2, TurnAroundRangeIonosphericDelayModifier 1, TurnAroundRangeTroposphericDelayModifier 1 |
| estimation/measurements/modifiers | declaration | ParametricModelEffect 4, ParametricModelEffectGradient 4 |
| estimation/measurements/modifiers | failure | AberrationModifier 2, BaseRangeRateTroposphericDelayModifier 3, BaseRangeTroposphericDelayModifier 4, DynamicOutlierFilter 4, ParallacticRefractionModifier 2, PhaseTroposphericDelayModifier 3, TDOATroposphericDelayModifier 3, TurnAroundRangeTroposphericDelayModifier 3 |
| estimation/measurements/modifiers | hands on | AbstractShapiroBaseModifier 7, OnBoardAntennaInterSatellitesPhaseModifier 5, OnBoardAntennaInterSatellitesRangeModifier 5, OnBoardAntennaOneWayGNSSPhaseModifier 6, OnBoardAntennaOneWayGNSSRangeModifier 6, ParallacticRefractionModifier 3 |
| estimation/measurements/modifiers | usual data | AberrationModifier 6 |
| estimation/sequential | access | AbstractKalmanEstimationCommon 3, KalmanEstimatorBuilder 4, PhysicalEstimatedState 2, SemiAnalyticalKalmanEstimator 9, SemiAnalyticalKalmanEstimatorBuilder 4, SemiAnalyticalKalmanModel 28, SemiAnalyticalUnscentedKalmanEstimator 9, SemiAnalyticalUnscentedKalmanEstimatorBuilder 4, SemiAnalyticalUnscentedKalmanModel 25, UnivariateProcessNoise 9, UnscentedKalmanEstimatorBuilder 4 |
| estimation/sequential | declaration | CovarianceMatrixProvider 4, KalmanEstimation 17, SemiAnalyticalProcess 8 |
| estimation/sequential | failure | AbstractKalmanEstimationCommon 19, KalmanEstimatorBuilder 2, KalmanEstimatorUtil 8, PhysicalEstimatedState 7, SemiAnalyticalKalmanEstimatorBuilder 2, SemiAnalyticalKalmanModel 3, SemiAnalyticalUnscentedKalmanEstimatorBuilder 4, SemiAnalyticalUnscentedKalmanModel 4, UnscentedKalmanEstimatorBuilder 4 |
| estimation/sequential | hands on | AbstractKalmanEstimator 5, ConstantProcessNoise 5, KalmanEstimator 12, MeasurementDecorator 3, SemiAnalyticalKalmanEstimator 6, UnivariateProcessNoise 4, UnscentedKalmanEstimator 12 |
| estimation/sequential | cannot be reached | KalmanEstimatorUtil 19, SemiAnalyticalUnscentedKalmanModel 4 |
| files/ccsds/definitions | access | CelestialBodyFrame 63, CenterName 5, OdMethodFacade 2, OnOff 2, PocMethodType 45 |
| files/ccsds/definitions | declaration | CcsdsFrameMapper 7 |
| files/ccsds/definitions | failure | FrameFacade 4, OdMethodFacade 2 |
| files/ccsds/definitions | hands on | BodyFacade 5 |
| files/ccsds/definitions | text and equality | OrekitCcsdsFrameMapper 4 |
| files/ccsds/definitions | usual data | BodyFacade 3, CenterName 1 |
| files/ccsds/ndm | access | AbstractBuilder 15, NdmConstituent 12, ParserBuilder 26 |
| files/ccsds/ndm | failure | NdmConstituent 13, NdmWriter 3 |
| files/ccsds/ndm/adm | access | AttitudeEndpoints 7, SpinFinder 2 |
| files/ccsds/ndm/adm | hands on | AdmMetadata 9, AttitudeType 2 |
| files/ccsds/ndm/adm | cannot be reached | AttitudeEndpoints 2, PrecessionFinder 4 |
| files/ccsds/ndm/adm | text and equality | AttitudeEndpoints 2, AttitudeType 2 |
| files/ccsds/ndm/adm/acm | access | AcmParser 2, AcmSatelliteEphemeris 9, AttitudeCovariance 2, AttitudeDeterminationSensor 2, AttitudeState 4, AttitudeStateHistory 9 |
| files/ccsds/ndm/adm/acm | hands on | AcmParser 2 |
| files/ccsds/ndm/adm/acm | cannot be reached | Acm 2, AcmWriter 3 |
| files/ccsds/ndm/adm/acm | state of a parser | AttitudeManeuverKey 7 |
| files/ccsds/ndm/adm/aem | access | AemSatelliteEphemeris 9, AttitudeEntry 2 |
| files/ccsds/ndm/adm/aem | failure | AemWriter 1, AttitudeWriter 5, StreamingAemWriter 10 |
| files/ccsds/ndm/adm/aem | hands on | AemParser 2 |
| files/ccsds/ndm/adm/aem | cannot be reached | AttitudeWriter 3 |
| files/ccsds/ndm/adm/aem | state of a parser | AemMetadataKey 3 |
| files/ccsds/ndm/adm/apm | access | ApmData 3, ApmParser 2, Euler 8 |
| files/ccsds/ndm/adm/apm | hands on | Apm 3, ApmData 2 |
| files/ccsds/ndm/adm/apm | state of a parser | SpinStabilizedKey 1 |
| files/ccsds/ndm/cdm | access | AdditionalCovarianceMetadata 26, AdditionalParameters 16, CdmData 16, CdmMessageWriter 7, CdmMetadata 10, CdmParser 2, CdmRelativeMetadata 41, ODParameters 2, XYZCovariance 2 |
| files/ccsds/ndm/cdm | failure | CdmRelativeMetadata 2, SigmaEigenvectorsCovariance 4, XYZCovariance 3 |
| files/ccsds/ndm/cdm | hands on | AdditionalCovarianceMetadata 5, Cdm 3, CdmData 6, XYZCovariance 40 |
| files/ccsds/ndm/cdm | cannot be reached | CdmMessageWriter 2, CdmParser 5, CdmWriter 2 |
| files/ccsds/ndm/cdm | state of a parser | CdmParser 3 |
| files/ccsds/ndm/cdm | text and equality | Maneuvrable 2 |
| files/ccsds/ndm/odm | access | OdmParser 2 |
| files/ccsds/ndm/odm | failure | OdmParser 2 |
| files/ccsds/ndm/odm/ocm | access | ManeuverFieldType 1, OcmParser 2, OcmSatelliteEphemeris 9, OrbitCovariance 2, OrbitCovarianceHistoryMetadata 2, OrbitPhysicalProperties 2 |
| files/ccsds/ndm/odm/ocm | failure | EphemerisOcmWriter 1, ManeuverFieldType 8, StreamingOcmWriter 10 |
| files/ccsds/ndm/odm/ocm | hands on | OcmParser 2, StreamingOcmWriter 3 |
| files/ccsds/ndm/odm/ocm | cannot be reached | EphemerisOcmWriter 3, OcmParser 8, OcmWriter 2 |
| files/ccsds/ndm/odm/oem | access | OemData 2, OemSatelliteEphemeris 6 |
| files/ccsds/ndm/odm/oem | failure | EphemerisOemWriter 1, OemWriter 1, StreamingOemWriter 10 |
| files/ccsds/ndm/odm/oem | cannot be reached | EphemerisOemWriter 2, Oem 2, OemWriter 2 |
| files/ccsds/ndm/odm/oem | state of a parser | OemParser 2 |
| files/ccsds/ndm/odm/omm | access | OmmParser 2 |
| files/ccsds/ndm/odm/omm | hands on | Omm 2 |
| files/ccsds/ndm/odm/omm | cannot be reached | OmmParser 2, OmmWriter 1 |
| files/ccsds/ndm/odm/omm | state of a parser | OmmParser 7 |
| files/ccsds/ndm/odm/opm | access | Opm 2, OpmData 5, OpmParser 2 |
| files/ccsds/ndm/odm/opm | hands on | Opm 14, OpmData 2 |
| files/ccsds/ndm/odm/opm | cannot be reached | OpmParser 2, OpmWriter 1 |
| files/ccsds/ndm/odm/opm | state of a parser | OpmParser 11 |
| files/ccsds/ndm/tdm | access | ObservationsBlock 6, TdmMetadata 35 |
| files/ccsds/ndm/tdm | declaration | RangeUnitsConverter 4 |
| files/ccsds/ndm/tdm | failure | ObservationType 3 |
| files/ccsds/ndm/tdm | cannot be reached | TdmWriter 2 |
| files/ccsds/section | access | CommentsContainer 4, Segment 4 |
| files/ccsds/section | declaration | Data 2 |
| files/ccsds/section | failure | Metadata 4 |
| files/ccsds/section | state of a parser | KvnStructureKey 3, XmlStructureKey 2 |
| files/ccsds/utils/generation | access | AbstractGenerator 3, AbstractMessageWriter 7, Generator 16 |
| files/ccsds/utils/generation | cannot be reached | AbstractGenerator 2, AbstractMessageWriter 2 |
| files/ccsds/utils/lexical | declaration | LexicalAnalyzer 3, MessageParser 9, XmlTokenBuilder 5 |
| files/ccsds/utils/lexical | failure | KvnLexicalAnalyzer 5, ParseToken 11, XmlLexicalAnalyzer 5 |
| files/ccsds/utils/lexical | hands on | ParseToken 2 |
| files/ccsds/utils/lexical | loading | LexicalAnalyzerSelector 39 |
| files/ccsds/utils/lexical | state of a parser | ParseToken 36 |
| files/ccsds/utils/parsing | access | AbstractMessageParser 2 |
| files/ccsds/utils/parsing | declaration | ProcessingState 3 |
| files/ccsds/utils/parsing | failure | AbstractMessageParser 6 |
| files/ccsds/utils/parsing | hands on | AbstractConstituentParser 8 |
| files/general | access | OrekitAttitudeEphemerisFile 7, OrekitEphemerisFile 10 |
| files/general | declaration | AttitudeEphemerisFileParser 3, EphemerisFileParser 3 |
| files/general | failure | EphemerisSegmentPropagator 5, OrekitAttitudeEphemerisFile 3 |
| files/general | loading | AttitudeEphemerisFileWriter 11, EphemerisFileWriter 12 |
| files/iirv | access | IIRVBuilder 132, IIRVEphemerisFile 13, IIRVMessage 1, IIRVSegment 2, IIRVVector 24, StreamingIIRVFileWriter 2 |
| files/iirv | failure | IIRVBuilder 2, IIRVEphemerisFile 2, IIRVFileWriter 3, IIRVParser 9, IIRVVector 26 |
| files/iirv | hands on | IIRVBuilder 2, IIRVEphemerisFile 3, IIRVMessage 57, IIRVParser 4, IIRVVector 5 |
| files/iirv | cannot be reached | IIRVFileWriter 2, IIRVVector 4 |
| files/iirv | text and equality | IIRVVector 20 |
| files/iirv/terms | access | CoordinateSystemTerm 2 |
| files/iirv/terms | failure | CheckSumTerm 7, IIRVTermUtils 2, SequenceNumberTerm 2 |
| files/iirv/terms | hands on | CoordinateSystemTerm 4, DataSourceTerm 4, DayOfYearTerm 4, MessageClassTerm 4, PositionVectorComponentTerm 4, SupportIdCodeTerm 5, VectorEpochTerm 9, VectorTypeTerm 3, VehicleIdCodeTerm 4 |
| files/iirv/terms | cannot be reached | IIRVTermUtils 2 |
| files/iirv/terms/base | failure | DoubleValuedIIRVTerm 4, IIRVVectorTerm 2, LongValuedIIRVTerm 6 |
| files/iirv/terms/base | cannot be reached | DoubleValuedIIRVTerm 2 |
| files/iirv/terms/base | text and equality | IIRVVectorTerm 5 |
| files/ilrs | access | CPF 17, CRD 4, CRDConfiguration 22, CRDHeader 32, CRDParser 1 |
| files/ilrs | failure | CPFParser 5, CPFWriter 1, CRDParser 3 |
| files/ilrs | hands on | CPF 3, CPFParser 2, CPFWriter 3, CRD 14, CRDParser 2, StreamingCpfWriter 25 |
| files/ilrs | cannot be reached | CPFParser 2, CPFWriter 2, CRD 3, CRDParser 2 |
| files/ilrs | text and equality | CRDConfiguration 13 |
| files/ilrs | usual data | CRDParser 3 |
| files/rinex | cannot be reached | HatanakaCompressFilter 2 |
| files/rinex/clock | access | ReferenceClock 5, RinexClock 1, RinexClockHeader 8 |
| files/rinex/clock | failure | RinexClockParser 3 |
| files/rinex/clock | state of a parser | RinexClockParser 2 |
| files/rinex/navigation | access | RinexNavigation 19 |
| files/rinex/navigation | failure | TypeSvMessage 4 |
| files/rinex/navigation | usual data | RinexNavigationWriter 1 |
| files/rinex/navigation/parsers | failure | ParseInfo 4, RecordLineParser 17 |
| files/rinex/navigation/writers/ephemeris | cannot be reached | AbstractNavigationMessageWriter 1 |
| files/rinex/observation | failure | RinexObservationParser 3 |
| files/rinex/observation | cannot be reached | RinexObservationWriter 4 |
| files/rinex/section | access | RinexBaseHeader 2 |
| files/rinex/utils | failure | BaseRinexWriter 7 |
| files/rinex/utils | cannot be reached | BaseRinexWriter 2 |
| files/sinex | access | DifferentialSignalBias 9, ObservableSpecificSignalBias 9, SatelliteDifferentialSignalBias 2, SatelliteObservableSpecificSignalBias 2, Station 17, StationDifferentialSignalBias 2, StationObservableSpecificSignalBias 2 |
| files/sinex | failure | AbstractSinexParser 3, Station 6 |
| files/sinex | hands on | DifferentialSignalBias 2, ObservableSpecificSignalBias 2 |
| files/sinex | text and equality | AntennaKey 2 |
| files/sp3 | access | SP3 10 |
| files/sp3 | failure | SP3Parser 7 |
| files/sp3 | hands on | SP3Parser 1 |
| files/spice/binary/daf/generic | access | DAFSummaryRecord 2 |
| files/spice/binary/daf/generic | failure | DAFFileRecord 3, DAFParser 3, DAFWriter 5 |
| files/spice/binary/daf/generic | hands on | DAFWriter 3 |
| files/spice/binary/daf/generic | cannot be reached | DAFWriter 6 |
| files/stk | access | STKEphemerisFile 7, STKEphemerisFileParser 2 |
| files/stk | failure | STKEphemerisFileParser 6 |
| frames | access | AbstractFrames 83, CachedTransformProvider 3, FieldCachedTransformProvider 8, FieldKinematicTransform 2, HelmertTransformation 3, ITRFVersion 4, LOFType 60, LazyLoadedEop 3, LocalMagneticFieldFrame 5, OrphanFrame 5, TopocentricTransformProvider 2, TransformProviderUtils 4 |
| frames | declaration | EOPBasedTransformProvider 4, ItrfVersionProvider 3 |
| frames | failure | BulletinAFilesLoader 2, EOPEntry 2, EOPHistory 30, EopC04FilesLoader 2, Frame 2, ITRFVersion 2, ITRFVersionLoader 2, LocalOrbitalFrame 3 |
| frames | hands on | AbstractFrames 1, EopHistoryLoader 42, FieldStaticTransform 3, FieldTransform 27, HelmertTransformation 12, ITRFVersionLoader 3, LOF 28, LOFType 29, LocalMagneticFieldFrame 5, LocalOrbitalFrame 7, OrphanFrame 4, StaticTransform 3, TIRFProvider 8, TopocentricFrame 35, Transform 29, TransformProviderUtils 7, UpdatableFrame 3 |
| frames | kept for speed | EOPHistory 26 |
| frames | loading | LazyLoadedEop 7, LazyLoadedFrames 12 |
| frames | never used by Orekit | TEMEProvider 21 |
| frames | cannot be reached | Frames 1, PeerCache 6 |
| frames | text and equality | OrphanFrame 2 |
| frames | usual data | EOPHistory 4, EclipticProvider 5, FramesFactory 238, HelmertTransformation 7, ITRFVersionLoader 3 |
| frames/encounter | hands on | EncounterLOF 4 |
| geometry/fov | access | CircularFieldOfView 2, EllipticalFieldOfView 7 |
| geometry/fov | declaration | FieldOfView 13 |
| geometry/fov | hands on | SmoothFieldOfView 2 |
| gnss | access | DOP 5, DOPComputer 3, PredefinedGnssSignal 1, RadioWave 9 |
| gnss | declaration | GnssSignal 6, ObservationType 6, TimeSystem 6 |
| gnss | failure | IGSUtils 2, PredefinedTimeSystem 2 |
| gnss | loading | SEMParser 20, YUMAParser 24 |
| gnss | text and equality | SatInSystem 4 |
| gnss/antenna | access | FrequencyPattern 2, SatelliteAntenna 3 |
| gnss/antenna | failure | Antenna 2 |
| gnss/antenna | hands on | Antenna 3 |
| gnss/antenna | loading | AntexLoader 20 |
| gnss/attitude | access | AbstractGNSSAttitudeProvider 9 |
| gnss/metric/messages/common | declaration | AccuracyProvider 3 |
| gnss/metric/messages/rtcm/correction | access | RtcmCorrectionMessage 16 |
| gnss/metric/messages/rtcm/ephemeris | access | RtcmEphemerisData 2 |
| gnss/metric/messages/rtcm/ephemeris | usual data | Rtcm1020Data 2 |
| gnss/metric/messages/rtcm/msm/headers | access | RtcmMsmSignalId 4 |
| gnss/metric/messages/ssr/igm | access | SsrIgm01 14, SsrIgm02 14, SsrIgm03 14, SsrIgm04 14, SsrIgm05 14, SsrIgm06 14, SsrIgm07 14 |
| gnss/metric/messages/ssr/igm | hands on | SsrIgm05Data 2, SsrIgm06Data 2 |
| gnss/metric/messages/ssr/subtype | usual data | SsrIm201 10 |
| gnss/metric/ntrip | access | CasterRecord 3, DataStreamRecord 2, GnssData 17, NetworkRecord 3, NtripClient 3 |
| gnss/metric/ntrip | declaration | MessageObserver 3 |
| gnss/metric/ntrip | failure | NtripClient 5, StreamMonitor 5 |
| gnss/metric/ntrip | cannot be reached | NtripClient 2, StreamMonitor 3 |
| gnss/metric/ntrip | text and equality | NavigationSystem 2 |
| gnss/metric/parser | declaration | MessageType 4 |
| gnss/metric/parser | failure | AbstractEncodedMessage 2, DataField 20, EncodedMessage 5, RtcmDataField 3 |
| gnss/metric/parser | loading | HexadecimalSequenceEncodedMessage 22, InputStreamEncodedMessage 14 |
| gnss/metric/parser | never used by Orekit | DataType 33 |
| gnss/metric/parser | cannot be reached | IgsSsrMessageType 1 |
| gnss/rflink/gps | access | SubFrame 2 |
| gnss/rflink/gps | hands on | SubFrame 2 |
| models | declaration | AtmosphericRefractionModel 3 |
| models/earth | access | EarthStandardAtmosphereRefraction 4, GeoMagneticField 1, Geoid 6, ITURP834AtmosphericRefraction 5, ReferenceEllipsoid 2 |
| models/earth | declaration | EarthShape 3, GeoMagneticFields 5 |
| models/earth | failure | GeoMagneticField 2, Geoid 19, ReferenceEllipsoid 2 |
| models/earth | hands on | GeoMagneticFieldFactory 10 |
| models/earth | loading | LazyLoadedGeoMagneticFields 7 |
| models/earth | text and equality | GeoMagneticElements 28 |
| models/earth | usual data | GeoMagneticFieldFactory 4 |
| models/earth/atmosphere | access | HarrisPriester 9, NRLMSISE00 2 |
| models/earth/atmosphere | declaration | DTM2000InputParameters 8, JB2006InputParameters 11, JB2008InputParameters 13, NRLMSISE00InputParameters 7 |
| models/earth/atmosphere | failure | AbstractJacchiaBowmanModel 3, DTM2000 9, NRLMSISE00 3 |
| models/earth/atmosphere | hands on | HarrisPriester 4, JB2008 10 |
| models/earth/atmosphere | cannot be reached | NRLMSISE00 8 |
| models/earth/atmosphere/data | access | AbstractSolarActivityData 2, CommonLineReader 4, CssiSpaceWeatherDataLoader 14, DtcDataLoader 3, MarshallSolarActivityFutureEstimation 2 |
| models/earth/atmosphere/data | failure | AbstractSolarActivityData 3 |
| models/earth/atmosphere/data | hands on | JB2008SpaceEnvironmentData 15 |
| models/earth/atmosphere/data | cannot be reached | MarshallSolarActivityFutureEstimation 2 |
| models/earth/atmosphere/data | text and equality | CssiSpaceWeatherDataLoader 70, MarshallSolarActivityFutureEstimationLoader 25 |
| models/earth/atmosphere/data | usual data | CssiSpaceWeatherData 4, MarshallSolarActivityFutureEstimation 12, MarshallSolarActivityFutureEstimationLoader 3 |
| models/earth/displacement | access | Tide 6 |
| models/earth/displacement | declaration | StationDisplacement 3 |
| models/earth/displacement | failure | OceanLoadingCoefficientsBlqParser 6 |
| models/earth/displacement | loading | OceanLoadingCoefficientsBLQFactory 46 |
| models/earth/displacement | text and equality | Tide 2 |
| models/earth/ionosphere | hands on | SingleLayerModelMappingFunction 4 |
| models/earth/ionosphere | loading | GlobalIonosphereMapModel 37, KlobucharIonoCoefficientsLoader 32 |
| models/earth/ionosphere/nequick | access | NeQuickGalileo 2, NeQuickItu 2, NeQuickModel 2 |
| models/earth/ionosphere/nequick | failure | CCIRLoader 9, ModipGrid 4, NeQuickGalileo 3 |
| models/earth/ionosphere/nequick | hands on | FieldNeQuickParameters 3 |
| models/earth/ionosphere/nequick | cannot be reached | FieldRay 2, ModipGrid 1 |
| models/earth/ionosphere/nequick | usual data | NeQuickGalileo 3 |
| models/earth/tessellation | failure | EllipsoidTessellator 7, Mesh 2 |
| models/earth/tessellation | hands on | EllipsoidTessellator 13 |
| models/earth/tessellation | never used by Orekit | Mesh 32 |
| models/earth/tessellation | rare case | EllipsoidTessellator 2, Mesh 6 |
| models/earth/troposphere | access | CanonicalSaastamoinenModel 5 |
| models/earth/troposphere | loading | ViennaModelCoefficientsLoader 55 |
| models/earth/troposphere | usual data | EstimatedModel 13, FixedTroposphericDelay 24, GlobalMappingFunctionModel 10, MendesPavlisModel 14, ModifiedSaastamoinenModel 60, NiellMappingFunctionModel 3, TimeSpanEstimatedModel 4 |
| models/earth/troposphere/iturp834 | failure | AbstractGrid 7, ITURP834MappingFunction 7 |
| models/earth/weather | loading | GptNParser 2 |
| models/earth/weather | usual data | GlobalPressureTemperature 18 |
| propagation/analytical/gnss | access | ClockCorrectionsProvider 2, FieldClockCorrectionsProvider 2, FieldGnssPropagator 4, GLONASSAnalyticalPropagator 7, GLONASSAnalyticalPropagatorBuilder 4, GNSSPropagator 1, SBASPropagator 9 |
| propagation/analytical/gnss | failure | GLONASSAnalyticalPropagator 1, SBASPropagator 2 |
| propagation/analytical/gnss | hands on | FieldGnssPropagator 7, GNSSExtendedPositionProvider 13, GNSSPropagator 9 |
| propagation/analytical/gnss/data | access | BeidouAlmanacFactory 4, BeidouCivilianNavigationMessageFactory 8, BeidouCivilianType 2, CivilianNavigationMessageFactory 5, GNSSOrbitalElementsFactory 2, GalileoAlmanacFactory 15, QZSSAlmanacFactory 8, SBASNavigationMessage 3 |
| propagation/analytical/gnss/data | declaration | FieldGNSSClockElements 8, GLONASSOrbitalElements 65, NavigationMessage 4, SBASOrbitalElements 24 |
| propagation/analytical/gnss/data | hands on | GLONASSAlmanac 5, GLONASSFdmaNavigationMessage 10, SBASNavigationMessage 5 |
| propagation/analytical/gnss/data | never used by Orekit | GLONASSEphemeris 95 |
| propagation/analytical/gnss/data | cannot be reached | NonKeplerianDriversFactory 3 |
| ssa/collision/shorttermencounter/probability/twod | access | Alfano2005 1, Alfriend1999 3, Alfriend1999Max 3, Chan1997 1, FieldShortTermEncounter2DDefinition 5, Laas2015 1, Patera2005 2, ShortTermEncounter2DDefinition 7, ShortTermEncounter2DPOCMethodType 20 |
| ssa/collision/shorttermencounter/probability/twod | hands on | AbstractShortTermEncounter1DNumerical2DPOCMethod 33, FieldShortTermEncounter2DDefinition 12, ShortTermEncounter2DDefinition 13, ShortTermEncounter2DPOCMethod 77 |
| ssa/metrics | access | FieldProbabilityOfCollision 4, ProbabilityOfCollision 4 |
| ssa/metrics | hands on | FieldProbabilityOfCollision 5, ProbabilityOfCollision 4 |
| time | access | ClockTimeScale 3, FieldAbsoluteDate 19, FieldTimeStampedPair 7, GMSTScale 2, PreloadedTimeScales 27, SatelliteClockScale 2, TimeOffset 2, UT1Scale 2, UTCScale 3 |
| time | declaration | DatesSelector 3, TimeInterpolator 8, TimeScalarFunction 4, TimeVectorFunction 4, UTCTAIOffsetsLoader 6 |
| time | failure | DateComponents 5, TimeOffset 8 |
| time | hands on | AbsoluteDate 74, AbstractFieldTimeInterpolator 5, AbstractTimeInterpolator 2, AbstractTimeScales 7, DateTimeComponents 28, FieldAbsoluteDate 154, FieldTimeInterpolator 22, FieldTimeStampedPair 5, GNSSDate 11, TimeComponents 63, TimeInterval 3, TimeOffset 18, TimeStampedDoubleAndDerivativeHermiteInterpolator 6, TimeStampedDoubleHermiteInterpolator 6, TimeStampedField 4, TimeUtils 4 |
| time | loading | LazyLoadedTimeScales 7 |
| time | cannot be reached | TimeOffset 2 |
| time | text and equality | ConstantOffsetTimeScale 3, DateComponents 4, GLONASSScale 3, GMSTScale 2, SatelliteClockScale 3, TCBScale 3, TCGScale 3, TDBScale 2, TimeOffset 24, TimeStampedDouble 3, TimeStampedDoubleAndDerivative 8, UT1Scale 3, UTCScale 2 |
| time | usual data | AGILeapSecondFilesLoader 4, GLONASSDate 7, TAIUTCDatFilesLoader 4, TimeScalesFactory 82, UTCTAIBulletinAFilesLoader 4, UTCTAIHistoryFilesLoader 3 |
| time/clocks | access | AggregatedFieldClockModel 2, PolynomialClockModel 18, SampledFieldClockModel 3 |
| time/clocks | failure | AggregatedFieldClockModel 4, ClockOffset 2, PolynomialClockModel 3 |
| time/clocks | hands on | AggregatedClockModel 14, ClockModel 2, ClocksDifference 3, ClocksSum 3, FieldClockModel 9, FieldClockOffset 4, PerfectClockModel 6, PolynomialClockModel 3 |
| time/clocks | cannot be reached | ClockOffset 6, PolynomialClockModel 2 |

### In propagation, orbits, attitudes, forces, signals and utilities

This is the same for the packages `propagation` (without `propagation/analytical/gnss`), `orbits`, `attitudes`, `forces`, `signal` and `utils`, in lists by reason.

`TruncatedCcsdsFormatter`, a way to write numbers that no code of Orekit uses, is the only class of these with results that the port does not have; the reason is in the table of what is never used by Orekit above.

What is left of a class whose results are compared: constructors that fill in usual values or take the same things in another form, methods that only give back what the class was made from, copies with one setting changed, messages and checks for the user's mistakes, `equals`, `hashCode` and `toString`, forms for `DerivativeStructure`, and branches that no comparison reaches (6,410 lines):

- `attitudes`: AbstractSwitchingAttitudeProvider 10, AggregateBoundedAttitudeProvider 17, AlignedAndConstrained 6, Attitude 5, AttitudeInterpolator 5, AttitudeProviderModifier 6, AttitudesSequence 21, AttitudesSwitcher 7, BoundedAttitudeProvider 5, FieldAttitude 7, FieldAttitudeInterpolator 5, FieldInertia 14, FixedRate 5, FrameAlignedProvider 6, GroundPointing 12, Inertia 14, TabulatedLofOffset 7, TabulatedProvider 2, TargetPointing 8, TargetProvider 20, TorqueFree 19
- `attitudes/transitions/models`: AbstractFixedDurationTransitionModel 5, TanyginTransitionModel 4
- `forces`: BoxAndSolarArraySpacecraft 10, ForceModelModifier 34, PointingPanel 2
- `forces/drag`: AbstractDragForceModel 7, IsotropicDrag 4, TimeSpanDragForce 7
- `forces/empirical`: TimeSpanParametricAcceleration 5
- `forces/gravity`: AbstractBodyAttraction 4, DeSitterRelativity 11, HolmesFeatherstoneAttractionModel 32, J2OnlyPerturbation 29, OceanTides 19, OceanTidesField 10, SolidTides 22, SolidTidesField 10
- `forces/gravity/potential`: AstronomicalAmplitudeReader 7, ConstantSphericalHarmonics 7, LazyLoadedGravityFields 14, Normalizer 23, OceanLoadDeformationCoefficients 15, PiecewiseSphericalHarmonics 16, PotentialCoefficientsReader 36, SHAFormatReader 6, SecularTrendSphericalHarmonics 6, Unnormalizer 10, WrappingNormalizedProvider 7, WrappingUnnormalizedProvider 7
- `forces/inertia`: InertialForces 4
- `forces/maneuvers`: ConstantThrustManeuver 60, FieldImpulseManeuver 42, FieldImpulseProvider 26, ImpulseManeuver 6, Maneuver 15, SmallManeuverAnalyticalModel 15
- `forces/maneuvers/jacobians`: TriggerDate 6
- `forces/maneuvers/propulsion`: AbstractConstantThrustPropulsionModel 37, BasicConstantThrustPropulsionModel 19, ProfileThrustPropulsionModel 33, PropulsionModel 5, ScaledConstantThrustPropulsionModel 22, SphericalConstantThrustPropulsionModel 22, ThrustPropulsionModel 17
- `forces/maneuvers/trigger`: AbstractManeuverTriggers 42, DateBasedManeuverTriggers 15, ManeuverTriggers 22, StartStopEventsTrigger 15, TimeIntervalsManeuverTrigger 3
- `forces/radiation`: AbstractLightFluxModel 13, AbstractRadiationForceModel 25, ConicallyShadowedLightFluxModel 11, CylindricallyShadowedLightFluxModel 7, KnockeRediffusedForceModel 13, RadiationPressureModel 5, SolarRadiationPressure 11
- `orbits`: AbstractOrbitInterpolator 2, AbstractOrbitalStateFactory 5, CartesianOrbit 15, CircularLatitudeArgumentUtility 4, CircularOrbit 39, EquinoctialLongitudeArgumentUtility 4, EquinoctialOrbit 29, FieldCartesianOrbit 34, FieldCircularLatitudeArgumentUtility 5, FieldCircularOrbit 43, FieldCircularParameters 13, FieldEquinoctialLongitudeArgumentUtility 5, FieldEquinoctialOrbit 32, FieldEquinoctialParameters 9, FieldKeplerianOrbit 44, FieldKeplerianParameters 3, FieldOrbit 18, FieldOrbitHermiteInterpolator 24, KeplerianOrbit 41, KeplerianParametersConverter 5, Orbit 36, OrbitHermiteInterpolator 24, OrbitParamsType 36, WalkerConstellation 12, WalkerConstellationSlot 2
- `orbits/cr3bp`: CR3BPDifferentialCorrection 19, HaloOrbit 10, LyapunovOrbit 12, RichardsonExpansion 8
- `propagation`: AbstractPropagator 8, AbstractStateModifier 3, CartesianToleranceProvider 7, FieldAbstractPropagator 14, FieldAbstractStateModifier 4, FieldPropagator 26, FieldSpacecraftState 21, FieldSpacecraftStateInterpolator 38, PropagatorsParallelizer 21, SpacecraftState 59, SpacecraftStateInterpolator 50, ToleranceProvider 5
- `propagation/analytical`: AbstractAnalyticalMatricesHarvester 6, AbstractAnalyticalPropagator 14, AdapterPropagator 9, AggregateBoundedPropagator 28, BrouwerLyddanePropagator 62, EcksteinHechlerPropagator 62, Ephemeris 62, FieldAbstractAnalyticalPropagator 14, FieldBrouwerLyddanePropagator 93, FieldEcksteinHechlerPropagator 93, FieldEphemeris 34, FieldKeplerianPropagator 14, J2DifferentialEffect 18, KeplerianPropagator 4
- `propagation/analytical/intelsat`: FieldIntelsatElevenElementsPropagator 13, IntelsatElevenElementsPropagator 11
- `propagation/analytical/tle`: DeepSDP4 25, FieldDeepSDP4 25, FieldTLE 55, FieldTLEPropagator 17, ParseUtils 4, SGP4 4, TLE 55, TLEPropagator 18, TleExtendedPositionProvider 5
- `propagation/analytical/tle/generation`: TleGenerationAlgorithm 8
- `propagation/conversion`: AbstractAnalyticalPropagatorBuilder 4, AbstractPropagatorBuilder 15, AbstractPropagatorConverter 9, AdamsBashforthIntegratorBuilder 8, AdamsMoultonIntegratorBuilder 6, DSSTPropagatorBuilder 10, DormandPrince54IntegratorBuilder 6, EphemerisPropagatorBuilder 22, ExplicitRungeKuttaIntegratorBuilder 2, FiniteDifferencePropagatorConverter 3, GraggBulirschStoerIntegratorBuilder 5, HighamHall54IntegratorBuilder 6, JacobianPropagatorConverter 12, NumericalPropagatorBuilder 14
- `propagation/conversion/averaging`: BrouwerLyddaneOrbitalState 4, DSST6X0OrbitalState 2, EcksteinHechlerOrbitalState 4, SGP4OrbitalState 8
- `propagation/conversion/averaging/converters`: FixedPointOsculatingToAveragedConverter 10, OsculatingToBrouwerLyddaneConverter 4, OsculatingToDSST6X0Converter 5, OsculatingToEcksteinHechlerConverter 4, OsculatingToSGP4Converter 9
- `propagation/conversion/osc2mean`: FixedPointConverter 16, LeastSquaresConverter 39, TLETheory 29
- `propagation/covariance`: AbstractStateCovarianceInterpolator 10, FieldStateCovariance 14, LinearKeplerianCovarianceHandler 20, StateCovarianceKeplerianHermiteInterpolator 29, StateCovarianceMatrixProvider 4
- `propagation/events`: AbstractDetector 8, AbstractTopocentricDetector 3, AlignmentDetector 16, AltitudeDetector 3, AngularSeparationDetector 8, AngularSeparationFromSatelliteDetector 9, ApsideDetector 16, BetaAngleDetector 22, BooleanDetector 7, CylindricalShadowEclipseDetector 4, DateDetector 14, DetectorModifier 3, EclipseDetector 9, ElevationDetector 6, EnablingPredicate 28, EventDetectionSettings 10, EventDetector 14, EventEnablingPredicateFilter 8, EventShifter 4, EventSlopeFilter 14, EventsLogger 10, ExtremumAngularSeparationDetector 11, ExtremumApproachDetector 3, FieldAbstractDetector 11, FieldAbstractTopocentricDetector 3, FieldAltitudeDetector 12, FieldAngularSeparationDetector 12, FieldApsideDetector 22, FieldBetaAngleDetector 27, FieldBooleanDetector 9, FieldCylindricalShadowEclipseDetector 9, FieldDateDetector 28, FieldDetectorModifier 3, FieldEclipseDetector 17, FieldElevationDetector 16, FieldElevationExtremumDetector 8, FieldEnablingPredicate 30, FieldEventDetectionSettings 16, FieldEventDetector 4, FieldEventEnablingPredicateFilter 9, FieldEventShifter 15, FieldEventSlopeFilter 15, FieldEventState 16, FieldEventsLogger 10, FieldExtremumAngularSeparationDetector 12, FieldExtremumApproachDetector 13, FieldGroundAtNightDetector 8, FieldLatitudeCrossingDetector 17, FieldLatitudeExtremumDetector 6, FieldLatitudeRangeCrossingDetector 24, FieldLongitudeCrossingDetector 16, FieldLongitudeExtremumDetector 6, FieldLongitudeRangeCrossingDetector 21, FieldNegateDetector 6, FieldNodeDetector 46, FieldOfViewDetector 11, FieldParameterDrivenDateIntervalDetector 56, FieldPlaneCrossingDetector 7, FieldRelativeDistanceDetector 4, FieldSingleDateDetector 16, FieldTimeIntervalDetector 9, FilterType 17, FootprintOverlapDetector 5, FunctionalDetector 4, GeographicZoneDetector 11, GroundAtNightDetector 4, GroundFieldOfViewDetector 6, InterSatDirectViewDetector 9, LatitudeCrossingDetector 3, LatitudeExtremumDetector 5, LatitudeRangeCrossingDetector 7, LongitudeCrossingDetector 3, LongitudeExtremumDetector 5, LongitudeRangeCrossingDetector 8, MagneticFieldDetector 16, NodeDetector 3, PlaneCrossingDetector 4, PositionAngleDetector 12, RelativeDistanceDetector 3, SingleDateDetector 9, TimeIntervalDetector 3
- `propagation/events/functions`: EventFunctionModifier 9, LongitudeValueCrossingFunction 3, PlaneCrossingFunction 6, ShiftedEventFunction 3, SingleDateEventFunction 8
- `propagation/events/handlers`: AbstractCounter 12, CountAndContinue 4, CountingHandler 7, EventHandler 4, EventMultipleHandler 36, FieldContinueOnEvent 3, FieldEventHandler 4, FieldStopOnDecreasing 3, FieldStopOnEvent 3, FieldStopOnIncreasing 3, RecallLastOccurrence 2, RecordAndContinue 13
- `propagation/events/intervals`: AdaptableInterval 3, DateDetectionAdaptableIntervalFactory 8
- `propagation/integration`: AbstractIntegratedPropagator 33, FieldAbstractIntegratedPropagator 98, FieldIntegratedEphemeris 13, FieldStateMapper 3, IntegratedEphemeris 6
- `propagation/numerical`: AbstractStateTransitionMatrixGenerator 17, EpochDerivativesEquations 9, FieldNumericalPropagator 12, GLONASSNumericalPropagator 37, GLONASSNumericalPropagatorBuilder 6, NumericalPropagator 25, NumericalTimeDerivativesEquations 4, SwitchEventHandler 7
- `propagation/numerical/cr3bp`: CR3BPMultipleShooter 8
- `propagation/relative`: FieldRelativeProvider 3, RelativeProvider 3
- `propagation/relative/clohessywiltshire`: ClohessyWiltshireProvider 9
- `propagation/relative/maneuver`: AbstractRelativeManeuver 15, FieldAbstractRelativeManeuver 10
- `propagation/relative/yamanakaankersen`: FieldYamanakaAnkersenMatrices 4, FieldYamanakaAnkersenRendezVous 8, YamanakaAnkersenMatrices 3
- `propagation/sampling`: FieldOrekitStepNormalizer 5, FieldPropagationStepRecorder 6, FieldStepHandlerMultiplexer 8, MultiSatStepHandler 4, MultisatStepNormalizer 5, OrekitStepNormalizer 2, PropagationStepRecorder 6
- `propagation/semianalytical/dsst`: DSSTPropagator 50, DSSTStateTransitionMatrixGenerator 7, FieldDSSTPropagator 62
- `propagation/semianalytical/dsst/forces`: DSSTAtmosphericDrag 13, DSSTSolarRadiationPressure 90, DSSTThirdBody 84, DSSTThirdBodyDynamicContext 6, FieldDSSTThirdBodyDynamicContext 6
- `propagation/semianalytical/dsst/utilities`: AuxiliaryElements 11, CoefficientsFactory 17, FieldAuxiliaryElements 12, FieldShortPeriodicsInterpolatedCoefficient 37, JacobiPolynomials 2, ShortPeriodicsInterpolatedCoefficient 5, UpperBounds 6
- `propagation/semianalytical/dsst/utilities/hansen`: FieldHansenThirdBodyLinear 4, HansenThirdBodyLinear 4
- `signal`: AbstractSignalTravelTime 3, AdjustableEmitterSignalTimer 4, AdjustableReceiverSignalTimer 4, FieldAbstractSignalTravelTime 6, FieldAdjustableEmitterSignalTimer 4, FieldAdjustableReceiverSignalTimer 6, FieldSignalEmissionCondition 12, FieldSignalReceptionCondition 12, SignalTravelTimeModel 5
- `utils`: AbsolutePVCoordinates 64, AbsolutePVCoordinatesHermiteInterpolator 18, AbstractMultipleShooting 16, AggregatedPVCoordinatesProvider 41, AngularCoordinates 95, AngularDerivativesFilter 2, CartesianDerivativesFilter 2, ConstantPositionProvider 3, ElevationMask 7, ExtendedStateScalarFunction 5, FieldAbsolutePVCoordinates 21, FieldAbsolutePVCoordinatesHermiteInterpolator 18, FieldAngularCoordinates 77, FieldPVCoordinates 137, FieldSortedListTrimmer 6, FieldTimeSpanMap 57, Formatter 10, GenericTimeStampedCache 69, GeodeticExtendedPositionProvider 12, IERSConventions 264, PVCoordinates 150, SecularAndHarmonic 9, SortedListTrimmer 6, TimeSpanMap 19, TimeStampedAngularCoordinates 6, TimeStampedAngularCoordinatesHermiteInterpolator 15, TimeStampedFieldAngularCoordinates 13, TimeStampedFieldAngularCoordinatesHermiteInterpolator 11, TimeStampedFieldPVCoordinates 150, TimeStampedFieldPVCoordinatesHermiteInterpolator 12, TimeStampedPVCoordinates 62, TimeStampedPVCoordinatesHermiteInterpolator 12, WaypointPVBuilder 40
- `utils/drivers`: BaseParameterDriver 6, BaseParameterDriversProvider 9, FieldParameterDriver 11, FieldParameterDriversList 10, ParameterDriver 4
- `utils/formatting`: FastDecimalFormatter 5, FastDoubleFormatter 6, FastLongFormatter 12
- `utils/units`: Lexer 10, Unit 37, UnitsConverter 8

Interfaces and enumerations without code of their own; the port has traits, closures or enumerations of its own (218 lines):

- `attitudes`: AttitudeBuilder 6, AttitudeRotationModel 4
- `attitudes/transitions/models`: AttitudeTransitionModel 4
- `attitudes/transitions/providers`: AttitudeTransitionProvider 4
- `forces/empirical`: AccelerationModel 6
- `forces/gravity/potential`: NormalizedSphericalHarmonicsProvider 10, RawSphericalHarmonicsProvider 7, SphericalHarmonicsProvider 7, TideSystemProvider 3, UnnormalizedSphericalHarmonicsProvider 10
- `forces/maneuvers/propulsion`: ThrustVectorProvider 4
- `forces/radiation`: RadiationForceModel 2, RadiationSensitive 10
- `orbits`: FieldOrbitalState 3, OrbitalState 2, OrbitalStateFactory 18, PositionAngleBased 6
- `propagation`: BoundedPropagator 2, EphemerisGenerator 3, FieldEphemerisGenerator 3
- `propagation/conversion`: FieldExplicitRungeKuttaIntegratorBuilder 8, PropagatorConverter 16
- `propagation/conversion/averaging`: AveragedOrbitalState 10
- `propagation/conversion/averaging/converters`: OsculatingToAveragedConverter 3
- `propagation/conversion/averaging/elements`: AveragedOrbitalElements 3
- `propagation/conversion/osc2mean`: OsculatingToMeanConverter 7
- `propagation/integration`: FieldAdditionalDerivativesProvider 10
- `propagation/numerical`: FieldTimeDerivativesEquations 5, TimeDerivativesEquations 5
- `propagation/semianalytical/dsst/forces`: FieldShortPeriodTerms 5, ShortPeriodTerms 5
- `propagation/semianalytical/dsst/utilities`: InterpolationGrid 4
- `utils`: StateFunction 4, StateJacobian 4
- `utils/drivers`: FieldParameterDriversProvider 11, ParameterFunction 4

Lists and maps for numbers and data. The port uses `Vec` and `Named` (933 lines):

- `utils`: DataDictionary 139, DoubleArrayDictionary 124, DoubleArrayList 291, DoubleList 56, FieldArrayDictionary 194, FieldDataDictionary 129

They keep what was computed, or say how much to keep. The port interpolates between the same samples where results depend on it, and otherwise computes anew or keeps results in its own way (336 lines):

- `forces/gravity/potential`: CachedNormalizedSphericalHarmonicsProvider 128
- `utils`: ImmutableFieldTimeStampedCache 87, ImmutableTimeStampedCache 86, OrekitConfiguration 32, TimeStampedGenerator 3

Handlers and observers that write down, count or hand on. In the port a closure or a method of a trait does this (295 lines):

- `attitudes`: AttitudeSwitchHandler 4
- `propagation/conversion/osc2mean`: LeastSquaresConverterObserver 3
- `propagation/events/handlers`: EventHandlerModifier 19, FieldCountAndContinue 17, FieldCountingHandler 18, FieldEventHandlerModifier 19, FieldRecallLastOccurrence 29, FieldRecordAndContinue 51, FieldSecondaryEventLogger 45, SecondaryEventLogger 43
- `propagation/sampling`: FieldOrekitFixedStepHandler 7, FieldOrekitStepInterpolator 11, MultiSatFixedStepHandler 7, OrekitStepInterpolator 13
- `utils/drivers`: FieldParameterObserver 9

They choose or make objects of other classes. In the port one makes these directly (485 lines):

- `forces/gravity/potential`: GravityFieldFactory 123, GravityFields 11
- `propagation/conversion`: AbstractFixedStepFieldIntegratorBuilder 24, AbstractLimitedVariableStepFieldIntegratorBuilder 12, AbstractVariableStepFieldIntegratorBuilder 40, AdamsBashforthFieldIntegratorBuilder 19, AdamsMoultonFieldIntegratorBuilder 19, ClassicalRungeKuttaFieldIntegratorBuilder 19, DormandPrince54FieldIntegratorBuilder 19, DormandPrince853FieldIntegratorBuilder 19, EulerFieldIntegratorBuilder 19, FieldODEIntegratorBuilder 8, GillFieldIntegratorBuilder 19, HighamHall54FieldIntegratorBuilder 19, LutherFieldIntegratorBuilder 19, MidpointFieldIntegratorBuilder 19, ODEIntegratorBuilder 5, PropagatorBuilder 17, ThreeEighthesFieldIntegratorBuilder 19
- `propagation/events`: FieldFunctionalDetector 36

They tell the user when an engine starts and stops (16 lines):

- `forces/maneuvers/trigger`: FieldManeuverTriggersResetter 6, ManeuverTriggersResetter 6, ResettableManeuverTriggers 4

Tolerances that the user gives as they are: fields of `Tolerances` (47 lines):

- `propagation`: ConstantCartesianToleranceProvider 23, SimpleToleranceProvider 24

They call other classes that are ported: fits of two-line elements by `mean_elements` with `Theory::Sgp4`, movers by `Moving` and `Whereabouts`, covariances by `covariance::convert_at`, numbers with derivatives by `From` (131 lines):

- `propagation/analytical`: EphemerisExtendedPositionProvider 9
- `propagation/analytical/tle/generation`: LeastSquaresTleGenerationAlgorithm 35
- `utils`: BoundedPVCoordinatesProvider 28, CartesianCovarianceUtils 28, FieldBoundedPVCoordinatesProvider 5, Fieldifier 26

Values, which stand in the port where they are used (106 lines):

- `utils`: Constants 106

Nothing in Orekit takes or calls them (27 lines):

- `utils`: TruncatedCcsdsFormatter 27

## Checking

Each part has a `<Name>Parity.java` in `bridge/`, found and run by `tools/parity.sh`. It compares with Java on random
and edge-case inputs, exits with 0 only if every bit matches, and takes from some seconds to several minutes, on four cores that also do other work up to half an hour. A new test should be shown
to fail when the Rust code is deliberately made slightly wrong.

## What was compared with Java, counted

On 1 January 2027 every comparison ran once as `tools/parity.sh` runs it, with the code of `98f61ac` and the quick build: 190 of the 191 ended with all values identical, with about 11 million cases and at least 14.0 billion values
together (the sum of what the comparisons themselves report; some report only a part). None found a different value. Three needed help:

- `FieldSwitchingParity` could not end, since one of its 432 propagations stays in one place in Orekit too (F351, C15 in `ADVERSARIAL-CHECK.md`). With the comparison repaired at `4a673b6` the other 431 are identical.
- `DataPlacesParity` stopped once because 1 GB was not enough for the tables that Orekit makes for a damaged `.Z` file (NEW-1, C13). With 3 GB it is identical.
- `PropagatorEventParity` was ended by a time limit of the machine after nine of its fourteen kinds of propagator. The other five ran by themselves, with the same random numbers.

With fewer or more cases than usual one more comparison failed, `FrameTreeParity 66` and `400`, for a wrong expectation about the reason of an error (C14), which is repaired. No value was different there either.

## Style

Lean, readable Rust: short functions, plain names, comments only for what the code cannot say. No dependencies.
Hot loops allocate nothing. Portable code first: any AVX2 copy of a loop is chosen at run time and gives the same bits.

## Tools

`tools/build.sh`, `tools/cargo.sh check|test|clippy`, `tools/java.sh <Class>`, `tools/parity.sh`. Across worktrees,
one build and two Java runs go at a time (a full build needs 12 GB or more free and may take 14, a quick one 5; Java runs of `tools/parity.sh` are alone), so a command may pause before it starts. A time limit around a command counts
that pause too; each script says on its error output when it starts waiting and how long it waited.

While working, use `tools/quick.sh <Name>Parity`: it builds faster than the release and compares only the named parts with Java.
Its library is slower, so never take timings with it. Before a part is finished, run `tools/build.sh`, its own
comparison and the unit tests once with the full build. The full `tools/parity.sh` is for merging, or for a change to
code that other parts share.

`tools/compare-far.sh` runs every comparison as `tools/parity.sh` does (`usual`), again with the seeds in `SEEDS` (`seeds`), and with many more cases (`long`, the lines of `tools/compare-far.txt`), one run per core. What has ended for the same code, by the The longest runs come first, and with `FAR_TIME=7000` none is begun that would not end within so many seconds. `PropagatorEventParity`, `PropagatorMatricesParity` and `PropagatorDataParity` take hours and are run for two kinds of propagator at a time, with the same random numbers as for all together.
hashes of `src`, `bridge` and the Cargo files, is not run again, so it can be stopped at any time and called again after a merge. `DataParity`, `DataPlacesParity` and `DataSetParity`, which write to one folder, wait for each other. A run is a pass only if the program
ends with 0 and with its line "ALL ... IDENTICAL"; runs that take too much memory or time are made again alone, and are never counted as passes. With `-Dorekit.count=true`, which the script sets, each comparison also says how many values it has compared and how often it
called the library (`Counted.java`); two values are compared by `MathParity.same`, so that they are counted in one place.

## Indirect control at the start of the frame work

Names below are relative to `control.indirect`. The single shooting search differentiates its own steps. `control::field` has the equations at one date for any numbers with derivatives, in any frame of a tree, with bodies given by anything that tells where they are; the functions that switch the control are among its results,
and there is no propagation with them.

| Package | Orekit classes | Rust at the start |
| --- | --- | --- |
| adjoint | CartesianAdjointEquationTerm, AbstractCartesianAdjointEquationTerm, AbstractCartesianAdjointGravitationalTerm, AbstractCartesianAdjointNewtonianTerm, CartesianAdjointKeplerianTerm, CartesianAdjointJ2Term | `control::Dynamics`, `newtonian`, `Oblateness` in GCRF |
| adjoint | AbstractCartesianAdjointNonCentralBodyTerm, CartesianAdjointSingleBodyTerm, CartesianAdjointThirdBodyTerm, CartesianAdjointInertialTerm | Only third bodies in GCRF. `propagation::Free` already knows absolute attraction and inertial forces without adjoints. |
| adjoint | CartesianAdjointDerivativesProvider, FieldCartesianAdjointDerivativesProvider | `Dynamics::slope`, Hamiltonian with the state in the force terms (see F155), internal gradients for shooting |
| adjoint.cost | CartesianCost, AbstractCartesianCost, CartesianFlightDurationCost, CartesianEnergyConsideringMass, UnboundedCartesianEnergyNeglectingMass, UnboundedCartesianEnergy, BoundedCartesianEnergy, CartesianFuelCost, PenalizedCartesianFuelCost, QuadraticPenaltyCartesianFuel, LogarithmicBarrierCartesianFuel, ControlSwitchFunction | `Cost`, `push`, `gain`, `switch`, `running_cost` |
| adjoint.cost | FieldCartesianCost, FieldAbstractCartesianCost, FieldCartesianFlightDurationCost, FieldCartesianEnergyConsideringMass, FieldUnboundedCartesianEnergyNeglectingMass, FieldUnboundedCartesianEnergy, FieldBoundedCartesianEnergy, FieldCartesianFuelCost, FieldPenalizedCartesianFuelCost, FieldQuadraticPenaltyCartesianFuel, FieldLogarithmicBarrierCartesianFuel | `control::field::Engine`; before that, internal gradients only |
| shooting | AbstractIndirectShooting, AbstractFixedInitialCartesianSingleShooting, AbstractFixedBoundaryCartesianSingleShooting, NewtonFixedBoundaryCartesianSingleShooting, ShootingBoundaryOutput | `control::Shooting`, `Shot`, fixed times and Cartesian orbits |
| shooting.boundary | CartesianBoundaryConditionChecker, NormBasedCartesianConditionChecker, FixedTimeBoundaryOrbits, FixedTimeCartesianBoundaryStates | Norms of position and velocity defects, mass adjoint tolerance, no absolute states |
| shooting.propagation | AdjointDynamicsProvider, CartesianAdjointDynamicsProvider, CartesianAdjointDynamicsProviderFactory, ShootingIntegrationSettings, ShootingIntegrationSettingsFactory, ShootingPropagationSettings | `Dynamics`, `Steps`, Dormand-Prince 8(5,3) only |
| org.orekit.utils and propagation.numerical.cr3bp | MultipleShooting, AbstractMultipleShooting, MultipleShooter, CR3BPMultipleShooter | `propagation/free/shooting.rs` and `three_body/shooting.rs` correct patches. Near-Earth forces in multiple shooting are missing. |
