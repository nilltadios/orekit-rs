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
- `Level` is what a kind of change must offer to be put together along the way (`between` in `src/frames/transform.rs`). Changes with derivatives by date or parameters fit in as one more `Level`, with one more method of
  `Provider`.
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
| `Force::OnlyJ2` | one rotation both ways | `J2OnlyPerturbation`: static `state → body`, back by its `getStaticInverse()`: the opposite direction of the gravity field | `forces` |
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
- What has derivatives cannot change its frame yet. `FrameError::NotConverted` is where `FieldTransform` belongs: `FieldOrbit::in_frame`, and `in_frame`, `place_at` and `position_at` of `FieldAbsolute`.
- `FieldSpans<V, T>` (`src/time/spans.rs`) is `FieldTimeSpanMap`. Its limits for old values, `resetDate` and links from one value to the next are left out: nothing in Orekit with derivatives uses them. Orekit's caches of samples and `FieldSortedListTrimmer` are pure Java
  machinery; `Interpolation::neighbors` takes the same samples from any slice in the order of dates.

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
