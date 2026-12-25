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
- `equals` and `isZero` of Orekit's numbers see the sign of a zero only for `Binary64`, and for what has a `Binary64` inside (NEW-2). `is_zero` does not; `are_zero` in `src/lof/field.rs` does.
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
