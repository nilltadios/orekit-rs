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

## Damaged and unfinished files

Orekit reads many damaged files without a message, but loses or makes up data. The port has one reader for each kind of file, which works in two ways (`src/reading.rs`):

- `parse(text, ..)` reads strictly: such a file is an error. This is the usual way.
- `read(text, .., &mut Reading)` does what the `Reading` says. `Reading::strict()` is the way of `parse`. With `Reading::like_orekit()` the result is exactly what Orekit gives, and
  `Reading::problems()` lists what was lost, skipped or made up, each with its line. A file has problems if and only if reading strictly refuses it.

In a reader, `how.note(line, what)?` marks each such place. When reading strictly it ends the reading with an error that names the problem; otherwise the problem is noted, and the code after it does
what Orekit does. A place where Orekit throws an exception is an error without a note. Where Orekit's result is of no use (`null`, a later `NullPointerException`, reading without end) or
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
| SINEX | the file ends within a block or without a last line | gives what was read, and ignores a block of that name in the next file |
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
