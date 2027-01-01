# Adversarial check

Tries to prove wrong that this port gives the same bits as Orekit, on the branch `cloud-adversarial`, which starts at `merge-work` `28b0ad2` (2026-12-30). A container with 4 cores and 15 GB, quick builds unless
something else is said. "Series" is the number after `seed=`; none means the usual random numbers.

New tools for this:

- `HostileParity`: conversions, dates, gravity and files with numbers that no other comparison gives them (NaN, infinities, zeros of both signs, the smallest and largest numbers, eccentricities at 1, dates at
  the ends of 64 bits).
- `-Dorekit.odd=true`: gives the same strange numbers to the comparisons that draw their inputs from `EnvironmentCheck` or `ShapesParity` and to those of Lambert's problem, initial orbits and collisions, once in twenty numbers. Without it their random numbers stay as they were.
  Such a run may fail for reasons that are no fault (see "Known differences with strange numbers"), so it is a tool for searching and not part of `tools/parity.sh`.
- `-Dtell=N`: `ShapesParity` and `SignalParity` print the first N cases that differ.

## Faults of the port

All are fixed. "Case" is what fails without the fix and passes with it.

| No. | Fault | How to reproduce | Case |
|---|---|---|---|
| P1 | **Mean elements: wrong states before an event that changes the orbit.** Where an impulse brings other terms of the Earth's gravity in resonance, the osculating states inside the step before it left out the terms that are resonant for the new orbit instead of those for the old one: 0.2 m in the semi-major axis, 7e-7 in the eccentricity vector. Orekit shows a step before it handles the event at its end; the port converted its output after it. Events and final states were right. | `AimParity 200 mean "tesseral 4x4" seed=1`, case 15 | `MeanEventsParity`, "resonances that change" |
| P2 | **Gravity: one place that is not a number spoils all later ones.** `GravityWork` kept numbers from call to call, which are multiplied by factors of zero: after NaN they stay NaN. Every later acceleration, matrix, potential and height of the geoid with the same work space was NaN. Propagations have a work space each, so satellites do not spoil each other. | gravity of degree 8 at 20,000 places, one in twenty of them strange: 49,350 of 60,000 values differed | `HostileParity`, "gravity after odd places" |
| P3 | **Numbers from inputs that are none.** Where Orekit uses `FastMath.max` or `min`, which give NaN for NaN, the port took the limit: an altitude that is NaN was sea level in the mapping functions of Niell and the global one and in GPT, a temperature that is NaN 0.01 degrees Celsius in the steam table, an elevation that is NaN the lowest one in the Saastamoinen models; the same in NeQuick, Klobuchar and NRLMSISE-00. | `TroposphereParity 5000 -Dorekit.odd=true` | the same |
| P4 | **A unit with some thousand parentheses ends the process** (stack overflow, SIGSEGV), also from a CCSDS file of some kB. Java throws a `StackOverflowError`. Now units may have 1000 parentheses within each other. | `RustUnits.text("(".repeat(5000) + "m" + ...)` | `UnitsParity`, "many parentheses" |
| P5 | Elements of a satellite that moves straight up or down, or rests: `Keplerian`, `Circular` and `Equinoctial::from_state` and `from_cartesian_orbit` gave elements of which some were numbers and others not, where Orekit throws. `Orbit` refused these already. Circular elements whose semi-major axis is not a number are refused too. | `HostileParity` | the same |
| P6 | Waypoints: `Circle::waypoints` panicked without points if there was more than one revolution, and took radii, periods and numbers of revolutions of zero or less, `linear` no points. Orekit refuses all of these. The bridge had refused them before the library saw them, so the comparison passed. Both give an `Option` now. | a circle with `points: 0, revolutions: 2` | `RelativeMotionParity` |
| P7 | A state moved between the same axes of a target lost the sign of a zero: Orekit hands back what it is given. | `RelativeMotionParity 20000` | the same |
| P8 | Dates: TAI-UTC of a date that is not a number was that of 2000 (32 s) and not the last one (37 s); calendar dates within a day of the ends of 64 bits were others than in Orekit, and `Scale::to_date_time` gave some date for an infinite one. | `HostileParity`, "odd dates" | the same |
| P9 | The clock of a receiver from a RINEX file whose `INTERVAL` is below zero: Orekit counts each satellite as a date and finds no clock, the port gave one. | `DamagedFilesParity 1500 903 -Ddamaged.numbers=true` | `HostileParity`, "an interval below zero" |
| P10 | The bridge made slices from null pointers for empty lists, which is undefined in Rust. | a library built with debug assertions; `DamagedFilesParity 400 77` | the same |
| P11 | `Footprint::new` with a distance of zero between its points never ended and took all memory; again only the bridge refused it. Now an error, as for more than 4 million points on an edge. | a step of 0 or 1e-300 | none: Orekit has the same fault |
| P12 | **Control in frames that are pushed but do not turn: zeros of the wrong sign.** The rates of the adjoint variables of the velocity were 0.0 for -0.0 and the other way round, because the push was turned to the axes of the frame without its derivatives, which are zeros of both signs in Orekit. The same partial derivatives go into the matrices of motion with absolute coordinates. | `ControlParity 800 seed=1`: 57 values in 44,800 states | `ControlParity`, frame "pushed" (25 differ in `ControlParity 40`) |
| P13 | Lambert's problem with a negative time and a position of 1e100 m or more, where the time in Orekit's units vanishes: a number of revolutions that is too large was reported as a search that fails. Numbers of revolutions beyond 31 bits were counted further than Orekit does. | `LambertParity 30000 -Dorekit.odd=true`, case 959 | the same |
| P14 | **Delays in the troposphere with derivatives for orbit determination: zeros of the wrong sign** among the derivatives by numbers that a delay does not depend on, with the mapping functions by Chao and some others, and in Vienna models without gradients. The comparison knew and did not count them (C4). | `DelayPartialsParity 4000` without the rule: 2,036 of 32,000 values for Chao | `DelayPartialsParity` |
| P15 | An antenna file with `NaN` for the seconds in `VALID FROM` or `VALID UNTIL` was refused, though Orekit reads it, as the readers of all other files here do. Such an antenna is valid from after all dates, or without end. | `DamagedFilesParity 400 906 -Ddamaged.numbers=true`, antenna file 66 | `DamagedFilesParity`, "a date without seconds" |
| P16 | **Events with derivatives in time: other times between the checks, and so other last digits of the event and all that follows.** Orekit divides the time left by the longest interval as a number with derivatives, and for first and second derivatives that is a product with the inverse: 240 s are 4 times 60 s there, but 5 times in the port, which divided plain numbers. In a flight across the edge of the Earth's shadow the event moved by 5e-12 s, the positions by 2e-9 m and their derivatives by 1e-9 of their size. | `FieldForceParity seed=2`, "sunlight with a cone in a propagation, second derivative", 17 of 432 values | unit test `checks_are_counted_as_numbers_with_derivatives`; the usual series do not show it |
| P17 | **The stack overflowed and the process ended (SIGSEGV)** in propagations with many derivatives, with laws that follow each other in frames that hang on moving frames, on a thread of Java with its usual stack of 1 MB. Changes of frame with derivatives, up to 10 kB each, were handed over by value: a frame that hangs on another took up to 265 kB more in the quick build, a law that asks another about 41 kB. Now the functions that go on to another frame or law keep them on the heap and compute in functions of their own (`src/frames/heap.rs`). See "Stack" below. | `FieldSwitchingParity 12 seed=2`: exit status 139 in each of 4 runs, after "6 parameters"; quick build | unit tests `a_chain_of_frames_needs_little_stack` and `a_chain_of_laws_needs_little_stack`; `FieldSwitchingParity 12 seed=2` |
| P18 | **A state without a velocity where Orekit has an error.** The way between two dates that a propagator with derivatives left behind, made from an ephemeris with a law in local axes and asked far outside the dates of its orbits: Orekit works out the attitude by the law of the ephemeris whenever the new propagator asks for the path, and refuses the orbit there, whose semi-major axis is below zero. The port asked only the law of the new propagator, and gave a state with a position and NaN for the velocity. | `FieldPropagatorParity 19 seed=4`, second derivative with 6 parameters, case 16 | the same |
| P19 | **Events after a new state beyond the end of the propagation.** A detector that shifts its events can hand its handler a state later than the target, and a new state made from it starts there. Orekit's filter that asks for a condition then looks anew in which direction the target lies and goes on at the other end of its history, and check intervals follow the time left. The port did both only with derivatives; without them it missed the next event or told another one. | `PropagatorEventParity 4000 28 NUMERICAL -Dcase=2737` | the same |
| P20 | **A position where Orekit never ends.** The ephemeris of a numerical propagation whose last step is as short as a rounding error has only the state at the end of that step. Asked, with detectors, for a date inside it, Orekit goes back and forth between the two dates for ever, as in F183; the port gave the state of the other date. Now an error. | `PropagatorEventParity 4000 30 NUMERICAL -Dcase=1290` | the same |
| P21 | **No error for a law that fails where no detector looks at the attitude.** Orekit makes the attitude for all detectors. At an orbit 1e44 m away the acceleration cannot be found ("matrix is singular"), and so yaw steering has none; the port left the attitude out and went on. | `PropagatorEventParity 4000 32 NUMERICAL -Dcase=1515` | the same |
| P22 | **The attitude by the wrong law after a new state.** The way between two dates that a propagator for navigation satellites with derivatives left behind, given another law and then a new state: Orekit hands the state on to the original propagator, whose initial state gets the attitude by its own law. The port took the law of the part. | `FieldGnssPropagatorParity 40`, 20 parameters, case 25: 210 of 582,958 values; the usual 100 cases do not show it | the same |
| P23 | **Dates in UTC before a leap-second history of a single entry.** Orekit applies such an entry also to all dates before it. The port did so from instants to UTC, but not from dates in UTC to instants, where it took an offset of zero. Histories of two or more entries are not affected. | `DataSetParity 1000 2004913 seed=101`: a damaged `tai-utc.dat` with only the line of 1961, and space weather with a day of 1957; the interpolated flux differs in the 12th digit | `TimeFilesParity`, "dates with few leap seconds" (4 of 20 cases differed), which also has the deliberate error; unit test `a_history_of_one_entry_holds_before_it_both_ways` |
| P24 | **A Kalman filter that goes on with an orbit that is no number.** Where a correction makes the orbit one that cannot be measured any more, Orekit ends with an exception in the same step ("unable to compute hyperbolic eccentric anomaly" for a turn-around range). The extended and the unscented filter, also those over builders, gave that orbit back without an error, with a corrected measurement that is no number, and failed only at the next measurement; the filter for mean elements was right. They give the error at once now, and the filters for numerical propagation stay as they were before the measurement. | `EstimationParity seed=101`, third part, case 4: one value in each of the two filters, the mass | `EstimationParity` has the case now; it also has the deliberate errors |
| P25 | **One-way measurements from a station or a satellite on a known path, for an orbit that is no number.** Orekit also moves the state of the satellite to the arrival of the signal, and fails there. The port leaves that out for a minute or less, which no orbit is too far for, but one that is no number is; and with derivatives from a station it never looked. It gave values that are no numbers instead of none. | `EstimationParity seed=101` with the measurements of P24: 76 values, all of `OneWayGNSSPhase` | `EstimationParity`, 32 cases of two-body motion with such a measurement: 1,785 values differed; it also has the deliberate errors |

### Stack (P17)

What one more frame of a chain takes, where each is found by a change of frame through the one before it. Bytes: the unit tests, without optimization, second derivatives for 20 parameters. Frames that fit: a thread of Java with the usual
1 MB, quick build, second derivatives for 6 parameters; with 20 parameters alone they are the same to within 10 %. Orekit then throws a `StackOverflowError`, the port ends the process.

| A frame that | bytes before | now | frames that fit before | now | in Orekit |
|---|---|---|---|---|---|
| follows an orbit in another frame (`LocalOrbitalFrame`) | 442,048 | 6,736 | 11 | 432 | 1,152 |
| sits at the origin of another (`FrameAdapter`) | 344,768 | 6,000 | 12 | 448 | 1,504 |
| turns as another one | 225,664 | 3,632 | 18 | 528 | not measured |
| is interpolated between samples of another | 178,576 | 5,856 | 26 | 320 | not measured |
| is shifted from samples of another | 256,992 | 8,480 | 19 | 248 | not measured |

- **So chains of more than 250 to 530 frames still overflow**, and end the process as before. Without derivatives, where nothing was changed, it is at about 280 frames that follow an orbit. A law that asks another takes 3 to 20 kB more
  without optimization; it was about 41 kB with it.
- **Other chains**: 182 of the 186 comparisons once more with half the usual stack (`-Xss512k`) and a sixteenth of the cases, each for 200 s at most; most of the 23 that did not end in that time again with fewer cases. Ten needed more. Six of
  them because the function of the bridge that follows a propagator with derivatives took 380 kB for itself; it now has the propagators on the heap. Covariances with 20 parameters fit since their orbits are there too. Three still
  need more, all with matrices of partial derivatives and without recursion, so that no input makes them deeper by itself: `AllParametersParity` 525 kB, `PropagatorMatricesParity` and `PropagatorEquationsParity` **between 700 and
  800 kB, which is the least room that was found**. The rest of 1 MB is there for some 60 frames without derivatives that hang on each other. `UnitsParity` fails with half the stack because Orekit itself overflows at 1000 parentheses.
- **The full build** (measured later, at `9c16503`) takes other amounts than the quick one, where all of the above was measured: there `FieldSwitchingParity` with second derivatives for 6 parameters still ended with SIGSEGV. The place of a
  body looked for through axes that hang on places of other bodies took 250 kB at each of three levels (`src/bodies/field.rs`); these changes of frame are on the heap now too. The machine code says how much each function takes and which
  it calls: the deepest way through these calls, as far as it can be seen without calls through pointers, went from 1125 to 839 kB (matrices of a kept orbit with an Adams method), and no function that calls itself again takes more than 100 kB in a loop.
- **Threads**: those that the library starts have the 2 MB of Rust and do the same work as the calling thread, which has less. A thread of Java with less than 1 MB can still be too small.
- **Time**: the native calls of three comparisons alone, before and after, the best of seven for each and of one to two runs, quick build: `FieldAttitudeParity 25` 562 and 556 ms, `FieldPropagatorParity 30` 1,514 and 1,480 ms, `FieldSwitchingParity 2`
  9,639 and 9,669 ms. By types of numbers it is between 21 % less and 16 % more, in both directions for the same type, as is usual between two quick builds. Propagations without derivatives do not use this code.

## Faults of the comparisons and documents

| No. | Fault | State |
|---|---|---|
| C1 | `DamagedFilesParity` with `-Ddamaged.numbers=true` ran out of memory in series 902: a negative `INTERVAL` makes `bundleByDates` endless in Orekit like a missing one (F475), which the comparison did not know. | fixed |
| C2 | `RelativeMotionParity` never saw P6, since `src/ffi/relative.rs` checked the arguments itself. The checks are in the library now. A search of `src/ffi` for other functions that refuse a number themselves (`if .. < .. { return`) found only limits of the bridge itself and P11. | fixed |
| C3 | The README said that the client for casters and delays by the electron content of IGS messages are missing, though both are ported and compared, and that the interfaces with derivatives for control are. | fixed |
| C4 | `DelayPartialsParity` added 0.0 to both sides, which hides the sign of zeros; no document said so. | the rule is gone, see P14 |
| C5 | **`ForcePartialsParity`, and with it the partial derivatives in `ForceParametersParity` and `AllParametersParity`, do not count zeros of the other sign.** The README says "bit-identical unless stated otherwise" and nothing stated this. With `ForcePartialsParity 300` 33,828 of 129,300 values are such zeros for the de Sitter precession alone. The port leaves out products with derivatives that are always zero; to have all signs, each force would have to do every operation of Orekit, which is a large change. | open in the port; the comparison counts and shows them now, and the README says it |
| C6 | `ForcedShiftParity` does not see the sign of zeros in positions alone: the port gives them without the change to the same frame that Orekit makes. With 200 cases these are 4 of 12,600 values, in one orbit in the plane of the equator. | left as it is, since the comparison says so |
| C7 | `CalendarParity` left out exact times without a digit, which Orekit reads as zero and the port refused. | fixed: `TimeOffset::parse_any` reads them as Orekit does |
| C8 | "takes well under a minute" (PORTING, for a comparison) and "rebuild in seconds" (README and PORTING, for `tools/quick.sh`) are not so with four cores: comparisons took up to 23 minutes with others beside them, quick builds 5 to 15 minutes. | corrected |
| C9 | `DataPlacesParity` ended with a `NumberFormatException` of Orekit for a damaged file in a list of paths (series 1). The same error counts as "Orekit breaks off" elsewhere in it, but there the port was not even run. | fixed: it goes on, and the port has to come to an end in these cases |
| C10 | `DelayPartialsParity` and `FieldIonosphereParity` end with a `NullPointerException` in series whose random IGS message has a number that means "no data" (F113; `DelayPartialsParity 2500 seed=2`). | fixed: they draw another message |
| C11 | `FieldDsstPropagatorParity` gave the port the Sun and the Moon for 40 days only. In series 2 events shift the state of a satellite again and again, back to December 2014, where Orekit goes on and the port had nothing: 59,871 of 110,266 values "differ" (`FieldDsstPropagatorParity 10 seed=2`, first derivative, case 6). Now it has them for ten years before and after, and all values agree. | fixed |
| C12 | `seed=N` did nothing in `PropagatorParity` and all comparisons that use its world (`PropagatorEventParity`, `PropagatorMatricesParity`, `PropagatorEquationsParity`, `PropagatorDataParity`, `StepHandlerParity`, `IntervalParity`, `ReuseParity`, and `IntegratorParity` without its builders), in `TogetherParity`, `OtherFramesParity`, `MeanEventsParity`, `MeanForcesParity` and `FieldEncounterParity`, or only in a part of them: they took their numbers from the series alone. Runs with other seeds repeated the usual cases, as `PropagatorParity 300 seed=7` and `PropagatorMatricesParity 30 32 seed=7` in `docs/CORRECTNESS-REVIEW.md` did. `PropagatorBuilderParity` always took notice of the seed. | fixed: all random numbers come from `Seeds.random`, and `tools/compare_far_table.py ... check` tells which comparisons count the same with every seed |
| C13 | `DataPlacesParity` ended with an `OutOfMemoryError` in one of its first runs with the 1 GB that `tools/parity.sh` gives: a damaged `.Z` file made Orekit ask for a table of gigabytes (NEW-1). It depends on which threads run at the same time. | fixed: it goes on, runs the port there too and counts how often Orekit breaks off; the `Data` comparisons get 3 GB |
| C14 | `FrameTreeParity 66` and `FrameTreeParity 400` failed at 1 of 4,147 and 2 of 25,040 cases of "names and places of moving frames": for an orbit in a frame that is not inertial and whose transform cannot be found either, since the orbit that carries it is hyperbolic, Orekit complains about the transform and the port about the frame. The comparison knew that Orekit looks at the transform first, but only for errors of Hipparchus. | fixed: where the transform alone fails in Orekit, the port must refuse the orbit, and the reasons are not compared |
| C15 | `FieldSwitchingParity` with its usual numbers never ended: in case 42 of the last kind of numbers (second derivatives with 6 parameters) an `AttitudesSwitcher` has two events that are the same apside, which set the derivatives back in turns (F351). Orekit then takes steps of 5.7e-14 s, 11,000 of them in 150 s, and the port does the same. | fixed: Orekit goes first and is stopped after 2000 steps; such a case is counted as "never ends" and not among the values. Cases that reach their end take at most 136 steps. `-Dcase=N -Dof="kind of numbers"` compares one case alone |
| C16 | `DataParity seed=102` failed at 5 of 2,001 sets of Earth orientation ("there is no file with leap seconds"). Where Orekit skips lines of a compressed file with leap seconds, the comparison takes them out and compresses the file again, and with this seed it did so twice in a row. The last line had no end any more and was joined to the first one of the copy, which the port refuses. No value differed. | fixed: the file is compressed once |
| C17 | `RinexWriterParity` leaves out files with a week number beyond 1,000,000, which the port refuses (see `docs/PORTING.md`), but looked for it in the message of Orekit, which moves a negative one by whole cycles until it looks usual. `RinexWriterParity seed=102`, damaged file 229: week −20,152,722. The file now gets a usual week in that line, and both sides must then do the same with it. | fixed |

## Known differences with strange numbers

With `-Dorekit.odd=true` some comparisons fail for reasons that were looked at and judged to be no fault of the port. They need inputs that are infinite, not a number, or beyond about 1e150:

- Both sides have no usable result but not the same one: NaN against an infinity after an overflow (clocks, `CollisionParity` with a satellite at 1.8e308 m, a line whose direction is too long to be squared, where Orekit refuses and
  the port gives NaN). A two-line element with an infinite mean motion shows "inf" where Java writes "∞".
- Derivatives next to infinite slopes: products with a derivative that is always zero are left out in the port, so a derivative can be a number, 0 or infinite where Orekit has NaN (`DelayPartialsParity`, 1 to 44 of 24,000 values for each model).
- The port refuses the whole question where Orekit gives a part: signals to a second mover without a position give nothing, where Orekit has the first delay.
- IONEX maps at such places: 0.0 where Orekit throws "cannot normalize a zero norm vector" (38 of 20,000).
- Some comparisons stop in Java, as Orekit itself throws an error that they do not expect: `AirDensityParity`, `EarthModelsParity`, `DisplacementParity`, `RelativeMotionParity`, `FieldGroundParity`, and NeQuick in `DelayPartialsParity`
  (`ArrayIndexOutOfBoundsException` in `ModipGrid`). They say nothing about what comes after.

## What the comparisons leave out, counted

| Rule | Where | How many |
|---|---|---|
| "take too long": more than so many events, impulses or steps in Orekit. The port is not asked for these. | `PropagatorEventParity 300 13` | 63 of 2,700 propagators of nine kinds: 22 of 300 with two-line elements, 16 with two bodies, 11 with Eckstein-Hechler, at most 7 for the others |
| the same | `PropagatorParity 300 13` | 15 of 4,200, 12 of them numerical |
| "only up to a failure of Orekit" | `PropagatorEventParity 300 13` | 12, all navigation messages |
| | `PropagatorParity 300 13` | 25 of 4,200: 9 navigation, 7 numerical, 4 mean elements, 3 free motion, 2 stored |
| "calls refused by both": the reason is not compared | `PropagatorParity 300 13` | 2,935 calls |
| propagations that fail in both | `AttitudeFlightsParity`, laws of one's own after each other | 108 of 200; 59 to 84 of 200 for the other sets there |
| objects in different inertial frames | `CollisionParity` | 176 of 2,039 messages; 327 more are refused by both |
| "Orekit breaks off with ..." | `DataPlacesParity` | 68 of 5,000 places, 11 of 10,000 with damaged files. Rust was not run there before; now it is, and must come to an end |
| states that are not numbers | `CovarianceParity` | 42 of 1,200 cases are refused by Orekit with two bodies, 33 of 776 with Brouwer-Lyddane |

None of these rules hid a difference in a case that was looked at. The largest blind spot is that a failure on both sides counts as the same whatever its reason.

## What was tried

Five and a half hours, about 340 runs, often four at the same time. "Passes" means that no value differs.

- **All comparisons in other series.** Series 1 with the usual number of cases for the first 30 in alphabetical order, then series 2 and 3 with an eighth of it for the others. Differences: P1, P12 and P16, the crash P17, and C9
  and C10. All others pass, or passed as far as they came in the time given (10 minutes): `AllParametersParity`, `EstimationParity`, `FlightMatricesParity`, `ForceEstimationParity`, `ForceFitParity`, `FrameFitParity`,
  `FreePartialsParity`, `OtherFramesParity`, `ShortPeriodParity` and `DataSetParity`.
- **Propagators**, 300 cases for each kind: `PropagatorParity` in series 13, 27, 37, 47 and 5007, `PropagatorMatricesParity` in 13, 27 and 47, `PropagatorEquationsParity` and `PropagatorDataParity` in 13, 27 and 37,
  `StepHandlerParity` in 13 and 27, `PropagatorEventParity` in 27 and most kinds of 13 and 37. **Nothing was found.** `TogetherParity 200` in 3 series: nothing.
- **Damaged files**, with bytes and with numbers changed: series 77 and 901 to 912, up to 1500 of each kind. P9, P10, P15 and C1; the last six series pass.
- **Hostile numbers**: `HostileParity` (P2, P5, P8, P9) and `-Dorekit.odd=true` in the shapes, atmospheres, tropospheres, ionospheres, magnetic fields, signals, Lambert's problem (P13), initial orbits and collisions (nothing).
- **Overflow checks and debug assertions**: 42 comparisons with fewer cases, among them files, messages, estimation, mean elements, tides, tessellation, events and any propagator. After P8 and P10 **no panic and no overflow**.
- **Without the AVX2 copies** (`x86-64`, portable): `MathParity`, `HostileParity`, SGP4, Kepler's equation, analytical models, atmospheres, elements, frames, tides, ionospheres, SP3, geometry, displacements, forces and partial
  derivatives. **Nothing was found.**
- **Rust**: the bridge for null pointers (P10) and for checks that hide faults of the library (C2), sizes that come from files or arguments (P4, P11), shared state between calls (P2). All 273 unit tests pass.
- `tools/check-small-errors.sh`: all errors still find their text; 5 were adapted, and 14 are new, for P1, P2, P4 to P9 and P12 to P15 and for C7. Each of these is caught, and without it the comparison passes.
  P3 has none, since its comparison also has a known difference with strange numbers, and P10, P11 and P16 none, since no quick comparison shows them.

## Not reached

- The full release build and the other x86-64 levels: everything here ran with quick builds, the figures for the stack too.
- `UpstreamFindings` as a whole, NTRIP against real casters, and other machines.
- Most of "Code without results" in PORTING.md. Read were the lines of `LambertSolver`, `TimeOffset` and `NRLMSISE00`, of which only the reading of times without a digit was another (C7).
- Series with the full number of cases for the comparisons after the first 30, and series beyond the first three for estimation. P7, P12 and P16 showed only with other series or numbers of cases, so more of them may find more.
