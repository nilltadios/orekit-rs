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
  kinds of company become more fields of `Along`, which has a default, and change no signature. Orekit's `StepHandlerMultiplexer` is `Handlers`, a handler made of others that can come and go also while a propagation runs.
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
  two-line elements, navigation satellites, with or without small effects), SBAS, GLONASS, Intelsat, and all that is stored, since Orekit's `Ephemeris` and `IntegratedEphemeris` are analytical propagators as well. `F` is a type
  parameter, so nothing inside is a dynamic call. For many satellites and dates, `states` is one call for each satellite, and `Flight::states`, `tle::propagate_grid` and the like need no interface at all.
- **Integrated** ones are one loop too (`Integrated<D>`) for every `Dynamics`: `Numerical`, `Coasting` (no central body), `Averaging` (mean elements) and `FromMessage` (numerical GLONASS). Such a one gets a `Leg`, from a state to a date, and
  gives back where that ended. The loop has what they share: first to the start of the span, where impulses rest and detectors do not look, then to its end, and which state is the initial one then (`stays` is `setResetAtEnd(false)`).
  Handlers hang into the integrator as a `Problem` around the `Problem` that is there (`Observed`), which hands each accepted step on, cut at the events. Without handlers and events it is not there, so that costs nothing.
- **What a propagation leaves behind** is `ephemeris`: a propagator with a span of dates (`Bounded`) that owns its steps and borrows only the world. Orekit's is tied to the propagator that made it. Integrated propagators keep their steps only if `keep` says so.
  Its law and numbers are those of the moment when it is asked for (NEW-8).
  Where an event changed the state there are two states at one date, and Orekit gives the one that is nearer to what it was asked before. The formula keeps that place (`Memory`), and the search for events notes with each date which
  state it got, so that it can leave out questions that Orekit asks and still see the same.
  Tables and flights of `stored` (`Listed`), several such propagators one after the other (`Joined`) and any propagator with small effects (`Adapted`) are formulas as well. Copies of a joined or adapted propagator share its parts, as in Orekit.

How the four kinds fit, which is what the trait was checked against before it was built: two-line elements know their initial state from their own date, cannot take another orbit and are asked at any date in any order; numerical
propagation goes from its initial state, moves it to the end, and may first have to go to the start of the span; mean elements do the same with an initial state that is osculating or mean and states that need the short-period
terms of their step; a stored orbit has a first and a last date, refuses new states and fails outside. All four can say all of the trait, and none needs more.

What follows on this: a builder makes a `Box<dyn Propagator<'a> + 'a>` or a type of its own from numbers, since a propagator is made from plain data; and propagators with derivatives are a second trait of the same form with a state of
`T: Scalar`, as nothing here says that numbers are `f64` but `State` itself.

### Matrices, numbers beside the motion, and the ephemerides that keep them

What Orekit has, what the port has without the interface, and what stands behind it.

| Orekit | in the port alone | behind the interface |
| --- | --- | --- |
| `AdditionalDerivativesProvider`, `CombinedDerivatives`: several of them, those that wait (`yields`), increments of the main rates | equations of the user for mean elements alone (`dsst::propagate_with_equations`) | `Equations`, given with `integrate` |
| what an event and a new state do to such numbers, which step handlers and detectors see | nothing | the same |
| `IntegratedEphemeris` with unmanaged, computed and integrated numbers and their rates | nothing | `Kept`, which has them beside its steps |
| `setupMatricesComputation`, `MatricesHarvester` | nothing | `matrices` gives a `Harvester` |
| `clearMatricesComputation` | nothing | left out: a new propagator does the same, and after it Orekit's columns do not change any more (NEW-17) |
| `NumericalPropagationHarvester`, also without a central body | `propagation::partials` | the same derivatives, integrated as numbers beside the motion |
| `ExtendedStateTransitionMatrixGenerator` with the mass, columns for the dates of manoeuvres | nothing | left out |
| `DSSTHarvester` | `dsst::propagate_with_partials` | the same derivatives, as above |
| `AbstractAnalyticalMatricesHarvester` (Kepler, Brouwer-Lyddane, Eckstein-Hechler, TLE, GNSS) | `analytical::partials`, `analytical::flight::matrices`, `tle::partials`, `gnss::partials` | the same functions, as numbers that are computed |
| matrices from `IntegratedEphemeris`, `Ephemeris`, `AggregateBoundedPropagator` | nothing | read from their states like other numbers; none of them computes any |
| `Field...`, `PropagatorsParallelizer`, orbit determination | in part | left out |

Numbers beside the motion are one row that follows the seven of the motion in the same steps (`propagation/observed/load.rs`); the motion alone decides about these. The row has one of three sizes, so that the
integrator stays a loop over a fixed number of values, and without such numbers it is the one of before. A matrix is such a row too. Its rates need the derivatives of the forces at the same point, which the motion
hands over as a `Flow`; a motion that nobody asks for them (`Varied` or not) does not compute them. At the edge of a shadow it hands over a `Jump`.

What a state is can depend on what was asked for before. An ephemeris remembers which step it looked at last, and where two steps meet that decides which one it takes, so propagators by formula that can hold such a
search (`Formula::SEARCHES`) ask for the end once more after the handlers. Mean elements keep the truncation of the gravity models from the latest orbit that was converted, and the derivatives that of the first one (NEW-20).
Equations that fail at the start do so before detectors hear of the propagation, and their first rates are kept for the integrator.

A matrix by formula is computed for each state. What reads it and what puts it into the states share one memory of the latest date, since Orekit's do. For navigation satellites Orekit
makes a Keplerian orbit of the numbers with derivatives, and for some extreme hyperbolas it finds none, although it finds one for plain numbers (`has_orbit` in `gnss/partials.rs`).
A new state whose attitude fails leaves them with new elements but the old initial state, and the matrices follow the latter (`former` in `propagator/formula.rs`).

With matrices the forces turn the satellite by themselves, because their derivatives need that. An impulse that has no attitude of its own (`Impulse::own`) still takes it from the law of the propagator, which computes it together
with its rate and so rounds it differently (`Motion::aside`).

What the numbers beside the motion show after a failure depends on where Orekit fails. What was wrong first counts: later evaluations of the derivatives give no numbers at once, and once a detector has failed no other one is
asked. `Fault` in `propagation/mod.rs` tells whether a force had no answer at a state that there was, or there was no state or attitude; only after the latter does the attitude of NEW-18 stay behind. A force with no answer (air
below the lowest altitude of a model, a satellite inside a body that hides the Sun) is not the same as one that gives no number (a cone below the surface, an attitude that is none): with the latter Orekit goes on to a state that
is no number, after the first trial of a step size also at a date that is none, and then the law decides (`Common::fails_nowhere`). Orekit makes the state, and with it the attitude, before it asks any force, so a law that has no answer comes before a force that has none (`Motion::fault_at`), and it is asked with the elements as they are, also where some are no numbers (`Orbit::unseen`). An attitude that is no number is no failure by itself; the next state fails only where Kepler's equation is solved, by the elements or by the law. A table of attitudes gives no numbers for a date that is none.
For Keplerian elements with a mean anomaly the equation is that of a hyperbola only with an eccentricity above one, so one that is no number fails nowhere. Axes along finite vectors whose products are infinite are refused like axes along vectors without a length (`span` in `attitude/moving.rs`). So are axes along a velocity of zero, which an orbit has whose size is infinite.
With a mean angle that is no number, Orekit looks for the solution of Kepler's equation after the law has turned the satellite and before it asks any force, so that is a failure after the state. The search for events ends as soon as one function has failed, also if no sign has changed (`propagation/events.rs`).
What is beside the motion is still asked at the last state before one that must fail (`Motion::foreseen`), because an equation or a number that fails there fails first.
A law that looks at the satellite then moves the orbit to that date first, which fails for all variables but Keplerian elements (`Orbit::moves_to`).
With mean elements a new state keeps the short-period terms of all steps before it, and Orekit chooses among them by the date. A new state can lie before the start, so all are kept as soon as anything can change the orbit (`Terms::keep`).
The comparison ends a case where Orekit's own way on cannot be told from outside: an attitude that fails with derivatives of its own, or while a detector is evaluated that does not need it, states farther than 1e40 m
or right in the centre without an attitude, and laws that fail on a way shorter than two nanoseconds that is asked far outside of itself. A propagation that never ends in Orekit is left out.
Beyond a last step without length, a kept way has only the state at its end, and Orekit goes on for ever unless a detector stops it before; the port does the same and refuses the end. Reading matrices of mean elements before the first
propagation (`Harvester::renew`) decides how many terms count for other bodies, as a propagation does.

Not there yet either: several satellites side by side (`PropagatorsParallelizer`). That needs `restrictStep` for steps that are integrated, where Orekit turns states into elements and back, which alters bits.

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
