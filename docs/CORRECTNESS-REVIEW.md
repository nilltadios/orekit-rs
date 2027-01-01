# Numerical correctness review

The commands with `tools/java.sh` and `tools/parity.sh` belong to the former Java bridge; `docs/PURE-RUST.md` names the last commit that has it.

I started from `28e9d2aaecce9cd2daf8105ae83bbab3f568d236`. The reference was Orekit 14.1-SNAPSHOT at `456fa3608379ef47a5b0fd3ca374c3d8c0531a70`, Hipparchus 5.0 and orekit-data at `fb5f0279320aacd8015780a7fda6f7f765a5ed4f`.
I used the prepared source archive and compiled classes, JDK 25, and the quick profile on x86-64 Linux. I left the reference libraries, frames and attitude laws unchanged.

Seven fixes are in the port and one in the comparison. Three public API differences remain open. I also reproduced one documented ephemeris difference. That accounts for the one failing standalone comparison. The final source revision was `bf222286b08d59a33eaaa06fe55481870edc3657`. The Rust code has been unchanged since `48cc4e68`.

## Differences

The table gives the results **before** each fix. Source lines refer to the starting revision unless marked otherwise. Java paths start at `src/main/java/org/orekit/`. In the reproduction column, run a Java class with `tools/java.sh` and a Rust test with `tools/cargo.sh test --lib` followed by its name. Set `OREKIT_RS_PROFILE=quick` for the build and the Java runs.

| ID | Result and reproduction | Cause | State |
|---|---|---|---|
| H1 | **CRD humidity changes with query order.** In `CrdHistoryParity`, the second and third queries give NaN in Java and 80.0 in Rust. `UpstreamFindings crdHumidity` isolates the Java behavior. | `files/ilrs/CRD.java:239–240,1384–1387,1423–1427` reuses the previous pair through its upper endpoint. The missing humidity still enters with zero weight. `src/crd.rs:251–260` searched anew every time. `CrdParity.java:72` also obtained a fresh Java reader on each call. | **Fixed** in `48cc4e68`. The port now copies this Orekit bug with a retained `Pass::meteo()` reader. `weather_at` still matches a fresh reader. |
| H2 | **False convergence with a NaN change.** `non_finite_change_does_not_mean_convergence` changes a single scaled unknown from 0 to NaN with a zero threshold. Java distance NaN, converged false. Rust distance 0, converged true. | `estimation/leastsquares/BatchLSEstimator.java:263–265` uses Hipparchus `ArrayRealVector.java:558`. `src/estimation/batch.rs:80` took a maximum that discarded NaN. | **Fixed** port error in `3b146424`. Reproduced at the convergence check. |
| H3 | **A missing component costs zero.** `largest_component_includes_nan` with (NaN, 0, 0) gives NaN in Java and 0.0 in Rust for the infinity norm. | `forces/maneuvers/Control3DVectorCostType.java:81` calls Hipparchus `Vector3D.java:268`. `src/propagation/maneuvers.rs:29` discarded NaN in the maximum. | **Fixed** port error in `0aedc374`. Checked the cost itself. |
| H4 | **A NaN date selects a value.** `unknown_date_is_beyond_the_known_span` and `unknown_field_date_is_beyond_the_known_span` give Java `EXPUNGED_SPAN`, Rust `Some(1)`. | `utils/TimeSpanMap.java:420` and `utils/FieldTimeSpanMap.java:476` check against future infinity. NaN sorts later there. `src/time/timeline.rs:51` and `src/time/spans.rs:26` used the stored pair's order. | **Fixed** port error in `21335b1c`. Both checked lookups now return `None`. |
| H5 | **The builder comparison crashes on a state-dependent impulse.** Run `JAVA_OPTS=-Dcase=21 tools/java.sh PropagatorBuilderParity 22 52 KEPLER BURNS seed=7`. Java threw a null pointer exception before the Rust call. There were zero values to compare. | In the bridge, `PropagatorParity.java:1080` enables this mode for series 40 through 4999. `PropagatorBuilderParity.java:238,248` passed a null orbit to `ImpulseParity.java:119` and `AimParity.java:41`, and used a constant impulse in Java. Rust takes the encoded effect in `src/ffi/builders.rs:261`. | **Fixed** comparison error in `08b8f898`. Use the builder's reference orbit to choose a target and the same impulse provider on both sides. All 1,351 values in case 21 now match. |
| H6 | **The public time order differs for special values.** Compare NaN to zero and the largest finite second to positive infinity as below. Java gives +1 and −1. Rust gives Less and Greater. | `time/TimeOffset.java:913–934` branches on finiteness. `src/time/offset.rs:10–12` derives order from the seconds and attoseconds, including the negative markers. `Epoch` inherits it. | **Open** port difference. Changing the global order affects every sorted collection and search. Java gives 0 for the reverse comparison at the largest second. A Rust total order cannot satisfy both directions. |
| H7 | **Large integer multiplication succeeds only in Rust.** Multiply one billion seconds by one billion. Java throws `OVERFLOW_IN_MULTIPLICATION`. Rust gives exactly 1000000000000000000 seconds. | `time/TimeOffset.java:572–590` rejects two nonzero high parts. `src/time/offset.rs:62–73` has separate public arithmetic and internal checked arithmetic. | **Open** public API difference. Matching the Java error would require deciding how the infallible public method and its callers should report failure. |
| H8 | **Calendar fields at the earliest day.** On J2000 day −2147483648, both give −5877490-03-03. Java throws for both day of year and calendar week. Rust gives 62 and 10 in the quick profile. The checked build panics on week. | `time/DateComponents.java:276–278,520–522,541–542,561–562` validates the previous December 31 and current January 1. Both are out of range. `src/time/calendar.rs:83–91,101–103` uses their wrapped day numbers. | **Open** port difference. Both methods return plain integers. A checked interface is needed to express the two errors. F298 covers an infinite field date. This test uses a finite calendar day. |
| H9 | **Nearest second overflows in a checked build.** `closest_second_wraps_as_in_orekit` uses 9223372036854775807 s plus 500000000000000001 attoseconds. Java gives −9.223372036854776E18, Rust panicked. | `time/TimeOffset.java:732–739` increments a long. `src/time/offset.rs:45` used ordinary addition. | **Fixed** port error in `27d41bf8`. |
| H10 | **Whole seconds overflow at the tie.** `seconds_wrap_at_half_a_second` uses the same second plus exactly half a second. Java gives −9223372036854775808, Rust panicked. | `time/TimeOffset.java:663–664` rounds up at equality. `src/time/unit.rs:38` added one without explicit wrapping. | **Fixed** port error in `e6adc849`. |
| H11 | **Weekday overflows at the end of the calendar.** `last_day_of_week` asks for J2000 day 2147483647. Java gives 3, Rust panicked. | `time/DateComponents.java:551–553` adds six with integer wraparound before taking the remainder. `src/time/calendar.rs:114` used ordinary addition. | **Fixed** port error in `b90941de`. H9–H11 already wrapped in optimized builds with overflow checks off. |
| H12 | **Mars x after a previous query.** Run `tools/java.sh EphemerisHistory`. On 23 April 2003 at 00:00 TDB, Java gives 8.040851202056656E10 m after 1 April, Rust gives 8.040851202056657E10 m. Asked for 23 April first, both give the latter. | `bodies/JPLEphemeridesLoader.java:1115` takes the first cached neighbor. `src/bodies.rs:59–64,216–217` uses the loaded piece starts and adjusts the end of a file. | **Stated difference** F441 in `UPSTREAM-FINDINGS.md`. Left unchanged. The standalone comparison deliberately reports the mismatch and exits 1. |

### Small reproductions

For H1, use humidity records at 0, 10 and 20 seconds with values missing, 80 and 90. Ask the same reader for 5, 10, 10, 15 and 10 seconds. Java gives NaN, NaN, NaN, 85 and 80. Looking up each date independently gives NaN, 80, 80, 85 and 80. I also checked all fields and rewritten records from the fresh-reader comparison. The failing experiment used the old Rust call at each date. To repeat it in the new test, change the last argument of the second `RustCrd.text` call from `true` to `false`.

For H2 and H3, the Java expressions below call the reference operations directly. The corresponding Rust tests exercise the actual port functions.

```java
import org.hipparchus.linear.ArrayRealVector;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.orekit.forces.maneuvers.Control3DVectorCostType;

var now = new ArrayRealVector(new double[]{Double.NaN});
double distance = now.getLInfDistance(new ArrayRealVector(new double[]{0}));
System.out.println(distance <= 0);
System.out.println(Control3DVectorCostType.INF_NORM.evaluate(new Vector3D(Double.NaN, 0, 0)));
```

For H4 each of the last two lookups raises `EXPUNGED_SPAN` when evaluated separately.

```java
import org.orekit.time.*;
import org.orekit.utils.*;
import org.hipparchus.util.Binary64Field;

var field = Binary64Field.getInstance();
var map = new TimeSpanMap<>(1);
map.addValidAfter(2, AbsoluteDate.J2000_EPOCH.shiftedBy(1000), false);
var date = new AbsoluteDate(TimeOffset.NaN);
map.get(date);
new FieldTimeSpanMap<>(1, field).get(new FieldAbsoluteDate<>(field, date));
```

For H6 and H7 use these statements in Java and Rust. The last Java operation throws.

```java
import org.orekit.time.TimeOffset;

System.out.println(TimeOffset.NaN.compareTo(TimeOffset.ZERO));
System.out.println(new TimeOffset(Long.MAX_VALUE, 500000000000000001L).compareTo(TimeOffset.POSITIVE_INFINITY));
System.out.println(TimeOffset.POSITIVE_INFINITY.compareTo(new TimeOffset(Long.MAX_VALUE, 500000000000000001L)));
System.out.println(new TimeOffset(1000000000L, 0L).multiply(1000000000L));
```

```rust
use orekit_rs::time::TimeOffset;

println!("{:?}", TimeOffset::NAN.cmp(&TimeOffset::ZERO));
println!("{:?}", TimeOffset::new(i64::MAX, 500000000000000001).cmp(&TimeOffset::POS_INFINITY));
println!("{:?}", TimeOffset::new(1000000000, 0).mul(1000000000));
```

For H8 run each Java getter separately on `var d = new org.orekit.time.DateComponents(Integer.MIN_VALUE);`. The exception from `d.getDayOfYear()` names −5877491-12-31, and the one from `d.getCalendarWeek()` names −5877490-01-01. For Rust use the following.

```rust
let d = orekit_rs::time::Date::from_j2000_day(i32::MIN);
println!("{}", d.day_of_year());
println!("{}", d.week());
```

I also checked the next day, day −2147483282 and day 2147483647. The next day gives the same two Java errors and Rust gives 63 and 10 in quick. The last two pairs match at 63 and 9, then 192 and 27.

For H9–H11 the reference calls are the following.

```java
import org.orekit.time.*;
import java.util.concurrent.TimeUnit;

new TimeOffset(Long.MAX_VALUE, 500000000000000001L).toDouble();
new TimeOffset(Long.MAX_VALUE, 500000000000000000L).getRoundedTime(TimeUnit.SECONDS);
new DateComponents(Integer.MAX_VALUE).getDayOfWeek();
```

## What I ran

Run the classes below with `tools/java.sh`. Where shown, the second numeric argument of a propagator comparison selects a series independently of `seed=N`. I used the existing exact comparisons, including their treatment of NaNs, without adding tolerances or disabling any checks. Counts include status fields and markers when a comparison records them. A pass covers the values the suite reached. Existing limits and expected rejections are listed below.

### Repeated calls and combinations

| Command arguments | Coverage and results |
|---|---|
| `ReuseParity` | 20 scripts with a fixed draw of 7. Each integrates the same orbit 40 times, going forward, repeating dates and going back, then asks for eight states from the saved orbit. A 120 s burn starts at 120 s. The impulse is at 0, 120, 180, 240 or 360 s. Each runs with and without matrices under 60 s Runge–Kutta and adaptive Dormand–Prince 8(5,3) integration. Includes a two-component additional state and velocity in the terrestrial frame. All 2,500 calls completed, with 480 matrix reads and 173,520 matching entries. |
| `PropagatorParity 300 seed=7` | Before and after the fixes, identical totals across 14 kinds in series 0. Of 4,200 requested, 4,185 compared, with 723,676 matching entries. Both refused 2,936 calls. 21 cases reached an Orekit failure. The suite left out 10 numerical, 2 mean and 3 free propagators for running too long. |
| `PropagatorBuilderParity 40 52 KEPLER,NUMERICAL BURNS seed=7` | Before H5, four Kepler cases failed in the comparison. After H5, 40 Kepler and 38 numerical cases, 134,645 matching entries, 43 joint refusals and two numerical cases over the suite limit. Includes 39 copies, 155 completed parameter changes, five impulse additions and 40 engines between dates. |
| `PropagatorBuilderParity 120 51 KEPLER,BROUWER,ECKSTEIN,TLE EVENTS seed=13` | 478 cases, 1,119 events, 245 copies and 26 returns to an earlier builder. All 638,789 entries matched. Both refused 266 calls. One Kepler and one Eckstein–Hechler case exceeded the limit. |
| `PropagatorMatricesParity 30 32 seed=7` | 417 propagators, 232 matrix reads, 169 events, 579,737 entries, 528 joint refusals. Two stored cases and one free case exceeded the suite limit. Identical totals before and after the fixes. |
| `AttitudeFlightsParity 20 9 seed=7` | Before and after, 24 numerical flights with 10 changes of law and 41 manoeuvres, 10 flights without a central body and 12 analytical flights. The groups reported nine failures, six refusals and two failures respectively. No mismatches or cases over the limits. |
| `ParametersParity 20 seed=7` | 2,000 individual cases, 500 dates, 800 lists and 4,000 sequences. All 5,028,377 entries matched. 135 list cases ended when an error broke the association between Orekit parameters. |
| `ForceParametersParity 30 seed=13` | 30 satellites, 14 backward flights, 16 with changed values after parameters were joined. 33,875 matching entries for parameters, accelerations, states and derivatives. Six propagations failed on both sides and one refusal was common to both. |
| `EstimationParity 1 1 seed=7` | Five two-body fits with 60 iterations, extended and unscented filters, smoothing and other stopping rules. 27,377 matching entries. The suite reported 10,229 missing values and five exceptions in the last group. |
| `MeanBatchParity 3 seed=13` | 21 DSST groups with four fits each, including moving stations, named parameters, tesseral terms and drag. 466 iterations and 26,034 matching entries. Orekit threw in 37 of the 84 fits. |

### Dates, shapes and orbits

| Command arguments | Coverage and results |
|---|---|
| `TimeParity 10000 seed=7` | 10,000 dates on each of eight scales, including instants adjacent to leap seconds. All offsets, calendar readings and reverse conversions matched. |
| `CalendarParity 2000 seed=7` | 40,497 questions including 3,422 Orekit refusals. No different answers. H8–H11 came from separate direct tests. |
| `HostileParity 300 seed=7` | 66 groups, 184,390 matching entries including odd dates, orbital elements, gravity after unusual positions and negative measurement intervals. |
| `ShapesParity 800 seed=7` | 16 groups of 800 cases, including 1,166 with no result. No differences. |
| `ElementsParity 8 50 seed=7`, `ElementsParity 8 500 seed=13` | 91 groups per run. Conversions and integrations included circular, equatorial, retrograde and hyperbolic inputs. 91,464 and 518,064 matching entries, including 4,400 and 42,356 NaNs or refusals in conversion tests. One satellite failed in Orekit in the first run. |
| `AirDensityParity 500 files seed=7` | 25,000 matching values including the ends of solar records, five leap seconds and observed versus predicted data. Four bad input combinations were rejected. |

### Readers and writers

| Command arguments | Coverage and results |
|---|---|
| `CrdHistoryParity`, `UpstreamFindings crdHumidity` | The five retained queries and the fresh-reader comparison in H1 passed after the change. The second command demonstrates the Java behavior alone. |
| `BoundaryFilesParity seed=7` | Four RINEX files with a satellite phase shift and scale factors for all, one, eleven or twelve of thirteen observation types (480 entries). ANTEX frequency followed by RMS data (57 entries). Two ICGEM time intervals with trend and periodic terms, eight queries at and around the TT boundary including ±1 attosecond. Compared degree, order, radius, gravitational parameter and degree-two coefficients. The Java provider was reused while Rust reparsed the file. SP3 accuracy exponents and event flags, full rewritten text and eight components of each of nine nonempty records. All matched. |
| `LeapFilesParity seed=7` | New files spanning 2016-12-31 23:59:60 UTC. CPF with velocities, comment, H5 and leap flags (1,296 entries), CCSDS OEM with day-of-year dates and a covariance at 60.5 s (1,648 entries), six days of Earth orientation with pole rates under three conventions (366 entries including queries at and outside both ends). An IONEX grid with RMS records and a missing TEC cell, three interpolation methods at 15 locations including the poles, equator and both signs of 180° longitude, seven dates per location. All 315 delays matched. |
| `EphemerisOrderParity` | Re-encoded the pinned DE440 file in big-endian order. Checked gravitational parameters and position and velocity of 11 bodies at eight requests each, revisiting both file endpoints. No differences. |
| `BodyParity 20 seed=7`, `EphemerisHistory` | 3,652 body and date combinations in the ordinary suite, including six runs of 32 days. Matched before and after extracting the shared comparison. Each of the two three-query runs reproduced H12 once. |
| `CrdParity 10 seed=7` | 11 source files with ten altered copies apiece. 47 read, 74 rejected by both, 189,956 matching entries. |
| `EopFilesParity 4 seed=7` | 90 groups, 1,480,081 matching entries. The suite counted 35 Rust-only rejections under its existing rules for units and damaged input. |
| `EphemerisFileParity 2 seed=7` | 30 files plus generated and changed OEM, CPF, STK and IIRV inputs. 1,069 messages written by both, 1,666,712 matching entries. |
| `CcsdsParity 2 seed=7` | 156 source files plus generated and altered messages. 10,043,672 matching entries. The existing rules count 282 Rust-only rejections of messages without data separately. |
| `IonosphereParity maps seed=7` | 201,000 matching entries including split files, overlaps and 120 sets of generated maps. Both read 80 sets and refused 35. The existing suite allows Rust to reject two sets with unordered dates and three with extra grid entries. |

I counted pre-existing allowances for malformed or unsupported input separately from numerical discrepancies. I did not change those rules. An early draft RINEX fixture put the satellite identifier in the wrong column. Orekit rejected it before comparison. I fixed the fixture and reran all four variants.

### Rust interface and tests

`CARGO_PROFILE_TEST_DEBUG=0 CARGO_PROFILE_DEV_DEBUG=0 tools/cargo.sh test` passed 282 unit tests, five integration tests and 13 documentation tests. The profile settings remove debug symbols and leave overflow checks on. The seven new unit tests failed before the corresponding changes and passed after them. I tested H1 through the bridge. I also called the public time and calendar methods directly in Rust and their counterparts in Java.

I ran `tools/cargo.sh run --profile quick --example NAME` for `propagators` and `propagator_speed`, with `-- "$OREKIT_DATA"` for `data` and `frames`, and with `-- "$OREKIT_DATA" sample.tle 2` for `catalogue`. The sample contained the two TLE lines from `examples/propagators.rs`. All five ran successfully. I checked that the examples produced output, without comparing their printed summaries or timings to Java.

## Suspicions without a reproduced numerical difference

- The DSST resonance test rounds with `FastMath.round` in `propagation/semianalytical/dsst/forces/DSSTTesseral.java:779` and by adding half and taking the floor in `src/dsst/tesseral.rs:73`. Immediately below half, the intermediate integers can differ. The resonance test also requires closeness to an integer, which excludes that region. I found no changed resonance or state.
- The CCSDS writer pre-rounds a version multiplied by ten in `src/ccsds/write.rs:70`. Java formats to one decimal place in `files/ccsds/utils/generation/KvnGenerator.java:115` and `XmlGenerator.java:147–155`. I found no differing output for a supported version.
- H2 and H3 reproduce in the individual operations. I did not establish a full orbit fit that converges incorrectly or a propagated mass that differs because of them.

## What remains unchecked

- I did not repeatedly refit a single estimator after editing measurements, or exhaust the combinations of mutable shared models and copies. Existing builder comparisons have limits on shared objects documented in `PORTING.md`.
- The new orbit scripts use a fixed attitude. The separate attitude flight suite covers sequences. I did not combine every attitude transition, force, reset, additional equation, frame and matrix in one propagation.
- I compared the fields exposed by the bridge. Some checks cover derived results or rewritten text. I did not independently extract every raw JPL coefficient, IONEX or ANTEX RMS entry, SP3 flag, or header field. I did not validate the generated files against an independent standards checker.
- I did not run the entire collection of parity classes, every seed, the machine fingerprint example, release builds or other architectures. I sampled DSST, estimation and CCSDS writing source. The order of all floating-point operations, map iterations and sorts remains unaudited.
