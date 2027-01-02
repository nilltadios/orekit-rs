# Adversarial check 2

Independent adversarial check of `orekit-rs` starting from commit `28e9d2aaecce9cd2daf8105ae83bbab3f568d236` (the state after the fixes from `docs/ADVERSARIAL-CHECK.md`), tested against Orekit 14.1-SNAPSHOT (`456fa3608379ef47a5b0fd3ca374c3d8c0531a70`), Hipparchus 5.0, and `orekit-data` (`fb5f0279320aacd8015780a7fda6f7f765a5ed4f`).

Environment: Linux x86-64 (AVX-512 capable), JDK 25, Rust stable, quick builds unless noted otherwise; also tested `x86-64-v4`, `x86-64` portable (`--cfg orekit_rs_portable`), and the full LTO release build (`lto = "fat"`, `codegen-units = 1`). All faults P1 to P18 and C1 to C10 from `docs/ADVERSARIAL-CHECK.md` are excluded. Code under `src/frames` and `src/attitude` was inspected read-only and not edited (P17 work in progress elsewhere).

## Findings

Ordered most serious first. "Classification" distinguishes faults of the port, faults of a comparison harness, and unsupported claims in `README.md`.

| No. | Classification | Summary | How to reproduce (baseline `28e9d2a`) | Cause (Orekit / Rust) | State |
|---|---|---|---|---|---|
| G1 | Port fault | **Brouwer-Lyddane STM and M2 Jacobian wrong in all 42/42 entries at exact eccentricity clamp limits (`0.0` or `0.999999`).** | Osculating Keplerian `(a=1e13, e=0.70001, i=0.5, ω=0.2, Ω=0.3, M=0.4)`, `dt=1024.0`, `m2=0xbcbbffe9d3ea8098`: `STM[0,0]` Java `3.7039756031703543 (0x400da1bdf606636c)` vs Rust `-1282.352706797403 (0xc09409692bf87fb1)`. | `FieldBrouwerLyddanePropagator.java:1223` (`FastMath.min` clamps on `>=`) vs `src/analytical/partials/brouwer_lyddane.rs:137` (`Real::at_most` clamped only on strict `>`). | Fixed (`e1e5aae`) |
| G2 | Port fault | **FFI memory-safety UB and null-pointer segfaults.** Raw `slice::from_raw_parts_mut(null, 0)` UB and unchecked frame indexing (`SIGABRT`) in `orekit_rs_fit_places_from`; 38 `orekit_rs_*_free` functions plus `orekit_rs_ccsds_text_take`, `orekit_rs_numbers_take`, `orekit_rs_stream_close`, and `orekit_rs_events_free` pass null pointers straight to `Box::from_raw` (`SIGSEGV`). | Call `orekit_rs_reading_free(null)` (exit signal 11, `SIGSEGV`); call `orekit_rs_fit_places_from(tree, 999, 0, 0, null)` (`SIGABRT`) or `(tree, 0, 0, 0, null)` (UB under debug assertions). | `src/ffi/conversion.rs:135-137`, `src/ffi.rs`, and 21 files in `src/ffi/`. | Fixed (`2a23b5b`) |
| G3 | Port fault | **15,037 hidden signed-zero bit divergences across 8 parity suites**, including initial Cartesian propagation STMs at `dt = 0`, measurement partial derivatives, constant clock slots, and correction/filter Jacobians. | Replace raw `!=` / `!(a == 0 && b == 0)` with `MathParity.same` in `MeasurementParity`, `NamedMeasurementParity`, `EstimationParity`, `MeanEstimationParity`, `BuiltEstimationParity`. Baseline counts: `MeasurementParity 1000` (11,103), `SeveralEstimationParity 8` (2,370), `EstimationParity 15` (810), `CorrectionParity` (724), `NamedMeasurementParity 200` (15), `BuiltEstimationParity 40` (8), `MeanEstimationParity 20` (6). | `AbstractStateTransitionMatrixGenerator.java:152,192` (`QRDecomposition(I).solve(I)` produces `-0.0` off-diagonal) vs `src/propagation/partials/{mod.rs,whole.rs}`; `src/measurements/partials.rs` (`WITHOUT_SHIFT` slot zeroing, `angles()`, `Moment::since`, `two_body`/`ellipse`/`hyperbola`, `RaDec` zero-field check); `src/clocks/named.rs:72`. | Fixed (`44a8b87`, `7dae7aa`, `001e655`, `816aae6`, `beb2916`) |
| G4 | Port fault | **`HarrisPriester` density and Field gradient miss Orekit's 1-ULP `cosPow` cutoff and return `None` instead of `NaN` for `altitude = NaN`.** | Sphere `f=0`, `r=6378137+300000`, `c=0x3e40000000000000`, `exponent=0x4043e38e38e38e38` (`cosPow = Double.MIN_VALUE = 0x1`), tangential `dp = 1e15 * tangent`: `d0` Java `0.0 (0x0000000000000000)` vs Rust `4.818962e-317 (0x000000000094d458)`. Position `(NaN, 0, 0)`: Java `Gradient(NaN)` vs Rust `None`. | `HarrisPriester.java:308,328,360` (`Precision.equals(cosPow, 0.)`) vs `src/atmosphere/gradient/mod.rs:161,175` and `src/atmosphere/harris_priester.rs:28`. | Fixed (`2c1d7b2`) |
| G5 | Port fault | **`NeQuick::modip` and `field_modip` return `NaN` on valid finite angles with `\|lat\| >= 10` or `\|lon\| >= 10` rad.** | `modip(0.5, 10.5)`: Java `45.06769981705737 (0x404688aa633a1a71)` vs Rust `NaN (0x7ff8000000000000)`; `modip(10.5, 0.5)`: Java `90.0 (0x4056800000000000)` vs Rust `NaN`; `modip(-2.0, 10.5)`: Java `-90.0 (0xc056800000000000)` vs Rust scalar `NaN`. | `ModipGrid.java:169-187` (pole clamp before longitude wrap, no 10 rad cap) vs `src/ionosphere/nequick.rs:318` and `src/ionosphere/nequick/partials.rs:271`. | Fixed (`91d8610`) |
| G6 | Port fault | **`Ambiguity::name` does not match Java `String.format(Locale.US, "%.2f", f)`.** | `wavelength = 0.0`: Java `"ambiguity-G01-ST1-Infinity"` vs Rust `"ambiguity-G01-ST1-inf"`. `wavelength = 0x3d7d4e234400ec57`: Java `"...17592186044416.13"` vs Rust `"...17592186044416.12"`. `wavelength = 1e-23`: Java `"...2930522561094819000000000.00"` vs Rust `"...2930522561094819252273152.00"`. | `AmbiguityDriver.java:61-63` vs `src/gnss/ambiguity.rs:87-93` (`{:.2}` + `1e-3` perturbation). | Fixed (`e07af33`) |
| G7 | Port fault | **Batch estimation `Threshold::Unknowns` swallows `NaN` unknowns and reports convergence (`true`).** | Compare `[1.0, 2.0]` against `[1.0, NaN]` with `Threshold::Unknowns(1.0)`: Java `ArrayRealVector.getLInfDistance` returns `NaN` (`<= 1.0` is `false`), Rust returned `true`. | Hipparchus `ArrayRealVector.getLInfDistance` (`FastMath.max`) vs `src/estimation/batch.rs:80` (`f64::max`). | Fixed (`be713c2`) |
| G8 | Port fault | **`math::roots::bracket` and `surround` swallow `NaN` via `f64::max`/`f64::min`.** | `solve_to` with `g(0)=-1`, `g(1)=1e-20`, `g(0.5)=-1`, else `NaN`: Rust stopped after 3-4 evaluations vs Hipparchus's 35. `surround(\|x\| x, 0.5, [0.0, 1.0], NaN, 10)`: returned `Some([0.0, 1.0])` instead of `None`. | Hipparchus `BracketingNthOrderBrentSolver` and `UnivariateSolverUtils.bracket` vs `src/math/roots.rs:27,57,79`. | Fixed (`bd5fd70`), but limits that are not numbers are not refused, as in Hipparchus (`verifyInterval` tests `lower >= upper`) |
| G9 | Port fault | **`Scale::Gmst::offset_from_tai` panics with integer overflow in debug builds on `Epoch::PAST_INFINITY` and `Epoch::FUTURE_INFINITY`.** | Call `Scale::Gmst(&utc, &\|_\| 0.0).offset_from_tai(Epoch::FUTURE_INFINITY)` in a debug build: panics with `attempt to add with overflow`; Java wraps modulo 2^64 (`-55809 s` / `55808 s`). | `GMSTScale.java:86-88` (Java `long` wraps) vs `src/time/scales.rs:194` (checked `-`/`+` in debug builds). | Fixed (`6b03b02`) |
| G10 | Port fault | **Public Rust API panics, 2.2 TB OOM allocation, and silent cross-patch corruption on bad inputs.** | `three_body::Shooting::correct(&mut [])` (`0 - 1` panic) and `fixed: &[(0, 6)]` (silently fixes patch 1 component 0); `propagation::free::Shooting::correct(&mut [])` / OOB `fixed`/`fixed_dates`/`wanted`; `Daf::write` with `integers: 0` (`0 - 2` panic) or `first_summary_record: i32::MAX` (2.2 TB alloc abort); `Polynomial::new(vec![]).value(0.0)` (panic); `fit_polynomial(..., usize::MAX)` & `minimize(&[], ...)` (panic); `Pass::weather_at(FUTURE_INFINITY)` on a record at `FUTURE_INFINITY` (`0 - 1` panic). | `src/three_body/shooting.rs`, `src/propagation/free/shooting.rs`, `src/daf.rs`, `src/math/polynomial.rs`, `src/math/levenberg_marquardt.rs`, `src/crd.rs`. | Fixed (`a9bff21`) |
| G11 | Port fault | **`AlignedAndConstrained` angular velocity `omega.x` has wrong zero sign.** | `AttitudeParity 500` with `MathParity.same`, `"pairs of directions"`, law 41 (`a=MOMENTUM, b=VELOCITY`), state 118 (`a={0;0;0}`), value 4: Java `-0.0 (0x8000000000000000)` vs Rust `0.0 (0x0000000000000000)`. | `AlignedAndConstrained.java:162-166` vs `src/attitude/moving.rs:323-331`. | Fixed (`001e655`) |
| G12 | Port fault | **FFI `extern "C"` entry points panic (aborting the JVM) on invalid caller-supplied IDs/tags.** | Call `orekit_rs_field_sample_count(999)`, `orekit_rs_field_orbit_count(99)`, or `orekit_rs_orbit_elements` with `set=99`: aborts process (`SIGABRT`). | Unchecked indexing / `.expect()` in `src/ffi/field_samples.rs:30`, `field_orbits.rs:32,150`, `field_states.rs:39`, `field_aims.rs:30`, `short_periods.rs:62,79`, `field_covariance.rs:18`, `field_spacecraft.rs:43`, `field_collision.rs:338,339,403-405`, `gnss_attitudes.rs:94`. | Fixed for kinds and sets; numbers of frames stay, see notes |
| G13 | Port fault | **Public Rust methods panic on empty or mismatched input with no error return in signature.** | `AttitudeSegment { points: vec![], .. }.start()` / `.stop()`; `Hermite::<2, 1>::new()` followed by `add(0.0, &[[1.0], [2.0]])` then `add(1.0, &[[3.0]])` (panics if derivative counts differ or empty). | `src/ephemeris/made.rs:60-61` (`self.points[0]`), `src/math/hermite.rs:15-22`. | Documented where it can panic |
| G14 | Comparison fault | **Ten `*Parity.java` harnesses mask signed-zero differences**, hiding G3 and G11. | Compare against `MathParity.same` in `BuiltEstimationParity.java:325`, `MeasurementParity.java:52` (also used by `CorrectionParity`), `NamedMeasurementParity.java:210`, `EstimationParity.java:627` (also used by `SeveralEstimationParity`), `MeanEstimationParity.java:269`, `AttitudeParity.java:97,116`, `ManeuverParity.java:81,85`, `PropagationParity.java:136`, `TidesParity.java:162-163`, `GravityFileParity.java:30-31,103`. | Raw `!=`/`==` comparisons or explicit `!(java[j] == 0 && rust[j] == 0)`. | Fixed: all ten compare the signs |
| G15 | Comparison fault | **`MeanEventsParity` discards pre-failure events and does not compare failure date or cause when both sides fail.** | Inspect `MeanEventsParity 30 seed=2026` (7 propagations fail on both sides). | `src/ffi/mean_events.rs:80-86` drops `found` on `Err` and emits only `[FAILED]`; `MeanEventsParity.java:145-149` returns without comparing pre-failure events, failure time, or error kind. | Fixed: the events before a failure are given and compared, which showed a fault of the port, also fixed (`816aae6`, see notes); neither side tells the cause in a way that can be compared |
| G16 | Comparison fault | **Two harness faults on extended seeds / odd mode:** (a) `ControlParity` fails with 0 value differences when a random seed yields fewer than 1/3 converged Lambert transfers; (b) `FieldTimeParity` throws an internal harness exception under `-Dorekit.odd=true`. | (a) `tools/java.sh ControlParity 100 seed=2026` (exit 1, `"2 VALUES DIFFER"`, 0 actual diffs with `-Dverbose=true`); (b) `JAVA_OPTS="-Xmx2g -Xss4m -Dorekit.odd=true" tools/java.sh FieldTimeParity 500 seed=1007` (`IllegalStateException: the offset is rounded`). | (a) `ControlParity.java:365` (`bad + (refused + missed > all * 2 / 3 ? 1 : 0)`); (b) `FieldDateCases.java:273`. | Fixed |
| G17 | Documentation mismatch | **`README.md` contradicts itself on four ported capabilities and understates signed-zero exceptions.** | Read `README.md` lines 4, 71 vs 190, 73 vs 189, 101 vs 221, 232, and 341-343. | Outdated prose after new features were added, plus unchecked signed-zero claims. | Fixed |

---

## Finding details

### G1 — Brouwer-Lyddane partials at exact eccentricity clamp limits (port fault, fixed `e1e5aae`)
- **Reproduction:** Osculating Keplerian orbit `(a = 1e13, e = 0.70001, i = 0.5, ω = 0.2, Ω = 0.3, M = 0.4)`, `mu = 3.986004415e14`, WGS84 zonal field (`radius = 0x415854a61d70a3d7`, `mu = 0x42f6a8665b911600`, `c = [0xbf51bcdd0c227407, 0x3ec53ec99ea45c6e, 0x3ebb2da75426a595, 0x3e8e970a7912462c, 0.0]`), `dt = 1024.0`, `m2 = -3.885733634721852e-16 (0xbcbbffe9d3ea8098)` chosen so `mean.e + drag[1] * dt * m2 == 0.999999` (`MAX_ECCENTRICITY`).
  - `STM[0,0]`: Java `3.7039756031703543 (0x400da1bdf606636c)` vs Rust `-1282.352706797403 (0xc09409692bf87fb1)`.
  - `dM2[0]`: Java `1.556142514057247e28 (0x45c9240df99c06e9)` vs Rust `-4.3383648936331066e30 (0xc64b6101aa43cbe5)`.
  - All 42 entries of the 6×7 Jacobian differed.
- **Cause:** `FieldBrouwerLyddanePropagator.java:1223` calls `FastMath.max(FastMath.min(tmp, MAX_ECC), 0.)`, where Hipparchus `FastMath.min(T, double)` returns the constant `MAX_ECC` (with zero derivatives) whenever `tmp.getReal() >= MAX_ECC` (and `FastMath.max(T, double)` returns constant `0.0` when `<= 0.0`). `src/analytical/partials/brouwer_lyddane.rs:137` used `Real::at_most` / `at_least`, which tested strict `>` / `<`, keeping the unclamped derivatives at equality.
- **Fix & verification:** Commit `e1e5aae` clamps on `>= MAX_ECCENTRICITY` and `<= 0.0`, with unit test `brouwer_lyddane_clamps_derivatives_at_max_eccentricity` (failed before, passed after). `MatricesParity` and `BuiltEstimationParity 40 BROUWER_LYDDANE` both pass `ALL BIT-IDENTICAL`.

### G2 — Unsafe FFI UB and null-pointer segfaults (port fault, fixed `2a23b5b`)
- **Reproduction:**
  - `orekit_rs_reading_free(null)`: immediate `SIGSEGV` (exit signal 11) in `Box::from_raw(null)`. The same pattern existed in 38 of 39 `orekit_rs_*_free` functions plus `orekit_rs_ccsds_text_take`, `orekit_rs_numbers_take`, `orekit_rs_stream_close`, and `orekit_rs_events_free`.
  - `orekit_rs_fit_places_from(tree, 999, 0, 0, null)`: unchecked `tree.frames[own as usize]` panics across `extern "C"` (`SIGABRT`).
  - `orekit_rs_fit_places_from(tree, 0, 0, 0, null)`: called `std::slice::from_raw_parts_mut(places, 0)` directly (missed by P10), which is UB in Rust and panics with debug assertions.
- **Cause:** `src/ffi/conversion.rs:135-137`, `src/ffi.rs`, and 21 other modules under `src/ffi/`.
- **Fix & verification:** Commit `2a23b5b` guards all `*_free`, `*_take`, and `orekit_rs_stream_close` entry points against null pointers (and negative `count` in `orekit_rs_events_free`), switches `orekit_rs_fit_places_from` to `slice_mut`, bounds-checks `own`/`other`, and adds unit tests. Verified with `tools/cargo.sh test` and `FrameFitParity 30` (`ALL BIT-IDENTICAL`).

### G3 — 15,037 hidden signed-zero divergences (port fault, fixed)
- **Reproduction:** Temporarily replacing raw `!=` / `!(java[j] == 0 && rust[j] == 0)` with `MathParity.same` in the parity harnesses on baseline `28e9d2a` exposed 15,037 signed-zero mismatches (`0x0000000000000000` vs `0x8000000000000000`) across 8 suites (plus 1 in `AttitudeParity`, reported separately as G11):
  - `MeasurementParity 1000`: 11,103 diffs (9,542 from `WITHOUT_SHIFT` unselected parameter slots leaking `-0.0`, 1,561 from `angles()`, `Moment::since`, `two_body`/`ellipse`/`hyperbola`, and `RaDec` identity frame transform).
  - `SeveralEstimationParity 8`: 2,370 diffs (all from initial Cartesian STM off-diagonal zeros at `dt = 0`).
  - `EstimationParity 15`: 810 diffs (809 from initial Cartesian STM at `dt = 0`; 1 from Harris-Priester extended filter 10, measurement 22, value 641).
  - `CorrectionParity`: 724 diffs (`ABERRATION, RA_DEC` 693; `IONOSPHERE, AZIMUTH_ELEVATION` 27; `TROPOSPHERE, BISTATIC_RANGE_RATE` 4).
  - `NamedMeasurementParity 200`: 15 diffs (from `ConstantClockModel` `a0` parameter slot missing in `Clock::variables` and measurement partial signed zeros).
  - `BuiltEstimationParity 40`: 8 diffs (4 fixed by `44a8b87`; 4 remain in `KEPLER 10`, extended filter, measurements 6 and 17, value 770 of 840: Orekit `-0.0`, Rust `0.0`).
  - `MeanEstimationParity 20`: 6 diffs (5 fixed; 1 remains in Harris-Priester drag extended filter 14, measurement 9, value 491).
- **Cause:**
  1. `AbstractStateTransitionMatrixGenerator.java:152,192` computes the initial Cartesian STM via `new QRDecomposition(I, THRESHOLD).getSolver().solve(I)`, whose Householder reflection yields `+1.0` on the diagonal and `-0.0` off-diagonal; `src/propagation/partials/{mod.rs,whole.rs}` initialized off-diagonals to `+0.0`.
  2. `src/measurements/partials.rs` returned `-0.0` in unselected slots on the `WITHOUT_SHIFT` path, added `number(...)` instead of scalar `f64` in `angles()`, `Moment::since`, and orbit helpers, and differed from `Frame.java:480-492` (`!date.hasZeroField()`) in `Kind::RaDec`.
  3. `src/clocks/named.rs:72` omitted the `a0` `Gradient` slot of Orekit's `ConstantClockModel`.
- **Fix & verification:**
  - Commit `44a8b87` fixed measurement partial derivatives and `Clock::Constant`, and tightened `NamedMeasurementParity.java:210` to `MathParity.same`. `NamedMeasurementParity 200` dropped from 15 to **0 of 12,624 (`ALL BIT-IDENTICAL`)**, and strict `MeasurementParity 1000` dropped from 11,103 to **2** (`RA_DEC turned Earth`, case 568, `j = 42, 43`, satellite clock derivatives).
  - Commit `7dae7aa` introduced `INITIAL_STM` matching Orekit's QR-solved identity matrix with a unit test. Strict `SeveralEstimationParity 8` dropped from 2,370 to **0 of 921,599 (`ALL BIT-IDENTICAL`)**, and strict `EstimationParity 15` dropped from 810 to **1**.
  - The rest, all signs of zeros, had these causes (`001e655`, `816aae6`, `beb2916`):
    - `ABERRATION, RA_DEC`: Orekit adds to the derivatives by a parameter only if it is selected, and its sums with a plain number leave the derivatives as they are.
    - `IONOSPHERE, AZIMUTH_ELEVATION`: the parameters of an ionosphere are variables of the measurement though angles do not depend on them, so that zeros with signs come out.
    - `TROPOSPHERE, BISTATIC_RANGE_RATE`: the difference of a delay by the numbers of a clock is a positive zero for negative delays too.
    - `RA_DEC turned Earth`: a rotation about an axis also multiplies the zeros of the axis; and where the date varies, frames are composed with derivatives.
    - The six values of the extended filters went away with these changes; which of them did it was not looked into.
  - `MeasurementParity 1000`, `CorrectionParity`, `NamedMeasurementParity 200`, `EstimationParity 15`, `SeveralEstimationParity 8`, `BuiltEstimationParity 40` and `MeanEstimationParity 20` are `ALL BIT-IDENTICAL` with the signs.

### G4 — `HarrisPriester` 1-ULP `cosPow` cutoff and `NaN` altitude (port fault, fixed `2c1d7b2`)
- **Reproduction:** Spherical Earth (`r = 6378137.0`, `f = 0.0`), altitude `300 km`, Sun along `+X`, position angled so `c = 0x3e40000000000000` and `exponent = 0x4043e38e38e38e38` giving `cosPow = Double.MIN_VALUE (0x0000000000000001)`, tangential velocity derivative scaled by `1e15`:
  - `d0`: Java `0.0 (0x0000000000000000)` vs Rust `4.818962e-317 (0x000000000094d458)`.
  - Position `(NaN, 0.0, 0.0)`: Java returns `Gradient(NaN)` without throwing; Rust returned `None` (mapped to an exception by the bridge).
- **Cause:** `HarrisPriester.java:308,360` checks `Precision.equals(cosPow, 0.)` (true when `|cosPow| <= Double.MIN_VALUE`, 1 ULP) whereas `src/atmosphere/gradient/mod.rs:175` and `src/atmosphere/harris_priester.rs:28` checked `day == 0.0`. `gradient/mod.rs:161` checked `!(height >= ALT_RHO[0][0])`, rejecting `NaN` instead of `height < ALT_RHO[0][0]` as in `HarrisPriester.java:328`.
- **Fix & verification:** Commit `2c1d7b2` matches the 1-ULP check (`day.abs() <= f64::from_bits(1)`), uses `height < ALT_RHO[0][0]`, guards zero position (`r.value() == 0.0`), and adds a unit test. Verified with `AtmosphereParity`, `DensityGradientParity`, and `FieldEnvironmentParity` (`ALL BIT-IDENTICAL`).

### G5 — `NeQuick::modip` and `field_modip` reject finite angles with `|lat| >= 10` or `|lon| >= 10` rad (port fault, fixed `91d8610`)
- **Reproduction:** `NeQuickGalileo` / `NeQuick(Version::Galileo([100.0, 0.0, 0.0]))`:
  - `modip(0.5, 10.5)`: Java `45.06769981705737 (0x404688aa633a1a71)` vs Rust `NaN (0x7ff8000000000000)`.
  - `modip(10.5, 0.5)`: Java `90.0 (0x4056800000000000)` vs Rust `NaN (0x7ff8000000000000)`.
  - `modip(-2.0, 10.5)`: Java `-90.0 (0xc056800000000000)` (and Rust `field_modip` `-90.0`) vs Rust scalar `modip` `NaN (0x7ff8000000000000)`.
- **Cause:** `ModipGrid.java:169-187` clamps latitude at the poles before looking at longitude and wraps any finite longitude without a 10 rad limit. `src/ionosphere/nequick.rs:318` checked `!(latitude.abs() < 10.0 && longitude.abs() < 10.0)` before the pole checks, and `src/ionosphere/nequick/partials.rs:271` checked `!(longitude.value().abs() < 10.0)`.
- **Fix & verification:** Commit `91d8610` checks poles first and widens the non-finite / runaway loop guard to `y.abs() < 1.0e5` in both scalar and Field paths, with unit tests. Verified with `IonosphereParity`, `DelayPartialsParity`, and `FieldIonosphereParity 50` (`ALL BIT-IDENTICAL`).

### G6 — `Ambiguity::name` formatting diverges from Java `%.2f` (port fault, fixed `e07af33`)
- **Reproduction:** `Ambiguity { emitter: "G01", receiver: "ST1", wavelength, value: 0.0 }.name()` vs `new AmbiguityDriver("G01", "ST1", wavelength).getName()`:
  - `wavelength = 0.0`: Java `"ambiguity-G01-ST1-Infinity"` vs Rust `"ambiguity-G01-ST1-inf"`.
  - `wavelength = f64::from_bits(0x3d7d4e234400ec57)` (`f = 17592186044416.125`): Java `"ambiguity-G01-ST1-17592186044416.13"` vs Rust `"ambiguity-G01-ST1-17592186044416.12"` (because `f + 1e-3 == f`).
  - `wavelength = 1e-23`: Java `"ambiguity-G01-ST1-2930522561094819000000000.00"` vs Rust `"ambiguity-G01-ST1-2930522561094819252273152.00"`.
- **Cause:** `AmbiguityDriver.java:61-63` uses `String.format(Locale.US, "%s-%s-%s-%.2f", ...)` (shortest decimal rounded half-up, with `Infinity`/`-Infinity`/`NaN`); `src/gnss/ambiguity.rs:87-93` used Rust `{:.2}` with a `f + 1e-3` perturbation.
- **Fix & verification:** Commit `e07af33` formats from the shortest decimal string with exact half-up rounding and Java special-value names, with unit test `ambiguity_name_matches_java`. Verified with `NamedAmbiguityParity` and `GnssProcessingParity` (`ALL BIT-IDENTICAL`).

### G7 — `estimation::Threshold::Unknowns` swallows `NaN` (port fault, fixed `be713c2`)
- **Reproduction:** `Threshold::Unknowns(1.0).reached` on `[1.0, 2.0]` vs `[1.0, NaN]`: Java `new ArrayRealVector({1.0, NaN}).getLInfDistance(new ArrayRealVector({1.0, 2.0}))` returns `NaN (0x7ff8000000000000)`, so `d <= 1.0` is `false`; Rust returned `true` (spurious convergence).
- **Cause:** `src/estimation/batch.rs:80` folded with Rust `f64::max` (which ignores `NaN` per IEEE 754 `maxNum`) instead of `crate::math::fast::max` (which propagates `NaN` like Hipparchus `FastMath.max`).
- **Fix & verification:** Commit `be713c2` switches to `crate::math::fast::max` with unit test `threshold_unknowns_rejects_nan`. Verified with `EstimationParity 10` and `SeveralEstimationParity 8` (`ALL BIT-IDENTICAL`).

### G8 — `math::roots::bracket` and `surround` swallow `NaN` (port fault, fixed `bd5fd70`)
- **Reproduction:**
  - `solve_to(g, (0.0, 1.0), Accuracy { absolute: 1e-12, relative: 0.0, value: 1e-15 }, 100)` where `g(0) = -1.0`, `g(1) = 1e-20`, `g(0.5) = -1.0`, else `NaN`: Java `BracketingNthOrderBrentSolver` ran 35 evaluations; Rust stopped after 3-4 evaluations because `f64::max(NaN, 1e-20) == 1e-20 < 1e-15`.
  - `surround(|x| x, 0.5, [0.0, 1.0], f64::NAN, 10)`: Rust returned `Some([0.0, 1.0])` instead of `None` because `step = NaN` bypassed `lower >= start` and was swallowed by `f64::max`/`f64::min`.
- **Cause:** `src/math/roots.rs:27,57,79` used negated comparisons that pass on `NaN` and `a.1.abs().max(b.1.abs()) < accuracy.value`.
- **Fix & verification:** Commit `bd5fd70` rejects `NaN` bounds/`!(step > 0.0)` and checks `a.1.abs() < accuracy.value && b.1.abs() < accuracy.value`, with unit test `roots_do_not_swallow_nan`. Verified with `MathParity` and `HostileParity 1000` (`ALL BIT-IDENTICAL`).

### G9 — `Scale::Gmst::offset_from_tai` overflows in debug builds on infinite epochs (port fault, fixed `6b03b02`)
- **Reproduction:** `Scale::Gmst(&utc, &|_| 0.0).offset_from_tai(Epoch::FUTURE_INFINITY)` and `Epoch::PAST_INFINITY` in a debug build panicked at `src/time/scales.rs:194` with `attempt to add with overflow` / `attempt to subtract with overflow`. Java `GMSTScale.offsetFromTAI` wraps `long` arithmetic modulo 2^64 (yielding `-55809 s` and `55808 s` for `dut1 = 0`).
- **Cause:** `GMSTScale.java:86-88` relies on Java two's-complement wrapping on `i64::MIN`/`i64::MAX`, while `src/time/scales.rs:194` used `-`/`+`.
- **Fix & verification:** Commit `6b03b02` uses `wrapping_sub(43200)` / `wrapping_add(43200)` with unit test `gmst_offset_from_tai_wraps_on_infinite_epochs`. Verified with `TimeParity` (`ALL IDENTICAL TO THE ATTOSECOND`).

### G10 — Public Rust API panics, OOM allocation, and silent cross-patch corruption (port fault, fixed `a9bff21`)
- **Reproduction (direct Rust calls bypassing bridge checks):**
  - `three_body::Shooting::correct(&mut [])` panicked on `patches.len() - 1` underflow; `fixed: &[(0, 6)]` silently wrote `free[6 * 0 + 6] = false`, locking patch 1 component 0 with no error; out-of-range `wanted` panicked.
  - `propagation::free::Shooting::correct(&mut [])` panicked on `patches.len() - 1`; out-of-range `fixed`, `fixed_dates`, and `wanted` panicked or silently crossed patch boundaries.
  - `Daf::write` with `integers: 0` panicked on `0 - 2` underflow; with `doubles = (1 << 30) + 1, integers = i32::MAX` wrapped `summary()` to `1`; with `first_summary_record: i32::MAX` attempted a ~2.2 TB allocation (OOM abort) and truncated 32-bit `free`.
  - `Polynomial::new(vec![]).value(0.0)` and `times` panicked on `0 - 1` underflow, violating its own doc comment invariant.
  - `levenberg_marquardt::fit_polynomial(&[0.0], &[1.0], usize::MAX)` wrapped `degree + 1` to `0` and panicked; `minimize(&[], ...)` panicked on `columns[0]`; mismatched `Sample` lengths panicked.
  - `crd::Pass::weather_at(Epoch::FUTURE_INFINITY)` when `pass.weather[0].date == Epoch::FUTURE_INFINITY` (or both `PAST_INFINITY`) yielded `NaN` for `date.since(first.date)`, skipped both clamp checks, got `partition_point == 0`, and panicked on `weather[i - 1]` underflow.
- **Cause:** Missing input validation in `src/three_body/shooting.rs`, `src/propagation/free/shooting.rs`, `src/daf.rs`, `src/math/polynomial.rs`, `src/math/levenberg_marquardt.rs`, and `src/crd.rs`.
- **Fix & verification:** Commit `a9bff21` validates all these inputs (returning existing error variants or normalizing empty `Polynomial` to `[0.0]`, while preserving empty `Array::values` in `Daf::write` as exercised by `DafParity`) and adds unit tests in all 6 modules. Verified with `tools/cargo.sh test` (288 unit + 5 integration + 13 doctests), `ThreeBodyParity`, `FreeMotionParity`, `DafParity 5000`, `CrdParity`, `ConversionParity`, and `MathParity` (all `ALL BIT-IDENTICAL`).

### G11 — `AlignedAndConstrained` signed-zero mismatch (port fault, fixed `001e655`)
- **Reproduction:** Replace raw `!=` with `MathParity.same` at `AttitudeParity.java:97` and run `tools/java.sh AttitudeParity 500`:
  - `"pairs of directions"`, law 41 (`AlignedAndConstrained`, `a = MOMENTUM`, `b = VELOCITY`), state 118 (`a = {0; 0; 0}`), value 4 (`omega.x`): Java `-0.0 (0x8000000000000000)` vs Rust `0.0 (0x0000000000000000)`.
- **Cause:** Intermediate sign difference in `AlignedAndConstrained.java:162-166` (`new FieldRotation<>(primaryDirection, secondaryDirection, primarySat, secondarySat)` + `new AngularCoordinates(inertToSatRotation)`) vs `src/attitude/moving.rs:323-331`.
- **State:** Fixed: one is added to a number with derivatives without touching these. `AttitudeParity 500` is `ALL BIT-IDENTICAL` with the signs.

### G12 — FFI `extern "C"` panics on invalid IDs/tags (port fault, fixed for kinds and sets)
- **Reproduction:** Direct C-ABI calls to `orekit_rs_field_sample_count(999)`, `orekit_rs_field_orbit_count(99)`, or `orekit_rs_orbit_elements` with `set = 99` panic inside `extern "C"` and abort the process (`SIGABRT` under `panic = "abort"`).
- **Cause:** Unchecked slice indexing and `.expect(...)` on `i32` enum/index parameters in `src/ffi/field_samples.rs:30`, `src/ffi/field_orbits.rs:32,150`, `src/ffi/field_states.rs:39`, `src/ffi/field_aims.rs:30`, `src/ffi/short_periods.rs:62,79`, `src/ffi/field_covariance.rs:18`, `src/ffi/field_spacecraft.rs:43`, `src/ffi/field_collision.rs:338,339,403-405`, and `src/ffi/gnss_attitudes.rs:94`.
- **State:** Fixed for numbers that stand for a kind, a set of variables or a function: there are 0 numbers of an unknown one, and its results are not numbers (`unknown_numbers_of_kinds_have_no_results`). A number of a frame, of a
  satellite or of an object that the library has given out itself is still used as it is, and a wrong one ends the process, as a wrong pointer would: the functions are `unsafe`, and only the classes of `bridge/` call them.

### G13 — Public Rust methods that panic with no error return (port fault, documented)
- **Reproduction:**
  - `AttitudeSegment { frame: Tree::GCRF, method: "LINEAR".into(), samples: 2, conditions: 1, points: vec![] }.start()` (or `.stop()`) panics on index `0` / `0 - 1` (`src/ephemeris/made.rs:60-61`).
  - `Hermite::<2, 1>::new()` followed by `add(0.0, &[[1.0], [2.0]])` and `add(1.0, &[[3.0]])` panics or corrupts divided-difference slots on mismatched derivative lengths (`src/math/hermite.rs:15-22`).
- **State:** Documented where it can panic; returning `Option`/`Result` would change public method signatures.

### G14 — Ten parity harnesses mask signed zeros (comparison fault, fixed)
- **Details:** `BuiltEstimationParity.java:325` explicitly exempts `!(java[j] == 0 && rust[j] == 0)`; `MeasurementParity.java:52` (shared with `CorrectionParity`), `NamedMeasurementParity.java:210` (fixed in `44a8b87`), `EstimationParity.java:627` (shared with `SeveralEstimationParity`), `MeanEstimationParity.java:269`, `AttitudeParity.java:97,116`, `ManeuverParity.java:81,85`, `PropagationParity.java:136`, `TidesParity.java:162-163`, and `GravityFileParity.java:30-31,103` use raw `!=`/`==` instead of `MathParity.same`.
- **Probe results on baseline `28e9d2a`:** Four suites (`ManeuverParity 500`, `GravityFileParity`, `TidesParity`, `PropagationParity 10`) had 0 signed-zero mismatches under strict comparison; the other 8 suites hid 15,038 signed-zero mismatches (G3 and G11).
- **State:** Fixed: all ten use `MathParity.same`, and pass.

### G15 — `MeanEventsParity` ignores pre-failure events and failure causes (comparison fault, fixed)
- **Details:** When DSST propagation fails in Rust (`Err(failure)`), `src/ffi/mean_events.rs:80-86` discards `found` (all events detected prior to failure) and emits only a single `FAILED` row. In `MeanEventsParity.java:145-149`, whenever both Java throws and Rust emits `FAILED`, the harness returns immediately as a pass without comparing events recorded before failure, the failure date, or the failure reason. (For example, `MeanEventsParity 30 seed=2026` had 7 propagations failing on both sides.)
- **State:** Fixed. The events before a failure are given and compared. That showed a fault of the port in 3 of some 860 propagations (cases 11, 36 and 92): after a detector had failed, or had met a state without an orbit, the port still told an event before it gave up, where Orekit stops at once. Fixed in `816aae6`; `MeanEventsParity` is `ALL BIT-IDENTICAL`.

### G16 — Comparison harness faults under extended seeds and odd mode (comparison fault, fixed)
- **(a) `ControlParity.java:365`:** `tools/java.sh ControlParity 100 seed=2026` exits `1` (`2 VALUES DIFFER`) with:
  - `FAIL Lambert, CIRCULAR: 126 values, 5 of 18 transfers found after 2.2 corrections, 2 refused by both; 1 differ`
  - `FAIL Lambert, EQUINOCTIAL: 126 values, 1 of 18 transfers found after 2.0 corrections, 0 refused by both; 1 differ`
  Re-running with `-Dverbose=true` confirmed 0 actual value differences; the `1 differ` comes solely from `bad + (refused + missed > all * 2 / 3 ? 1 : 0)` where `all = 18` (`13 > 12` and `17 > 12`).
- **(b) `FieldDateCases.java:273`:** `JAVA_OPTS="-Xmx2g -Xss4m -Dorekit.odd=true" tools/java.sh FieldTimeParity 500 seed=1007` fails on Earth orientation (`IERS_1996`/`2003`/`2010`, plain and 0-parameter) with `java.lang.IllegalStateException: the offset is rounded`. Odd mode feeds an unrepresentable `double offset` into `new TimeOffset(offset)`, triggering the harness's own guard and counting it as a Java-vs-Rust failure.
- **State:** Fixed.

### G17 — Contradictions and unsupported claims in `README.md` (documentation mismatch, fixed)
1. `README.md:71` lists `FieldDSSTPropagator` as ported (`FieldDsstPropagatorParity`, `ShortPeriodParity`), while `README.md:190` states that `FieldDSSTPropagator` "is not ported".
2. `README.md:73` claims `FieldStateCovariance` works "between all frames and at other dates", while `README.md:189` states "not between two different inertial frames, and without `shiftedBy`".
3. `README.md:101` lists `FieldAttitude` of all `GNSSAttitudeProvider`s as ported (`FieldGnssAttitudeParity`), while `README.md:221` states "except those of navigation satellites".
4. `README.md:4,341-343` states that signed-zero differences are limited to `ForcePartialsParity` and that propagation matrices compare zeros with their signs, contradicting `BuiltEstimationParity.java:325`, `EstimationParity.java:627`, and G3/G11.
5. `README.md:232` states "As in Orekit, the offset of a constant clock has no derivatives", overlooking that Orekit's `ConstantClockModel` still allocates a selected `a0` `Gradient` slot whose `+0.0` derivative changes sign to `-0.0` under negative scaling (fixed in `44a8b87`).

---

## Suspicions not reproduced

- **`FixedTroposphericDelay` / `ModifiedSaastamoinen` / `CanonicalSaastamoinen` at `altitude = -0.0`:** Tested directly in Java and Rust; both produced identical bits.
- **`SolarRadiationPressure` and `FieldRay` `cos_d` ordering:** Checked against Orekit source; operation order and clamping matched.
- **`jacchia_bowman` `java_min`/`java_max` and `NRLMSISE00` `min()`:** Checked NaN propagation; matched Orekit.
- **`ode.rs` `growth(error)`:** Checked NaN/zero error handling against Hipparchus `EmbeddedRungeKuttaIntegrator`; matched.
- **`Lanes::to_i32` and `Lanes::pow` (AVX2 vs scalar portable):** Built and tested both `x86-64` portable and `x86-64-v4` across `MathParity` (including `pow, 4 at once`) and 15 other suites; 0 differences.
- **`estimation::fit(&[], &[], ...)`:** Returns `Err(Unfit::NoMeasurements)` cleanly without panicking.
- **Multi-threaded FFI contention on shared `Context` and `Tree`:** Ran 8 threads × 500 concurrent `orekit_rs_fit_places_from` calls on a shared `Context`/`Tree`; completed without races, crashes, or panics.
- **`BuiltEstimationParity` least-squares failure codes (`-3`, `-4`, `-6`, `-8`):** Audited against Java exception messages across `BuiltEstimationParity`; Rust failure codes corresponded consistently to the Java exception categories (singular matrix, max iterations/evaluations, non-finite/orbit range, missing derivatives).
- **`CollisionParity 1000 -Dorekit.odd=true seed=1007` (14 diffs):** Inspected failing pairs (401, 442, 772, VALSECCHI): Java `NaN` vs Rust `±Infinity` on `1.8e308` overflow inputs, already documented in `docs/ADVERSARIAL-CHECK.md` under "Known differences with strange numbers".

---

## What was tried

All runs below used `OREKIT_RS_PROFILE=quick` and `JAVA_OPTS="-Xmx2g -Xss4m"` unless noted.

### 1. Comparison blind-spot audit (baseline `28e9d2a`)
- Audited all `*Parity.java` files for raw `!=`/`==`, signed-zero exemptions, skipped/filtered cases, and both-failed branches.
- Ran strict `MathParity.same` probes across 12 suites: `MeasurementParity 1000`, `CorrectionParity`, `NamedMeasurementParity 200`, `EstimationParity 15`, `SeveralEstimationParity 8`, `BuiltEstimationParity 40`, `MeanEstimationParity 20`, `AttitudeParity 500` (found G3 and G11); `ManeuverParity 500`, `GravityFileParity`, `TidesParity`, `PropagationParity 10` (0 diffs).
- Audited both-failed handling in `MeanEventsParity` (found G15) and `BuiltEstimationParity` (0 mismatches).

### 2. Source line-by-line review and direct reproducers
- Audited `docs/PORTING.md` ("Code without results"), `src/analytical/partials`, `src/atmosphere`, `src/ionosphere`, `src/gnss`, `src/estimation`, `src/math`, `src/time`, `src/measurements`, `src/propagation`, `src/three_body`, `src/daf.rs`, `src/crd.rs`, `src/ephemeris/made.rs`, and `src/ffi/*` against Orekit/Hipparchus Java source.
- Wrote targeted Java + Rust probes reproducing G1, G2, G4–G10, G12, G13.

### 3. Extended seeds (1000+) and odd-mode sweeps (baseline `28e9d2a`)
- **Passed `ALL BIT-IDENTICAL` (0 value differences):**
  - `seed=1001`: `ControlShootingParity 8`, `FieldControlParity 40`, `FieldAimParity 100`, `LambertParity 400`, `LambertCorrectionParity 100`, `RelativeMotionParity 100`, `FieldRelativeMotionParity 60`, `FieldRelativeManeuverParity 40`, `EscortParity 60`, `LeastSquaresMeanParity 15`, `FieldDetectorParity 40`, `FieldPropagatorParity 30`, `CovarianceParity 80`, `FieldCovarianceFramesParity 80`, `FieldEncounterParity 80`, `CollisionParity 200`, `FieldCollisionParity 80`, `InterpolationParity 80`, `PartialsParity 20`, `BurnPartialsParity 80`, `BuiltEstimationParity 15`, `FieldForceParity 3`, `FieldDsstPropagatorParity 3`, `FieldNumericalPropagatorParity 10`, `NamedEstimationParity 30`, `BurnEstimationParity 15`.
  - `seed=1007`: `FieldDetectorParity 40`, `FieldPropagatorParity 30`; with `-Dorekit.odd=true`: `LambertParity 10000`, `InitialOrbitParity 2000`, `FieldCollisionParity 100`, `PartialsParity 30`.
  - `seed=2026`: `BuiltEstimationParity 20`, `MeanEventsParity 30`, `MeanElementsParity 40`, `MeanPartialsParity 100`, `MeanParametersParity 40`, `NamedEstimationParity 30`, `BurnEstimationParity 15`, `FieldAimParity 100`, `FieldControlParity 40`, `FieldCovarianceFramesParity 80`, `FieldCollisionParity 80`.
- **Failures investigated:**
  - `ControlParity 100 seed=2026` -> G16a (0 value diffs).
  - `FieldTimeParity 500 -Dorekit.odd=true seed=1007` -> G16b.
  - `CollisionParity 1000 -Dorekit.odd=true seed=1007` -> 14 diffs, all documented `1.8e308` overflow `NaN` vs `±Infinity`.
- **Hit 120 s per-command cap in sweep loop (no failures printed before timeout):** `AimParity 200 seed=1001`, `ShortPeriodParity 25 seed=1001`, `FieldSwitchingParity 3 seed=1001`, `EstimationParity 6 seed=1001`, `ForceEstimationParity 30 seed=1001`, `SeveralEstimationParity 6 seed=1001`, `MeanEstimationParity 25 seed=1001`, `MeanBatchParity 15 seed=2026`.

### 4. CPU levels and full LTO release build (baseline `28e9d2a`)
- **`x86-64-v4` (`quick`, AVX-512 + AVX2 + FMA, `target/x86-64-v4/quick/liborekit_rs.so`):** 16 suites passed (`ALL BIT-IDENTICAL` / `ALL IDENTICAL`): `MathParity`, `HostileParity 1000`, `TleParity`, `FrameParity 2000`, `PropagationParity 10`, `TidesParity`, `IonosphereParity`, `AirDensityParity`, `AtmosphereParity`, `MeanElementsParity 40`, `PartialsParity 20`, `FieldOrbitParity 40`, `FieldForceParity 3`, `BuiltEstimationParity 15`, `ControlParity 100`, `CollisionParity 200`. **0 differences.**
- **`x86-64` portable (`quick`, `--cfg orekit_rs_portable`, `target/x86-64/quick/liborekit_rs.so`):** 16 suites covering every AVX2-split module passed (`ALL BIT-IDENTICAL` / `ALL IDENTICAL`): `MathParity`, `HostileParity 1000`, `TleParity`, `FrameParity 2000`, `PropagationParity 10`, `PartialsParity 20`, `TidesParity`, `DisplacementParity`, `IonosphereParity`, `DelayPartialsParity`, `AirDensityParity`, `AtmosphereParity`, `AnalyticalParity`, `KeplerParity`, `Sp3Parity`, `EphemerisFileParity`. **0 differences.**
- **Full LTO release build (`lto = "fat"`, `codegen-units = 1`, `target/release/liborekit_rs.so`, ~30 min, ~10.2 GiB peak RSS):** 19 suites passed (`ALL BIT-IDENTICAL` / `ALL IDENTICAL`): all 16 from `x86-64-v4` plus `DisplacementParity`, `DelayPartialsParity`, `AnalyticalParity`. **0 differences.**

### 5. Post-fix verification (final commit `a9bff21`)
- `tools/cargo.sh test`: 288 unit tests + 5 integration tests + 13 doctests passed (0 failed).
- Rebuilt `OREKIT_RS_PROFILE=quick tools/build.sh` and ran all 25 touched Java parity suites, all passing `ALL BIT-IDENTICAL` / `ALL IDENTICAL TO THE ATTOSECOND`: `MatricesParity`, `NamedMeasurementParity 200` (strict), `MeasurementParity 1000`, `CorrectionParity`, `EstimationParity 10`, `SeveralEstimationParity 8`, `BuiltEstimationParity 40 BROUWER_LYDDANE`, `PartialsParity 20`, `AtmosphereParity`, `DensityGradientParity`, `FieldEnvironmentParity`, `NamedAmbiguityParity`, `GnssProcessingParity`, `IonosphereParity`, `FieldIonosphereParity 50`, `DelayPartialsParity`, `TimeParity`, `MathParity`, `HostileParity 1000`, `ConversionParity`, `FrameFitParity 30`, `CrdParity`, `ThreeBodyParity`, `FreeMotionParity`, `DafParity 5000`.

---

## What was not reached

- Separate full-LTO builds for `x86-64-v2` and `x86-64-v3` via `tools/check-arch.sh` (each full-LTO build takes ~30 minutes; tested `x86-64` portable and `x86-64-v4` in `quick`, plus portable default in full-LTO `release`).
- Running the complete `tools/parity.sh` (all 96 parity classes) against the full-LTO release library or against the final quick rebuild (only the 19 release suites and 25 post-fix suites listed above were run).
- Non-x86-64 architectures (such as aarch64).
- Dynamic sanitizers / Miri (ASan, TSan, UBSan) across `src/ffi/*`.
- Re-running the 8 heavy extended-seed suites that exceeded 120 s in the sweep loop with longer time budgets.
- Editing or stress-testing fixes inside `src/frames` and `src/attitude` (deferred because of P17).
