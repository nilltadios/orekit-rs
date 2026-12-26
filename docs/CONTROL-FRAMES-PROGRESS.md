# Optimal control in other frames

Steps 1 and 2 are implemented. The full OtherFramesParity regression run is in progress. Everything else below passed. Multiple shooting and general Field interfaces are outside the requested work.

## Starting point

Started at 51c4381. The quick build passed ControlParity (25 checks) and ThreeBodyParity (8), both bit-identical. The 233 Rust tests passed. The inventory at the start is in PORTING.md (b2ac672).

## Equations in a frame

0b7793c added ordered terms, rates and both Hamiltonians, with ABI 145. The first 2,688-state comparison exposed signed zeros and refusal of a zero direction. After matching both, all states agreed, including 130 refusals. There is no implicit central attraction. The Hamiltonian in the existing convention and that of the Orekit provider (F155) are both available.

The release build succeeded. ControlParity (26 checks), ThreeBodyParity (8) and FreeMotionParity (11) reported bit-identical results. A second seed (27419) matched on 14,336 states including 131 refusals. All 235 Rust tests passed. Clippy completed with 37 existing warnings. All 21 deliberate errors compiled and gave different answers.

## Single shooting in a frame

After the push of 0b7793c, fetched and merged main at 223e8db in a5cea8c. It had OtherFramesParity and propagation in turning frames. The merge passed cargo check.

7801750 and e860725 added propagation and shooting with all five integration methods, absolute and orbital boundaries, a Cartesian predicate in Rust and the internal gradients required for Newton's method. The initial comparison found fixed-step builder refusals (NEW-1) and missing switch detectors in the standalone Java path comparison. The comparison now installs the same detectors as the search. The Rust side reproduces the refusal. The Java-only reproduction confirmed all five builders.

All 28 further deliberate errors gave different values. For the 49 error checks the quick profile used optimization level 0 and 256 code generation units. The source was clean again before the release build.

The release build passed, as did all 242 Rust tests (233 library, 5 integration and 4 documentation). Clippy completed with 37 warnings outside the changed files. The following release comparisons were bit-identical.

| Suite | Checks | New cases |
| --- | ---: | --- |
| ControlParity | 33 | 44,800 states (129 refused), 1,280 paths, 1,280 searches, 9 exact boundary cases and 20 searches with orbital boundaries |
| FreeMotionParity | 16 | 22,400 states (65 refused), 640 paths and 640 searches without Kepler |
| ThreeBodyParity | 8 | Existing comparisons |
| PropagationParity | 13 | Existing comparisons |

Each path also checks three samples. Each search checks the start and end states, convergence, iteration count and refusal. A non-converged search returns the last candidate evaluated (F159). The fixed-step builders reject non-inertial frames (NEW-1). The two adaptive builders accept them with inertial forces.
