# Earth forces in multiple shooting

The commands with `tools/java.sh` belong to the former Java bridge; `docs/PURE-RUST.md` names the last commit that has it.

Started from `03a9117` on `shooting-forces`. Java reference `456fa3608`, ABI 165.

## Baseline

`tools/quick.sh FreePartialsParity` exited 0 with all five groups bit-identical. The four groups of 400 derivative cases reported 174, 242, 246 and 211 refusals. They include 98, 126, 168 and 155 cases outside the port's derivative support. The 800 shooting cases reported 355 refusals. The suite recorded 2 endless impulse sequences, 5 missing attitude rates and 18 slow cases left out, and 58 substitutions of a fixed attitude. An earlier unoptimized build segfaulted before reporting any results and the larger-stack retry was stopped in favour of the normal quick profile.

## Implementation

Each arc uses propagation's settings and job via `Shared::new` and `Shared::forces`. Patches supply the current states and dates, including the reset to 1000 kg after correction (F232). Only a pull corresponding to `ThirdBodyAttractionEpoch` contributes directly to the epoch column (F236). The Java overload with separate lists still works, with zero areas for light and drag. The overload taking `RustFreeMotion.Arc` accepts both areas and coefficients.

The new near-Earth comparisons start from straight lines or Keplerian orbits independently of the two propagators. They check every patch, including low bits of attoseconds, and keep the old cases with their original random sequences.

## Attitude rates

The first comparison of the new mixed arcs uncovered a correction that sends the satellite very far from Earth on a nearly radial path (case 2 in series 0). At this point Orekit throws while finding the rate of the centre-pointing attitude, as in F75. The initial Rust run continued with very small steps and was stopped to investigate. The mapper needs the ordinary rate with the acceleration of the step, then the gradient converter checks it again with different rounding and a different tolerance. The port uses its existing attitude and coordinate operations to check whether both exist, only for this law in GCRF in the epoch equations. It also checks the interpolation stages. There is no new public field interface.

The isolated case now reports one refusal on both sides, with no exclusion. Of 12 almost radial motions with the gravity field alone, the ordinary check caught three refusals and the converter check the fourth. All 12 agree. No change to the shooting equations was needed.

## Step 1

The optimized quick build passed. `FreeMotionParity 50 shooting` compared 50 searches for each of gravity, sunlight, Harris-Priester drag, NRLMSISE-00 drag, solid tides, ocean tides and all together, plus the 12 rate checks and two low sunlit paths with a burn across a join and Lense-Thirring relativity. `FreePartialsParity 200 0 earth-shooting` compared 25 further searches with manoeuvres and other forces, 13 refused, none left out. Both exited 0 with zero differences.

Still open at this point are different models on successive arcs, dedicated constraint, limit and failure cases, deliberate errors and the full build and regressions. No build failures remain.

## Step 2

Added varying arcs, each with its own forces, integration settings and job. The searches fix components and dates, ask for values including a repeated constraint, and use iteration limits of 0, 1, 2 and 4. The new directed refusals start the second arc below the Harris-Priester table or inside the body that hides the Sun.

In the first expanded run some corrections turned arcs of seconds into many years (one reached 5.84e12 s). Stopped the run and the initial release build to trace them. A diagnostic guard at 30000 s flagged seven of 208 searches as differences on purpose. For the varying arcs the comparison now uses the existing Orekit step and span limits and runs the same input again at the last complete iteration if a correction exceeds them. It prints the case and limit, keeps the original draws and checks all returned patches. An overlong initial arc fails the test.

The quick build with a larger Java stack passed FreeMotionParity 0 shooting with 12 almost radial cases, two low sunlit cases, four second-arc refusals and eight varying searches, zero differences. This run also contained a trial check for non-finite slopes in a rejected step. The larger run and deliberate errors are still open. Case 70 of the new mixed searches made Orekit stop at 209.589 s of the third propagation with a NaN during integration while Rust continued. Investigating F290.

## Step 3

For case 70, the slope at the last interpolation stage of a rejected step from 151.29018849098614 s with length 58.29895030657071 s had three infinite accelerations. Their zero weights give NaNs in Hipparchus (F290). The bridge now uses the existing ForceEstimationParity.Steady for shooting with NRLMSISE-00, retaining the bounds and tolerances of each arc. The comparisons print its count of recovered steps. The experimental change in the shared Rust integrator was discarded. Two obsolete release builds were stopped while investigating.

In a shorter version of this fall towards Earth, changing the end time between 198 and 210 seconds exposed a distinct refusal. At 204 seconds the infinite acceleration occurs one stage earlier. NumericalTimeDerivativesEquations.addNonKeplerianAcceleration multiplies it by the zero entries of the Cartesian Jacobian in the position rows, so the next position is undefined. NRLMSISE00.Output.densu throws before the error estimate. In Rust the position rows are the velocity directly. The epoch equations with this atmosphere now refuse a stage reached with infinite velocity. This case differed before the change. No new upstream finding.

In the quick build with a larger stack, FreeMotionParity 0 shooting and case 70 of FreePartialsParity 1600 0 earth-shooting both exited 0 when run separately. The earlier combined shell command returned 1 despite both logs reporting bit identity. All 39 focused searches agree, including 13 re-entries with seven refusals and two recovered steps. In case 70 Steady recovered one step. The third propagation then passed the existing 5000-step limit. The comparison retained the draw and checked the patches after two corrections. Counts of starts now give the iteration to compare directly in both new groups.

## Release checks

The default tools/build.sh passed. tools/cargo.sh test passed all 234 unit tests, five integration tests and four doc tests. tools/cargo.sh clippy exited 0 with 37 warnings on unchanged lines.

The following full comparisons with tools/java.sh exited 0 with zero differences.

- FreePartialsParity ran the five baseline groups with exactly the same refusal, exclusion and substitution counts as before, plus 200 mixed searches near Earth, 89 refused. Steady recovered one step. No additional exclusions.
- FreeMotionParity ran 3099 cases including 601 new shooting cases and the original 100 searches (31 refused). The new groups were 12 almost radial (four refused), two with thrust, 16 second-arc refusals, 208 varying (13 refused), 13 re-entries (seven refused) and seven groups of 50 with individual or combined forces. Steady recovered two steps. The control comparisons also passed for 22400 states, 640 paths and 640 searches.
- ThreeBodyParity ran 88519 cases, including 150 shooting cases (30 refused).
- OtherTidesParity passed all 69 groups including 12 searches near the Moon (four refused).

Eight searches were compared at the last completed correction because the next propagation exceeded the existing limits. Mixed case 70 and varying case 173 reached two corrections. Varying cases 77, 102, 141, 143, 189 and 197 reached one. These results do not cover the subsequent corrections.

ForceEstimationParity exited 0 after sharing Steady. All six refusal checks of 950 values passed. For 494 parameters in 201 cases the fit, two filters and two smoothers compared 42223, 329007, 151704, 300390 and 147150 values with zero differences. No steps were recovered in this suite.

After the merge with main, whose low steps end where those of Orekit do (F290), shooting is compared with Orekit's own integrator again, without Steady. The 13 re-entries then have nine refusals.

## Deliberate errors and final status

All 21 changes in the shooting block of tools/check-small-errors.sh were caught by value differences. The quick profile used optimization level 0, 256 code generation units and a 16 MB Java stack for these tests. All four invocations exited 0.

- FreeMotion with src/ffi/free.rs caught 16 changes to forces, arc settings, jobs, constraints and iteration limits.
- FreeMotion with src/propagation/free/varied.rs caught both missing attitude rate checks.
- FreeMotion with the infinite velocity check in src/propagation/partials/mod.rs caught the missing atmospheric refusal.
- FreePartials with src/ffi/free.rs caught the two updated substitutions for manoeuvres and less common forces with case 0. The unchanged run passed first. The full release run above used all cases.

The source was restored after each error. No change remains in the shared Rust integrator. The coverage script reports 128889 of 188608 lines (68.3%, or 78.2% excluding Field classes). All requested steps build and pass within the propagation limits recorded above. There are no new upstream findings. The Field versions, restricted three-body shooting and control code were outside this work.
