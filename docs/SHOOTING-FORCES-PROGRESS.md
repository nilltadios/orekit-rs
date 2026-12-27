# Earth forces in multiple shooting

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
