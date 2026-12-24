# Event port verification

The six changes on `events-rest` start at `cloud-all` commit `2a17c00`. The reference is Orekit `456fa3608`.

| Commit | Change | Direct comparisons with Orekit | Differences |
| --- | --- | ---: | ---: |
| 4085808 | Extrema of angular separation | 20,000 | 0 |
| 60a800d | ITU-R P.834 in elevation, masks and night | 20,000 | 0 |
| 61014e8 | Polygonal regions including holes, viewed from the satellite and from the ground | 20,000 each | 0 |
| 9b075ee | Eclipses by other planets | 20,000 | 0 |
| 9ffcf8d | Intervals for either apside, periapsis, apoapsis and elevation | 20,000 each | 0 |
| ea5c556 | Counting, recording, combined responses and last occurrences | 20,000 | 0 |

The detector samples compare both the switching value and the interval at a random date. The handler cases compare actual Orekit handlers with the list operations. Reproduce with
`JAVA_OPTS="-Xmx2g -Dsamples=true" tools/java.sh EventParity 20000 "extreme separation,radio,polygon,planet,adaptive,handlers"`.
Propagation tests are separate and include searches in both directions and searches that start or end at an event.

## Completed checks

- The release build passed. All 170 Rust tests passed. Clippy completed with 32 warnings on unchanged lines.
- NumericalEventParity compared 998 propagations with 855 manoeuvres and 2,430 events. Both sides stopped 311 times and failed 20 times. No differences.

## In progress

- A full EventParity run stalled in Orekit at an event boundary. Three cases in the first 250 draws per kind repeat the same date with a zero interval, twice at periapsis and once at apoapsis. The first periapsis example can be run with `JAVA_OPTS="-Xmx2g -Dcase=67" tools/java.sh EventParity 250 "adaptive periapsis"`. It can run indefinitely at ea5c556. A Java-only reproduction and comparison of failure dates are pending.
- The full EventParity run, the related comparisons, `tools/check-small-errors.sh Event` and `tools/check-event-tests.sh` are pending. Run deliberate errors only in a clean checkout.

## Scope

Angular extrema support bodies and stations in GCRF and TEME. Rings use spherical polygon holes. The adaptive intervals require an orbit. The returned event list has dates, directions and indices, so the handlers omit Java callback lifecycles, state and reset snapshots and secondary trajectories.
