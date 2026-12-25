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

- The release build at c15228e passed. All 171 Rust tests passed, including the zero-interval regression test. Clippy completed with 32 warnings on unchanged lines.
- NumericalEventParity compared 998 propagations with 855 manoeuvres and 2,430 events. Both sides stopped 311 times and failed 20 times. No differences.
- The Java-only reproduction `tools/java.sh UpstreamFindings zeroApsideInterval` shows four identical dates and intervals, all zero. See NEW-1 in [the findings](UPSTREAM-FINDINGS.md). Rust reports failure at that date. The comparison checks the date too.
- Repeating the boundary checks gave 486 periapsis searches with 2,649 events and 482 apoapsis searches with 2,296 events. All agreed, including two stalled periapsis searches. The slow apoapsis case advanced by 211 attoseconds per check and finished normally.

## In progress

- The release comparison has passed all four adaptive interval groups. Through adaptive elevation, the first 43 propagation groups compared 20,386 searches and 66,466 events with zero differences. The first full run stalled during the two periapsis searches above.
- `tools/check-small-errors.sh Event` is being repeated after 309664d. The previous script passed several arguments as one in altered runs, so an exception could look like detection. Those results do not count. The first runs with correct arguments missed the reversed rate near angular opposition and a small change to the slope filter at a decreasing crossing. Both need additional cases and repeat checks. Run deliberate errors only in a clean checkout.

## Scope

Angular extrema support bodies and stations in GCRF and TEME. Rings use spherical polygon holes. The adaptive intervals require an orbit. The returned event list has dates, directions and indices, so the handlers omit Java callback lifecycles, state and reset snapshots and secondary trajectories.
