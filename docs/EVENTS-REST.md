# Event port verification

The six changes on `events-rest` start at `cloud-all` commit `2a17c00`. The reference is Orekit `456fa3608`.

| Commit | Change | Direct comparisons with Orekit | Differences |
| --- | --- | ---: | ---: |
| 4085808 | Extrema of angular separation, including opposition added in 765d50a | 20,001 | 0 |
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
- EventParity compared 23,312 searches with 75,295 events, 7,934 searches starting or ending at an event and 2,881 tangent cases. It reported 5,048 stops, 61 failures on both sides and three cases left out for attitude by the existing harness. Zero differences. The separate adjustable-interval driver comparison had 10,000 cases, 154 refused by both sides, 14,167 events and zero differences. All 250 additional handler cases agreed.
- NumericalEventParity compared 998 propagations with 855 manoeuvres and 2,430 events. Both sides stopped 311 times and failed 20 times. No differences.
- The Java-only reproduction `tools/java.sh UpstreamFindings zeroApsideInterval` shows four identical dates and intervals, all zero. See NEW-1 in [the findings](UPSTREAM-FINDINGS.md). Rust reports failure at that date. The comparison checks the date too.
- Repeating the boundary checks gave 486 periapsis searches with 2,649 events and 482 apoapsis searches with 2,296 events. All agreed, including two stalled periapsis searches. The slow apoapsis case advanced by 211 attoseconds per check and finished normally.

- MagneticParity, BodyParity, BodyFramesParity, FieldOfViewParity and GeometryParity passed with zero differences.
- At 765d50a the clean tests passed for 20,001 angular samples and 401 slope searches. Repeating the two missed mutations caught one difference each, at opposition and just before a decreasing crossing.

## In progress

- KeplerParity passed. FreeEventParity passed its first three groups, then stalled in Rust in case 591. The isolated case uses a direct view detector during a backward propagation in the Earth-Moon barycentric frame.
- `tools/check-small-errors.sh Event` is being repeated after 309664d. The previous script passed several arguments as one in altered runs, so an exception could look like detection. Those results do not count. The first `tools/check-event-tests.sh` run caught 14 of 16. The slope filter now catches its error. Losing an enabling filter reset went undetected with the expanded detector list in NumericalEventParity 8000 5. Commit 4efd071 adds 100 checks around impulses. The expanded quick run passed 1,098 propagations with 955 manoeuvres and 2,476 events. The deliberate error is being repeated. All 17 newly added small errors were detected including the separate opposition rerun. The older mutations are still running. Run deliberate errors only in a clean checkout.

## Scope

Angular extrema support bodies and stations in GCRF and TEME. Rings use spherical polygon holes. The adaptive intervals require an orbit. The returned event list has dates, directions and indices, so the handlers omit Java callback lifecycles, state and reset snapshots and secondary trajectories.
