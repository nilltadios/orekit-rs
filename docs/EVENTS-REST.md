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

- The release build at fc35c60 passed. All 171 Rust tests passed, including the zero-interval regression test. Clippy completed with 32 warnings on unchanged lines.
- EventParity compared 23,313 searches with 75,295 events, 7,934 searches starting or ending at an event and 2,881 tangent cases. It reported 5,048 stops, 61 failures on both sides and three cases left out for attitude by the existing harness. Zero differences. After the extra boundary tests the time interval group was rerun with 528 searches and 1,185 events, also with zero differences. Counting the 51 additional searches once gives 23,364 searches and 75,482 events. The separate adjustable-interval driver comparison had 10,000 cases, 154 refused by both sides, 14,167 events and zero differences. All 250 additional handler cases agreed.
- NumericalEventParity with the 100 extra impulse checks at 4efd071 compared 1,098 propagations with 955 manoeuvres and 2,476 events. Both sides stopped 311 times and failed 20 times. No differences.
- The clean run of `NumericalEventParity 8000 5` compared 8,091 propagations with 7,146 manoeuvres and 19,453 events. Both sides stopped 2,349 times and failed 150 times. Zero differences.
- The Java-only reproduction `tools/java.sh UpstreamFindings zeroApsideInterval` shows four identical dates and intervals, all zero. See NEW-1 in [the findings](UPSTREAM-FINDINGS.md). Rust reports failure at that date. The comparison checks the date too.
- Repeating the boundary checks gave 486 periapsis searches with 2,649 events and 482 apoapsis searches with 2,296 events. All agreed, including two stalled periapsis searches. The slow apoapsis case advanced by 211 attoseconds per check and finished normally.
- FreeEventParity matched on all four groups, reporting 1,599 propagations and 5,193 events, 171 stops and 99 failures in Orekit. The existing harness reported one endless impulse sequence and two missing attitude rates left out, and ten fixed initial attitudes. In 16 searches the detector returned zero 2,000 times in a row. The comparison applies this existing Java limit to Rust too, including direct view case 591. The limit is off in ordinary propagation.
- The related comparisons all reported zero differences.

| Comparison | Reported volume |
| --- | ---: |
| KeplerParity | 11,402,400 values |
| MagneticParity | 2,502,920 values and four refusal checks |
| BodyParity | 23,100 dates |
| BodyFramesParity | 416,013 cases |
| FieldOfViewParity | 469,519 cases |
| GeometryParity | 1,000,966 cases |

## Deliberate errors

- At 765d50a the clean tests passed for 20,001 angular samples and 401 slope searches. Repeating the two missed mutations caught one difference each, at opposition and just before a decreasing crossing.

- All 16 changes in `tools/check-event-tests.sh` produced differences across the initial run and two focused repeats. The original run caught 14. The added decreasing crossing caught the slope error in one search. Enabling a detector briefly around an impulse caught the omitted reset in 17 searches in NumericalEventParity 8000 5.

- `tools/check-small-errors.sh Event` is being repeated after 309664d. The previous script passed several arguments as one in altered runs, so an exception could look like detection. Those results do not count. All 17 newly added errors were detected including the separate opposition rerun. Of 52 total mutations, 47 have run. The targeted boundary checks caught all three missed date changes. The shift correction produced 23 differences, tied stops produced two, and a crossing after a function touched zero produced 12. All 51 extra searches matched without an error, including 187 events. Two older mutations hit the script’s own limit, one in tessellation and one in backward time interpolation. Five root solver checks remain. Run deliberate errors only in a clean checkout.

## Scope

Angular extrema support bodies and stations in GCRF and TEME. Rings use spherical polygon holes. The adaptive intervals require an orbit. The returned event list has dates, directions and indices, so the handlers omit Java callback lifecycles, state and reset snapshots and secondary trajectories.
