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

The 180,001 detector samples compare both the switching value and the interval at a random date or at opposition. The handler cases compare actual Orekit handlers with the list operations. Reproduce with
`JAVA_OPTS="-Xmx2g -Dsamples=true" tools/java.sh EventParity 20000 "extreme separation,radio,polygon,planet,adaptive,handlers"`.
Propagation tests are separate and include searches in both directions and searches that start or end at an event.

## Completed checks

The release build at fc35c60 passed. All 166 unit tests and five integration tests passed, including the zero-interval regression test. Clippy completed with 32 warnings on unchanged lines.

| Release comparison | Propagations | Events | Stops | Failures on both sides | Differences |
| --- | ---: | ---: | ---: | ---: | ---: |
| EventParity, including the boundary rerun | 23,364 | 75,482 | 5,054 | 61 | 0 |
| NumericalEventParity | 1,098 | 2,476 | 311 | 20 | 0 |
| NumericalEventParity 8000 5 | 8,091 | 19,453 | 2,349 | 150 | 0 |
| FreeEventParity | 1,599 | 5,193 | 171 | 99 | 0 |

- The full EventParity run had 23,313 searches with 75,295 events, 5,048 stops, 7,934 searches starting or ending at an event and 2,881 tangent cases. The existing harness left out three cases for attitude. The table replaces the 477 time interval searches with the final run of that group, 528 searches and 1,185 events. The 51 extra searches added 187 events and six stops. The separate adjustable-interval driver comparison had 10,000 cases, 154 refused by both sides, 14,167 events and zero differences. All 250 additional handler cases agreed.
- The numerical runs included 100 extra impulse checks each and compared 955 and 7,146 manoeuvres respectively. The harness omitted two and nine cases respectively for endless impulses or unavailable attitudes.
- The initial full quick comparison was stopped when periapsis checks failed to advance. Focused quick checks and the release comparison passed after adding the guard. The full quick comparison was not repeated.
- The Java-only reproduction `tools/java.sh UpstreamFindings zeroApsideInterval` shows four checks at the same date, each with a zero interval. See NEW-1 in [the findings](UPSTREAM-FINDINGS.md). Rust reports failure at that date. The comparison checks the date too.
- Repeating the boundary checks gave 486 periapsis searches with 2,649 events and 482 apoapsis searches with 2,296 events. All agreed, including two stalled periapsis searches. The slow apoapsis case advanced by 211 attoseconds per check and finished normally.
- In FreeEventParity the existing harness reported one endless impulse sequence and two missing attitude rates left out, and ten fixed initial attitudes. In 16 searches the detector returned zero 2,000 times in a row. The comparison applies this existing Java limit to Rust too, including direct view case 591. The limit is off in ordinary propagation.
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

Use a clean checkout for the deliberate errors. The totals include focused repeats after adding cases. The initial event test script exited with status 1.

- All 16 changes in `tools/check-event-tests.sh` produced differences. The original run caught 14. The added decreasing crossing at 765d50a caught the slope error in one of 401 searches. Enabling a detector briefly around an impulse at 4efd071 caught the omitted reset in 17 searches in NumericalEventParity 8000 5.
- Before 309664d, the small-error script passed several arguments as one during altered runs, so an exception could look like detection. Those results do not count.
- The corrected `tools/check-small-errors.sh Event` was interrupted after 51 results. Running the last change separately with `tools/check-small-errors.sh Event 'if points > 2 && to - from != points'` caught 70 differences. Across those 52 checks, 46 produced numerical differences, two reached the script's limit and four were missed. Focused repeats caught the four misses, bringing the total with numerical differences to 50 of 52. All 17 new changes produced numerical differences, including one at opposition. The three older date changes produced 23 differences for rounding the shift, two for tied stops and 12 for a crossing after touching zero.
- Two older changes reached the script's limit in tessellation and backward time interpolation. The script counted them as failures. Neither produced a numerical result.

Each number below is the count of differing cases for one new deliberate error. Counts from different errors can include the same case.

| Rule changed | Differing cases |
| --- | ---: |
| Station position, separation derivative denominator, sign at opposition, ephemeris time | 168, 830, 1, 104 |
| Refraction altitude | 500 |
| Angular radius and polygon margin | 248, 1,000 |
| Position of the occulting planet in its frame | 500 |
| Forward periapsis, backward apoapsis, elevation interval, date of stalled check | 194, 196, 285, 1 |
| Stop marker, counter, last occurrence, stop priority, restart on the other slope | 308, 448, 168, 202, 11 |

## Scope

Angular extrema support bodies and stations in GCRF and TEME. Rings use spherical polygon holes. The adaptive intervals require an orbit. The returned event list has dates, directions and indices, so the handlers omit Java callback lifecycles, state and reset snapshots and secondary trajectories.
